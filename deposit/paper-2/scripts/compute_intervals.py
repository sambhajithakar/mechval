#!/usr/bin/env python3
"""Depletion metrics with intervals, per PRESPEC-ADDENDUM-INTERVALS.md.

Reads the full-run splits and weights, re-runs inference on the three held-out regimes,
reproduces the published ROC AUC exactly as an acceptance test, then computes average
precision and MCC at a fixed 0.5 threshold with cluster and naive bootstrap intervals.

The frozen scorer is not imported and not touched. The attribution endpoints are not touched.
"""
import ast, json, os, sys
import numpy as np
import torch
import torch.nn as nn

P2 = "/mnt/project-files/xai-microbiome-toxicity/submission/paper-2"
STAGE = "/mnt/user-data/uploads/paper2-stage06/p2run/paper-2/pipeline/work"
EMB = os.path.join(STAGE, "embeddings")
SEED_BOOT = 20261229
NBOOT = 2000
THRESH = 0.5

sys.path.insert(0, os.path.join(P2, "pipeline", "lib"))
from pipeline_io import load_smiles                      # noqa: E402
from rdkit import Chem                                   # noqa: E402
from rdkit.Chem import rdFingerprintGenerator            # noqa: E402

# ---- the model, copied verbatim from steps/07_train_mil.py and asserted equal to it -------
HID, NBITS = 960, 2048


class DrugConditionedMIL(nn.Module):
    def __init__(self, d_prot=HID, d_drug=NBITS, h=128, drug_in_head=True):
        super().__init__()
        self.drug_in_head = drug_in_head
        self.prot = nn.Sequential(nn.Linear(d_prot, h), nn.ReLU())
        self.drug = nn.Sequential(nn.Linear(d_drug, h), nn.ReLU())
        self.V = nn.Linear(2 * h, h)
        self.U = nn.Linear(2 * h, h)
        self.w = nn.Linear(h, 1)
        self.head = nn.Sequential(nn.Linear((2 if drug_in_head else 1) * h, h),
                                  nn.ReLU(), nn.Linear(h, 1))

    def forward(self, x, d):
        hp = self.prot(x)
        hd = self.drug(d).expand(hp.shape[0], -1)
        z = torch.cat([hp, hd], dim=1)
        a = self.w(torch.tanh(self.V(z)) * torch.sigmoid(self.U(z))).squeeze(1)
        a = torch.softmax(a, dim=0)
        pooled = (a.unsqueeze(1) * hp).sum(0)
        bag = torch.cat([pooled, hd[0]], dim=0) if self.drug_in_head else pooled
        return self.head(bag).squeeze(), a


def _class_src(path, name):
    tree = ast.parse(open(path, encoding="utf-8").read())
    for node in tree.body:
        if isinstance(node, ast.ClassDef) and node.name == name:
            src = ast.unparse(node)
            # the one legitimate difference: step 07 takes the default from its env-read
            # DRUG_IN_HEAD, this script takes it from the variant being run
            return src.replace("drug_in_head=DRUG_IN_HEAD", "drug_in_head=_DEFAULT") \
                      .replace("drug_in_head=True", "drug_in_head=_DEFAULT")
    raise SystemExit("class %s not found in %s" % (name, path))


assert _class_src(__file__, "DrugConditionedMIL") == _class_src(
    os.path.join(P2, "pipeline", "steps", "07_train_mil.py"), "DrugConditionedMIL"), \
    "the model class here is not step 07's class"
print("model class matches step 07 (AST)", flush=True)

# ---- splits -------------------------------------------------------------------------------
sp = json.load(open(os.path.join(STAGE, "model", "SPLITS.json")))
bags = sp["bags"]
held_d, held_s = set(sp["held_out_drugs"]), set(sp["held_out_strains"])
splits = {"train": [], "unseen_pair": [], "unseen_strain": [], "unseen_drug": []}
for i, b in enumerate(bags):
    dh, sh = b["drug"] in held_d, b["strain"] in held_s
    splits["unseen_pair" if (dh and sh) else "unseen_drug" if dh else
           "unseen_strain" if sh else "train"].append(i)
for k, v in sp["sizes"].items():
    assert len(splits[k]) == v, (k, len(splits[k]), v)
print("split sizes reproduce SPLITS.json:", sp["sizes"], flush=True)

# ---- drug fingerprints ----------------------------------------------------------------------
gen = rdFingerprintGenerator.GetMorganGenerator(radius=2, fpSize=NBITS)
smiles = load_smiles(os.path.join(P2, "..", "..", "data", "zimmermann2019",
                                  "TableS2_DrugScreenInfo.csv"))
drug_fp = {}
for name, s in smiles.items():
    m = Chem.MolFromSmiles(s)
    if m is not None:
        drug_fp[name] = np.array(gen.GetFingerprint(m), dtype=np.float32)
print("drugs with a usable SMILES:", len(drug_fp), flush=True)

emb_cache = {}


def bag_matrix(asm):
    if asm not in emb_cache:
        emb_cache.clear()
        with np.load(os.path.join(EMB, "%s.npz" % asm)) as z:
            emb_cache[asm] = z["emb"].astype(np.float32)
    return emb_cache[asm]


def infer(variant):
    model = DrugConditionedMIL(drug_in_head=(variant == "drughead"))
    sd = torch.load(os.path.join(STAGE, "model", "mil-%s.pt" % variant),
                    map_location="cpu", weights_only=True)
    model.load_state_dict(sd)
    model.eval()
    out = {}
    for regime in ("unseen_strain", "unseen_drug", "unseen_pair"):
        idxs = sorted(splits[regime], key=lambda i: bags[i]["assembly"])
        ys, ps, drugs, strains = [], [], [], []
        with torch.no_grad():
            for n, i in enumerate(idxs):
                b = bags[i]
                x = torch.from_numpy(bag_matrix(b["assembly"]))
                d = torch.from_numpy(drug_fp[b["drug"].upper()]).unsqueeze(0)
                logit, _ = model(x, d)
                ys.append(float(b["y"])); ps.append(float(torch.sigmoid(logit)))
                drugs.append(b["drug"]); strains.append(b["strain"])
                if n % 500 == 0:
                    print("  %s %s %d/%d" % (variant, regime, n, len(idxs)), flush=True)
        out[regime] = {"y": np.array(ys), "p": np.array(ps),
                       "drug": np.array(drugs), "strain": np.array(strains)}
    return out


# ---- metrics ---------------------------------------------------------------------------------
def auroc(y, p):
    if y.min() == y.max():
        return None
    order = np.argsort(p, kind="mergesort")
    r = np.empty(len(p), dtype=float)
    sp_ = p[order]
    i = 0
    ranks = np.arange(1, len(p) + 1, dtype=float)
    while i < len(p):
        j = i
        while j + 1 < len(p) and sp_[j + 1] == sp_[i]:
            j += 1
        r[order[i:j + 1]] = ranks[i:j + 1].mean()
        i = j + 1
    n1 = y.sum(); n0 = len(y) - n1
    return (r[y == 1].sum() - n1 * (n1 + 1) / 2) / (n1 * n0)


def average_precision(y, p):
    if y.sum() == 0:
        return None
    order = np.argsort(-p, kind="mergesort")
    ys = y[order]
    tp = np.cumsum(ys)
    prec = tp / np.arange(1, len(ys) + 1)
    return float((prec * ys).sum() / y.sum())


def mcc_at(y, p, thr=THRESH):
    yhat = (p >= thr).astype(int)
    tp = int(((yhat == 1) & (y == 1)).sum()); tn = int(((yhat == 0) & (y == 0)).sum())
    fp = int(((yhat == 1) & (y == 0)).sum()); fn = int(((yhat == 0) & (y == 1)).sum())
    den = float((tp + fp) * (tp + fn) * (tn + fp) * (tn + fn)) ** 0.5
    return (None if den == 0 else (tp * tn - fp * fn) / den), {"tp": tp, "fp": fp,
                                                               "tn": tn, "fn": fn}


def boot(y, p, clusters, fn):
    """percentile bootstrap; clusters=None means the naive per-row resample"""
    rng = np.random.default_rng(SEED_BOOT)
    vals, discarded = [], 0
    if clusters is None:
        n = len(y)
        for _ in range(NBOOT):
            take = rng.integers(0, n, n)
            v = fn(y[take], p[take])
            if v is None:
                discarded += 1
            else:
                vals.append(v)
    else:
        uniq = np.unique(clusters)
        index = {c: np.flatnonzero(clusters == c) for c in uniq}
        for _ in range(NBOOT):
            pick = rng.integers(0, len(uniq), len(uniq))
            take = np.concatenate([index[uniq[k]] for k in pick])
            v = fn(y[take], p[take])
            if v is None:
                discarded += 1
            else:
                vals.append(v)
    if not vals:
        return None, None, discarded, 0
    lo, hi = np.percentile(vals, [2.5, 97.5])
    return float(lo), float(hi), discarded, len(vals)


CLUSTER_BY = {"unseen_strain": "strain", "unseen_drug": "drug", "unseen_pair": "drug"}
published = {v: json.load(open(os.path.join(P2, "pipeline", "out",
                                            "TRAIN-REPORT-%s.json" % v)))["regimes"]
             for v in ("drughead", "attnonly")}

results = {"prespecification": "PRESPEC-ADDENDUM-INTERVALS.md", "n_bootstrap": NBOOT,
           "seed": SEED_BOOT, "mcc_threshold": THRESH, "variants": {}}
for variant in ("drughead", "attnonly"):
    preds = infer(variant)
    results["variants"][variant] = {}
    for regime, d in preds.items():
        y, p = d["y"], d["p"]
        a = auroc(y, p)
        pub = published[variant][regime]["auroc"]
        ok = abs(a - pub) < 1e-12
        print("ACCEPTANCE %s %s: recomputed %.16f published %.16f %s"
              % (variant, regime, a, pub, "MATCH" if ok else "MISMATCH"), flush=True)
        ap = average_precision(y, p)
        m, cm = mcc_at(y, p)
        cl = d[CLUSTER_BY[regime]]
        row = {"n": int(len(y)), "n_positive": int(y.sum()),
               "positive_rate": float(y.mean()),
               "auroc": a, "auroc_published": pub, "auroc_matches_published": bool(ok),
               "average_precision": ap, "mcc_at_0.5": m, "confusion_at_0.5": cm,
               "cluster_unit": CLUSTER_BY[regime],
               "n_clusters": int(len(np.unique(cl)))}
        for label, clusters in (("cluster", cl), ("naive", None)):
            for mname, f in (("auroc", auroc),
                             ("average_precision", average_precision),
                             ("mcc_at_0.5", lambda a_, b_: mcc_at(a_, b_)[0])):
                lo, hi, disc, used = boot(y, p, clusters, f)
                row["ci95_%s_%s" % (label, mname)] = [lo, hi]
                row["ci95_%s_%s_discarded" % (label, mname)] = disc
        results["variants"][variant][regime] = row
        print("  ", regime, json.dumps({k: v for k, v in row.items()
                                        if k.startswith(("auroc", "average", "mcc", "ci95_cluster_auroc"))},
                                       default=float), flush=True)
    # per-bag predictions for the deposit
    with open("PREDICTIONS-%s.json" % variant, "w") as fh:
        json.dump({r: {"drug": d["drug"].tolist(), "strain": d["strain"].tolist(),
                       "y": d["y"].astype(int).tolist(), "p": d["p"].tolist()}
                   for r, d in preds.items()}, fh)

with open("INTERVALS-RESULTS.json", "w") as fh:
    json.dump(results, fh, indent=1, default=float)
print("written INTERVALS-RESULTS.json")
