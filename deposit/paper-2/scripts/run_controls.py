#!/usr/bin/env python3
"""The enzyme-ablation control (prespecified) and the positive control (post hoc).

Procedure is fixed in PRESPEC-ADDENDUM-CONTROLS.md, written before this ran.
Nothing here touches lib/mechval_score.py, the trained weights, or any reported endpoint.

Run:
  P2_ROOT=... PROJ_DATA=... EMB=... MODEL=... python3 -I controls/run_controls.py
"""
import json, os, sys

import numpy as np
import torch
import torch.nn as nn

P2 = os.environ["P2_ROOT"]
PROJ_DATA = os.environ["PROJ_DATA"]
EMB = os.environ["EMB"]
MODEL = os.environ["MODEL"]
OUT = os.path.join(P2, "controls")
SEED = 20261229
N_DRAWS = 200
NBITS = 2048
HID = 960

sys.path.insert(0, os.path.join(P2, "pipeline", "lib"))
from pipeline_io import load_smiles                        # noqa: E402
from rdkit import Chem                                     # noqa: E402
from rdkit.Chem import rdFingerprintGenerator              # noqa: E402

gen = rdFingerprintGenerator.GetMorganGenerator(radius=2, fpSize=NBITS)


class DrugConditionedMIL(nn.Module):
    """Identical to steps/07_train_mil.py's declaration."""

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


# --- inputs ------------------------------------------------------------------
ref = json.load(open(os.path.join(P2, "REFERENCE-GOF.json")))
rows = {}
for p in ref["pairs"]:
    acc = p.get("protein_accession")
    if acc:
        rows.setdefault((p["drug"], p["assembly"]), set()).add(acc)
rows = {k: sorted(v) for k, v in sorted(rows.items())}
assert len(rows) == 32, f"expected endpoint A's 32 rows, got {len(rows)}"

smiles = load_smiles(os.path.join(PROJ_DATA, "zimmermann2019",
                                  "TableS2_DrugScreenInfo.csv"))
fp = {}
for name, s in smiles.items():
    m = Chem.MolFromSmiles(s)
    if m is not None:
        fp[name] = np.array(gen.GetFingerprint(m), dtype=np.float32)

cache = {}


def matrix(asm):
    if asm not in cache:
        with np.load(os.path.join(EMB, f"{asm}.npz")) as z:
            ids = [i.split()[0] for i in z["ids"].astype(str)]
            cache[asm] = (np.array(ids), z["emb"].astype(np.float32))
    return cache[asm]


def predict(model, mat, drug_vec, keep=None):
    x = torch.from_numpy(mat if keep is None else mat[keep])
    d = torch.from_numpy(drug_vec).unsqueeze(0)
    with torch.no_grad():
        logit, _ = model(x, d)
    return float(torch.sigmoid(logit))


results = {"what": "enzyme-ablation control (prespecified) and positive control (post hoc)",
           "prespecification": "controls/PRESPEC-ADDENDUM-CONTROLS.md, written before this ran",
           "seed": SEED, "n_random_draws": N_DRAWS, "variants": {}}

for variant in ("drughead", "attnonly"):
    model = DrugConditionedMIL(drug_in_head=(variant == "drughead"))
    model.load_state_dict(torch.load(os.path.join(MODEL, f"mil-{variant}.pt"),
                                     map_location="cpu"))
    model.eval()
    rng = np.random.default_rng(SEED)
    per_row, missing = [], []
    for (drug, asm), accs in rows.items():
        key = drug.upper()
        if key not in fp:
            missing.append({"drug": drug, "assembly": asm, "why": "no usable SMILES"})
            continue
        ids, mat = matrix(asm)
        idx = np.flatnonzero(np.isin(ids, accs))
        if len(idx) == 0:
            missing.append({"drug": drug, "assembly": asm,
                            "why": "reference accession absent from the embedding ids"})
            continue
        p_full = predict(model, mat, fp[key])
        keep = np.setdiff1d(np.arange(len(ids)), idx)
        d_true = p_full - predict(model, mat, fp[key], keep)
        d_rand = []
        for _ in range(N_DRAWS):
            drop = rng.choice(len(ids), size=len(idx), replace=False)
            k = np.setdiff1d(np.arange(len(ids)), drop)
            d_rand.append(p_full - predict(model, mat, fp[key], k))
        d_rand = np.array(d_rand)
        p_emp = float((np.abs(d_rand) >= abs(d_true)).mean())
        per_row.append({"drug": drug, "assembly": asm, "n_reference": len(idx),
                        "n_proteins": int(len(ids)), "p_full": p_full,
                        "delta_true": float(d_true),
                        "delta_random_median": float(np.median(d_rand)),
                        "delta_random_absmax": float(np.abs(d_rand).max()),
                        "p_empirical_two_sided": p_emp})
        print(variant, drug, asm, f"d_true={d_true:+.5f} p={p_emp:.3f}", flush=True)
    deltas = np.array([r["delta_true"] for r in per_row])
    results["variants"][variant] = {
        "ablation": {
            "n_rows_scored": len(per_row), "n_rows_missing": len(missing),
            "missing": missing,
            "median_delta_true": float(np.median(deltas)) if len(deltas) else None,
            "max_abs_delta_true": float(np.abs(deltas).max()) if len(deltas) else None,
            "n_rows_p_le_0.05": int(sum(r["p_empirical_two_sided"] <= 0.05
                                        for r in per_row)),
            "per_row": per_row,
        }
    }

# --- positive control: leave-one-row-out logistic probe -----------------------
assemblies = sorted({asm for _, asm in rows})
X, y, meta = [], [], []
for asm in assemblies:
    ids, mat = matrix(asm)
    refs = set()
    for (drug, a), accs in rows.items():
        if a == asm:
            refs |= set(accs)
    lab = np.isin(ids, sorted(refs)).astype(np.int64)
    X.append(mat); y.append(lab)
    meta.append((asm, ids))
Xa = np.vstack(X); ya = np.concatenate(y)
mu, sd = Xa.mean(0), Xa.std(0) + 1e-6


def fit(mask):
    """Logistic regression by full-batch gradient descent, class-weighted."""
    xb = torch.from_numpy(((Xa - mu) / sd)[mask])
    yb = torch.from_numpy(ya[mask].astype(np.float32))
    w = torch.zeros(Xa.shape[1], requires_grad=True)
    b = torch.zeros(1, requires_grad=True)
    pw = torch.tensor(float((yb == 0).sum() / max(1.0, float((yb == 1).sum()))))
    opt = torch.optim.Adam([w, b], lr=0.05)
    lossf = nn.BCEWithLogitsLoss(pos_weight=pw)
    for _ in range(300):
        opt.zero_grad()
        lossf(xb @ w + b, yb).backward()
        opt.step()
    return w.detach().numpy(), float(b.detach())


probe_rows = []
for (drug, asm), accs in rows.items():
    held = np.zeros(len(ya), dtype=bool)
    off = 0
    for a, ids in meta:
        if a == asm:
            held[off + np.flatnonzero(np.isin(ids, accs))] = True
        off += len(ids)
    w, b = fit(~held)
    ids, mat = matrix(asm)
    score = ((mat - mu) / sd) @ w + b
    order = np.argsort(-score, kind="mergesort")
    ranked = ids[order]
    pos = [int(np.flatnonzero(ranked == a)[0]) + 1 for a in accs
           if (ranked == a).any()]
    if not pos:
        continue
    probe_rows.append({"drug": drug, "assembly": asm, "best_rank": min(pos),
                       "n_candidates": int(len(ids))})
    print("probe", drug, asm, "best_rank", min(pos), "of", len(ids), flush=True)

ranks = np.array([r["best_rank"] for r in probe_rows])
results["positive_control"] = {
    "status": "POST HOC - not in the original prespecification",
    "what": "leave-one-row-out logistic probe on the frozen ESM-C vectors, scored on the "
            "same rows and the same candidate sets as endpoint A",
    "caveat": "the probe is supervised on the reference class, which the model never was; "
              "it bounds what these rows can detect, it is not a comparison with the model",
    "n_rows": len(probe_rows),
    "hit_at_1": float((ranks <= 1).mean()) if len(ranks) else None,
    "hit_at_3": float((ranks <= 3).mean()) if len(ranks) else None,
    "hit_at_5": float((ranks <= 5).mean()) if len(ranks) else None,
    "median_best_rank": float(np.median(ranks)) if len(ranks) else None,
    "per_row": probe_rows,
}

os.makedirs(OUT, exist_ok=True)
with open(os.path.join(OUT, "CONTROLS-RESULTS.json"), "w") as fh:
    json.dump(results, fh, indent=1)
print("written", os.path.join(OUT, "CONTROLS-RESULTS.json"))
