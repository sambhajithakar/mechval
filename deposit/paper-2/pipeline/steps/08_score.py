#!/usr/bin/env python3
"""Step 08 — score the trained attributions against reference sets the model never saw.

Two endpoints, both prespecified in PRESPEC.md before any score existed:

  A (co-primary, the powered one)
     Protein-level hit@k over the resolved gain-of-function pairs (82 of 89).
     For each (drug, assembly) pair the model ranks that assembly's whole proteome by
     attention; a hit at k means a reference gene product is in the top k.

  B (co-primary, the external one)
     MechVal hit@1 over the scoreable rows, on rankings of enzyme FAMILIES. MechVal is
     Paper 1's own reference set; this is the first time any model's attributions are
     scored against it. Computed in lib/endpoint_b.py; see PRESPEC.md Amendment 5 for
     why this step reported it as NOT COMPUTED until 28 December 2026 and why that
     reason did not hold.

Every score is printed beside all four nulls from step 05 — per-row uniform, in-sample
constant ranker, leave-one-row-out constant ranker, permutation — because a hit@k with
no null is the error the review is about. The binding baseline on endpoint A is the
CONSTANT RANKER over product names (0.3659 at k=1), not the uniform null (0.000597).
Quoting the uniform null alone would make a weak result look like a strong one.

Two limits that travel with endpoint A wherever it is printed:
  * All 82 pairs come from ONE primary source, so the cluster bootstrap over evidence
    units has n = 1 and no interval can be computed from it. This step reports that as
    undefined, and does NOT substitute a naive per-pair bootstrap, which would state a
    precision the design cannot support.
  * A gain-of-function screen shows a gene is sufficient when expressed, not that it is
    the native catalyst. That is weaker than MechVal grade A.

Run: python3 -I steps/08_score.py
"""
import csv, json, os, sys

import numpy as np

P2_ROOT = os.environ["P2_ROOT"]
PROJ_DATA = os.environ["PROJ_DATA"]
WORK = os.environ["WORK"]
OUT = os.environ["OUT"]
KS = [int(k) for k in os.environ["REPORT_KS"].split(",")]
SEED = 20261217

sys.path.insert(0, os.environ["LIB"])
import mechval_score as ms
from pipeline_io import load_smiles                                   # noqa: E402

NBITS = 2048
HID = int(os.environ.get("P2_HIDDEN", "960"))
DRUG_IN_HEAD = os.environ.get("P2_DRUG_IN_HEAD", "1") == "1"
# With drug_in_head the bag classifier sees the drug vector directly, so a depletion
# label can be predicted from drug identity alone and the attention is free to ignore the
# drug. That is exactly what happened on the first run: the attention ordering was
# IDENTICAL for every drug in an assembly (pairwise Spearman 1.0000). Setting
# P2_DRUG_IN_HEAD=0 removes that path, so the only route from the drug to the prediction
# runs through the attention weights. Both runs are kept; see PRESPEC.md Amendment 3.
VARIANT = "drughead" if DRUG_IN_HEAD else "attnonly"

EMB = os.path.join(WORK, "embeddings")
MODEL_DIR = os.path.join(WORK, "model")

for need in (os.path.join(EMB, "DONE"), os.path.join(MODEL_DIR, f"mil-{VARIANT}.pt"),
             os.path.join(MODEL_DIR, "SPLITS.json"), os.path.join(P2_ROOT, "NULLS.json")):
    if not os.path.exists(need):
        sys.exit(f"FAIL: {need} is absent. Steps 05, 06 and 07 must all have run; a score "
                 f"computed without the nulls beside it is the error this paper is about.")

import torch                                                  # noqa: E402
import torch.nn as nn                                         # noqa: E402

# Step 07 is a script, not an importable module, so the model class is re-declared below
# rather than imported. The test suite asserts the two declarations agree layer for layer
# and shape for shape; if they drift, the build fails rather than loading weights into a
# different architecture and reporting its attention as the model's.




class DrugConditionedMIL(nn.Module):
    def __init__(self, d_prot=HID, d_drug=NBITS, h=128, drug_in_head=DRUG_IN_HEAD):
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


from rdkit import Chem                                        # noqa: E402
from rdkit.Chem import rdFingerprintGenerator                 # noqa: E402

gen = rdFingerprintGenerator.GetMorganGenerator(radius=2, fpSize=NBITS)

model = DrugConditionedMIL()
model.load_state_dict(torch.load(os.path.join(MODEL_DIR, f"mil-{VARIANT}.pt"), map_location="cpu"))
model.eval()

with open(os.path.join(P2_ROOT, "NULLS.json")) as fh:
    nulls = json.load(fh)
with open(os.path.join(P2_ROOT, "REFERENCE-GOF.json")) as fh:
    ref = json.load(fh)

smiles = load_smiles(os.path.join(PROJ_DATA, "zimmermann2019",
                                  "TableS2_DrugScreenInfo.csv"))


def fingerprint(drug):
    s = smiles.get(drug.upper())
    if not s:
        return None
    m = Chem.MolFromSmiles(s)
    if m is None:
        return None
    return np.array(gen.GetFingerprint(m), dtype=np.float32)


def attention(drug, assembly):
    """-> (protein accessions in the proteome's order, attention weights)."""
    with np.load(os.path.join(EMB, f"{assembly}.npz")) as z:
        ids, emb = z["ids"], z["emb"].astype(np.float32)
    fp = fingerprint(drug)
    if fp is None:
        return None, None
    with torch.no_grad():
        _, a = model(torch.from_numpy(emb), torch.from_numpy(fp).unsqueeze(0))
    return ids, a.numpy()


# --- endpoint A: protein hit@k over the resolved reference pairs ---------------
truth = {}
for p in ref["pairs"]:
    acc = p.get("protein_accession")
    if acc:
        truth.setdefault((p["drug"], p["assembly"]), set()).add(acc)

rng = np.random.default_rng(SEED)
rows_A, skipped = [], []
for (drug, asm), true_set in sorted(truth.items()):
    ids, a = attention(drug, asm)
    if ids is None:
        skipped.append({"drug": drug, "assembly": asm, "why": "no usable SMILES"})
        continue
    present = [t for t in true_set if t in set(ids.tolist())]
    if not present:
        skipped.append({"drug": drug, "assembly": asm,
                        "why": "no reference protein accession occurs in this proteome"})
        continue
    order = np.argsort(-a, kind="mergesort")
    ranked = ids[order].tolist()
    best = min(ranked.index(t) + 1 for t in present)
    rows_A.append({"drug": drug, "assembly": asm, "n_candidates": len(ids),
                   "m_true": len(present), "best_rank": best})

report = {
    "endpoint_A": {
        "what": "protein-level hit@k over the resolved gain-of-function pairs",
        "variant": VARIANT,
        "n_scored": len(rows_A),
        "n_skipped": len(skipped),
        "skipped": skipped,
        "evidence_units": ref["evidence_units"],
        "cluster_bootstrap_ci": None,
        "cluster_bootstrap_note":
            "Undefined: all pairs come from one primary source, so the cluster bootstrap "
            "has n = 1. No interval is reported and no per-pair bootstrap is substituted.",
        "by_k": {},
        "nulls": nulls.get("zimmermann_s13", nulls),
    },
    "endpoint_B": None,          # filled in below
}

for k in KS:
    hits = sum(1 for r in rows_A if r["best_rank"] <= k)
    n = len(rows_A)
    perm = []
    for _ in range(2000):
        c = 0
        for r in rows_A:
            # permutation null: the same candidate-set sizes and the same number of true
            # proteins per row, ranked at random. Computed per row and then averaged,
            # because k/n is convex in n and averaging the sizes first is optimistic.
            c += int(rng.random() < 1 - np.prod(
                [(r["n_candidates"] - r["m_true"] - i) / (r["n_candidates"] - i)
                 for i in range(min(k, r["n_candidates"] - r["m_true"]))]))
        perm.append(c / max(1, n))
    perm = np.array(perm)
    report["endpoint_A"]["by_k"][f"k={k}"] = {
        "hits": hits, "n": n, "hit_at_k": (hits / n) if n else None,
        "permutation_null_mean": float(perm.mean()),
        "permutation_p_one_sided": float(((perm >= (hits / n if n else 0)).sum() + 1)
                                         / (len(perm) + 1)),
    }

# --- post hoc diagnostics, labelled as such ------------------------------------
# These were added AFTER endpoint A returned hit@k = 0 at every reported k. They are
# descriptive and are never reported as the study's result; PRESPEC.md Amendment 2
# records when and why they were added. Two questions a zero at k<=5 leaves open:
# does the ranking carry ANY signal further down, and is the attention degenerate?
if rows_A:
    pcts = [100.0 * r["best_rank"] / r["n_candidates"] for r in rows_A]
    pcts_sorted = sorted(pcts)
    obs_median = pcts_sorted[len(pcts_sorted) // 2]
    # Null: within each row the true proteins sit at uniformly random ranks. The
    # statistic is the MEDIAN percentile of the best true protein, computed per row and
    # then taken across rows, so a row with a big candidate set cannot dominate.
    draws = []
    for _ in range(10000):
        sim = []
        for r in rows_A:
            n, m = r["n_candidates"], r["m_true"]
            sim.append(100.0 * float(np.min(rng.choice(n, size=m, replace=False)) + 1) / n)
        sim.sort()
        draws.append(sim[len(sim) // 2])
    draws = np.array(draws)
    report["endpoint_A"]["post_hoc_rank_diagnostic"] = {
        "status": "POST HOC, not the prespecified endpoint",
        "statistic": "median over rows of (best true protein's rank / candidate set size)",
        "observed_median_percentile": round(obs_median, 3),
        "best_percentile": round(pcts_sorted[0], 3),
        "worst_percentile": round(pcts_sorted[-1], 3),
        "null_median_percentile": round(float(draws.mean()), 3),
        "p_one_sided": float(((draws <= obs_median).sum() + 1) / (len(draws) + 1)),
        "reading": "A low percentile with hit@k = 0 means the ranking orders enzymes "
                   "better than chance but never places one in the top k. Those are not "
                   "in conflict, and only the second is what a user of an attribution "
                   "method would act on.",
    }

    # Degeneracy: if the top-ranked protein is the same whatever the drug, the attention
    # is a property of the proteome and the per-drug attribution claim is empty.
    tops = {}
    for r in rows_A:
        ids, a = attention(r["drug"], r["assembly"])
        tops.setdefault(r["assembly"], []).append(ids[int(np.argmax(a))])
    report["endpoint_A"]["attention_degeneracy"] = {
        "status": "POST HOC diagnostic",
        "per_assembly_distinct_top1_over_drugs": {
            k: {"drugs": len(v), "distinct_top1": len(set(v))} for k, v in tops.items()},
        "reading": "distinct_top1 near 1 would mean the attention barely depends on the "
                   "drug, which would make the attribution claim vacuous whatever hit@k "
                   "said.",
    }

# --- endpoint B ---------------------------------------------------------------
# Until 28 December 2026 this block emitted "status": "NOT COMPUTED" with a reason that
# did not hold: it said a product-name match was something "nobody prespecified", when
# PRESPEC.md section 4 had fixed exactly that as the third tier of its matching ladder
# on 16 December, before any score existed. The EC tier genuinely cannot fire here -
# no RefSeq header in the panel carries an EC number or a gene symbol - and endpoint_b
# says so in its own output rather than implying an EC match was made. PRESPEC.md
# Amendments 4 and 5 record the change and its reasons.
import endpoint_b                                             # noqa: E402

MECHVAL_CSV = os.environ.get("MECHVAL_CSV", "")
PROTEOME_DIR = os.environ.get("PROTEOME_DIR", "")
TERMS_PATH = os.path.join(os.path.dirname(os.path.abspath(__file__)),
                          "MECHVAL-FAMILY-TERMS.json")

missing = [n for n, p in (("MECHVAL_CSV", MECHVAL_CSV), ("PROTEOME_DIR", PROTEOME_DIR),
                          ("MECHVAL-FAMILY-TERMS.json", TERMS_PATH))
           if not p or not os.path.exists(p)]
if missing:
    # Not computed because an input this run was not given, which is a different and
    # smaller claim than the one this block used to make.
    report["endpoint_B"] = {
        "what": "MechVal hit@1 over the scoreable rows, on enzyme-family rankings",
        "status": "NOT COMPUTED IN THIS RUN",
        "why": "This run was not given: " + ", ".join(missing) + ". The endpoint is "
               "computable; see lib/endpoint_b.py and PRESPEC.md Amendment 5.",
    }
else:
    with open(os.path.join(P2_ROOT, "STRAIN-ASSEMBLY-MAP.json")) as fh:
        _smap = json.load(fh)
    panel = [((x.get("genus") or "").lower(), (x.get("species") or "").lower(),
              x["accession"])
             for x in _smap["matched"] + _smap.get("species_fallback", [])
             if x.get("accession")]

    _emb_cache = {}

    def load_embeddings(acc):
        if acc not in _emb_cache:
            with np.load(os.path.join(EMB, f"{acc}.npz")) as z:
                _emb_cache[acc] = (z["ids"].tolist(), z["emb"].astype(np.float32))
        return _emb_cache[acc]

    def fp_from_smiles(s):
        m = Chem.MolFromSmiles(s)
        return None if m is None else np.array(gen.GetFingerprint(m), dtype=np.float32)

    report["endpoint_B"] = endpoint_b.compute(
        model=model, torch=torch, fingerprint=fp_from_smiles,
        mechval_csv=MECHVAL_CSV, terms_path=TERMS_PATH,
        product_index=endpoint_b.index_products(PROTEOME_DIR),
        panel=panel, load_embeddings=load_embeddings,
        tableS2_path=os.path.join(PROJ_DATA, "zimmermann2019",
                                  "TableS2_DrugScreenInfo.csv"),
        extra_smiles_path=os.environ.get("EXTRA_SMILES", ""),
        ks=KS, variant=VARIANT)

os.makedirs(OUT, exist_ok=True)
with open(os.path.join(OUT, f"SCORES-{VARIANT}.json"), "w") as fh:
    json.dump(report, fh, indent=1)
with open(os.path.join(OUT, f"ATTRIBUTION-RANKS-{VARIANT}.json"), "w") as fh:
    json.dump(rows_A, fh, indent=1)

print(json.dumps(report["endpoint_A"]["by_k"], indent=1))
print(f"scored {len(rows_A)} reference pairs, skipped {len(skipped)}")
_b = report["endpoint_B"]
if _b.get("status"):
    print(f"endpoint B: {_b['status']} - {_b['why']}")
else:
    for _regime, _v in _b["regimes"].items():
        _d = _v["best_rank_distribution"]
        print(f"endpoint B / {_regime}: n={_v['n_rows']} "
              f"predicted={_v['n_with_a_prediction']} coverage={_v['coverage']:.3f}  "
              f"hit@1={_v['by_k']['k=1']['hit_at_k']:.4f} vs leave-one-out prior "
              f"{_v['constant_ranker_loo']['by_k']['k=1']['hit_at_k']:.4f}; "
              f"true family's best rank median {_d['median']} of "
              f"{_v['median_candidates']} candidates (best {_d['min']})")
print(f"wrote out/SCORES-{VARIANT}.json and out/ATTRIBUTION-RANKS-{VARIANT}.json")
