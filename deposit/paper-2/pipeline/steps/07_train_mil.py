#!/usr/bin/env python3
"""Step 07 — train the drug-conditioned multiple-instance model.

The idea this step exists to test, and the one methodological contribution the public
data can actually support:

    Depletion labels are per (drug, strain). Mechanism is per (drug, enzyme).
    That mismatch is a multiple-instance learning problem, not a missing dataset.

    bag          = one (drug, assembly) pair
    instances    = every protein in that assembly's proteome, as an ESM-C vector
    bag label    = whether that drug was depleted by that strain (our declared rule:
                   FDR <= 0.05 and >= 20% consumed; the authors' own rule differs)
    attention    = the per-protein attribution, which is the thing being evaluated

Nothing here is trained on mechanism. The attention is never shown a reference enzyme.
That is the whole point: step 08 evaluates it against reference sets it never saw, so a
hit is evidence about the attribution and not about the fit.

Inputs
  work/embeddings/<assembly>.npz        step 06
  data/zimmermann2019/TableS3_drug_fold_changes.csv
  data/zimmermann2019/TableS2_DrugScreenInfo.csv   (SMILES, from the same deposit)
  STRAIN-ASSEMBLY-MAP.json

Outputs
  work/model/mil.pt                     weights
  work/model/SPLITS.json                the exact membership of every split
  out/TRAIN-REPORT.json                 losses and AUROC per regime, counted not estimated

Declared choices
  * Three evaluation regimes, prespecified, mirroring Park et al. 2026 so the numbers are
    comparable: unseen PAIR, unseen STRAIN, unseen DRUG. The review's own criticism is
    that published models report the easiest of the three, so all three are reported or
    none is.
  * Splits are drawn once from a fixed seed and written to disk before training. A split
    that is redrawn after a score exists is endpoint-shopping.
  * Drug features are Morgan fingerprints from the deposit's own SMILES column. NOT MolE:
    the MolE weights are on zenodo.org, which this container cannot reach, so using them
    would be an unverifiable claim. The substitution is stated, not hidden.
  * The four B. fragilis panel strains that resolve to ONE assembly are DROPPED, with
    their identities written into SPLITS.json. Keeping them would feed identical bacterial
    input with four different depletion labels, which is label noise we manufactured.

Run: python3 -I steps/07_train_mil.py
"""
import csv, json, os, sys

import numpy as np

P2_ROOT = os.environ["P2_ROOT"]
PROJ_DATA = os.environ["PROJ_DATA"]
WORK = os.environ["WORK"]
OUT = os.environ["OUT"]
FDR_MAX = float(os.environ["DEPLETION_FDR_MAX"])
PCT_MIN = float(os.environ["DEPLETION_PCT_MIN"])
SEED = 20261217

EMB = os.path.join(WORK, "embeddings")
MODEL_DIR = os.path.join(WORK, "model")

# Four panel strains collapse onto GCF_000025985.1 (step 02). Dropped, by name.
COLLAPSED = ["NCTC9343", "3397 T10", "HMW610", "ATCC43859"]

if not os.path.exists(os.path.join(EMB, "DONE")):
    sys.exit("FAIL: work/embeddings/DONE is absent, so step 06 has not delivered "
             "embeddings. Nothing here may run on a partial embedding set: a missing "
             "proteome silently shrinks a bag and changes every attention weight in it.")

try:
    import torch
    import torch.nn as nn
except ImportError:
    sys.exit("FAIL: torch is not installed in this interpreter.")

sys.path.insert(0, os.environ["LIB"])
from pipeline_io import (load_depletion, load_smiles,       # noqa: E402
                         load_strain_map, norm)
from rdkit import Chem                                     # noqa: E402
from rdkit.Chem import rdFingerprintGenerator              # noqa: E402

os.makedirs(MODEL_DIR, exist_ok=True)
os.makedirs(OUT, exist_ok=True)
rng = np.random.default_rng(SEED)
torch.manual_seed(SEED)

# --- drug features -----------------------------------------------------------
NBITS = 2048
gen = rdFingerprintGenerator.GetMorganGenerator(radius=2, fpSize=NBITS)


def morgan(smiles):
    m = Chem.MolFromSmiles(smiles)
    if m is None:
        return None
    return np.array(gen.GetFingerprint(m), dtype=np.float32)


smiles = load_smiles(os.path.join(PROJ_DATA, "zimmermann2019",
                                  "TableS2_DrugScreenInfo.csv"))

drug_fp = {}
for name, s in smiles.items():          # names are already uppercased
    fp = morgan(s)
    if fp is not None:
        drug_fp[name] = fp
print(f"drugs with a usable SMILES: {len(drug_fp)} of {len(smiles)}")

# --- bags --------------------------------------------------------------------

strain_asm, dropped = load_strain_map(os.path.join(P2_ROOT, "STRAIN-ASSEMBLY-MAP.json"),
                                      COLLAPSED)
labels = load_depletion(os.path.join(PROJ_DATA, "zimmermann2019",
                                    "TableS3_drug_fold_changes.csv"),
                        FDR_MAX, PCT_MIN)

# Stage 06 may have delivered a SUBSET of the 64 assemblies. A bag whose .npz is absent
# cannot be built, and skipping it silently would let the report describe a model trained
# on three genomes as though it had seen all 64. So the loss is counted and printed.
bags, no_embedding = [], 0
for (drug, strain), y in sorted(labels.items()):
    asm = strain_asm.get(norm(strain))     # the map is keyed by norm(); TableS3's
                                          # header text is not normalised
    if not asm or drug.upper() not in drug_fp:
        continue
    if not os.path.exists(os.path.join(EMB, f"{asm}.npz")):
        no_embedding += 1
        continue
    bags.append({"drug": drug, "strain": strain, "assembly": asm, "y": y})

embedded = sorted(f[:-4] for f in os.listdir(EMB) if f.endswith(".npz"))
n_mapped_assemblies = len(set(strain_asm.values()))
SCOPE = {
    "assemblies_embedded": len(embedded),
    "assemblies_mapped": n_mapped_assemblies,
    "bags_buildable_with_a_full_embedding_set": len(bags) + no_embedding,
    "bags_used": len(bags),
    "bags_dropped_for_want_of_an_embedding": no_embedding,
}
if no_embedding:
    print("SCOPE WARNING: embeddings cover "
          f"{len(embedded)} of {n_mapped_assemblies} mapped assemblies. "
          f"{no_embedding} bags of {len(bags)+no_embedding} cannot be built and are "
          f"dropped. Every statement about this model must say it saw "
          f"{len(embedded)} genomes.", flush=True)
if not bags:
    sys.exit("FAIL: no bag survives the join of depletion labels, strain map, SMILES and "
             "embeddings. Check which of the four is empty before changing anything here.")
npos = sum(b["y"] for b in bags)
print(f"bags: {len(bags)} ({npos} depleted, {len(bags)-npos} not), "
      f"strains dropped as collapsed: {dropped}")

# --- splits, drawn once, written before training ------------------------------
drugs = sorted({b["drug"] for b in bags})
strains = sorted({b["strain"] for b in bags})
held_drugs = set(rng.choice(drugs, max(1, len(drugs) // 5), replace=False).tolist())
held_strains = set(rng.choice(strains, max(1, len(strains) // 5), replace=False).tolist())

splits = {"train": [], "unseen_pair": [], "unseen_strain": [], "unseen_drug": []}
for i, b in enumerate(bags):
    d_held, s_held = b["drug"] in held_drugs, b["strain"] in held_strains
    if d_held and s_held:
        splits["unseen_pair"].append(i)       # neither the drug nor the strain was seen
    elif d_held:
        splits["unseen_drug"].append(i)
    elif s_held:
        splits["unseen_strain"].append(i)
    else:
        splits["train"].append(i)

with open(os.path.join(MODEL_DIR, "SPLITS.json"), "w") as fh:
    json.dump({"seed": SEED, "scope": SCOPE, "assemblies_embedded": embedded,
               "held_out_drugs": sorted(held_drugs),
               "held_out_strains": sorted(held_strains),
               "collapsed_strains_dropped": dropped,
               "sizes": {k: len(v) for k, v in splits.items()},
               "bags": bags}, fh, indent=1)
print({k: len(v) for k, v in splits.items()})

# --- embeddings, memory-mapped per assembly -----------------------------------
emb_cache = {}


def bag_matrix(asm):
    if asm not in emb_cache:
        with np.load(os.path.join(EMB, f"{asm}.npz")) as z:
            emb_cache[asm] = (z["ids"], z["emb"].astype(np.float32))
    return emb_cache[asm]


HID = int(os.environ.get("P2_HIDDEN", "960"))
DRUG_IN_HEAD = os.environ.get("P2_DRUG_IN_HEAD", "1") == "1"
# With drug_in_head the bag classifier sees the drug vector directly, so a depletion
# label can be predicted from drug identity alone and the attention is free to ignore the
# drug. That is exactly what happened on the first run: the attention ordering was
# IDENTICAL for every drug in an assembly (pairwise Spearman 1.0000). Setting
# P2_DRUG_IN_HEAD=0 removes that path, so the only route from the drug to the prediction
# runs through the attention weights. Both runs are kept; see PRESPEC.md Amendment 3.
VARIANT = "drughead" if DRUG_IN_HEAD else "attnonly"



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


def run(model, idxs, train, opt=None, pos_weight=None):
    lossf = nn.BCEWithLogitsLoss(pos_weight=pos_weight)
    model.train(train)
    tot, ys, ps = 0.0, [], []
    for i in idxs:
        b = bags[i]
        _, mat = bag_matrix(b["assembly"])
        x = torch.from_numpy(mat)
        d = torch.from_numpy(drug_fp[b["drug"].upper()]).unsqueeze(0)
        y = torch.tensor(float(b["y"]))
        if train:
            logit, _ = model(x, d)
            loss = lossf(logit, y)
            opt.zero_grad(); loss.backward(); opt.step()
        else:
            with torch.no_grad():
                logit, _ = model(x, d)
                loss = lossf(logit, y)
        tot += float(loss.detach())
        ys.append(float(y)); ps.append(float(torch.sigmoid(logit.detach())))
    return tot / max(1, len(idxs)), np.array(ys), np.array(ps)


def auroc(y, p):
    """Exact rank AUROC with ties averaged. No sklearn: this container has no network
    guarantee for it and the formula is three lines."""
    pos, neg = y == 1, y == 0
    if pos.sum() == 0 or neg.sum() == 0:
        return None
    order = np.argsort(p, kind="mergesort")
    ranks = np.empty(len(p), dtype=float)
    ranks[order] = np.arange(1, len(p) + 1)
    _, inv, cnt = np.unique(p, return_inverse=True, return_counts=True)
    sums = np.zeros(len(cnt)); np.add.at(sums, inv, ranks)
    ranks = (sums / cnt)[inv]
    return float((ranks[pos].sum() - pos.sum() * (pos.sum() + 1) / 2)
                 / (pos.sum() * neg.sum()))


model = DrugConditionedMIL()
opt = torch.optim.Adam(model.parameters(), lr=1e-4)
pw = torch.tensor((len(bags) - npos) / max(1, npos))
EPOCHS = int(os.environ.get("P2_EPOCHS", "8"))

report = {"seed": SEED, "epochs": EPOCHS, "scope": SCOPE, "variant": VARIANT,
          "drug_in_head": DRUG_IN_HEAD,
          "n_bags": len(bags), "n_depleted": npos,
          "pos_weight": float(pw), "drug_features": f"Morgan r=2 {NBITS} bits",
          "note": "AUROC on depletion is a sanity check, never the paper's claim. "
                  "The claim is the attribution, scored in step 08 against reference "
                  "sets this model never saw.",
          "epoch_loss": [], "regimes": {}}

for ep in range(EPOCHS):
    order = rng.permutation(splits["train"]).tolist()
    tr, _, _ = run(model, order, True, opt, pw)
    report["epoch_loss"].append(round(tr, 5))
    print(f"epoch {ep+1}/{EPOCHS} train loss {tr:.5f}", flush=True)

for regime in ("unseen_strain", "unseen_drug", "unseen_pair"):
    if not splits[regime]:
        report["regimes"][regime] = {"n": 0, "auroc": None,
                                     "why": "split is empty at this seed"}
        continue
    ls, y, p = run(model, splits[regime], False, pos_weight=pw)
    report["regimes"][regime] = {"n": len(y), "n_positive": int(y.sum()),
                                 "loss": round(ls, 5), "auroc": auroc(y, p)}
    print(regime, report["regimes"][regime], flush=True)

torch.save(model.state_dict(), os.path.join(MODEL_DIR, f"mil-{VARIANT}.pt"))
with open(os.path.join(OUT, f"TRAIN-REPORT-{VARIANT}.json"), "w") as fh:
    json.dump(report, fh, indent=1)
print(f"wrote out/TRAIN-REPORT-{VARIANT}.json and work/model/mil-{VARIANT}.pt")
