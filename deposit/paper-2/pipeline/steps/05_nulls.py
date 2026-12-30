#!/usr/bin/env python3
"""Step 05 — the nulls for both primary endpoints, computed from real candidate sets.

The prespecification requires four nulls beside every score: per-row uniform, in-sample
constant ranker, leave-one-row-out constant ranker, and permutation. Until now the
uniform null could not be computed for the gain-of-function endpoint, because it needs
the number of candidates per row, which needs the proteomes. Those are in hand, so it
is computed here, before any model exists -- which is the only order in which a null
means anything.

Two endpoints, deliberately not averaged together:

  MechVal v1.2   29 scoreable rows, candidates are enzyme FAMILIES, matched by family.
                 Nulls come from Paper 1's frozen scorer, unmodified.

  Zimmermann S13 the resolved gain-of-function pairs, candidates are the PROTEINS of
                 the strain's proteome, matched by protein accession. The uniform null
                 here is brutal by construction -- one right answer in a few thousand
                 proteins -- and that is the point: it is the honest denominator for a
                 model asked to name the enzyme.

The per-row uniform null is averaged AFTER being computed per row. For fixed k the
single-positive form k/n is convex in n, so averaging n first understates the null in
the model's favour. Paper 1 makes the same point; it is implemented here, not assumed.

Run: python3 -I 05_nulls.py
"""
import csv, json, os, sys
from collections import Counter

sys.path.insert(0, os.path.join(os.environ["LIB"]))
import mechval_score as ms

P2_ROOT = os.environ["P2_ROOT"]
KS = tuple(int(x) for x in os.environ.get("REPORT_KS", "1,3,5").split(","))
MECHVAL_CSV = os.environ["MECHVAL_CSV"]


def hit_by_k(res, k):
    """Pull hit@k out of the scorer's return shape, which nests under by_k['k=N']."""
    return res["by_k"]["k=%d" % k]["hit_at_k"]

out = {"ks": list(KS)}

# --- endpoint 1: MechVal v1.2 ------------------------------------------------
rows = list(csv.DictReader(open(MECHVAL_CSV, encoding="utf-8-sig")))
scoreable = [r for r in rows
             if (r.get("scoreable") or "").strip().lower() in ("1", "true", "yes", "y")]
families = [(r.get("enzyme_family") or "").strip().lower() for r in scoreable]
families = [f for f in families if f]

mv = {
    "n_rows_total": len(rows),
    "n_rows_scoreable": len(scoreable),
    "n_distinct_families": len(set(families)),
    "constant_ranker_insample": ms.constant_ranker_insample(families, ks=KS),
    "constant_ranker_loo": ms.constant_ranker_loo(families, ks=KS),
    "permutation_null_constant": ms.permutation_null_constant(families, ks=KS),
    "uniform_null_per_row_mean": {
        k: sum(ms.uniform_null(k, len(set(families)), m=1) for _ in families) / len(families)
        for k in KS
    },
    "uniform_null_note": "candidate set is the set of enzyme families present in the "
                         "scoreable stratum; with one family per row this is the same "
                         "for every row, so the per-row average equals the per-row value",
}
out["mechval_v1_2"] = mv

# --- endpoint 2: the gain-of-function pairs ----------------------------------
ref_path = os.path.join(P2_ROOT, "REFERENCE-GOF.json")
counts_path = os.path.join(P2_ROOT, "PROTEOME-COUNTS.json")
if not (os.path.exists(ref_path) and os.path.exists(counts_path)):
    sys.exit("FAIL: run steps 03, 04 and 04b before this step")

ref = json.load(open(ref_path))
proteome = json.load(open(counts_path))["per_assembly"]

# A row of this endpoint is one (drug, assembly) pair: the model is asked which protein
# of THAT strain acts on THAT drug. Several true proteins for the same pair are m_i > 1,
# which the uniform null must account for -- crediting a hit when any of them is found.
pairs_by_row = {}
for p in ref["pairs"]:
    key = (p["drug"], p["assembly"])
    pairs_by_row.setdefault(key, set()).add(p["protein_accession"])

rows_gof = []
missing_proteome = []
for (drug, asm), prots in sorted(pairs_by_row.items()):
    n = proteome.get(asm)
    if not n:
        missing_proteome.append((drug, asm))
        continue
    rows_gof.append({"drug": drug, "assembly": asm, "n_candidates": n,
                     "m_true": len(prots),
                     "proteins": sorted(prots)})

if missing_proteome:
    sys.exit(f"FAIL: no protein count for {missing_proteome[:3]} ... run step 03")

uniform = {k: sum(ms.uniform_null(k, r["n_candidates"], m=r["m_true"])
                  for r in rows_gof) / len(rows_gof) for k in KS}

# A frequency prior over proteins is meaningless across strains -- a protein accession
# exists in one assembly only -- so the constant-ranker nulls are computed over the
# PRODUCT NAME of the true protein, which is the thing a fixed guess could actually
# emit ("nitroreductase family protein" and so on).
products = [ (p.get("product_current") or p.get("product_2019") or "").strip().lower()
             for p in ref["pairs"] ]
products = [p for p in products if p]

gof = {
    "row_definition": "one (drug, assembly) pair",
    "n_rows": len(rows_gof),
    "n_resolved_protein_pairs": len(ref["pairs"]),
    "n_pairs_in_source_table": ref["n_positive_pairs_in_table"],
    "n_gene_products_unresolved": ref["n_gene_products_unresolved"],
    "evidence_units": ref["evidence_units"],
    "candidates_min": min(r["n_candidates"] for r in rows_gof),
    "candidates_max": max(r["n_candidates"] for r in rows_gof),
    "m_true_distribution": dict(Counter(r["m_true"] for r in rows_gof)),
    "uniform_null_per_row_mean": uniform,
    "constant_ranker_insample_over_product_names": ms.constant_ranker_insample(products, ks=KS),
    "constant_ranker_loo_over_product_names": ms.constant_ranker_loo(products, ks=KS),
    "n_distinct_product_names": len(set(products)),
    "caveats": [
        "All pairs come from one primary source: one evidence unit in a cluster bootstrap.",
        "A gain-of-function screen shows a gene is sufficient when expressed, not that "
        "it is the native catalyst.",
        "Candidate sets are whole proteomes. Park et al. first keep only proteins in "
        "metabolism-related KEGG pathways, which needs www.genome.jp; that host is not "
        "reachable here, so the filtered candidate counts are NOT COMPUTED and the "
        "uniform null below is the unfiltered one.",
    ],
}
out["zimmermann_s13"] = gof
out["rows_gof"] = rows_gof

dest = os.path.join(P2_ROOT, "NULLS.json")
json.dump(out, open(dest, "w"), indent=1)

print("=== MechVal v1.2 ===")
print(f"  scoreable rows {mv['n_rows_scoreable']}, distinct families {mv['n_distinct_families']}")
for k in KS:
    print(f"  k={k}: uniform {mv['uniform_null_per_row_mean'][k]:.4f}  "
          f"constant(in-sample) {hit_by_k(mv['constant_ranker_insample'], k):.4f}  "
          f"constant(LOO) {hit_by_k(mv['constant_ranker_loo'], k):.4f}")
print()
print("=== Zimmermann Table S13 (protein resolution) ===")
print(f"  rows {gof['n_rows']} from {gof['n_resolved_protein_pairs']} resolved pairs "
      f"(of {gof['n_pairs_in_source_table']} in the table)")
print(f"  candidates per row: {gof['candidates_min']}-{gof['candidates_max']} proteins")
print(f"  true proteins per row: {gof['m_true_distribution']}")
for k in KS:
    print(f"  k={k}: uniform {gof['uniform_null_per_row_mean'][k]:.6f}  "
          f"constant over product names (in-sample) "
          f"{hit_by_k(gof['constant_ranker_insample_over_product_names'], k):.4f}  "
          f"(LOO) {hit_by_k(gof['constant_ranker_loo_over_product_names'], k):.4f}")
print()
print(f"wrote {dest}")
