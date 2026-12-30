#!/usr/bin/env python3
"""Score the Park arm's rankings on endpoint A, under PRESPEC Amendment 7.

Reads the `attention analysis/` tree that `prediction.py` writes (one directory per
(drug, strain) row, each holding `protein_attention_ranking.csv`) and scores it with the
same construction `pipeline/steps/08_score.py` uses for our own model, so the two numbers
are comparable in every respect except the model and the candidate pool.

What Amendment 7 fixes, and this script obeys:

  * The input carried **no `target protein:` line**, so the candidate set is their published
    KO filter alone. Their `ko_filtering()` adds user-supplied proteins to the pool even when
    the automatic filter dropped them; supplying the answer would have changed the pool the
    ranking is produced over, per row, in their model's favour.
  * A row whose reference protein the KO filter dropped is **uncoverable**. It goes in the
    coverage denominator and is NEVER scored as a miss. Scoring it as a miss would charge
    their model for a protein it was never shown.
  * Every comparison carries the denominator caveat: their candidate pool is a few hundred
    KO-selected proteins, ours is the whole proteome (2,037-4,645). hit@k is not on the same
    scale across the two, which is why the permutation null is computed from each row's own
    pool size rather than assumed.

Usage:  python3 -I score_park_arm.py --attn <dir> [--out park-arm-RESULTS.json]
where <dir> is the extracted `attention analysis` directory from the Kaggle output.
"""

import argparse, csv, json, os, sys
import numpy as np

HERE = os.path.dirname(os.path.abspath(__file__))
P2 = os.path.dirname(HERE)
KS = (1, 3, 5)
SEED = 20261229


def safe_name(name):
    """prediction.py's `_safe_name`, reproduced so directory lookup cannot drift."""
    return "".join(c if (c.isalnum() or c in "._-") else "_" for c in str(name)).strip("_")


def main():
    ap = argparse.ArgumentParser()
    ap.add_argument("--attn", required=True,
                    help="the extracted 'attention analysis' directory")
    ap.add_argument("--ref", default=os.path.join(P2, "REFERENCE-GOF.json"))
    ap.add_argument("--out", default=os.path.join(HERE, "park-arm-RESULTS.json"))
    a = ap.parse_args()

    with open(a.ref) as fh:
        ref = json.load(fh)
    truth = {}
    for p in ref["pairs"]:
        acc = p.get("protein_accession")
        if acc:
            truth.setdefault((p["drug"], p["assembly"]), set()).add(acc)

    rows, uncoverable, missing = [], [], []
    for (drug, asm), true_set in sorted(truth.items()):
        d = os.path.join(a.attn, safe_name(f"{drug}_{asm}"))
        path = os.path.join(d, "protein_attention_ranking.csv")
        if not os.path.exists(path):
            missing.append({"drug": drug, "assembly": asm, "why": "no ranking directory",
                            "looked_for": path})
            continue
        with open(path, newline="") as fh:
            table = list(csv.DictReader(fh))
        pool = [r["protein_id"] for r in table]
        injected = sum(1 for r in table
                       if str(r.get("user_defined", "")).strip().lower() == "true")
        assert injected == 0, (
            f"{path} has {injected} user_defined proteins. Amendment 7 says the input carries "
            "no target-protein line, so nothing may have been injected into the pool. Stop.")
        present = [t for t in true_set if t in set(pool)]
        if not present:
            uncoverable.append({"drug": drug, "assembly": asm,
                                "n_candidates": len(pool),
                                "reference_proteins": sorted(true_set),
                                "why": "their KO filter dropped every reference protein for "
                                       "this row; counted in coverage, not scored as a miss"})
            continue
        # `order` is their own column: 1 = highest mean attention across the five folds.
        by_id = {r["protein_id"]: int(r["order"]) for r in table}
        best = min(by_id[t] for t in present)
        rows.append({"drug": drug, "assembly": asm, "n_candidates": len(pool),
                     "m_true": len(present), "best_rank": best,
                     "percentile": 100.0 * best / len(pool)})

    n_rows_total = len(truth)
    n_scored = len(rows)
    rng = np.random.default_rng(SEED)
    out = {
        "what": "Park et al. (bbag578) scored on endpoint A of our benchmark",
        "prespecification": "PRESPEC Amendment 7, decided before any Park score existed",
        "coverage": {
            "rows_in_endpoint_A": n_rows_total,
            "rows_with_a_ranking": n_scored + len(uncoverable),
            "rows_scored": n_scored,
            "rows_uncoverable": len(uncoverable),
            "rows_missing_a_ranking": len(missing),
            "read_this_first": "Coverage is the first number, not hit@k. An uncoverable row "
                               "is one whose reference protein their KO filter dropped; it is "
                               "in this denominator and is never scored as a miss.",
        },
        "denominator_caveat":
            "Their candidate pool is the KO-filtered subset (a few hundred proteins per "
            "genome); ours is the whole proteome (2,037-4,645). hit@k on the two is not on "
            "the same scale. The permutation null below is computed from each row's own pool "
            "size, so it is the right baseline for THIS pool, and it is not our null.",
        "uncoverable": uncoverable,
        "missing": missing,
        "rows": rows,
        "by_k": {},
    }

    for k in KS:
        hits = sum(1 for r in rows if r["best_rank"] <= k)
        perm = []
        for _ in range(2000):
            c = 0
            for r in rows:
                c += int(rng.random() < 1 - np.prod(
                    [(r["n_candidates"] - r["m_true"] - i) / (r["n_candidates"] - i)
                     for i in range(min(k, r["n_candidates"] - r["m_true"]))]))
            perm.append(c / max(1, n_scored))
        perm = np.array(perm)
        obs = (hits / n_scored) if n_scored else None
        out["by_k"][f"k={k}"] = {
            "hits": hits, "n": n_scored, "hit_at_k": obs,
            "permutation_null_mean": float(perm.mean()),
            "permutation_p_one_sided": float(((perm >= (obs or 0)).sum() + 1) / (len(perm) + 1)),
        }

    if rows:
        br = np.array([r["best_rank"] for r in rows], dtype=float)
        pc = np.array([r["percentile"] for r in rows], dtype=float)
        out["rank_distribution"] = {
            "note": "Quote this beside any zero. A zero with the true protein at the 44th "
                    "percentile and a zero with it at rank 7 are different findings.",
            "best_rank_min": float(br.min()), "best_rank_median": float(np.median(br)),
            "best_rank_max": float(br.max()),
            "percentile_median": float(np.median(pc)),
            "percentile_min": float(pc.min()), "percentile_max": float(pc.max()),
            "n_candidates_min": int(min(r["n_candidates"] for r in rows)),
            "n_candidates_max": int(max(r["n_candidates"] for r in rows)),
        }

    with open(a.out, "w") as fh:
        json.dump(out, fh, indent=2)
    print(f"coverage: {n_scored} scored, {len(uncoverable)} uncoverable, "
          f"{len(missing)} missing, of {n_rows_total} rows")
    for k in KS:
        v = out["by_k"][f"k={k}"]
        print(f"  hit@{k} = {v['hits']}/{v['n']}"
              + (f" = {v['hit_at_k']:.4f}" if v["hit_at_k"] is not None else "")
              + f"   permutation null {v['permutation_null_mean']:.4f}")
    if rows:
        d = out["rank_distribution"]
        print(f"  best rank: median {d['best_rank_median']:.0f} of "
              f"{d['n_candidates_min']}-{d['n_candidates_max']} candidates "
              f"(median percentile {d['percentile_median']:.1f})")
    print("wrote", a.out)


if __name__ == "__main__":
    main()
