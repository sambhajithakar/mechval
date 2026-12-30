#!/usr/bin/env python3
"""Tier 1 scoring, written to JSON for both variants — 29 December 2026.

Replaces `score_tier1.py`, whose output ranked the true label among 10,712 *proteins*
where the levels being ranked are distinct EC numbers, and `score_tier1_both.py`, which
computed the corrected ranks but only printed them. The rule is unchanged from
`RESULTS-TIER1.md`: ranks reset per assembly, a row's pooled rank is the minimum across
assemblies, unannotated proteins are skipped rather than ranked last, and a row with no
relevant label in the annotated panel is unscoreable rather than a miss.

No prespecified endpoint, threshold or frozen scorer is touched. This only writes down,
in a deposited file, the numbers §3.6 of the manuscript already reports.

Run: python3 -I score_tier1_v2.py drughead attnonly
"""
import csv, gzip, json, os, sys
from collections import Counter

import numpy as np

HERE = os.path.dirname(os.path.abspath(__file__))
EC_INDEX = os.path.join(HERE, "ec_index.json.gz")
RANKS_JSON = "/mnt/project-files/ENDPOINT-B-PROTEIN-RANKS-%s.json"
RANKS_NPZ = "/mnt/project-files/ENDPOINT-B-PROTEIN-RANKS-%s.npz"
MECHVAL = os.path.join(HERE, "..", "mechval-v1.4", "MechVal_v1.4.csv")


def subsub(ec):
    p = ec.split(".")
    return ".".join(p[:3]) if len(p) >= 3 else ec


def load_ec():
    opener = gzip.open if EC_INDEX.endswith(".gz") else open
    with opener(EC_INDEX, "rt") as fh:
        return json.load(fh)["assemblies"]


def score(variant, ecidx):
    meta = json.load(open(RANKS_JSON % variant))
    z = np.load(RANKS_NPZ % variant)
    mech = {r["row_id"]: r for r in csv.DictReader(open(MECHVAL))}
    annotated = [a for a in meta["assemblies"] if a in ecidx and ecidx[a]["ec"]]

    # the two candidate sets, and the abundance comparator, built once
    # PRESPEC-ADDENDUM-COMPARATOR.md: "every candidate label ordered by the NUMBER OF
    # PROTEINS in the panel that carry it, descending, ties broken alphabetically".
    # Per protein, not per EC occurrence: a protein carrying two ECs of one sub-subclass
    # counts once for that class.
    # The candidate set is the labels actually ranked: an annotated protein that never
    # appears in a ranking export (two ECs, on length-filtered proteins) is not a candidate.
    # The candidate set is the set of labels actually ranked: an annotated protein that
    # never appears in a ranking export is not a candidate (two ECs fall out this way).
    ranked_ec = set()
    for a in annotated:
        try:
            ids = z["ids::%s" % a]
        except KeyError:
            continue
        ecmap = ecidx[a]["ec"]
        for pid in ids:
            if pid in ecmap:
                ranked_ec.update(ecmap[pid])
    ranked_sub = {subsub(e) for e in ranked_ec}

    # Abundance is "the number of proteins in the panel that carry it", counted per protein
    # over every annotated protein, ties broken alphabetically (PRESPEC-ADDENDUM-COMPARATOR).
    exact_counts, sub_counts = Counter(), Counter()
    for a in annotated:
        for pid, ecs in ecidx[a]["ec"].items():
            for e in set(ecs):
                exact_counts[e] += 1
            for x in {subsub(e) for e in ecs}:
                sub_counts[x] += 1
    abundance_exact = [e for e, _ in sorted(((e, exact_counts[e]) for e in ranked_ec),
                                            key=lambda kv: (-kv[1], kv[0]))]
    abundance_sub = [e for e, _ in sorted(((e, sub_counts[e]) for e in ranked_sub),
                                          key=lambda kv: (-kv[1], kv[0]))]

    rows, const_321 = [], {}
    for row in meta["rows"]:
        ec = (mech[row["row_id"]].get("ec_number") or "").strip()
        fp = row["fingerprint"]
        rec = {"row_id": row["row_id"], "drug": row["drug"], "ec": ec,
               "enzyme_family": row.get("enzyme_family")}
        best_e = best_s = None
        rank_321 = None
        for a in annotated:
            key = "rank::%s::%s" % (a, fp)
            if key not in z:
                continue
            ids, rank, ecmap = z["ids::%s" % a], z[key], ecidx[a]["ec"]
            keep = [i for i, pid in enumerate(ids) if pid in ecmap]
            if not keep:
                continue
            seen_e, seen_s = [], []
            for i in sorted(keep, key=lambda i: rank[i]):
                for e in sorted(ecmap[ids[i]]):
                    if e not in seen_e:
                        seen_e.append(e)
                    if subsub(e) not in seen_s:
                        seen_s.append(subsub(e))
            if "3.2.1" in seen_s:
                r = seen_s.index("3.2.1") + 1
                rank_321 = r if rank_321 is None else min(rank_321, r)
            if ec:
                if ec in seen_e:
                    r = seen_e.index(ec) + 1
                    best_e = r if best_e is None else min(best_e, r)
                if subsub(ec) in seen_s:
                    r = seen_s.index(subsub(ec)) + 1
                    best_s = r if best_s is None else min(best_s, r)
        const_321[row["row_id"]] = rank_321
        if not ec:
            rec["status"] = "no EC on the benchmark side"
        else:
            rec.update(best_rank_exact=best_e, best_rank_subsubclass=best_s,
                       abundance_rank_exact=(abundance_exact.index(ec) + 1
                                             if ec in abundance_exact else None),
                       abundance_rank_subsubclass=(abundance_sub.index(subsub(ec)) + 1
                                                   if subsub(ec) in abundance_sub else None))
            rec["status"] = ("scoreable" if best_s is not None
                             else "unscoreable: no EC match in the annotated panel")
        rows.append(rec)

    out = {
        "what": "tier 1 of the matching ladder, scored at exact EC and at EC sub-subclass",
        "variant": variant,
        "supersedes": "TIER1-drughead.json of 28 Dec 2026, whose ranks were out of 10,712 "
                      "annotated proteins rather than out of the distinct EC levels ranked",
        "annotated_assemblies": len(annotated),
        "panel_assemblies": len(meta["assemblies"]),
        "candidate_set_sizes": {"distinct_ec": len(abundance_exact),
                                "distinct_subsubclass": len(abundance_sub),
                                "note": "labels actually ranked; two ECs carried only by proteins absent from the ranking export are excluded"},
        "rows": rows,
    }
    for tag, field, abfield in (("exact", "best_rank_exact", "abundance_rank_exact"),
                                ("subsubclass", "best_rank_subsubclass",
                                 "abundance_rank_subsubclass")):
        sc = [r for r in rows if r.get(field) is not None]
        ab = [r for r in sc if r.get(abfield) is not None]
        out["hit_at_k_" + tag] = {
            "n_scoreable": len(sc),
            **{"k=%d" % k: (sum(1 for r in sc if r[field] <= k) / len(sc) if sc else None)
               for k in (1, 3, 5)},
            "ranks": sorted(r[field] for r in sc),
            "abundance_comparator": {
                "n": len(ab),
                **{"k=%d" % k: (sum(1 for r in ab if r[abfield] <= k) / len(ab) if ab else None)
                   for k in (1, 3, 5)},
                "ranks": sorted(r[abfield] for r in ab),
            },
        }
    v = [x for x in const_321.values() if x]
    out["class_3_2_1_constancy"] = {
        "n_fingerprints": len(v),
        "n_at_rank_1": sum(1 for x in v if x == 1),
        "other_ranks": sorted(x for x in v if x != 1),
        "abundance_rank_of_3.2.1": abundance_sub.index("3.2.1") + 1,
    }
    path = os.path.join(HERE, "TIER1-%s.json" % variant)
    json.dump(out, open(path, "w"), indent=1)
    print(json.dumps({k: val for k, val in out.items() if k != "rows"}, indent=1))
    print("written", path)


if __name__ == "__main__":
    ecidx = load_ec()
    for v in (sys.argv[1:] or ["drughead", "attnonly"]):
        score(v, ecidx)
