#!/usr/bin/env python3
"""Compute every number the manuscript reports about MechVal, from the CSV.

    python3 -I run_analysis.py --mechval ../mechval/MechVal_v1.2.csv --out ../validation

NO MODEL IS SCORED ANYWHERE IN HERE. Every value is a property of the reference
set or of the metric's definition. There is no trained model, no dataset for the
framework the article proposes, and no performance result for it.

Stratification is by `enzyme_grade`, which is the authoritative field. The
legacy single `confidence_grade` column is reported alongside it for continuity
with v1.0 and must not be used for stratification: it conflates the reaction,
enzyme and host-outcome claims, which is how the grade-A stratum came to look
better than it was.
"""
import argparse
import csv
import json
import os
import sys
from collections import Counter

sys.path.insert(0, os.path.dirname(os.path.abspath(__file__)))
import mechval_score as M  # noqa: E402

KS = (1, 2, 3, 4, 5, 10)
REPORT_KS = (1, 3, 5)
N_GRID = (10, 30, 100, 300, 1000, 10000, 100000, 1000000)
YES = ("yes", "true", "y")


def load(path):
    rows = list(csv.DictReader(open(path, encoding="utf-8")))
    for r in rows:
        r["_fam"] = (r.get("enzyme_family") or "").strip()
        r["_scoreable"] = (r.get("scoreable") or "").strip().lower() in YES
        r["_eg"] = (r.get("enzyme_grade") or "").strip()
        r["_cg"] = (r.get("confidence_grade") or "").strip().upper()
        r["_host"] = (r.get("in_scope_host_effect") or "").strip().lower() in YES
        r["_ther"] = (r.get("is_therapeutic_drug") or "").strip().lower() in YES
        r["_unit"] = (r.get("evidence_unit") or "").strip() or ("row-" + r["row_id"])
    return rows


def strata(rows):
    """Scope strata. Each is a subset of the scoreable rows; the article must
    report which one a number came from, because they differ."""
    sc = [r for r in rows if r["_scoreable"]]
    return {
        "all_scoreable": sc,
        "therapeutic_only": [r for r in sc if r["_ther"]],
        "host_effect_only": [r for r in sc if r["_host"]],
        "therapeutic_and_host_effect": [r for r in sc if r["_ther"] and r["_host"]],
        "enzyme_grade_A": [r for r in sc if r["_eg"] == "A"],
        "enzyme_grade_A_therapeutic_and_host_effect":
            [r for r in sc if r["_eg"] == "A" and r["_ther"] and r["_host"]],
        "enzyme_grade_BC": [r for r in sc if r["_eg"] in ("B", "C")],
    }


def composition(rows):
    sc = [r for r in rows if r["_scoreable"]]
    A = [r for r in sc if r["_eg"] == "A"]
    famA = Counter(r["_fam"] for r in A)
    return {
        "n_rows": len(rows),
        "n_scoreable": len(sc),
        "n_unscoreable": len(rows) - len(sc),
        "unscoreable_rows": [r["row_id"] for r in rows if not r["_scoreable"]],
        "enzyme_grade_counts": dict(Counter(r["_eg"] for r in rows)),
        "reaction_grade_counts": dict(Counter(
            (r.get("reaction_grade") or "").strip() for r in rows)),
        "host_outcome_grade_counts": dict(Counter(
            (r.get("host_outcome_grade") or "").strip() for r in rows)),
        "legacy_confidence_grade_counts": dict(Counter(r["_cg"] for r in rows)),
        "n_distinct_families_all_scoreable":
            len({r["_fam"] for r in sc}),
        "n_distinct_families_enzyme_grade_A": len(famA),
        "families_enzyme_grade_A": dict(famA),
        "largest_family_share_enzyme_grade_A":
            (max(famA.values()) / len(A)) if A else float("nan"),
        "n_evidence_units_enzyme_grade_A": len({r["_unit"] for r in A}),
        "evidence_units_enzyme_grade_A": dict(Counter(r["_unit"] for r in A)),
        "n_assignment_level_gene_enzyme_grade_A": sum(
            1 for r in A
            if (r.get("enzyme_assignment_level") or "").strip() == "gene"),
        "source_access_counts": dict(Counter(
            (r.get("source_access") or "").strip() for r in rows)),
        "scope_counts": {
            "in_scope_host_effect": sum(1 for r in rows if r["_host"]),
            "is_therapeutic_drug": sum(1 for r in rows if r["_ther"]),
        },
        "stratum_sizes": {k: len(v) for k, v in strata(rows).items()},
        "note": "Stratify by enzyme_grade. legacy_confidence_grade_counts is "
                "reported for continuity with v1.0 only.",
    }


def nulls(rows):
    out = {
        "what_this_is": "Properties of the reference set and of the metric's "
                        "definition. No model is scored.",
        "by_stratum": {},
    }
    for name, sub in strata(rows).items():
        fams = [r["_fam"] for r in sub]
        if not fams:
            continue
        ins = M.constant_ranker_insample(fams, KS)
        loo = M.constant_ranker_loo(fams, KS)
        perm = M.permutation_null_constant(fams, KS)
        entry = {"n_rows": len(sub),
                 "n_distinct_families": len(set(fams)),
                 "constant_ranker_ranking": ins["ranking"],
                 "saturates_at_k": len(set(fams)),
                 "by_k": {}}
        for k in KS:
            kk = "k=%d" % k
            entry["by_k"][kk] = {
                "constant_ranker_in_sample": ins["by_k"][kk]["hit_at_k"],
                "constant_ranker_in_sample_emits": ins["by_k"][kk]["emitted"],
                "constant_ranker_leave_one_row_out": loo["by_k"][kk]["hit_at_k"],
                "uniform_null_by_n_candidates": {
                    str(n): M.uniform_null(k, n) for n in N_GRID},
                "permutation_null_constant_ranker": perm["by_k"][kk],
            }
        entry["permutation_note"] = perm["why"]
        out["by_stratum"][name] = entry
    out["two_baselines"] = (
        "constant_ranker_in_sample counts family frequencies over the very "
        "rows being scored: it is what a fixed guess achieves ON this set, and "
        "it is the binding null for a benchmark report. "
        "constant_ranker_leave_one_row_out estimates the frequencies from the "
        "other rows only: it is an independently estimated predictive "
        "baseline, and it is the honest comparator for a model. They are "
        "different quantities and the article reports both.")
    out["uniform_null_curvature"] = (
        "For fixed k > 0 the uniform null k/n is CONVEX in n (second "
        "derivative 2k/n**3 > 0). By Jensen's inequality the per-row average "
        "therefore EXCEEDS the null evaluated at a mean candidate count, so "
        "using a mean n understates the null and flatters the model. The "
        "per-row value is computed first and averaged afterwards.")
    return out


def power(rows):
    out = {"status": "ILLUSTRATIVE",
           "caveat": "These are exact binomial calculations that assume "
                     "INDEPENDENT ROWS. MechVal rows are not independent: "
                     "several share one primary source, which is recorded in "
                     "the evidence_unit field. True power is lower than stated "
                     "here by an amount this calculation does not model. Read "
                     "them as an upper bound on what the set can detect, "
                     "alongside the cluster bootstrap in dependence.json.",
           "by_stratum": {}}
    for name, sub in strata(rows).items():
        n = len(sub)
        if n == 0:
            continue
        fams = [r["_fam"] for r in sub]
        ins = M.constant_ranker_insample(fams, REPORT_KS)
        e = {"n_rows": n, "by_k": {}}
        for k in REPORT_KS:
            kk = "k=%d" % k
            p0 = ins["by_k"][kk]["hit_at_k"]
            crit = M.exact_critical_value(n, p0, 0.05)
            mde = None
            if crit is not None:
                for i in range(crit, n + 1):
                    if M.binom_sf(crit, n, i / n) >= 0.80:
                        mde = i / n
                        break
            e["by_k"][kk] = {
                "null_p0_constant_ranker_in_sample": p0,
                "critical_value_alpha_0.05": crit,
                "significance_reachable": crit is not None,
                "exact_alpha_at_critical":
                    M.binom_sf(crit, n, p0) if crit is not None else None,
                "minimum_detectable_hit_rate_at_80pct_power": mde,
                "power_vs_true": {
                    str(p): M.exact_power(n, p0, p)
                    for p in (0.5, 0.6, 0.7, 0.8, 0.9, 0.95, 1.0) if p > p0},
                "clopper_pearson_if_all_hit": M.clopper_pearson(n, n),
                "clopper_pearson_if_half_hit":
                    M.clopper_pearson(round(n / 2), n),
            }
        out["by_stratum"][name] = e
    return out


def dependence(rows):
    """How much of a score rests on one source or one family. This is the
    analysis the concentration of the set makes mandatory."""
    out = {"by_stratum": {}}
    for name, sub in strata(rows).items():
        if len(sub) < 2:
            continue
        fams = [r["_fam"] for r in sub]
        units = [r["_unit"] for r in sub]
        ins = M.constant_ranker_insample(fams, REPORT_KS)
        e = {"n_rows": len(sub), "by_k": {}}
        for k in REPORT_KS:
            kk = "k=%d" % k
            emitted = set(ins["by_k"][kk]["emitted"])
            per_row = [1.0 if f in emitted else 0.0 for f in fams]
            e["by_k"][kk] = {
                "micro_mean": sum(per_row) / len(per_row),
                "macro_by_evidence_unit": M.macro_average(per_row, units),
                "macro_by_enzyme_family": M.macro_average(per_row, fams),
                "cluster_bootstrap_by_evidence_unit":
                    M.cluster_bootstrap(per_row, units, n_boot=10000),
                "leave_one_evidence_unit_out": M.leave_one_out(per_row, units),
                "leave_one_family_out": M.leave_one_out(per_row, fams),
            }
        out["by_stratum"][name] = e
    out["note"] = ("The values scored here are the CONSTANT RANKER's, not a "
                   "model's. The point is to show how much the headline figure "
                   "moves when a single source or family is removed.")
    return out


def sensitivity_csv(rows, path):
    with open(path, "w", encoding="utf-8", newline="") as fh:
        w = csv.writer(fh)
        w.writerow(["stratum", "n_rows", "k", "constant_ranker_in_sample",
                    "constant_ranker_leave_one_row_out",
                    "uniform_null_n10", "uniform_null_n100",
                    "uniform_null_n1000", "uniform_null_n1e6", "saturated"])
        for name, sub in strata(rows).items():
            fams = [r["_fam"] for r in sub]
            if not fams:
                continue
            ins = M.constant_ranker_insample(fams, KS)
            loo = M.constant_ranker_loo(fams, KS)
            nf = len(set(fams))
            for k in KS:
                kk = "k=%d" % k
                w.writerow([name, len(sub), k,
                            "%.6f" % ins["by_k"][kk]["hit_at_k"],
                            "%.6f" % loo["by_k"][kk]["hit_at_k"],
                            "%.6f" % M.uniform_null(k, 10),
                            "%.6f" % M.uniform_null(k, 100),
                            "%.6f" % M.uniform_null(k, 1000),
                            "%.8f" % M.uniform_null(k, 1000000),
                            "yes" if k >= nf else "no"])


def report(rows, comp, nul, pwr, dep, path):
    A = "enzyme_grade_A"
    S = "all_scoreable"
    nA, nS = nul["by_stratum"][A], nul["by_stratum"][S]
    L = ["# MechVal v1.2 — what the reference set and the metric can support",
         "",
         "Generated by `run_analysis.py` from the deposited CSV. **No model is "
         "scored anywhere in this report.** There is no trained model, no "
         "dataset for the framework proposed in the article, and no "
         "performance result for it. Every number below is a property of the "
         "reference set or of the metric's definition, and can be regenerated "
         "by running the script.", "",
         "Stratification is by `enzyme_grade`. The legacy single "
         "`confidence_grade` column is reported for continuity only.", "",
         "## Composition", "",
         "- %d rows, **%d scoreable**, %d with no enzyme assignment (%s)."
         % (comp["n_rows"], comp["n_scoreable"], comp["n_unscoreable"],
            ", ".join("row " + r for r in comp["unscoreable_rows"])),
         "- Enzyme-grade counts: %s." % comp["enzyme_grade_counts"],
         "- Host-outcome-grade counts: %s. The asymmetry is the point: this set "
         "is assembled from mechanistic literature, not clinical literature."
         % comp["host_outcome_grade_counts"],
         "- **%d grade-A rows on the enzyme claim, spanning %d enzyme families "
         "and %d independent evidence units.** %d of the %d carry a gene-level "
         "assignment; the rest are family-level."
         % (len(strata(rows)[A]), comp["n_distinct_families_enzyme_grade_A"],
            comp["n_evidence_units_enzyme_grade_A"],
            comp["n_assignment_level_gene_enzyme_grade_A"],
            len(strata(rows)[A])),
         "- Largest single family is %.1f%% of the grade-A stratum."
         % (100 * comp["largest_family_share_enzyme_grade_A"]),
         "- Source access: %s." % comp["source_access_counts"],
         "",
         "### Scope strata", "",
         "| Stratum | Rows |", "|---|---|"]
    for k, v in comp["stratum_sizes"].items():
        L.append("| `%s` | %d |" % (k, v))
    L += ["", "The article reports `all_scoreable` as primary and names the "
          "stratum for every other figure. A number quoted without its "
          "stratum is not interpretable on this set.", "",
          "## The two frequency-prior baselines", "", nul["two_baselines"], "",
          "| k | Constant ranker, in-sample (grade A) | Leave-one-row-out "
          "(grade A) | In-sample (all scoreable) | Leave-one-row-out (all "
          "scoreable) | Uniform null, n = 1,000 |",
          "|---|---|---|---|---|---|"]
    for k in REPORT_KS + (4,):
        kk = "k=%d" % k
        L.append("| %d | **%.3f** | %.3f | %.3f | %.3f | %.4f |" % (
            k,
            nA["by_k"][kk]["constant_ranker_in_sample"],
            nA["by_k"][kk]["constant_ranker_leave_one_row_out"],
            nS["by_k"][kk]["constant_ranker_in_sample"],
            nS["by_k"][kk]["constant_ranker_leave_one_row_out"],
            nA["by_k"][kk]["uniform_null_by_n_candidates"]["1000"]))
    L += ["", "**Saturation.** The grade-A stratum spans %d families, so a "
          "constant ranker reaches hit@k = 1.000 at **k = %d**: at or above "
          "that k the stratum cannot separate any model from a fixed guess. "
          "The full scoreable stratum spans %d families and saturates at "
          "k = %d."
          % (nA["n_distinct_families"], nA["saturates_at_k"],
             nS["n_distinct_families"], nS["saturates_at_k"]), "",
          "**On curvature.** " + nul["uniform_null_curvature"], "",
          "**On the permutation null.** " + nA["permutation_note"] + ". The "
          "informative permutation test for a ranker whose output depends on "
          "the row is implemented separately as "
          "`permutation_test_row_dependent`, and is not the same procedure.",
          "", "## What the set can detect", "", "**" + pwr["status"] + ".** "
          + pwr["caveat"], ""]
    pA = pwr["by_stratum"][A]["by_k"]
    pS = pwr["by_stratum"][S]["by_k"]
    L += ["| k | Grade A (n = %d): critical value | Grade A: min detectable | "
          "All scoreable (n = %d): critical value | All scoreable: min "
          "detectable |" % (pwr["by_stratum"][A]["n_rows"],
                            pwr["by_stratum"][S]["n_rows"]),
          "|---|---|---|---|---|"]
    for k in REPORT_KS:
        kk = "k=%d" % k
        def cv(e, n):
            return ("%d of %d" % (e["critical_value_alpha_0.05"], n)
                    if e["significance_reachable"] else "**not reachable**")
        def md(e):
            v = e["minimum_detectable_hit_rate_at_80pct_power"]
            return "%.2f" % v if v else "—"
        L.append("| %d | %s | %s | %s | %s |" % (
            k, cv(pA[kk], pwr["by_stratum"][A]["n_rows"]), md(pA[kk]),
            cv(pS[kk], pwr["by_stratum"][S]["n_rows"]), md(pS[kk])))
    lo, hi = pA["k=1"]["clopper_pearson_if_all_hit"]
    L += ["", "A perfect score on the grade-A stratum would give a 95%% "
          "Clopper–Pearson interval of [%.3f, %.3f]. That figure is an "
          "ILLUSTRATION of what the stratum's size permits, not an observed "
          "result, and the interval assumes independent rows, which this set "
          "violates." % (lo, hi), "",
          "## How much rests on one source", ""]
    d = dep["by_stratum"][A]["by_k"]["k=1"]
    L += ["At k = 1 on the grade-A stratum: micro mean %.3f, macro mean by "
          "evidence unit %.3f over %d units, macro mean by enzyme family %.3f "
          "over %d families."
          % (d["micro_mean"], d["macro_by_evidence_unit"]["macro_mean"],
             d["macro_by_evidence_unit"]["n_groups"],
             d["macro_by_enzyme_family"]["macro_mean"],
             d["macro_by_enzyme_family"]["n_groups"]),
          "",
          "Cluster bootstrap over evidence units: %.3f [%.3f, %.3f]."
          % (d["cluster_bootstrap_by_evidence_unit"]["mean"],
             d["cluster_bootstrap_by_evidence_unit"]["lo"],
             d["cluster_bootstrap_by_evidence_unit"]["hi"]),
          "",
          "Leave one evidence unit out: " + ", ".join(
              "%s %.3f" % (g, v) for g, v in
              sorted(d["leave_one_evidence_unit_out"].items())) + ".",
          "",
          "Leave one enzyme family out: " + ", ".join(
              "%s %.3f" % (g, v) for g, v in
              sorted(d["leave_one_family_out"].items())) + ".",
          "",
          "## What must be reported with any hit@k on this set", "",
          "1. The stratum, by name, from the table above.",
          "2. Coverage, separately from score: how many rows the model could "
          "be scored on at all.",
          "3. Both frequency-prior baselines, and the per-row uniform null at "
          "the candidate-set size actually used.",
          "4. Clopper–Pearson intervals, with the cluster bootstrap over "
          "evidence units beside them.",
          "5. hit@k, precision@k and recall@k under their own names. hit@k is "
          "not precision@k.",
          "6. Whether the ranking was de-duplicated to distinct enzyme "
          "families. If it was not, precision@k and recall@k are inflated.",
          ""]
    open(path, "w", encoding="utf-8").write("\n".join(L) + "\n")


def main():
    ap = argparse.ArgumentParser()
    ap.add_argument("--mechval", required=True)
    ap.add_argument("--out", required=True)
    a = ap.parse_args()
    os.makedirs(a.out, exist_ok=True)
    rows = load(a.mechval)
    comp, nul, pwr, dep = (composition(rows), nulls(rows), power(rows),
                           dependence(rows))
    for name, obj in (("composition", comp), ("nulls", nul),
                      ("power", pwr), ("dependence", dep)):
        json.dump(obj, open(os.path.join(a.out, name + ".json"), "w",
                            encoding="utf-8"), indent=1, sort_keys=True)
    sensitivity_csv(rows, os.path.join(a.out, "sensitivity.csv"))
    report(rows, comp, nul, pwr, dep, os.path.join(a.out, "REPORT.md"))
    gA = strata(rows)["enzyme_grade_A"]
    print("rows=%d scoreable=%d gradeA(enzyme)=%d families=%d units=%d"
          % (comp["n_rows"], comp["n_scoreable"], len(gA),
             comp["n_distinct_families_enzyme_grade_A"],
             comp["n_evidence_units_enzyme_grade_A"]))
    print("combined therapeutic+host-effect scoreable = %d"
          % comp["stratum_sizes"]["therapeutic_and_host_effect"])
    for k in REPORT_KS:
        kk = "k=%d" % k
        print("  %s  gradeA in-sample %.3f  loo %.3f | scoreable in-sample "
              "%.3f  loo %.3f" % (
                  kk,
                  nul["by_stratum"]["enzyme_grade_A"]["by_k"][kk]["constant_ranker_in_sample"],
                  nul["by_stratum"]["enzyme_grade_A"]["by_k"][kk]["constant_ranker_leave_one_row_out"],
                  nul["by_stratum"]["all_scoreable"]["by_k"][kk]["constant_ranker_in_sample"],
                  nul["by_stratum"]["all_scoreable"]["by_k"][kk]["constant_ranker_leave_one_row_out"]))


if __name__ == "__main__":
    main()
