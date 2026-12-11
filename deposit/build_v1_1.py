#!/usr/bin/env python3
"""Build MechVal v1.1 from v1.0, applying the December 2026 review findings.

Every change is declared below as data, applied to the deposited v1.0 CSV, and
written out with a changelog. v1.0 is never modified in place: it stays as
deposited, and v1.1 is a new version under the same concept DOI.

Why a script and not a spreadsheet: the CSV carries Greek characters (beta-),
and re-saving it from a spreadsheet application corrupts them. It has to be
transformed programmatically and byte-checked.

v1.1 makes three kinds of change.

1. CORRECTIONS to rows that were wrong. These are errors, and they are listed
   individually with the evidence for the correction.
2. SEPARATION of the single confidence grade into three graded claims -
   that the reaction occurs, that a named enzyme catalyses it, and that a host
   outcome follows. Collapsing these is what allowed the grade-A subset to
   become concentrated in one enzyme family supported largely by one study.
3. NEW FIELDS that the scoring protocol needs and v1.0 did not carry:
   a scoreable flag, a normalised enzyme family, an in-scope flag for the
   host-effect denominator, and a therapeutic-drug flag.

No row's grade is RAISED by this script. Two rows are candidates for promotion
to grade A but each requires a full-text check the preparation environment could
not perform, and they are recorded as pending rather than promoted.

Usage:
    python3 -I build_v1_1.py --in MechVal_v1.0.csv --out MechVal_v1.1.csv \
                             --changelog CHANGELOG-v1.1.md
"""
import argparse
import csv
import hashlib
import re

NEW_COLUMNS = [
    "enzyme_family",
    "scoreable",
    "reaction_grade",
    "enzyme_grade",
    "host_outcome_grade",
    "in_scope_host_effect",
    "is_therapeutic_drug",
    "upgrade_status",
    "v1_1_note",
]

# --------------------------------------------------------------------------
# CORRECTIONS. Keyed by row_id. Each entry: the fields to overwrite, plus the
# reason, which goes into the changelog verbatim.
# --------------------------------------------------------------------------
CORRECTIONS = {
    "28": {
        "fields": {
            "enzyme_or_gene": "Dopamine dehydroxylase (dadh); molybdenum-dependent",
        },
        "reason": (
            "v1.0 described Dadh as 'Cgr-related'. It is not. Cgr2 is flavin- "
            "and [4Fe-4S]-dependent (Koppel et al. 2018, doi:10.7554/eLife.33953); "
            "Dadh is molybdenum-dependent (Maini Rekdal et al. 2019, "
            "doi:10.1126/science.aau6323). Different cofactor classes and "
            "different enzyme families. Treating them as related would merge two "
            "of the four distinct grade-A families into one and make the "
            "concentration problem worse than it already is."),
    },
    "30": {
        "fields": {
            "reaction_class": "Hydrolysis - other",
            "enzyme_or_gene": ("Pyrimidine nucleoside phosphorylase / thymidine "
                               "phosphorylase (EC 2.4.2.4)"),
            "reaction": ("N-glycosidic phosphorolysis of sorivudine to "
                         "(E)-5-(2-bromovinyl)uracil (BVU)"),
        },
        "reason": (
            "v1.0 filed sorivudine under 'Decarboxylation / dehydroxylation / "
            "acetylation' and left the enzyme unassigned. The reaction is "
            "N-glycosidic phosphorolysis by a bacterial pyrimidine nucleoside "
            "phosphorylase, EC 2.4.2.4. This row matters out of proportion to "
            "its grade: it is the only row in the set where a microbial product "
            "goes on to inhibit a HOST enzyme (dihydropyrimidine dehydrogenase), "
            "so it is the only row that exercises the Stage 1 to Stage 2 "
            "coupling the review proposes. Enzyme assignment at family level "
            "makes the row scoreable, which it previously was not."),
    },
    "31": {
        "fields": {
            "reaction_class": "Reduction",
            "reaction": "C-9 keto reduction of tacrolimus to the M1 metabolite",
            "direction_of_effect": "Inactivation (M1 ~15-fold less potent)",
            "source": ("Guo Y et al. Commensal gut bacteria convert the "
                       "immunosuppressant tacrolimus to less potent metabolites. "
                       "Drug Metab Dispos 2019;47(3):194-202."),
            "source_doi": "10.1124/dmd.118.084772",
            "source_type": "primary report",
        },
        "reason": (
            "v1.0 filed tacrolimus under 'Decarboxylation / dehydroxylation / "
            "acetylation' with direction 'Altered exposure' and no source. The "
            "reaction is C-9 keto reduction; M1 was isolated, purified and "
            "assigned by mass spectrometry and NMR, and is about fifteen-fold "
            "less potent, so the direction is inactivation. Verified on PubMed "
            "(PMID 30598508). The grade stays B: the responsible enzyme is NOT "
            "identified, and a well-evidenced reaction with an unidentified "
            "enzyme is a grade-B row."),
    },
    "26": {
        "fields": {
            "source": ("Zheng X et al. Melamine-induced renal toxicity is "
                       "mediated by the gut microbiota. Sci Transl Med "
                       "2013;5(172):172ra22."),
            "source_doi": "10.1126/scitranslmed.3005114",
            "source_type": "primary report",
        },
        "reason": (
            "v1.0 asserted species-level attribution to Klebsiella terrigena on "
            "the authority of a compilation review. The primary study exists and "
            "is now cited: K. terrigena converts melamine to cyanuric acid "
            "directly in culture, and colonised rats showed exacerbated "
            "nephrotoxicity. Verified on PubMed (PMID 23408055). Grade stays B "
            "because no hydrolase is identified. Note that the PubMed abstract "
            "carries a '[corrected]' marker; a published correction notice "
            "should be checked for before final citation."),
    },
    "29": {
        "fields": {
            "enzyme_or_gene": ("Microbial acetyltransferases (thiolase and "
                               "acyl-CoA N-acyltransferase superfamilies); "
                               "arylamine N-acetyltransferase"),
            "source": ("Mehta RS et al. Gut microbial metabolism of 5-ASA "
                       "diminishes its clinical efficacy in inflammatory bowel "
                       "disease. Nat Med 2023;29(3):700-709."),
            "source_doi": "10.1038/s41591-023-02217-7",
            "source_type": "primary report",
        },
        "reason": (
            "v1.0 named only arylamine N-acetyltransferase and cited no primary "
            "report. Twelve previously uncharacterised microbial "
            "acetyltransferases in two superfamilies have since been identified, "
            "with in vitro characterisation of representatives of both and "
            "prospective validation in an independent cohort. Verified on PubMed "
            "(PMID 36823301). This is the strongest grade-A candidate in the "
            "set and would add an enzyme family absent from the current grade-A "
            "subset; it is marked pending rather than promoted because the "
            "full text was not reachable from the preparation environment and "
            "which representatives were characterised must be confirmed. The "
            "row also understated host metabolism: N-acetylation of 5-ASA "
            "occurs by a dominant host NAT1 route as well as the microbial one, "
            "so microbial activity is not the sole determinant."),
    },
    "21": {
        "fields": {
            "source_type": "compilation review",
        },
        "reason": (
            "v1.0 marked this row 'primary report' while carrying grade B, the "
            "only row in the set where those two fields contradicted each "
            "other, and attached it to a study of ENDOBIOTIC glucuronides whose "
            "drug-related finding is that approved therapeutics INHIBIT "
            "beta-glucuronidase - the opposite direction to the one the row "
            "claims. The mis-citation is removed. The row remains grade B on "
            "family-level evidence."),
    },
    "9": {
        "fields": {
            "enzyme_or_gene": ("Nitroreductase activity; reduction coupled to "
                               "ferredoxin reduced by pyruvate:ferredoxin "
                               "oxidoreductase (PFOR)"),
        },
        "reason": (
            "v1.0's enzyme field read 'Nitroreductase / ferredoxin- and "
            "PFOR-type', which describes PFOR as a type of nitroreductase. PFOR "
            "reduces ferredoxin; it does not reduce the drug. The row is also "
            "now flagged out of scope for the host-effect denominator: "
            "metronidazole's nitroreduction is the drug's own antimicrobial "
            "mechanism inside its target anaerobe, not a commensal altering "
            "host exposure. v1.0 said so in prose and then counted the row "
            "anyway."),
    },
    "20": {
        "fields": {
            "drug": "Mycophenolate mofetil (substrate: MPAG)",
            "reaction": ("Hydrolysis of mycophenolic acid glucuronide (MPAG) to "
                         "mycophenolic acid (MPA) in the gut lumen"),
        },
        "reason": (
            "The substrate of the microbial reaction is the glucuronide MPAG, "
            "not mycophenolate mofetil itself. v1.0's wording conflated the "
            "administered prodrug with the actual substrate - the same "
            "parent-versus-conjugate confusion the review identifies as the "
            "omission half of the endpoint gap."),
    },
    "23": {
        "fields": {
            "reaction": ("Stepwise beta-glucosidic hydrolysis (amygdalin to "
                         "prunasin to mandelonitrile) with subsequent release "
                         "of HCN"),
        },
        "reason": (
            "v1.0 compressed amygdalin to HCN into a single beta-glucosidase "
            "step. It proceeds stepwise via prunasin and mandelonitrile. The "
            "compression matters for a benchmark whose unit is a reaction."),
    },
}

# Rows that cannot be scored because no enzyme is assigned, after corrections.
# Determined programmatically below rather than hard-coded.

# Grade separation. Where the three sub-grades differ from the overall grade,
# they are given explicitly; otherwise the overall grade is used for the
# reaction and enzyme grades and the host-outcome grade is assigned from the
# evidence actually cited.
HOST_OUTCOME_GRADE = {
    # Rows with a direct clinical or in-vivo host outcome reported.
    "1": "B", "16": "A", "17": "B", "18": "B", "19": "B", "20": "B",
    "26": "B", "27": "B", "28": "C", "30": "B", "31": "C",
}
DEFAULT_HOST_OUTCOME_GRADE = "C"

OUT_OF_SCOPE_HOST_EFFECT = {"9"}       # metronidazole, see correction above
NON_THERAPEUTIC = {"23", "24", "26"}   # amygdalin, cycasin, melamine

UPGRADE_PENDING = {
    "29": ("GRADE-A CANDIDATE. Mehta 2023 characterises representatives of both "
           "acetyltransferase superfamilies in vitro. Promote once the full "
           "text confirms which representatives were assayed with 5-ASA as "
           "substrate. Adds a family absent from the grade-A subset."),
    "2": ("GRADE-A CANDIDATE. Koppel 2018 expressed Cgr2 heterologously and "
          "reported strict specificity for digoxin and other cardenolides. If "
          "digitoxin is in that substrate panel, this row qualifies on the "
          "already-cited report with no new citation needed. Cheapest "
          "available upgrade; requires a figure-level check of the full text."),
    "3": ("GRADE-A CANDIDATE. Requires a purified-enzyme or heterologous-"
          "expression assay using sulfasalazine itself as substrate - not an "
          "azo-dye surrogate - with 5-ASA and sulfapyridine identified as "
          "products."),
    "30": ("GRADE-A CANDIDATE. Requires a purified-enzyme or isolate-level "
           "report producing BVU. Highest value in the set after row 29: the "
           "only row coupling a microbial product to a host enzyme."),
}

# Rows sharing a single source, which must not be counted as independent.
SHARED_SOURCE_NOTE = {
    "17": "Shares its source study with rows 18 and 19 (Saitta 2014).",
    "18": "Shares its source study with rows 17 and 19 (Saitta 2014).",
    "19": "Shares its source study with rows 17 and 18 (Saitta 2014).",
    "27": "Shares its source study with row 28 (Maini Rekdal 2019).",
    "28": "Shares its source study with row 27 (Maini Rekdal 2019).",
}

UNASSIGNED_PAT = re.compile(r"unassigned|^reductase$", re.I)

FAMILY_PATTERNS = (
    (r"cardiac glycoside reductase|cgr2|cgr operon|cgr-type",
     "cardiac glycoside reductase (Cgr)"),
    (r"glucuronidase|\bgus\b|uida", "beta-glucuronidase (GUS)"),
    (r"glucosidase", "beta-glucosidase"),
    (r"azoreductase|azor", "azoreductase"),
    (r"nitroreductase", "nitroreductase"),
    (r"sulfoxide reductase", "sulfoxide reductase"),
    (r"tyrosine decarboxylase|tyrdc", "tyrosine decarboxylase (TyrDC)"),
    (r"dopamine dehydroxylase|dadh", "dopamine dehydroxylase (Dadh)"),
    (r"acetyltransferase", "microbial acetyltransferase"),
    (r"nucleoside phosphorylase|thymidine phosphorylase",
     "pyrimidine nucleoside phosphorylase"),
    (r"triazine hydrolase", "triazine hydrolase"),
)


def assign_family(enzyme_field):
    s = (enzyme_field or "").lower().replace("β", "beta")
    s = " ".join(s.split())
    if UNASSIGNED_PAT.search(s) and not any(
            re.search(p, s) for p, _ in FAMILY_PATTERNS):
        return "", False
    for pat, label in FAMILY_PATTERNS:
        if re.search(pat, s):
            return label, True
    return "", False


def main():
    ap = argparse.ArgumentParser()
    ap.add_argument("--in", dest="inp", required=True)
    ap.add_argument("--out", required=True)
    ap.add_argument("--changelog", required=True)
    a = ap.parse_args()

    raw = open(a.inp, "rb").read()
    src_md5 = hashlib.md5(raw).hexdigest()
    rows = list(csv.DictReader(open(a.inp, encoding="utf-8")))
    fieldnames = list(rows[0].keys()) + NEW_COLUMNS

    applied, log = [], []
    for r in rows:
        rid = r["row_id"].strip()
        if rid in CORRECTIONS:
            c = CORRECTIONS[rid]
            before = {k: r.get(k, "") for k in c["fields"]}
            r.update(c["fields"])
            applied.append(rid)
            log.append((rid, r["drug"], before, c["fields"], c["reason"]))

        fam, scoreable = assign_family(r["enzyme_or_gene"])
        r["enzyme_family"] = fam
        r["scoreable"] = "yes" if scoreable else "no"

        grade = r["confidence_grade"].strip().upper()
        r["reaction_grade"] = grade
        r["enzyme_grade"] = grade if scoreable else "unassigned"
        r["host_outcome_grade"] = HOST_OUTCOME_GRADE.get(
            rid, DEFAULT_HOST_OUTCOME_GRADE)
        r["in_scope_host_effect"] = "no" if rid in OUT_OF_SCOPE_HOST_EFFECT else "yes"
        r["is_therapeutic_drug"] = "no" if rid in NON_THERAPEUTIC else "yes"
        r["upgrade_status"] = UPGRADE_PENDING.get(rid, "")
        r["v1_1_note"] = SHARED_SOURCE_NOTE.get(rid, "")

    with open(a.out, "w", newline="", encoding="utf-8") as fh:
        w = csv.DictWriter(fh, fieldnames=fieldnames)
        w.writeheader()
        w.writerows(rows)

    out_md5 = hashlib.md5(open(a.out, "rb").read()).hexdigest()

    n_scoreable = sum(1 for r in rows if r["scoreable"] == "yes")
    fams = sorted({r["enzyme_family"] for r in rows if r["enzyme_family"]})
    gradeA = [r for r in rows if r["confidence_grade"].strip().upper() == "A"]
    famA = sorted({r["enzyme_family"] for r in gradeA if r["enzyme_family"]})

    L = []
    L.append("# MechVal v1.1 - changelog\n")
    L.append("Built from the deposited v1.0 CSV by `build_v1_1.py`. v1.0 is "
             "unchanged and remains available at its own version DOI; v1.1 is a "
             "new version under the same concept DOI.\n")
    L.append("| | |")
    L.append("|---|---|")
    L.append("| Source file | `%s` |" % a.inp.split("/")[-1])
    L.append("| Source md5 | `%s` |" % src_md5)
    L.append("| Output md5 | `%s` |" % out_md5)
    L.append("| Rows | %d (unchanged) |" % len(rows))
    L.append("| Rows corrected | %d |" % len(applied))
    L.append("| New columns | %d |" % len(NEW_COLUMNS))
    L.append("| **Scoreable rows** | **%d** |" % n_scoreable)
    L.append("| Distinct enzyme families | %d |" % len(fams))
    L.append("| Grade-A rows | %d, spanning %d families |"
             % (len(gradeA), len(famA)))
    L.append("")
    L.append("**No row's grade was raised.** Four rows are grade-A candidates "
             "and are recorded in the `upgrade_status` column as pending, each "
             "with the evidence that would be required. Promoting a row on "
             "anything less than that evidence is how the concentration "
             "reported in v1.1 arose in the first place.\n")

    L.append("## What changed, and why\n")
    L.append("### 1. Corrections\n")
    for rid, drug, before, after, reason in log:
        L.append("**Row %s - %s**\n" % (rid, drug))
        for k in after:
            L.append("- `%s`" % k)
            L.append("  - was: %s" % (before.get(k) or "(empty)"))
            L.append("  - now: %s" % after[k])
        L.append("")
        L.append("> %s\n" % reason)

    L.append("### 2. The single grade is separated into three\n")
    L.append("v1.0 carried one `confidence_grade`, which collapsed three "
             "distinct claims: that the reaction occurs, that a named enzyme "
             "catalyses it, and that a host outcome follows. A grade-A enzyme "
             "assignment does not establish human clinical toxicity, and "
             "treating it as though it did is what allowed a subset supported "
             "largely by one mouse inhibitor study to carry the set's headline "
             "claim. v1.1 adds `reaction_grade`, `enzyme_grade` and "
             "`host_outcome_grade`. `confidence_grade` is retained unchanged "
             "so that any score computed on v1.0 remains reproducible.\n")

    L.append("### 3. New fields the scoring protocol needs\n")
    L.append("- `enzyme_family` - normalised family label, so that family-level "
             "concentration can be measured rather than inferred by eye.")
    L.append("- `scoreable` - whether the row carries an enzyme assignment at "
             "all. **%d of %d rows are scoreable.** Unscoreable is not "
             "incorrect; it means the row cannot contribute to a hit@k "
             "denominator." % (n_scoreable, len(rows)))
    L.append("- `in_scope_host_effect` - excludes rows that are not a commensal "
             "altering host exposure, currently metronidazole only.")
    L.append("- `is_therapeutic_drug` - separates the drug-only subset from "
             "non-drug xenobiotics, so both can be reported.")
    L.append("- `upgrade_status` - the specific evidence each grade-A candidate "
             "requires.")
    L.append("- `v1_1_note` - records rows that share a source study and must "
             "not be treated as independent observations.\n")

    L.append("## Enzyme families after v1.1\n")
    for f in fams:
        n = sum(1 for r in rows if r["enzyme_family"] == f)
        nA = sum(1 for r in gradeA if r["enzyme_family"] == f)
        L.append("- %s - %d row(s), %d grade A" % (f, n, nA))
    L.append("")
    L.append("## Known limitations carried forward\n")
    L.append("- Graded by one author. No second grader and no inter-annotator "
             "agreement. A blinded curation sheet is deposited so that a second "
             "curator can regrade independently; until that is done, no "
             "agreement statistic exists and none should be quoted.")
    L.append("- The grade-A subset remains concentrated, and v1.1 does not fix "
             "that - it measures and documents it. Broadening family coverage "
             "is the work, and the four pending upgrades are the route.")
    L.append("- Four full-text checks could not be performed from the "
             "preparation environment because the publisher sites were "
             "unreachable. They are listed in `upgrade_status` and must be done "
             "by the authors before any row is promoted.")

    with open(a.changelog, "w", encoding="utf-8") as fh:
        fh.write("\n".join(L) + "\n")

    print("v1.1 written: %d rows, %d corrected, %d scoreable, %d families "
          "(%d grade A across %d families)"
          % (len(rows), len(applied), n_scoreable, len(fams),
             len(gradeA), len(famA)))
    print("source md5 %s -> output md5 %s" % (src_md5, out_md5))


if __name__ == "__main__":
    main()
