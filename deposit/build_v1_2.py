#!/usr/bin/env python3
"""Build MechVal v1.2 from v1.1: source-level adjudication of every grade-A row.

v1.1 separated the single confidence grade into three graded claims but did not
re-read the primary sources. The December 2026 post-revision assessment asked
for exactly that, and for upgrades only after genuine source-level
adjudication. This script applies the result of reading five primary sources in
full text, and records for every grade-A row what was read and what it showed.

Three principles, all of which constrain what is below.

1. **No grade moves without a full text.** Where the publisher page could not be
   reached, the row keeps its v1.1 grade and `source_access` records
   `abstract only`. One row (melamine) is in that position and is NOT upgraded.
2. **A downgrade is as much a finding as an upgrade.** One row loses grade A on
   the enzyme claim, because the paper says in terms that heterologous
   expression failed and the activity was shown in an enriched native fraction.
3. **Dependence between rows is recorded as data, not prose.** v1.1 described
   the shared-source problem in a note; v1.2 carries an `evidence_unit` field so
   that an analysis can group by it without parsing English.

Sources read in full text for this release (all via PubMed Central):
  - Koppel et al. 2018, eLife, PMID 29761785, doi 10.7554/eLife.33953
  - Maini Rekdal et al. 2019, Science, PMID 31196984, doi 10.1126/science.aau6323
  - Mehta et al. 2023, Nat Med, PMID 36823301, doi 10.1038/s41591-023-02217-7
  - Saitta et al. 2014, Xenobiotica, PMID 23829165, doi 10.3109/00498254.2013.811314
  - LoGuidice et al. 2012, JPET, PMID 22328575, doi 10.1124/jpet.111.191122
    (located during this adjudication; it is the primary source for the
    diclofenac row, which v1.1 cited to Saitta 2014 instead)

Usage:
    python3 -I build_v1_2.py --in MechVal_v1.1.csv --out MechVal_v1.2.csv \
                             --changelog CHANGELOG-v1.2.md
"""
import argparse
import csv
import hashlib

NEW_COLUMNS = [
    # Rows sharing an evidence unit are not independent observations. Group by
    # this field for any macro average, cluster bootstrap or leave-one-out.
    "evidence_unit",
    # gene | family | none. A family-level assignment is still scoreable, but it
    # is a weaker claim than a named gene and the two must not be conflated.
    "enzyme_assignment_level",
    # full text | abstract only. What the grade rests on being READ, not cited.
    "source_access",
    # What was read and what it showed, per row.
    "adjudication",
]

# ---------------------------------------------------------------------------
# Adjudications. Each entry: the fields to set, and the reason, quoting or
# closely paraphrasing what the source actually says.
# ---------------------------------------------------------------------------
ADJUDICATIONS = {
    "1": {
        "set": {"enzyme_grade": "A", "reaction_grade": "A",
                "enzyme_assignment_level": "gene",
                "source_access": "full text"},
        "reason":
            "Koppel 2018 identified Cgr2 in Eggerthella lenta, expressed it "
            "heterologously, and assayed the purified enzyme against a "
            "cardenolide panel. Grade A on the enzyme claim is earned at gene "
            "level. Host outcome stays B: digoxin inactivation in patients is "
            "long established clinically but this paper does not supply that "
            "evidence.",
    },
    "2": {
        "set": {"reaction_grade": "A", "enzyme_grade": "A",
                "enzyme_family": "cardiac glycoside reductase (Cgr)",
                "enzyme_assignment_level": "gene",
                "source_doi": "10.7554/eLife.33953",
                "source": "Koppel N, Bisanz JE, Pandelia ME, Turnbaugh PJ, "
                          "Balskus EP. eLife 2018;7:e33953",
                "source_type": "primary report",
                "upgrade_status": "",
                "source_access": "full text"},
        "reason":
            "UPGRADE, and it needed no new citation - the evidence was inside a "
            "paper already cited for row 1. Koppel 2018 lists digitoxin among "
            "the substrates purchased and assayed (Sigma D5878), reports that "
            "Cgr2 was active only toward cardenolides, and states in its "
            "discussion: 'we unambiguously show that the E. lenta protein, "
            "Cgr2, inactivates cardenolides, including the pharmaceutical "
            "agents digoxin and digitoxin'. v1.1 graded this row B/B on a "
            "review citation. Honest caveat, recorded because it matters for "
            "what the upgrade buys: this row shares both its enzyme family and "
            "its source with row 1, so it adds a row but neither a family nor "
            "an independent source. Host outcome stays C - there is no "
            "clinical digitoxin evidence here.",
    },
    "17": {
        "set": {"enzyme_grade": "A", "reaction_grade": "A",
                "enzyme_assignment_level": "family",
                "source_doi": "10.1124/jpet.111.191122",
                "source": "LoGuidice A, Wallace BD, Bendel L, Redinbo MR, "
                          "Boelsterli UA. J Pharmacol Exp Ther "
                          "2012;341(2):447-54",
                "source_type": "primary report",
                "source_access": "full text"},
        "reason":
            "CITATION CORRECTED, and the correction strengthens the row. v1.1 "
            "cited Saitta 2014 for diclofenac, but Saitta 2014 says in its own "
            "introduction that the diclofenac result is from the earlier "
            "LoGuidice 2012 study and that its own contribution is the "
            "extension to indomethacin and ketoprofen. LoGuidice 2012 is also "
            "the stronger evidence: it confirmed that diclofenac acyl "
            "glucuronide is a substrate for PURIFIED E. coli beta-D-"
            "glucuronidase, measured inhibition of that hydrolysis in vitro "
            "(IC50 about 164 nM), then showed in-vivo rescue with the "
            "bacteria-specific inhibitor and confirmed by pharmacokinetics that "
            "systemic diclofenac exposure was unchanged. Assignment level is "
            "family, not gene. Side effect of the correction: this row is no "
            "longer in the same evidence unit as rows 18 and 19, so the "
            "'three grade-A rows on one study' problem becomes two.",
    },
    "18": {
        "set": {"enzyme_grade": "A", "reaction_grade": "A",
                "enzyme_assignment_level": "family",
                "source_access": "full text"},
        "reason":
            "Grade A retained, under the inhibitor-rescue clause, and the "
            "evidence is better than the grade alone conveys: Saitta 2014 shows "
            "90% and 89% reductions in indomethacin ulcer number and area with "
            "a bacteria-specific beta-glucuronidase inhibitor, and includes two "
            "negative controls that localise the effect to the gut lumen - the "
            "inhibitor did not alter hepatobiliary glucuronide export in "
            "cannulated mice, and did not protect hepatocytes from diclofenac "
            "cytotoxicity in vitro. Assignment is family level. The authors' "
            "own conclusion is hedged ('compatible with the hypothesis', "
            "'presently limited to the mouse model') and the hedge is carried.",
    },
    "19": {
        "set": {"enzyme_grade": "A", "reaction_grade": "A",
                "host_outcome_grade": "C",
                "enzyme_assignment_level": "family",
                "source_access": "full text"},
        "reason":
            "Enzyme grade A retained on the same inhibitor-rescue evidence, but "
            "HOST OUTCOME DOWNGRADED to C. Saitta 2014 reports that ketoprofen "
            "alone caused only mild jejunal ulceration and that 5 of 10 mice "
            "were non-responders. A host outcome demonstrated in half the "
            "animals of one mouse experiment is not grade B evidence, and v1.1 "
            "graded it as though the three NSAID rows were interchangeable.",
    },
    "28": {
        "set": {"enzyme_grade": "B", "reaction_grade": "A",
                "enzyme_assignment_level": "gene",
                "source_access": "full text"},
        "reason":
            "DOWNGRADE on the enzyme claim, and this is the clearest finding of "
            "the adjudication. The grade-A criterion requires knockout, "
            "heterologous expression, purified assay or causal inhibitor "
            "rescue. Maini Rekdal 2019 states: 'Heterologous expression of >20 "
            "constructs in multiple hosts failed to provide active enzyme, "
            "prompting us to pursue native purification', and the in-vitro "
            "activity reported is that of 'Dadh-containing fractions purified "
            "from E. lenta A2' - an activity-guided enriched native fraction, "
            "supported by molybdenum dependence (tungstate substitution) and a "
            "natural-variant association. That is strong evidence for the "
            "reaction and for molybdenum dependence; it is not purified-enzyme "
            "or heterologous-expression evidence for a single protein. Reaction "
            "grade A is retained.",
    },
    "27": {
        "set": {"enzyme_grade": "A", "reaction_grade": "A",
                "enzyme_assignment_level": "gene",
                "source_access": "full text"},
        "reason":
            "Grade A confirmed, in contrast to row 28 from the same paper. "
            "Maini Rekdal 2019 used PURIFIED E. faecalis TyrDC in competition "
            "experiments and in inhibitor assays with a reported IC50, so the "
            "decarboxylation step does meet the purified-assay criterion where "
            "the dehydroxylation step does not. The same paper therefore "
            "supports one grade-A and one grade-B enzyme assignment, which is "
            "the kind of distinction a single collapsed grade could not make.",
    },
    "29": {
        "set": {"reaction_grade": "A", "enzyme_grade": "A",
                "host_outcome_grade": "B",
                "enzyme_family": "thiolase / acyl-CoA N-acyltransferase "
                                 "(5-ASA N-acetyltransferase)",
                "enzyme_or_gene": "Firmicutes CAG:176 thiolase (FcTHL, UniRef90 "
                                  "R6CZ24); Faecalibacterium prausnitzii "
                                  "acyl-CoA N-acetyltransferase (FpGNAT, "
                                  "UniRef90 C7H1G6)",
                "enzyme_assignment_level": "gene",
                "upgrade_status": "",
                "source_access": "full text"},
        "reason":
            "UPGRADE, and the most valuable one in the set, because it is the "
            "only grade-A row in a family that is not already represented. "
            "Mehta 2023 synthesised codon-optimised genes, expressed them in "
            "E. coli BL21 and purified them by cobalt affinity, then ran an in "
            "vitro mass-spectrometry assay which 'confirmed the ability of the "
            "Firmicutes CAG:176 thiolase and the F. prausnitzii acyl-CoA "
            "N-acetyltransferase to acetylate 5-ASA using acetyl-CoA', at over "
            "25% conversion in a physiologic time frame. Km 1.88 +/- 0.46 mM. "
            "Specificity was tested: no acetylation of 4-ASA, isoniazid, "
            "procainamide or hydralazine. A 1.9 A crystal structure of FcTHL "
            "shows the conserved Cys-His-Cys triad. Host outcome B rather than "
            "A: the paper reports that N-acetyl 5-ASA lacks anti-inflammatory "
            "activity in placebo-controlled trials and that higher microbial "
            "acetylation associates with 5-ASA treatment failure, which is loss "
            "of efficacy evidenced by association, not a demonstrated toxicity.",
    },
    "26": {
        "set": {"source_access": "abstract only",
                "enzyme_assignment_level": "family"},
        "reason":
            "NOT UPGRADED, and the reason is recorded rather than left to look "
            "like an oversight. The post-revision assessment asked for this row "
            "to be reassessed against original experimental evidence. Zheng "
            "2013 is not in PubMed Central and the publisher page is not "
            "reachable from the preparation environment, so only the abstract "
            "could be read. No upgrade is made on an abstract. The row keeps "
            "grade B on reaction and enzyme; the family assignment stays "
            "hedged, because no hydrolase was identified in the gut isolate. "
            "Separately, the PubMed abstract carries a '[corrected]' marker, so "
            "a published correction notice must be checked before citation.",
    },
    "16": {
        "set": {"enzyme_assignment_level": "gene",
                "source_access": "abstract only"},
        "reason":
            "Grade A retained unchanged from v1.1. The irinotecan/SN-38G row "
            "rests on the purified-enzyme and structural work on bacterial "
            "beta-glucuronidase, with a gene-level assignment. The sources were "
            "verified bibliographically but not re-read in full text in this "
            "release, and that is recorded rather than implied.",
    },
    "20": {
        "set": {"enzyme_assignment_level": "family",
                "source_access": "abstract only"},
        "reason":
            "Grade A retained unchanged from v1.1, at family level. Not re-read "
            "in full text in this release.",
    },
}

# Rows sharing a primary source are one unit of evidence, whatever their count.
EVIDENCE_UNITS = {
    "1": "U-KOPPEL2018", "2": "U-KOPPEL2018",
    "16": "U-GUS-STRUCTURAL",
    "17": "U-LOGUIDICE2012",
    "18": "U-SAITTA2014", "19": "U-SAITTA2014",
    "20": "U-MMF2022",
    "27": "U-MAINIREKDAL2019", "28": "U-MAINIREKDAL2019",
    "29": "U-MEHTA2023",
}

# Rows not individually adjudicated keep their v1.1 grades. They are B or C on
# the enzyme claim and so do not enter the grade-A stratum; stating the access
# level for all of them keeps the field honest rather than selectively filled.
DEFAULT_ACCESS = "not re-read in this release"


def main():
    ap = argparse.ArgumentParser()
    ap.add_argument("--in", dest="src", required=True)
    ap.add_argument("--out", required=True)
    ap.add_argument("--changelog", required=True)
    a = ap.parse_args()

    raw = open(a.src, "rb").read()
    src_md5 = hashlib.md5(raw).hexdigest()
    rows = list(csv.DictReader(open(a.src, encoding="utf-8")))
    fields = list(rows[0].keys())
    for c in NEW_COLUMNS:
        if c not in fields:
            fields.append(c)

    changes = []
    for r in rows:
        rid = r["row_id"].strip()
        for c in NEW_COLUMNS:
            r.setdefault(c, "")
        r["evidence_unit"] = EVIDENCE_UNITS.get(rid, "")
        if not r["source_access"]:
            r["source_access"] = DEFAULT_ACCESS
        if not r["enzyme_assignment_level"]:
            fam = (r.get("enzyme_family") or "").strip()
            r["enzyme_assignment_level"] = "family" if fam else "none"

        adj = ADJUDICATIONS.get(rid)
        if not adj:
            continue
        before = {}
        for k, v in adj["set"].items():
            if r.get(k, "") != v:
                before[k] = r.get(k, "")
            r[k] = v
        r["adjudication"] = adj["reason"]
        changes.append((rid, r["drug"], before, adj))

    with open(a.out, "w", encoding="utf-8", newline="") as fh:
        w = csv.DictWriter(fh, fieldnames=fields)
        w.writeheader()
        for r in rows:
            w.writerow(r)
    out_md5 = hashlib.md5(open(a.out, "rb").read()).hexdigest()

    nA = sum(1 for r in rows if r["enzyme_grade"].strip() == "A")
    famA = sorted({r["enzyme_family"].strip() for r in rows
                   if r["enzyme_grade"].strip() == "A"})
    unitsA = sorted({r["evidence_unit"] for r in rows
                     if r["enzyme_grade"].strip() == "A"})

    L = ["# Changelog — MechVal v1.2", "",
         "Built from `%s` (md5 `%s`) by `build_v1_2.py`. Output md5 `%s`. "
         "v1.1 is not modified." % (a.src, src_md5, out_md5), "",
         "**What this release is.** A source-level adjudication of every row "
         "that claimed or was a candidate for grade A on the enzyme claim. Five "
         "primary sources were read in full text through PubMed Central. Two "
         "rows are upgraded, one is downgraded, one host-outcome grade is "
         "lowered, one citation is corrected to the paper that actually "
         "contains the evidence, and one row that was asked about is "
         "deliberately **not** changed because its full text could not be "
         "reached.", "",
         "**No grade in this release moved on the strength of an abstract.**", "",
         "## Effect on the grade-A stratum", "",
         "| | v1.1 | v1.2 |", "|---|---|---|",
         "| Grade-A rows (enzyme claim) | 8 | **%d** |" % nA,
         "| Distinct enzyme families | 4 | **%d** |" % len(famA),
         "| Independent evidence units | 5 | **%d** |" % len(unitsA), "",
         "Families: %s." % ", ".join(famA), "",
         "The row count and the independence both improve; the **family count "
         "does not change**, because the upgraded digitoxin row falls in a "
         "family already represented and the downgraded dopamine row removes "
         "one. Saturation of the constant-ranker null on this stratum therefore "
         "still occurs at k = 4. That is stated here so the improvement is not "
         "read as more than it is.", "",
         "## New columns", "",
         "| Column | Why |", "|---|---|",
         "| `evidence_unit` | Rows sharing a primary source are one unit of "
         "evidence. v1.1 said so in a note; v1.2 makes it machine-readable so "
         "macro averages and leave-one-unit-out analyses need no parsing. |",
         "| `enzyme_assignment_level` | `gene`, `family` or `none`. A "
         "family-level assignment is scoreable but is a weaker claim than a "
         "named gene. |",
         "| `source_access` | Whether the grade rests on a source that was read "
         "in full text, read only as an abstract, or not re-read in this "
         "release. |",
         "| `adjudication` | What was read, and what it showed. |", "",
         "## Row-by-row", ""]
    for rid, drug, before, adj in changes:
        L.append("### Row %s — %s" % (rid, drug))
        L.append("")
        if before:
            L.append("| Field | v1.1 | v1.2 |")
            L.append("|---|---|---|")
            for k in sorted(before):
                L.append("| `%s` | %s | %s |"
                         % (k, before[k] or "*(empty)*", adj["set"][k]))
        else:
            L.append("*No field changed; the adjudication is recorded as the "
                     "reason the row stands.*")
        L.append("")
        L.append(adj["reason"])
        L.append("")
    L += ["## Not deposited yet", "",
          "**v1.2 has no version DOI.** The archived record holds v1.1. Until "
          "v1.2 is deposited by the authors, the manuscript cites v1.1's "
          "version identifier for what is archived and the concept identifier "
          "for the current version, and the deposit of v1.2 is a listed, "
          "blocking author action. Nothing in this package states that v1.2 is "
          "publicly archived.", ""]
    open(a.changelog, "w", encoding="utf-8").write("\n".join(L) + "\n")

    print("v1.2: %d rows, %d adjudicated, grade-A(enzyme)=%d across %d "
          "families and %d evidence units"
          % (len(rows), len(changes), nA, len(famA), len(unitsA)))
    print("  src md5 %s -> out md5 %s" % (src_md5, out_md5))


if __name__ == "__main__":
    main()
