#!/usr/bin/env python3
"""Emit the blinded curation sheet for an independent second grader.

Every field that encodes a judgement is stripped: the three grades, the
direction of effect, the toxicity relevance, the scope flags and the v1.1
notes. What remains is the compound, the reaction as described, the enzyme or
gene as named in the source, the organism and the source itself, so that a
second grader reads the same primary evidence without seeing the first
grader's conclusion.

The grade columns are emitted empty. They are not pre-filled, and no agreement
statistic is computed anywhere in this project, because there is no second
grader yet.

    python3 -I make_curation_sheet.py MechVal_v1.1.csv MechVal_v1.1_curation_sheet_BLINDED.csv
"""
import csv
import sys

KEEP = ["row_id", "drug", "reaction", "enzyme_or_gene", "organism",
        "source_type", "source", "source_doi"]
BLANK = ["reaction_grade__SECOND_GRADER", "enzyme_grade__SECOND_GRADER",
         "host_outcome_grade__SECOND_GRADER", "enzyme_family__SECOND_GRADER",
         "scoreable__SECOND_GRADER", "direction_of_effect__SECOND_GRADER",
         "grader_initials", "date_graded", "grader_note"]

GUIDE = [
    "# Blinded curation sheet - MechVal v1.1",
    "#",
    "# Grade each of the three claims SEPARATELY. They are different claims and",
    "# they do not move together.",
    "#   reaction_grade      the evidence that this transformation occurs",
    "#   enzyme_grade        the evidence that the named enzyme catalyses it",
    "#   host_outcome_grade  the evidence that a host consequence follows",
    "#",
    "# A = experimental identification by knockout, heterologous expression,",
    "#     purified assay or causal inhibitor rescue, with a citable primary",
    "#     report. For the host outcome, A requires a controlled comparison",
    "#     (germ-free vs conventional, antibiotic abolition, or clinical).",
    "# B = the family or the effect is established, but the specific assignment",
    "#     rests on inference.",
    "# C = the reaction is attributed to the microbiota and the enzyme inferred.",
    "#",
    "# Leave a cell empty rather than guessing. An empty cell is data; a guessed",
    "# grade is not. Record in grader_note anything that decided a borderline",
    "# call, and whether you could reach the full text or only the abstract.",
    "#",
    "# The first grader's decisions are deliberately absent from this file.",
]


def main(src, out):
    rows = list(csv.DictReader(open(src, encoding="utf-8")))
    with open(out, "w", encoding="utf-8", newline="") as fh:
        for line in GUIDE:
            fh.write(line + "\n")
        w = csv.DictWriter(fh, fieldnames=KEEP + BLANK)
        w.writeheader()
        for r in rows:
            o = {k: r[k] for k in KEEP}
            o.update({k: "" for k in BLANK})
            w.writerow(o)
    print("wrote %s - %d rows, %d judgement columns blank"
          % (out, len(rows), len(BLANK)))


if __name__ == "__main__":
    main(sys.argv[1], sys.argv[2])
