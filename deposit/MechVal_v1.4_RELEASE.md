# MechVal v1.4 — release note

**Date:** 28 December 2026.
**Supersedes:** v1.3 (published, Zenodo 10.5281/zenodo.25637808), whose CSV is
byte-identical to v1.2.
**Change class:** data. An EC column is a change to the benchmark's content, so it
cannot be folded into v1.3, and v1.0, v1.1, v1.2 and v1.3 are not touched.

## What changed

Three columns were appended. **Nothing else.** 31 rows in, 31 rows out, 29 scoreable,
as before.

A correction to an earlier draft of this note, which claimed the build asserts that
identity: it does not. The Paper 2 test suite checks the row count and the presence of
the new columns, not the value of every pre-existing cell. The two CSVs were therefore
compared directly instead — all 31 rows, all 25 pre-existing columns, in their original
order — on 28 December and again on 30 December, and **zero values differ**. The check
is a four-line read of both files with `csv.DictReader`, so anyone can repeat it; that
is a better guarantee than a claim about a build.

| column | contents |
|---|---|
| `ec_number` | the EC number of the enzyme the row names, or empty |
| `ec_basis` | how that EC was arrived at, or empty |
| `ec_note` | why, including why a row has none |

## Coverage, stated before the use it was put to

**16 of the 31 rows carry an EC. All 16 are scoreable rows; 13 scoreable rows carry
none.** A row was left empty rather than filled with an approximation wherever the
enzyme the row names does not correspond to one EC entry.

| rows | family | EC | basis |
|---|---|---|---|
| 3–6 | azoreductase | 1.7.1.6 | IUBMB: azobenzene reductase; created 1961 as EC 1.6.6.7, transferred 2002 |
| 16–22 | beta-glucuronidase (GUS) | 3.2.1.31 | IUBMB: β-D-glucuronoside glucuronosohydrolase |
| 23–25 | beta-glucosidase | 3.2.1.21 | IUBMB: β-D-glucoside glucohydrolase |
| 27 | tyrosine decarboxylase | 4.1.1.25 | IUBMB: L-tyrosine carboxy-lyase (tyramine-forming) |
| 30 | pyrimidine nucleoside phosphorylase | 2.4.2.4 | already stated in the row's own enzyme field |

Left empty, with the reason recorded in `ec_note`:

- **Rows 1, 2 — cardiac glycoside reductase (Cgr2).** No EC class accommodates it.
  PRESPEC.md Amendment 1 already records that Cgr2's cofactor class excludes EC 1.3.1
  and that no sub-subclass replaces it. This is the same finding, not a new one.
- **Rows 7–12 — nitroreductase.** Not a single EC entity. NfsB is carried under
  EC 1.5.1.34, whose formal name is 6,7-dihydropteridine reductase; NfsA under the
  provisional EC 1.7.1.B3. These rows name no gene, so assigning either would be a
  choice the evidence does not make.
- **Rows 13, 14 — sulfoxide reductase.** Reduction of sulindac and sulfinpyrazone is
  reported as several thioredoxin-dependent systems rather than one enzyme.
- **Row 26 — triazine hydrolase.** The row itself records the enzyme as unassigned.
- **Row 28 — dopamine dehydroxylase.** No EC entry exists for it.
- **Row 29 — 5-ASA N-acetylation.** The row names two distinct enzymes, a thiolase and
  an acyl-CoA N-acetyltransferase, which fall under different EC entries.
- **Rows 15, 31.** Enzyme unassigned; these are the two rows that were never scoreable.

## What the EC column does not do

It was added so that endpoint B of Paper 2 could be computed at the EC tier of
PRESPEC.md §4's matching ladder. **On the corpus Paper 2 actually ranks, that tier
cannot fire.** Zero of the 226,635 RefSeq protein headers across the 64-genome panel
carry an EC number, and none carries a gene symbol. The EC is present on the benchmark
side and absent on the proteome side, so the match falls through to §4's third tier,
the case-folded enzyme-family name.

This is recorded here rather than left to be discovered, because it is the difference
between what the column was expected to buy and what it bought. The column remains
worth having: it makes MechVal usable against any EC-annotated proteome, which this
one is not.

## Grading

No grade changed. `confidence_grade`, `reaction_grade`, `enzyme_grade`,
`host_outcome_grade`, `source_access` and `adjudication` are carried through
untouched. Adding an EC is a nomenclature act, not an evidential one, and it does not
upgrade any row's evidence.

## One grader

As with every previous version, these assignments were made by one person and are not
independently adjudicated.
