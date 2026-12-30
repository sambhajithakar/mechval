# Tier 4, homology — result

Prespecified in `PRESPEC-ADDENDUM-HOMOLOGY.md`, written before the search was run. Code
`score_homology_tier.py`, result `HOMOLOGY-TIER-RESULTS.json`, queries `C8WLM1.fasta` and
`A0A369NIV7.fasta` as downloaded from UniProtKB. **Labelled post hoc; neither co-primary
endpoint changes.**

## What the search found

phmmer against all 226,635 proteins of the 64-genome panel, E ≤ 1e-20 and ≥ 60% of the query
covered, as fixed in the addendum:

| query | enzyme | assemblies with a homolog | homologs |
|---|---|---|---|
| `C8WLM1` | Cgr2, cardiac glycoside reductase | 4 of 64 | 26 |
| `A0A369NIV7` | DadH, dopamine dehydroxylase | 9 of 64 | 37 |

Both are found in *Eggerthella lenta* `GCF_003340105.1`, which is the strain-matched assembly for
all three rows, with a full-length identity hit at E = 0.0 and coverage 1.0 in each case — that
is the protein itself. **So the proteins are in the panel.** Rows 1, 2 and 28 were uncoverable
under tier 3 because RefSeq calls them a flavoprotein and a molybdopterin oxidoreductase, not
because the panel lacks them, and the referee objection that the uncoverable count is a naming
artifact is correct on that narrow point.

## What the model does with them

Rank of the best-ranked homolog, pooled across the assemblies carrying one, by the same
convention as tier 1:

| row | drug | enzyme | `drughead` | `attnonly` | candidates searched |
|---|---|---|---|---|---|
| 1 | digoxin | Cgr2 | 1,996 | 59 | 16,636 |
| 2 | digitoxin | Cgr2 | 1,990 | 65 | 16,636 |
| 28 | dopamine | DadH | 1,233 | 19 | 33,781 |

**hit@1 = hit@3 = hit@5 = 0.000 over the three rows, in both variants.** The outcome declared in
advance for this case therefore holds: the rows tier 3 could not cover are missed under a
criterion that cannot be blamed on nomenclature, and three rows that had been silent on the
central finding now speak to it.

Two things in the table are worth saying plainly because they cut in different directions.
`attnonly` places the true enzyme at 19th to 65th of tens of thousands, which is far better than
chance and far better than `drughead`'s 1,233rd to 1,996th on the same rows — the ordering is not
random. And it is still a miss at every k the prespecification names, on rows whose enzyme is in
the panel as a full-length identity.

## The caveat that was declared before the result

Homology cannot distinguish an active enzyme from an inactive one. UniProtKB's `C8WLC6`
(Elen_0471) is a 1,017-residue *E. lenta* protein annotated as an **inactive** dopamine
dehydroxylase homolog, and it passes these thresholds comfortably. Nineteen proteins of
`GCF_003340105.1` match the DadH query at this stringency and the tier treats them all as the
right answer, which makes a hit here weaker evidence than endpoint A's exact-accession match.
Since the result is a miss in both variants, the caveat does not flatter it; it would have
mattered had the ranking come out the other way, and it is recorded for that reason.

## Scope

Three rows, one search method, one grader, and a single phmmer pass with no profile built and no
iterative search. Row 26 is not queried at all: its own enzyme field records the enzyme as
unassigned, so there is no reference protein to search with, and it stays uncoverable under this
tier as it was under tier 3 — a property of the reference set, not of the panel.
