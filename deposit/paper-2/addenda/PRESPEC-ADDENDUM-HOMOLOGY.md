# Prespecification addendum — a homology matching tier

**Written 30 December 2026, before any homology search was run and before any number from
one existed.** It is dated against the files it produces: the search had not been executed when
this was saved, and the two outcomes below were both declared here in advance.

## Why this exists

`PRESPEC.md` §4's matching ladder has three tiers: EC number, gene symbol, and case-folded
enzyme-family name. On the 64-genome RefSeq panel, tiers 1 and 2 never fire — no protein header
carries an EC number or a gene symbol — so every endpoint B score comes from tier 3, the family
name. Four rows match no protein in any proteome under that tier and are reported as
**uncoverable, not as misses**: rows 1 and 2 (cardiac glycoside reductase, Cgr2), row 26
(triazine hydrolase) and row 28 (dopamine dehydroxylase, Dadh).

A referee can reasonably say that this is a naming artifact rather than a fact about the panel.
RefSeq annotates Cgr2 as a generic flavoprotein and Dadh as a molybdopterin oxidoreductase; the
proteins are in the panel, under names the reference set does not use. **This tier tests that
objection directly**, by identifying those proteins by sequence instead of by name.

## What is being added

A fourth matching tier, used **only** in this sensitivity analysis and never in either
co-primary endpoint. A row's truth set under this tier is the set of panel proteins homologous
to a named reference protein, rather than the set whose product name matches the row's family.

**Queries, fixed here.** Reviewed UniProtKB entries, downloaded as deposited:

| row(s) | enzyme | query | accession | length |
|---|---|---|---|---|
| 1, 2 | cardiac glycoside reductase | Cgr2, *Eggerthella lenta* DSM 2243 | `C8WLM1` | 560 |
| 28 | dopamine dehydroxylase | DadH, *Eggerthella lenta* | `A0A369NIV7` | 1017 |

**Row 26 is deliberately not queried.** The row itself records its enzyme as unassigned, so
there is no reference protein to search with. It stays uncoverable under this tier too, and that
is a property of the reference set, not of the panel.

**Search.** `pyhmmer`'s `phmmer`, one query at a time, against all 226,635 proteins of the
64-genome panel as deposited. A panel protein is a homolog of the query if its full-sequence
E-value is **≤ 1e-20** and the summed envelope of its domain hits covers **≥ 60% of the query
length**. Both thresholds are fixed here and are not to be adjusted after seeing the result.

**Scoring.** The model's per-protein rankings are the same deposited exports used for tier 1
(`ENDPOINT-B-PROTEIN-RANKS-{drughead,attnonly}`), ranks reset per assembly and pooled across
assemblies by minimum, as in `PRESPEC-ADDENDUM-EC.md`. hit@1, hit@3 and hit@5 are computed over
the rows this tier covers, **with n printed beside every score**, and are reported separately
from endpoint B. They are never pooled with the 29-row endpoint, because this tier scores at
protein-identifier granularity while endpoint B scores at family granularity, and pooling scores
of different granularity would make the denominator meaningless.

**Nothing about the co-primary endpoints changes.** The 12/29 = 0.414 threshold is untouched,
the frozen scorer `lib/mechval_score.py` is not modified, and no reported endpoint A or B figure
is recomputed. This analysis is **post hoc and labelled as such** wherever it appears.

## The two outcomes, declared in advance

- **If the model ranks a homolog within the top k for these rows**, then for them the zero at
  family granularity was in part a naming artifact, the uncoverable count overstates what the
  panel lacks, and the paper says so in those words.
- **If it does not**, then the rows that tier 3 could not cover are missed under a criterion
  that cannot be blamed on nomenclature, and the central finding is strengthened on rows that
  were previously silent on it. That is the result this analysis was written to be able to
  deliver against us as much as for us.

## A limitation that is declared before the result, not after

**Homology cannot distinguish an active enzyme from an inactive one.** UniProtKB carries
`C8WLC6` (Elen_0471), a 1,017-residue *Eggerthella lenta* protein annotated as an **inactive**
dopamine dehydroxylase homolog — the same length as the active DadH and certain to pass any
threshold set here. A hit under this tier therefore means "the model ranked a protein of the
right family" and not "the model ranked the protein that does the chemistry". It is weaker
evidence than endpoint A's exact-accession match, and a hit will be reported with that caveat
attached rather than as an attribution success.

## One grader, one method

The queries were chosen by one person from UniProtKB's reviewed entries, and phmmer is the only
search method used. No profile was built, no iterative search was run, and no second method was
used to check the hit sets.
