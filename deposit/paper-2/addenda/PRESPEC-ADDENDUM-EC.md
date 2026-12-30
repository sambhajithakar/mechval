# Addendum of 28 December 2026: EC annotation of the protein panel

Written **before any tier-1 score exists**, and dated for that reason. This is an addition to
the analysis, not a revision of it. It does not touch the prespecified endpoints, the 12/29
threshold, the frozen scorer, or any number already reported. If it produces a score, that
score is reported as an addition with its own coverage, beside the primary result and never
in place of it.

## Why

PRESPEC §4's matching ladder is EC number → gene symbol → case-folded enzyme-family name.
Tiers 1 and 2 have never fired, because no RefSeq header in the 64-genome panel carries an EC
number or a gene symbol, so every score so far rests on tier 3. That leaves one question
open and it is the obvious referee question: **is hit@1 = 0.000 a property of the model, or a
property of name matching?** Annotating the panel with EC numbers from an independent source
lets tier 1 run for the first time and answers it.

## What was done, and what it covers

UniProt REST was queried for each of the 64 assemblies: the RefSeq assembly accession was
converted to its GenBank form, the matching UniProt proteome was found by `genome_assembly`,
and every UniProtKB entry of that proteome was streamed with its EC number and its RefSeq
cross-reference. The script is `fetch_ec.py`; the index is `ec_index.json.gz`, keyed by
assembly and then by RefSeq protein accession; per-assembly counts are in
`ec_coverage_report.json`.

**Coverage, reported before any use is made of it:**

- 58 of 64 assemblies have a UniProt proteome identifier.
- **15 of 64 have UniProtKB entries indexed at all.** The rest resolve to proteomes that
  UniProt lists with a protein count but serves no searchable entries for, by proteome
  identifier or by taxonomy identifier.
- Over those 15: **53,483 proteins carry a UniProt record and 13,902 of them (26.0%) carry
  at least one EC number**, against 226,635 proteins in the full panel.
- Endpoint A's 32 rows come from 3 assemblies, 2 of which are covered: **22 of 32 rows**.

So a tier-1 analysis is possible on a minority of the panel and must carry that denominator
in the same sentence as any score it produces, exactly as every other score in this work does.

## What is not yet possible here, and why

Scoring at tier 1 needs the full per-protein attention rankings. The files in
`pipeline/out/` record only each row's summary (candidate count, number of true proteins,
best rank); the full rankings were produced on the author's own machine together with the
ESM-C embeddings, which are not in this environment. Until those rankings or the embeddings
are available, this addendum delivers the annotation layer and nothing else.

**Pre-committed, before any tier-1 number exists:**

1. The tier-1 analysis is run on the covered rows only, and the coverage figure above is
   reported with it.
2. The four nulls are recomputed on the tier-1 candidate set; the constant ranker is the
   binding comparator there as elsewhere.
3. If tier 1 returns a non-zero hit@1, that is reported as the finding, in full, and the
   manuscript's conclusion is rewritten around it rather than the result being set aside as a
   secondary analysis. A result that contradicts the primary one is the more important result.
4. If tier 1 returns zero, it is reported as a second granularity at which the zero holds,
   with no change to the primary endpoints.
5. The full-panel alternative — a KOfam HMM annotation pass over all 226,635 proteins, which
   the comparator study's own pipeline uses — is not run here. It is reachable from this
   environment and is a day or more of compute; it is named as the way to close the coverage
   gap rather than quietly skipped.
