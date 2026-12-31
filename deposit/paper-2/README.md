# Paper 2 — prespecification, pipeline and scored results

This directory mirrors the deposit for the Paper 2 benchmark
("Benchmarking Mechanistic Attribution Against Experimental Mechanism:
17,344 Gut Bacterial Drug–Strain Pairs"). It is the record a reader needs in
order to check what was declared before the scores existed, how the scores were
produced, and what every reported number is.

## What is here

| Path | Contents |
|---|---|
| `PRESPEC.md` | The prespecification, §1–§7 plus **Amendments 1–7**. Amendment 7 (the Park comparator arm's candidate-set rule) is in this copy; earlier mirror copies did not have it. |
| `addenda/` | The six dated prespecification addenda: controls, homology tier, confidence intervals, EC annotation, abundance comparator, and the Park-arm protocol. Each was written before the number it governs existed. |
| `pipeline/` | The nine-stage build (`build_paper2.sh`), `config.sh` (single source of truth for every path, URL and threshold), `lib/`, `steps/`, `tests/` (52 tests) and `MANIFEST.sha256`. |
| `results/` | Every scored result file and its write-up: endpoint A and B, tier-1 EC scoring, the homology tier, the two controls, the confidence intervals, the Park comparator arm, and the KO scan that explains its zero coverage. |
| `scripts/` | The standalone scoring and analysis scripts used for the addendum analyses. |
| `ATTRIBUTION-RANKS-*.json`, `SCORES-*.json`, `TRAIN-REPORT-*.json` | The stage 07/08 outputs, as published in Zenodo record 25735176. |

## What is deliberately NOT here, and why

- **The trained model weights of the reported run.** `pipeline/work/` is excluded.
  The copies on the build machine are the superseded 18 December three-genome run
  (`mil-drughead.pt` 1,941,289 B), not the 64-genome weights the paper reports
  (1,942,237 B). Depositing the former under the latter's name would misrepresent
  the record. The reported weights and the 391 MB ESM-C embedding set are held by
  the corresponding author and are available on request; a separate archival
  deposit for them is in preparation.
- **The ESM-C protein embeddings** (226,635 vectors, 404 MB compressed) — over the
  size this mirror carries. Reproducible from `pipeline/jobs/` and the cached
  proteome FASTAs.
- **Superseded intermediate files** (`*.superseded*`, `*.pre-endpointB`,
  `*.pre-namefix`). The superseded copies are kept in the project record so that a
  corrected number can be traced to what it replaced, but they are not part of the
  deposit.

## Caveats that travel with the numbers

- The Park comparator arm is **zero coverage, not a zero score**: 0 of 32 rows
  scoreable, 32 uncoverable, so hit@k is **undefined** for that arm.
- Candidate-set denominators are not comparable across arms: the comparator ranks
  within 361–660 KO-filtered proteins, endpoint A within 2,037–4,645.
- The 12/29 (0.414) endpoint B threshold is prespecified and was not revised in
  light of the result.
- `lib/mechval_score.py` is Paper 1's frozen metric; its sha256 is pinned in
  `config.sh` and the build fails if it changes.

Archived on Zenodo under CC BY 4.0: **version DOI 10.5281/zenodo.25819164**, concept DOI
10.5281/zenodo.25819163. That record holds `paper2-pipeline-and-prespecification.zip` (this
directory, 74 files) plus this README, `PRESPEC.md` and `SHA256SUMS` as separate files.

Licence: CC BY 4.0, as for the rest of this repository's deposits.
