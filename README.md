# MechVal

A confidence-graded reference set of **31 drug biotransformations carried out by gut
bacteria**, in which the responsible enzyme is named and the evidence for each claim is
graded — so that a machine-learning model's **explanation** can be scored against an
independently established mechanism, not only its prediction scored against a label.

This repository is the working copy of the deposit that accompanies the review article
*Beyond drug depletion: evaluating mechanistic explanations in artificial intelligence models
of gut microbial drug metabolism and toxicity*.

## Licence and citation

Everything here is released under **CC BY 4.0** (see `LICENSE`).

The archived, citable version lives on Zenodo. **Cite the version-specific DOI of the release
you used**, because the grades changed between releases; quote the concept DOI in addition,
never instead:

- **Version 1.3 — the release in this repository:**
  <https://doi.org/10.5281/zenodo.25637808>
- Version 1.2 (same data file, earlier documentation):
  <https://doi.org/10.5281/zenodo.25075019>
- Concept DOI (always resolves to the latest version):
  <https://doi.org/10.5281/zenodo.23624422>

> **Deposit status, 11 December 2026.** Version 1.2 is published on Zenodo at version DOI
> **10.5281/zenodo.25075019** — record <https://zenodo.org/records/25075019>, CC BY 4.0, public,
> 25 files, matching `deposit/` plus its own manifest. The preceding record (23886217) carried the
> label 1.1 while its files were still v1.0; that is what this deposit corrected. The published
> record's keywords were carried over from that previous version and still differ from
> the deposit metadata sheet kept with the manuscript package; the files and the DOI are unaffected.
>
> **Version 1.3, 25 December 2026 — `deposit/` now holds version 1.3.** Documentation and one
> figure layout only, relative to the archived v1.2: `CENSUS.md` (amended 17 and 19 December, and
> Appendix E of 25 December), `PROTOCOL.md` (corrected to the v1.2 grade-A stratum, plus a dated
> note), `code/make_figure.py` and `figure-3-hitk-nulls.svg` (canvas widened so the legend is not
> clipped; every plotted value unchanged), `README.md` and `MANIFEST.md`. **No data file, scoring
> function, analysis output, test or grade changed**; `MechVal_v1.2.csv` is byte-identical to v1.2.
> **Published on Zenodo 25 December 2026: version DOI 10.5281/zenodo.25637808**, record
> <https://zenodo.org/records/25637808>, CC BY 4.0, open, 25 files, each md5 matching `deposit/`.

## What is in `deposit/`

| Path | What it is |
|---|---|
| `MechVal_v1.2.csv` | The reference set. 31 rows, 25 columns. **Score against this one.** |
| `MechVal_v1.1.csv`, `MechVal_v1.0.csv` | Previous releases, unchanged, for comparison. |
| `CHANGELOG-v1.2.md` | Every row-level change from v1.1, **quoting the passage of the primary source it rests on**, with the file's md5 before and after. |
| `CHANGELOG-v1.1.md` | Every row-level change from v1.0. |
| `build_v1_2.py`, `build_v1_1.py` | The scripts that produced each release from its predecessor. Declarative; they never edit in place. |
| `code/mechval_score.py` | The scoring library. Dependency-free. |
| `code/test_mechval_score.py` | **44 unit tests** over all of it. |
| `code/run_analysis.py` | Reads the CSV, stratifies on `enzyme_grade`, writes every output file. **Scores no model.** |
| `code/make_figure.py` | Generates the chance-level figure from the CSV. |
| `TESTS-RUN.txt` | Captured output of the test run that produced this deposit. |
| `REPORT.md`, `*.json`, `sensitivity.csv` | The analysis outputs, all regenerable. |
| `PROTOCOL.md` | The prespecified evaluation protocol. |
| `CENSUS.md` | The per-study census, with search strings, screening decisions and source-access status. |
| `MechVal_v1.1_curation_sheet_BLINDED.csv` | The set with every judgement column stripped, for an independent second grader. |
| `MANIFEST.md` | md5 for every file. |

`deposit/README.md` is the reference set's own documentation and is the thing to read before
scoring anything.

## Running the tests

No third-party packages are needed. Nothing here imports anything outside the standard library.

```bash
cd deposit/code
python3 -I test_mechval_score.py      # 44 tests
python3 -I run_analysis.py --mechval ../MechVal_v1.2.csv --out ..
```

## Three things to know before you score a model on this set

1. **A fixed guess does well.** A constant ranker that emits the most frequent enzyme families
   for every drug, with no model and no input, reaches hit@1 = 0.556 on the grade-A stratum and
   **1.000 at k = 4**. Report the constant-ranker null, or your number means nothing. Report both
   frequency-prior baselines — in-sample and leave-one-row-out — because they separate above
   k = 1.
2. **Rows are not independent.** Group by `evidence_unit`: rows sharing a unit rest on one
   primary source. Nine grade-A rows span **four enzyme families** and **seven evidence units**,
   and dropping β-glucuronidase takes the fixed guess to 0.000.
3. **One grader.** Every grade was assigned by one person. **No inter-annotator agreement
   statistic exists and none is reported.** The blinded curation sheet is how that gets fixed:
   regrade it and deposit your grades.

## What is deliberately not here

No trained model, no dataset for the framework described in the article, and no
model-performance result. None exists. The unit tests use synthetic input and test the scoring
code; they are not a result about any model.

The earlier `mechval_metrics.py` module is withdrawn: it stated the per-row uniform null as
concave in the candidate-set size where it is **convex**, and `deposit/code/` replaces it.
