# Manifest

Every file in this deposit, with its size and md5 checksum. **Check the archive record's file list against this table after upload.** The previous release's archive was missing the scoring code and the protocol while the article implied they were deposited; this manifest exists so that cannot recur silently. Paths are relative to the deposit root, so `code/` must be uploaded as a folder.

| File | Bytes | md5 | What it is |
|---|---|---|---|
| `CENSUS.md` | 18311 | `bf4525e17224175e839e941ffe944757` | The per-study census behind Table 2, with the search strings (Appendix A), the study-level screening decisions (B) and the source-access status of the reference set (C). |
| `CHANGELOG-v1.1.md` | 10945 | `b3ca7539ee080efcb97358c3d14af01e` | Every row-level change from v1.0, with its reason. |
| `CHANGELOG-v1.2.md` | 12171 | `503061d7915ff9f2d2d6d3164c8d7e50` | Every row-level change from v1.1, each citing the passage of the primary source it rests on, with md5 before and after. |
| `MechVal_v1.0.csv` | 9455 | `4844e7cada8f9e5bd67b159e750534bb` | The first release, unchanged, for comparison. |
| `MechVal_v1.1.csv` | 12495 | `69e9deed7a65164d2715ca6a31ae307e` | The previous release, unchanged, for comparison. |
| `MechVal_v1.1_curation_sheet_BLINDED.csv` | 8877 | `09cdfd4a4b81ff874e6b8b4038e02f8c` | The set with every judgement column stripped, for a second grader. |
| `MechVal_v1.2.csv` | 19349 | `4a9e1f9aaf401d7d3b49ba85ebdba6ab` | The reference set as this article reports it. 31 rows; three graded claims per row; evidence_unit, enzyme_assignment_level, source_access and adjudication carried per row. Cite this release by its own version DOI. |
| `PROTOCOL.md` | 7236 | `49e1015abff069e02729c6eb46ebd445` | Prespecified evaluation protocol for MechVal hit@k. |
| `README.md` | 13244 | `87e566ea48a69b853b78cb2dd2e4563d` | What the set is, and the limits that bound any score on it. |
| `REPORT.md` | 5656 | `efaad46252dad6240fb3600c03a3a8f6` | Output of the analysis driver on v1.2, in prose. |
| `TESTS-RUN.txt` | 27 | `d3b8d84accb4d747939ec308470ba3c6` | Captured output of the test run performed by the build that produced this deposit. If it does not say OK, nothing here should be trusted. |
| `build_v1_1.py` | 21011 | `312bc5f8164d506ef030458299a3a7dc` | Produced v1.1 from v1.0. Declarative; never edits in place. |
| `build_v1_2.py` | 19982 | `1c4ac01bb78868c2abe73cca00a81624` | Produced v1.2 from v1.1. Declarative; never edits in place. |
| `code/make_figure.py` | 7441 | `605c1b17ac2b55a6401f20426bc09766` | Generates Figure 3 from the reference set. |
| `code/mechval_score.py` | 18573 | `f5f861be04b62e4fd567f23ae997cc14` | The scoring library: hit@k, precision@k, recall@k, family deduplication, tie handling by expectation, the nulls, Clopper-Pearson intervals, exact power, cluster bootstrap and leave-one-out. Dependency-free. |
| `code/run_analysis.py` | 20413 | `4a875d7c33880ab5d5b77a3fe8947ae0` | Reads the CSV, stratifies on enzyme_grade, writes every output file here. Scores no model. |
| `code/test_mechval_score.py` | 12414 | `6466da6fe05df8e82fe04241c9026344` | 44 unit tests over all of the above, including the convexity of the null and the 1/k ceiling on true precision. Run: python3 -I test_mechval_score.py |
| `composition.json` | 1557 | `a16d65f8274394363fc72c62bc55b3ce` | Composition audit: families, evidence units, grades, denominators, stratum sizes. |
| `dependence.json` | 50863 | `7cb4a9722e6fbabd002b7c70d07bdf5c` | Macro averages by family and by evidence unit, cluster bootstrap, leave-one-out. |
| `figure-3-hitk-nulls.svg` | 15358 | `3695836781a88350d0ba44d7ed9086f9` | Figure 3 as deposited, regenerable from code/make_figure.py. |
| `make_curation_sheet.py` | 3033 | `d5b49393e47913e645ea6409ec0e6fa2` | Produced the blinded sheet. |
| `nulls.json` | 33571 | `ec61931ff40b133c41bbaeb69090d00e` | The nulls, by stratum and by k, including both frequency-prior baselines. |
| `power.json` | 13673 | `514b6f84403ddc61c991acbbec8d5509` | Exact critical values, power, minimum detectable effects. Illustrative: assumes independent rows. |
| `sensitivity.csv` | 3794 | `35a2cc5cb9d5f3322cd1c776e33d3c77` | hit@k sensitivity to k, to candidate-set size and to the scope strata. |

**24 files.** Licence for all of them: CC BY 4.0.

## Environment

Every script here is dependency-free Python 3 and runs under `python3 -I` with no third-party package installed. No pinned environment file is needed, and none is supplied, because there is nothing to pin.

## What is deliberately not here

No trained model, no dataset for the framework described in Section 6 of the article, and no benchmark result for it. None exists. The unit tests use synthetic input and are labelled as such; they test the scoring code, and they are not a result about any model.

The legacy `mechval_metrics.py` module is deliberately absent. It stated the curvature of the per-row uniform null backwards, as concave in the candidate-set size where it is convex, and `code/` replaces it. A reader who has the earlier archive should discard that file.

No inter-annotator agreement statistic. The set was graded by one person, and the blinded curation sheet is here so that a second grading can be produced and compared.
