# Manifest

Every file in this deposit, with its size and md5 checksum. **Check the archive record's file list against this table after upload.** An earlier release's archive was missing the scoring code and the protocol while the article implied they were deposited; this manifest exists so that cannot recur silently. Paths are relative to the deposit root, so `code/` must be uploaded as a folder.

| File | Bytes | md5 | What it is |
|---|---|---|---|
| `CENSUS.md` | 22335 | `081e42f487865817960c5917ee9be63f` | The per-study census behind Table 2, with the search strings (Appendix A), the study-level screening decisions (B), the source-access status (C), the reopened searches (D) and the full-text verification of the two abstract-graded grade-A rows (E). |
| `CHANGELOG-v1.1.md` | 10945 | `b3ca7539ee080efcb97358c3d14af01e` | Every row-level change from v1.0, with its reason. |
| `CHANGELOG-v1.2.md` | 12171 | `503061d7915ff9f2d2d6d3164c8d7e50` | Every row-level change from v1.1, each citing the passage of the primary source it rests on, with md5 before and after. |
| `EXTRA-SMILES-PUBCHEM.json` | 4094 | `901b19b806de542d782ff787162c81a0` | PubChem CIDs and SMILES for the 22 drugs in the set whose structures are not in the Zimmermann et al. deposit. Each CID was resolved by name and each SMILES parsed with RDKit. |
| `MechVal_v1.0.csv` | 9455 | `4844e7cada8f9e5bd67b159e750534bb` | The first release, unchanged, for comparison. |
| `MechVal_v1.1.csv` | 12495 | `69e9deed7a65164d2715ca6a31ae307e` | An earlier release, unchanged, for comparison. |
| `MechVal_v1.1_curation_sheet_BLINDED.csv` | 8877 | `09cdfd4a4b81ff874e6b8b4038e02f8c` | The set with every judgement column stripped, for a second grader. |
| `MechVal_v1.2.csv` | 19349 | `4a9e1f9aaf401d7d3b49ba85ebdba6ab` | The same set without the EC columns: the file versions 1.2 and 1.3 were scored against, unchanged. 31 rows, 25 columns. |
| `MechVal_v1.4.csv` | 22214 | `49936c157927bea7339f1255c047f59a` | The reference set as version 1.4. 31 rows, 28 columns: MechVal_v1.2.csv with ec_number, ec_basis and ec_note appended and no other value changed. This is the release to score against. Cite it by its own version DOI. |
| `MechVal_v1.4_RELEASE.md` | 4358 | `db8d3c290319e3a5ba7915bbc04d879a` | What the three EC columns are, which 16 rows carry one, why each of the 13 empty scoreable rows is empty, and what the column did not buy. |
| `PROTOCOL.md` | 7588 | `c6a32ef510308b11d89d38862990319c` | Prespecified evaluation protocol for MechVal hit@k. |
| `README.md` | 17964 | `0fd190d7158b7312735bfa9055db21a5` | What the set is, what changed in 1.4, and the limits that bound any score on it. |
| `REPORT.md` | 5656 | `efaad46252dad6240fb3600c03a3a8f6` | Output of the analysis driver, in prose. Computed on the CSV without the EC columns; the EC columns add no row and change no value, so every number holds for v1.4. |
| `TESTS-RUN.txt` | 27 | `04b58a29605b863b29fc2406321c1f24` | Captured output of the test run performed by the build that produced this deposit. If it does not say OK, nothing here should be trusted. |
| `build_v1_1.py` | 21011 | `312bc5f8164d506ef030458299a3a7dc` | Produced v1.1 from v1.0. Declarative; never edits in place. |
| `build_v1_2.py` | 19982 | `1c4ac01bb78868c2abe73cca00a81624` | Produced v1.2 from v1.1. Declarative; never edits in place. |
| `composition.json` | 1557 | `a16d65f8274394363fc72c62bc55b3ce` | Composition audit: families, evidence units, grades, denominators, stratum sizes. |
| `dependence.json` | 50863 | `7cb4a9722e6fbabd002b7c70d07bdf5c` | Macro averages by family and by evidence unit, cluster bootstrap, leave-one-out. |
| `figure-3-hitk-nulls.svg` | 15358 | `3695836781a88350d0ba44d7ed9086f9` | Figure 3 as deposited, regenerable from code/make_figure.py. |
| `make_curation_sheet.py` | 3033 | `d5b49393e47913e645ea6409ec0e6fa2` | Produced the blinded sheet. |
| `nulls.json` | 33571 | `ec61931ff40b133c41bbaeb69090d00e` | The nulls, by stratum and by k, including both frequency-prior baselines. |
| `power.json` | 13673 | `514b6f84403ddc61c991acbbec8d5509` | Exact critical values, power, minimum detectable effects. Illustrative: assumes independent rows. |
| `sensitivity.csv` | 3794 | `35a2cc5cb9d5f3322cd1c776e33d3c77` | hit@k sensitivity to k, to candidate-set size and to the scope strata. |
| `code/make_figure.py` | 7441 | `605c1b17ac2b55a6401f20426bc09766` | Generates Figure 3 from the reference set. |
| `code/mechval_score.py` | 18573 | `f5f861be04b62e4fd567f23ae997cc14` | The scoring library: hit@k, precision@k, recall@k, family deduplication, tie handling by expectation, the nulls, Clopper-Pearson intervals, exact power, cluster bootstrap and leave-one-out. Dependency-free. Byte-identical to the file archived in 1.2 and 1.3. |
| `code/run_analysis.py` | 20413 | `4a875d7c33880ab5d5b77a3fe8947ae0` | Reads the CSV, stratifies on enzyme_grade, writes every output file here. Scores no model. |
| `code/test_mechval_score.py` | 12414 | `6466da6fe05df8e82fe04241c9026344` | 44 unit tests over all of the above, including the convexity of the null and the 1/k ceiling on true precision. Run: python3 -I test_mechval_score.py |
| `SCORES-drughead.json` | 39025 | `0afeebe1534191722295c46a2755350a` | Paper 2, stage 08: every endpoint A and endpoint B figure for the drug-conditioned-head variant, including the depletion AUROCs and the hit@k against this reference set. Archived in version 1.3.1. |
| `SCORES-attnonly.json` | 39013 | `de0bf2b98c3d9adf307d2df01b5bcc55` | The same for the attention-only variant. Archived in version 1.3.1. |
| `TRAIN-REPORT-drughead.json` | 1059 | `669ab60e4107710704732b9e93726e6a` | Paper 2, stage 07: the training record for the drug-conditioned-head variant. Archived in version 1.3.1. |
| `TRAIN-REPORT-attnonly.json` | 1052 | `1856fc422d6e8767f707383dd9509290` | The same for the attention-only variant. Archived in version 1.3.1. |
| `ATTRIBUTION-RANKS-drughead.json` | 4229 | `42c6a8075678ae48ce62a5e43674d58a` | Per-row attribution rank summaries on endpoint A, drug-conditioned head. Archived in version 1.3.1. |
| `ATTRIBUTION-RANKS-attnonly.json` | 4225 | `d6540dd8e45f610c3e36cee310cf6a19` | The same for the attention-only variant. Archived in version 1.3.1. |

**33 files, plus this manifest: the record shows 34.** Licence for all of them: CC BY 4.0.

## Environment

Every script here is dependency-free Python 3 and runs under `python3 -I` with no third-party package installed. No pinned environment file is needed, and none is supplied, because there is nothing to pin.

## A correction to the previous manifest

Version 1.3.1 added six Paper 2 output files to this record — the two `SCORES-`, two
`TRAIN-REPORT-` and two `ATTRIBUTION-RANKS-` files above — but its `MANIFEST.md` was not
regenerated and still said **24 files**, listing none of them. The record held 31 while the
manifest described 25. That is exactly the kind of silent gap this manifest exists to prevent,
so it is stated here rather than quietly fixed: **this manifest covers every file on the
record**, and the six are listed with the md5 each was published under, re-verified against the
local copies that produced them.

## What changed in the file list since version 1.3.1

Added: `MechVal_v1.4.csv`, `MechVal_v1.4_RELEASE.md` and `EXTRA-SMILES-PUBCHEM.json`. Changed: `README.md` (what 1.4 is), `MANIFEST.md` (this file) and `TESTS-RUN.txt` (the run that produced this deposit). **Every other file is byte-identical to version 1.3.1**, checked file by file and not assumed, and `MechVal_v1.2.csv` is byte-identical back to version 1.2.

## What is deliberately not here

No trained weights, no embeddings and no per-protein ranking files. Paper 2's six output files are on this record, archived in version 1.3.1, and are **not part of the reference set**: scoring a model against MechVal uses `MechVal_v1.4.csv` and `code/`, nothing else here.

The legacy `mechval_metrics.py` module is deliberately absent. It stated the curvature of the per-row uniform null backwards, as concave in the candidate-set size where it is convex, and `code/` replaces it. A reader who has the earlier archive should discard that file.

No inter-annotator agreement statistic. The set was graded by one person, and the blinded curation sheet is here so that a second grading can be produced and compared. The EC assignments in 1.4 were likewise made by one person.
