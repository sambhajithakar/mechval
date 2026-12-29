# MechVal v1.4 — a confidence-graded reference set of gut-microbial drug biotransformations

**Deposit version 1.4, 30 December 2026. `MechVal_v1.4.csv` is the file to score against. It is `MechVal_v1.2.csv` with three EC columns appended and nothing else changed — every pre-existing value in all 31 rows is identical, checked column by column rather than asserted.**

MechVal is a small, deliberately conservative reference set of drug biotransformations
carried out by gut bacteria, in which the responsible enzyme is named and the evidence for
each claim is graded. It exists so that a machine-learning model's **explanation** can be
scored against an independently established mechanism, rather than only its prediction being
scored against a label.

It is a seed set. It is not a sample of anything, it is not large, and the limits below bound
what any score computed on it can mean. They are stated here rather than left to be
discovered.

> **What changed in 1.4 — a data change, which is why it is not folded into 1.3.** Three
> columns were appended to the reference set: `ec_number`, `ec_basis` and `ec_note`. 16 of the
> 31 rows carry an EC number and all 16 are scoreable rows; 13 scoreable rows are deliberately
> empty, because the enzyme the row names does not correspond to one EC entry, and the reason
> is recorded per row in `ec_note`. No grade changed and no other value changed; assigning an
> EC is a nomenclature act, not an evidential one. The full account, including what the column
> was expected to buy and what it actually bought, is `MechVal_v1.4_RELEASE.md`.
>
> `EXTRA-SMILES-PUBCHEM.json` is also new: the PubChem CIDs and SMILES for the 22 drugs in the
> set whose structures are not in the Zimmermann et al. deposit, recorded so that a featuriser
> built on this set does not have to resolve them again.
>
> `MANIFEST.md` was also regenerated to cover **every file on the record**. Version 1.3.1's
> manifest still said 24 files and listed none of the six Paper 2 outputs it had just added, so
> the record held 31 files while the manifest described 25; the correction is recorded in the
> manifest itself rather than made silently.
>
> **If you scored a model against 1.2 or 1.3, your score stands**: the rows, the grades and the
> enzyme fields are the same bytes.
>
> **What changed in 1.3 — documentation and one figure layout only.** Version 1.2
> (`https://doi.org/10.5281/zenodo.25075019`) was archived on 11 December 2026. Since then:
>
> 1. `CENSUS.md` was amended twice. On 17 December one record was added, a 2026 study that
>    publishes per-pair protein-level attributions, which three statements in the article had
>    said no study did. On 19 December the census was reopened and five 2025–2026 records were
>    added, with the searches run recorded in its new Appendix D.
> 2. `PROTOCOL.md` was corrected to the v1.2 grade-A stratum: the constant-ranker hit@1 is
>    0.556 (it had said 0.625), the critical value is 8 of 9 (it had said 8 of 8), and the cluster
>    bootstrap is by evidence unit (it had said by enzyme family).
> 3. `code/make_figure.py` widens the canvas of Figure 3 (760 → 845 px, right margin 232 → 310),
>    because two legend entries were clipped at the right edge; `figure-3-hitk-nulls.svg` was
>    regenerated. Every plotted value is unchanged.
> 4. On 25 December the two grade-A rows that had been graded from abstracts — row 16
>    (irinotecan), which is also the only grade A on the host outcome, and row 20 (MPAG) — were
>    read in full text. **Every grade was confirmed and none moved.** The record is `CENSUS.md`
>    Appendix E, with a dated note in `PROTOCOL.md` and a section of this README below. Two
>    descriptive-field defects in row 16 and the `source_access` values for both rows are
>    recorded there for correction in the data; the v1.2 CSV deposited here is unaltered.
> 5. This README was updated to say so, and `MANIFEST.md` was regenerated.
>
> **No data file, scoring-code function, analysis output, test or grade changed**, so every
> number in the article comes equally from version 1.2 or 1.3.

## What is in this release

| File | What it is |
|---|---|
| `MechVal_v1.4.csv` | The reference set. 31 rows, 28 columns. **This is the release to score against.** |
| `MechVal_v1.4_RELEASE.md` | What the three EC columns are, which rows carry one, and why each empty row is empty. |
| `EXTRA-SMILES-PUBCHEM.json` | PubChem CIDs and SMILES for the 22 drugs whose structures are not in the Zimmermann et al. deposit. |
| `MechVal_v1.2.csv` | The same set without the EC columns — the file versions 1.2 and 1.3 were scored against, unchanged. |
| `MechVal_v1.1.csv`, `MechVal_v1.0.csv` | The earlier releases, unchanged, for comparison. |
| `CHANGELOG-v1.2.md` | Every row-level change from v1.1, each **quoting the passage of the primary source it rests on**, with the file's md5 before and after. |
| `CHANGELOG-v1.1.md` | Every row-level change from v1.0 to v1.1, with the reason for each. |
| `build_v1_2.py`, `build_v1_1.py` | The scripts that produced each release from its predecessor. Declarative; they never edit in place. |
| `MechVal_v1.1_curation_sheet_BLINDED.csv` | The set with every judgement column stripped, for an independent second grader. |
| `make_curation_sheet.py` | The script that produced it. |
| `code/mechval_score.py` | The scoring library. Dependency-free: hit@k, precision@k, recall@k, enzyme-family deduplication, tie handling by expectation, the nulls, Clopper–Pearson intervals, exact power, cluster bootstrap, leave-one-out. |
| `code/test_mechval_score.py` | **44 unit tests** over all of it. Run `python3 -I test_mechval_score.py`. |
| `TESTS-RUN.txt` | The captured output of the run performed by the build that produced this deposit. If it does not say `OK`, trust nothing here. |
| `code/run_analysis.py` | Reads the CSV, stratifies on `enzyme_grade`, writes every output file. **Scores no model.** |
| `REPORT.md`, `composition.json`, `nulls.json`, `power.json`, `dependence.json`, `sensitivity.csv` | The outputs, all regenerable. |
| `PROTOCOL.md`, `CENSUS.md` | The prespecified protocol, and the per-study census with its search strings, screening decisions and source-access status. |
| `SCORES-*.json`, `TRAIN-REPORT-*.json`, `ATTRIBUTION-RANKS-*.json` | Paper 2's stage 07 and 08 outputs, archived on this record in version 1.3.1. They are results **computed against** this set, not part of it. |

## What changed in 1.2

Five primary sources were read in full text and **four grades moved**: 5-aminosalicylic acid up
to grade A on the enzyme claim, adding an enzyme family absent from the previous grade-A
stratum; digitoxin up to grade A with **no new citation**, because the paper already cited for
digoxin assayed digitoxin against the same enzyme; dopamine dehydroxylation **down** from A to B
on the enzyme claim, because the source states that heterologous expression of more than twenty
constructs failed and the activity came from an enriched native fraction; and one host-outcome
grade down from B to C, because the source's own words are "mild" with half the animals
non-responders. One row's citation was corrected to the study that actually contains its
evidence, which also separates it from the two rows that share a mouse inhibitor study.

Four columns were added: `evidence_unit` (which rows rest on one primary source),
`enzyme_assignment_level` (gene or family), `source_access` (full text, abstract only, or not
re-read in this release) and `adjudication` (why the row carries its current grade).

**No grade was moved in either direction on the strength of an abstract.** The melamine row is
the clearest case: its full text was not reachable, so it was left where it was and
`source_access` says `abstract only`.

## Full-text verification of the two `abstract only` grade-A rows, 25 December 2026

Two rows of the grade-A enzyme stratum were archived at `source_access = abstract only`: row 16
(irinotecan / SN-38G), which is also the only grade A on the host outcome, and row 20
(mycophenolate / MPAG). All three of their cited sources were reached through PubMed Central on
25 December 2026 and read in full. **Every grade was confirmed and none moved**, so no analysis
output, null, interval or table value changes. Row 16's enzyme grade rests on a purified-enzyme
assay of SN-38G hydrolysis and its host-outcome grade on causal inhibitor rescue in mice; row
20's enzyme grade rests on a purified, heterologously expressed GUS panel assayed against MPAG,
and its host-outcome B is correct because that paper's host evidence is correlative.

The version 1.2 CSV deposited here is **unaltered** and still reads `abstract only` for both
rows, because it is archived under a published DOI; the field is corrected in version 1.3. The
verification record, including two descriptive-field defects found in row 16 and deferred to
version 1.3, is Appendix E of `CENSUS.md`.

## The three grades, and why there are three

v1.0 carried a single confidence grade per row. That was a mistake, and it is the mistake
that most distorted the set: one grade was carrying three different claims at once, so a row
with strong enzymology and no clinical evidence looked the same as a row with both.

This release grades the three claims separately:

- **`reaction_grade`** — the evidence that the transformation occurs.
- **`enzyme_grade`** — the evidence that the named enzyme catalyses it.
- **`host_outcome_grade`** — the evidence that a host consequence follows.

In each case **A** means experimental identification by knockout, heterologous expression,
purified assay or causal inhibitor rescue, with a citable primary report; **B** means the
family or the effect is established but the specific assignment rests on inference; **C**
means the reaction is attributed to the microbiota and the enzyme inferred.

The grades do not move together, and that is the point. **Nine** rows are grade A on the enzyme
claim; **one** is grade A on the host outcome. That is the honest position for a set assembled
from mechanistic literature rather than clinical literature, and a single grade could not say it.

**Stratify on `enzyme_grade`, not on `confidence_grade`.** The latter is the v1.0 single grade,
retained only for continuity, and it no longer agrees with the three graded claims.

## Limits you need before you score anything on this set

1. **The grade-A stratum spans only four enzyme families.** A constant ranker that emits the
   most frequent families for every drug, with no model and no input, attains **hit@1 = 0.556**
   there and reaches **1.000 at k = 4**. At k ≥ 4 the grade-A stratum cannot separate any model
   from a fixed guess. Dropping β-glucuronidase from the stratum takes that fixed guess to
   **0.000** — the whole apparent performance of a chance ranker on the strongest part of this
   set is one enzyme family. Report the constant-ranker null, or the number you report means
   nothing. Report **both** frequency-prior baselines: the in-sample one, which is the binding
   null for a benchmark table, and the leave-one-row-out one, which is the honest comparator for
   a model. They agree at k = 1 and separate above it.
2. **Rows are not independent, and the file now says which.** Group by `evidence_unit`: rows
   sharing a unit rest on one primary source and are one observation, not several. There are
   nine grade-A rows across **seven** evidence units. Use a cluster bootstrap over units and a
   leave-one-family-out analysis, not only a row bootstrap — the row bootstrap at this size is
   not merely optimistic but misleading.
2a. **Deduplicate before scoring.** Collapse a ranking to distinct enzyme families, keeping each
   family's best position. A system that emits five β-glucuronidase features is making one
   mechanistic claim; crediting it with five inflates precision and recall at no cost. The
   library does this for you and reports the raw and deduplicated lengths.
3. **Two rows carry no enzyme-family assignment** and are marked `scoreable = no`. They are
   excluded from every denominator. An unscoreable row is **not** an incorrect prediction, and
   counting it as a miss is wrong.
4. **Power is severe, and the calculation is illustrative.** On the nine grade-A rows, an exact
   one-sided binomial test against the in-sample constant-ranker null reaches α = 0.05 only at
   **8 of 9** at k = 1, where 80% power requires a true hit rate of 1.000, and at k = 3 and above
   significance is unreachable at any score. Over all 29 scoreable rows at k = 1 the critical
   value is 12 of 29. **These are exact calculations that assume independent rows, which limit 2
   says is false**; read them as upper bounds on what the set can detect, with the cluster
   bootstrap beside them. Treat the grade-A stratum as a sanity check and report over the
   scoreable set.
4a. **The permutation null against a constant ranker is degenerate.** Permuting which row carries
   which family leaves the family multiset unchanged and a constant ranker ignores the row, so
   every permutation returns the same score and the interval has zero width. The library returns
   that with a `degenerate` flag and a reason rather than presenting it as precision. For a
   ranker whose output depends on the row, use `permutation_test_row_dependent`.
5. **One grader.** Every grade in this file was assigned by one person. There is no second
   grader and **no inter-annotator agreement statistic exists** — none is reported here or
   anywhere in the associated article, and none should be inferred. The blinded sheet in this
   release is how that gets fixed: regrade it and compare.
6. **Scope flags matter.** One row is marked out of scope for the host-effect denominator,
   because the reaction is the drug's own antimicrobial mechanism inside its target organism
   rather than a commensal altering host exposure. Three rows are non-therapeutic xenobiotics.
   Use `in_scope_host_effect` and `is_therapeutic_drug` to report the subset you mean.
7. **The remaining grade-A candidates are not promoted.** `upgrade_status = pending` records
   which, and `adjudication` says what evidence each needs. Two were adjudicated and promoted in
   this release; one was adjudicated and **demoted**; the rest stand. None was raised on the
   strength of an abstract.
8. **Some fields are empty where the evidence was not reachable.** Exact product identifiers
   with stereochemistry, and source figure and page locations, need full-text access. Empty
   means unknown, not absent.

## Column reference

| Column | Meaning |
|---|---|
| `row_id` | Stable identifier. Never reused, never renumbered. |
| `reaction_class`, `reaction` | The chemistry, as a class and as described. |
| `drug` | The substrate. Note that for one row the substrate is a conjugate, not the parent. |
| `enzyme_or_gene` | The enzyme or gene as named in the source. |
| `enzyme_family` | The normalised family, used for matching. Empty where unassigned. |
| `organism` | The organism in which the activity was shown. |
| `direction_of_effect` | Inactivation, activation or toxification. **Not binary** — three rows are simultaneously efficacy-reducing and toxifying. |
| `toxicity_relevance` | Why the row matters clinically, where it does. |
| `confidence_grade` | The v1.0 single grade, retained for continuity. **Superseded** by the three grades. |
| `reaction_grade`, `enzyme_grade`, `host_outcome_grade` | The three graded claims. |
| `scoreable` | Whether the row can be scored at all. |
| `in_scope_host_effect`, `is_therapeutic_drug` | Scope flags. |
| `upgrade_status` | `pending` where the row is a grade-A candidate awaiting a full-text check. |
| `source_type`, `source`, `source_doi` | The evidence. Group by `source_doi` to find shared sources. |
| `v1_1_note` | What changed in this row in v1.1 and why. |
| `evidence_unit` | Rows sharing a unit rest on one primary source. **Group by this for any macro average, cluster bootstrap or leave-one-out.** |
| `enzyme_assignment_level` | `gene`, `family` or `none` — the resolution of the enzyme assignment. |
| `source_access` | `full text`, `abstract only`, or `not re-read in this release`. A row at `abstract only` is not presented as audited. |
| `adjudication` | Why the row carries its current grade, quoting the source where a grade moved. |

## How to score a model against this set

Use `code/mechval_score.py`, deposited with it, and run `code/test_mechval_score.py` first so
that you are trusting tested code. The metric is **hit@k**: score 1 if the annotated
enzyme family appears in the model's top *k* attributed features, else 0, averaged over
scoreable rows. It is not precision@k — with one relevant item per row, true precision@k
cannot exceed 1/k, and the quantity reported in v1.0's documentation under that name was
hit@k. Report k = 1, 3, 5; k is bounded by the length of the candidate list, not by the number
of rows here, so when a study publishes only five features, hit@10 is hit@5 by construction.

Report coverage separately from score: how many rows the model could be scored on at all.

## Citing it

Version 1.2 is archived at https://doi.org/10.5281/zenodo.25075019 and version 1.3 at
https://doi.org/10.5281/zenodo.25637808. This release, version 1.4, takes its own version
identifier when it is published; the concept identifier
https://doi.org/10.5281/zenodo.23624422 resolves to the current version.

Cite the **version-specific identifier of the release you scored against**, because the grades
changed between releases and a concept identifier alone cannot say which grades you used. Quote
the concept identifier additionally, since it resolves to the current version. If you regrade the
blinded sheet, please deposit your grades — a second independent grading is the most useful thing
anyone can contribute to this set.

## Licence

CC BY 4.0.
