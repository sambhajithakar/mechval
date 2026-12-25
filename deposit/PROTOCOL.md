# MechVal hit@k — evaluation protocol

Version 1.2, 19 December 2026. This protocol is prespecified; figures and strata below are those of MechVal v1.2. It describes how to score a
model's **explanation** against an independently established mechanism. It is not a protocol
for scoring predictions.

**Nothing in this document has been run against a trained model.** No benchmark result exists
for any model. Every number in the associated article is a property of the reference set or of
the metric's definition.

## 1. What is scored

For each scoreable row *i* of the reference set, the model under evaluation must supply a
**ranked list of attributed features** for the drug in that row, *R_i*. The row annotates one
or more enzyme families *E_i* established experimentally to catalyse the transformation.

**hit_i(k) = 1** if any feature in the first *k* entries of *R_i* maps to a family in *E_i*,
else 0. **hit@k** is the mean of hit_i(k) over scoreable rows.

This is hit@k, equivalently single-positive recall@k. It is **not** precision@k: with one
relevant item per row, true precision@k cannot exceed 1/k. Earlier documentation of this set
reported hit@k under the name "mechanistic precision@k". That was a naming error, corrected
here. True precision@k and recall@k may be reported as secondary measures on multi-positive
rows.

## 2. Prespecified choices

- **k = 1, 3, 5.** Any larger *k* must be justified against the saturation analysis in §5.
  *k* is bounded by the length of the candidate list, not by the number of rows in the set:
  when a study publishes only five features, hit@10 is identical to hit@5 by construction, and
  a k = 10 column silently mixes "no hit" with "the list ended".
- **Strata.** Report over the **scoreable set** as primary, and over the **grade-A enzyme
  stratum** separately as a sanity check. Do not report grade A alone (§5).
- **Matching.** A model feature matches a row's family by enzyme classification number where
  both give one; otherwise by gene symbol; otherwise by family name. **Every match decision
  must be written to the output** so that it can be disputed. A generic-family match that
  covers a large share of the set is a known attack surface.
- **Ties.** Resolve by taking the **expectation over uniform orderings within the tied block
  that straddles k**. Breaking ties by input order is optimistic, and under permutation
  importance most features tie at zero.
- **Coverage.** Report the number of rows the model could be scored on at all, separately from
  the score. A score on a favourable subset is not a score on the set.
- **Version.** State the version of the reference set scored against. It is frozen and
  versioned for this reason.

## 3. The three nulls, all of which must be reported

A hit@k reported without its nulls is uninterpretable on a set this concentrated.

1. **Per-row uniform null.** 1 − C(n_i − m_i, k)/C(n_i, k), computed **per row and then
   averaged**, where n_i is the candidate-set size for row *i* and m_i = |E_i|. Applying the
   formula to a mean candidate count rather than averaging the per-row values understates the
   null in the model's favour. Report it across a range of plausible n_i, because the candidate
   count is a modelling choice and not a fact.
2. **Constant-ranker (frequency-prior) null.** Emit the globally most frequent enzyme families
   for every drug, with no model, no training and no per-drug input. **This is the binding
   null.** On the v1.2 grade-A stratum it attains hit@1 = 0.556 and saturates at hit@4 = 1.000.
   Report the in-sample value and the leave-one-row-out value together; they agree at k = 1 and
   separate above it.
3. **Row-permutation empirical null**, B = 10⁴, for the p-value. Note that this null is
   **degenerate against a constant ranker**: permuting labels leaves the family multiset
   unchanged and a constant ranker ignores the row, so it returns an identical mean and a
   zero-width interval. Report that rather than presenting the interval as informative.

## 4. Intervals and tests

- **Clopper–Pearson exact binomial intervals.** A row bootstrap is degenerate at these sample
  sizes: at n = 8 it returns [0.00, 1.00].
- Clopper–Pearson assumes **independent rows**, which this set violates — several rows share a
  single source study. Report an **evidence-unit cluster bootstrap**, together with a leave-one-family-out analysis and a
  **leave-one-family-out** analysis alongside it.
- Test against the **constant-ranker null**, one-sided, exact binomial, α = 0.05. Report the
  critical value and the minimum detectable effect at 80% power alongside the result, so that a
  null result can be distinguished from an underpowered one.

## 5. Saturation — read this before reporting any k ≥ 4

The grade-A stratum spans **four enzyme families**, so a constant ranker reaches
**hit@4 = 1.000** there. At k ≥ 4 that stratum cannot separate any model from a fixed guess,
and a high number is evidence of nothing. The scoreable set spans eleven families and saturates
at k = 11.

Power on the grade-A stratum is correspondingly severe: significance at α = 0.05 against the
constant-ranker null requires **8 of 9** at k = 1 on the v1.2 grade-A stratum, and at k = 3 it is **unreachable at any
score**.

**Note, 25 December 2026.** Two of the nine grade-A rows were archived at `source_access =
abstract only`, including the only grade A on the host outcome. All three of their sources have
since been read in full text; every grade was confirmed and none moved, so every figure in this
protocol stands unchanged. The record is Appendix E of `CENSUS.md`.

## 6. Controls that must accompany a reported hit@k

- **Shuffled-label control.** Retrain on permuted labels. Expect collapse to approximately the
  **frequency-prior** null, not to k/n, because tree ensembles concentrate on abundant,
  high-variance features irrespective of the label. Run repeated permutations against a
  prespecified null, with a fixed split and the dependency structure preserved.
- **Decoy control.** Features matched on abundance, prevalence and sparsity. Add a negative
  drug set.
- **Enzyme ablation.** State the unit, the metric, the statistical test and the sham arm.
  Distinguish **test-time masking** from **retraining without the feature** — they answer
  different questions. Ablate at **homology-cluster level**: protein language model embeddings
  place homologues adjacent, so single-sequence ablation cannot reduce performance even under
  total reliance. Use matched random and correlated-family controls.
- **Attribution stability.** Report rank overlap across independently initialised models.
  Stability is necessary and not sufficient — stable attributions can still be wrong.

## 7. What a score here does and does not establish

A grade-A enzyme is ground truth about **nature**. It is not ground truth about the label the
model was trained on. A model trained on depletion that attributes faithfully to the features
driving *its own* prediction may be penalised by this metric, and would deserve to be, but the
finding is about the training signal rather than about the attribution method. **Mechanistic
plausibility and attribution faithfulness are distinct properties** and a complete evaluation
needs both.

A graded standard for explanation claims follows: an attribution supported only by feature
ranking is a **hypothesis**; one supported by the ablation and decoy controls is a
**model-reliance finding**; one supported by enzyme-level perturbation in culture is a
**mechanism**.
