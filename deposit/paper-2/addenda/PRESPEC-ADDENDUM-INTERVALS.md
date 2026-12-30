# Prespecification addendum — interval estimation for the depletion metrics

**Written 29 December 2026, before any interval, MCC or precision–recall number existed.**
Nothing in `PRESPEC.md` §1–§7 or Amendments 1–7 specifies a method for interval estimation, so
there is no prespecified method to follow and this addendum declares one in advance instead.

## Why this exists

The referees of the sibling manuscript ci-2026-038978, and our own blind review rounds of 28 and
29 December, made the same objection: the depletion metrics are reported as bare ROC AUC on a
class that is 10.7% positive, with no Matthews correlation coefficient, no precision–recall
summary and no interval on any figure. `MANUSCRIPT-JCIM.md` §4.5 currently concedes this as a
limitation. This addendum closes it by computation rather than by concession.

It touches **only the depletion sanity-check metrics**. Both co-primary attribution endpoints,
their thresholds, their nulls and the frozen scorer `lib/mechval_score.py` are untouched; its
sha256 is asserted by the build and is not to change.

## What is computed

For each model variant (`drughead`, `attnonly`) and each of the three prespecified held-out
regimes (unseen strain, unseen drug, unseen pair):

1. **ROC AUC** — the figure already reported, recomputed from the same weights.
2. **Average precision** (area under the precision–recall curve), reported beside the regime's
   own positive rate, which is the baseline a PR curve must be read against.
3. **Matthews correlation coefficient** at a **fixed probability threshold of 0.5**, declared
   here and **not tuned**. The model was trained with a positive class weight, so 0.5 is not a
   calibrated operating point; it is simply a threshold fixed before the number is seen. No
   threshold search is performed and no best-threshold MCC is reported.
4. The confusion matrix at that threshold, so a reader can recompute any other summary.

## How the intervals are made

Nonparametric bootstrap, **2,000 resamples**, **percentile** interval at **95%**, seed
**20261229**, drawn before the metrics are read.

**Primary interval — cluster bootstrap over the unit the split holds out**, because the rows of
a split are not independent: every row of a held-out strain shares that strain's proteome, and
every row of a held-out drug shares that drug's fingerprint.

* unseen strain → resample the **12 held-out strains** with replacement, taking all of a
  resampled strain's rows.
* unseen drug → resample the **54 held-out drugs** with replacement, taking all of their rows.
* unseen pair → resample the **54 held-out drugs** with replacement, since the drug is the
  coarser of the two clusters present and the interval should be the wider one.

**Secondary interval — naive per-bag bootstrap**, resampling rows with replacement. It ignores
the clustering and is therefore the optimistic one. It is reported beside the primary interval
and labelled as such, never in its place.

A resample in which the held-out rows carry only one class gives an undefined AUROC, average
precision or MCC. Such resamples are **discarded and counted**, and the discard count is
reported with the interval.

## Acceptance test, declared before the run

The recomputed ROC AUC for each variant and regime **must equal the published value to every
digit printed in `out/TRAIN-REPORT-{variant}.json`** (unseen strain 0.8892885882037374 for
`drughead`, and so on). If any does not, nothing from this run is reported and the discrepancy
is investigated first: a mismatch would mean the splits, the weights or the inference path
differ from the run the paper describes.

## Declared in advance: what happens if a number contradicts the paper

If any interval, MCC or average precision contradicts a sentence already in the manuscript — for
example if an interval on a reported AUROC crosses 0.5, or if the MCC implies the classifier is
near-useless at the declared threshold — **the sentence is not softened and the number is not
withheld.** It is reported as computed, the affected sentence is corrected to say what the new
measurement shows, and the correction is recorded here and in the merged review report. The
direction of the paper's argument does not depend on the depletion metrics being good; it
depends on their being reported honestly beside an attribution score of zero.
