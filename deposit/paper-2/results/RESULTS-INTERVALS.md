# Depletion metrics with intervals — run 29 December 2026

Prespecified in `PRESPEC-ADDENDUM-INTERVALS.md`, **written before any of these numbers existed**.
Code `compute_intervals.py`, machine-readable results `INTERVALS-RESULTS.json`, per-bag
predictions `PREDICTIONS-{drughead,attnonly}.json`, run log `run.log`.

## The acceptance test passed first

Every one of the six recomputed ROC AUCs equals the published figure in
`pipeline/out/TRAIN-REPORT-{variant}.json` **to all sixteen printed digits** — for example
`drughead` unseen strain 0.8892885882037374 and `attnonly` unseen pair 0.7496875000000000. The
split sizes reproduce `SPLITS.json` exactly (11,284 / 648 / 2,604 / 2,808), and the model class
in the scoring script is asserted equal to step 07's by abstract syntax tree, so the two cannot
drift apart. Nothing else was reported until those checks passed.

The frozen scorer was never imported. Both attribution endpoints, their thresholds and their
nulls are untouched.

## The numbers

Intervals are the **cluster bootstrap** declared in the addendum: 2,000 resamples, percentile
method, resampling the unit the split holds out — 12 strains for unseen strain, 54 drugs for the
other two. No resample was discarded for want of both classes, in any cell.

| Regime | Variant | ROC AUC [95% CI] | Average precision [95% CI] | Positive rate | MCC at 0.5 [95% CI] |
|---|---|---|---|---|---|
| Unseen strain | `drughead` | 0.889 [0.783, 0.983] | 0.751 [0.619, 0.905] | 0.111 | 0.511 [0.385, 0.638] |
| Unseen strain | `attnonly` | 0.888 [0.789, 0.982] | 0.734 [0.621, 0.902] | 0.111 | 0.562 [0.421, 0.716] |
| Unseen drug | `drughead` | 0.739 [0.642, 0.810] | 0.194 [0.097, 0.368] | 0.071 | 0.234 [0.141, 0.319] |
| Unseen drug | `attnonly` | 0.771 [0.623, 0.878] | 0.396 [0.079, 0.700] | 0.071 | 0.280 [0.121, 0.445] |
| Unseen pair | `drughead` | 0.700 [0.600, 0.784] | 0.183 [0.094, 0.341] | 0.074 | 0.189 [0.077, 0.306] |
| Unseen pair | `attnonly` | 0.750 [0.612, 0.857] | 0.368 [0.091, 0.650] | 0.074 | 0.274 [0.110, 0.457] |

The naive per-bag intervals, which ignore that clustering and are the optimistic ones, are in
`INTERVALS-RESULTS.json` beside every figure. They are roughly a third as wide: `drughead`
unseen strain reads [0.862, 0.914] naively against [0.783, 0.983] by strain cluster. Quoting the
naive interval would misstate the evidence, because the 2,604 unseen-strain rows are 12 strains.

## What this changes in the paper, and what it does not

1. **No interval on any reported AUROC crosses 0.5.** The lowest bound anywhere is 0.600
   (`drughead`, unseen pair). The depletion model is not a coin toss on any split.
2. **MCC at the declared 0.5 threshold is 0.51 and 0.56 on unseen strains and 0.19 to 0.28 on
   the two harder splits.** That is the sober view the referees asked for: a reader shown only
   "ROC AUC 0.739" on unseen drugs would overestimate what the model does at a working
   threshold, where it turns in 122 true positives against 576 false ones. This is the paper's
   own thesis about reported metrics, now turned on the paper's own depletion numbers, and it
   belongs in the Results rather than in a reply to a referee.
3. **Average precision is above the base rate on every split** — 0.751 against a 0.111 positive
   rate on unseen strains, 0.183 to 0.396 against 0.071 to 0.074 on the harder ones — so the
   ranking carries real information about depletion even where the thresholded classifier is
   poor.
4. **The central contrast survives in full, and is sharpened.** Attribution hit@1 is 0.000 on
   both co-primary endpoints whatever the depletion metrics say; what the intervals add is that
   the depletion side is strongest exactly where a reader would be most tempted to read
   mechanism into it (unseen strains, the regime most papers report) and weakest on the splits
   that would test generalisation hardest.

One sentence in §3.1 had to be corrected against our own interest. It read "The model predicts
depletion well, and on the two hard splits it improved substantially…" — true of the AUROC, but
no longer a fair summary once the MCC is in front of the reader. It now says what each split
shows, and the unchanged AUROC improvement is still reported.
