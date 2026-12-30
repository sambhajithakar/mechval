# Paper 2 — the first trained-model result, 18 December 2026

Everything below was computed by `pipeline/steps/07_train_mil.py` and
`pipeline/steps/08_score.py` from the embeddings Sambhaji produced on his own machine.
Nothing here is estimated. The raw outputs are `pipeline/out/TRAIN-REPORT-*.json`,
`pipeline/out/SCORES-*.json` and `pipeline/out/ATTRIBUTION-RANKS-*.json`.

## Scope, stated before any number

Stage 06 delivered **3 of 64 assemblies** — the three reference genomes, 11,020 proteins,
7.9 hours on his CPU. Verified independently here: shapes (4645, 960), (2037, 960),
(4338, 960), float16, no NaNs, no all-zero rows, protein ids in FASTA order against our
own copies of the proteomes, and **82 of 82 resolved reference pairs present**, so all 32
(drug, assembly) cells of endpoint A are scoreable.

The training set is **813 of the 17,344 bags** the full 64 assemblies would give — 4.7 per
cent. Step 07 now prints that loss rather than skipping absent bags silently, and
`SPLITS.json` records it. **Every statement about this model must say it saw three
genomes.**

## The prespecified endpoint: hit@k

| variant | k=1 | k=3 | k=5 | n |
|---|---|---|---|---|
| drug vector reaches the classifier (`drughead`) | **0/32** | **0/32** | **0/32** | 32 |
| drug reaches the prediction only through attention (`attnonly`) | **0/32** | **0/32** | **0/32** | 32 |

Not one of the 82 experimentally identified gene products was placed in the top five of
its proteome by either model. The prespecified primary endpoint is **not met**, and no
reading of these numbers makes it met.

Nulls, for the record: the uniform null at k=1 is 0.000797 and the constant ranker over
product names is **0.3659**. A score of 0 is below both.

## The diagnostic that explains it

The first architecture's attention ordering is **identical for every drug in an
assembly** — pairwise Spearman **1.0000** across all 18 drugs in *B. thetaiotaomicron*,
all 10 in *B. dorei*, all 4 in *C. aerofaciens*, and one distinct top-ranked protein per
assembly. The attention had become a property of the proteome. A per-drug attribution
that does not vary with the drug is not a weak attribution; it is not an attribution.

The cause is in the architecture and was ours: the bag classifier received the drug
vector directly, so a depletion label could be predicted from drug identity alone and the
attention branch was free to ignore the drug. Removing that path (`attnonly`) leaves the
attention as the only route from drug to prediction. It helped, and not much: distinct
top-ranked proteins went from 1 to 2 of 18 drugs and 1 to 3 of 10, and hit@k stayed at 0.

## What the depletion AUROC says, and why it is not the result

| regime | n | positives | AUROC (`drughead`) | AUROC (`attnonly`) |
|---|---|---|---|---|
| unseen strain | 217 | 20 | 0.892 | 0.884 |
| unseen drug | 108 | 21 | 0.617 | 0.594 |
| unseen pair (neither seen) | 54 | 2 | 0.471 | 0.490 |

These look respectable and they measure nothing the paper claims. Reporting 0.89 as a
success, beside an attribution that cannot find a single known enzyme, is precisely the
error Paper 1 is about. The unseen-drug collapse (0.892 → 0.617) reproduces the pattern
Park et al. report (0.949 → 0.690) on 4.7 per cent of the data. The unseen-pair figure
rests on two positives and means nothing.

## Post hoc, and labelled as such

After hit@k came back 0, two descriptive diagnostics were added (PRESPEC Amendment 2):
the median percentile of the best true protein was 15.0 against a null of 31.3 in
`drughead` (p = 0.004) and 22.9 (p = 0.108) in `attnonly`. **The first p-value is not
usable**: with the ranking identical across drugs there are three independent rankings,
not 32, so the effective n is 3. It is recorded because suppressing a diagnostic that
flatters the model and keeping only the one that does not would be its own bias.

## What this does and does not establish

It establishes that **this** model, trained on **4.7 per cent** of the available bags over
**three** genomes, produces attributions that find none of 82 known gene products, and
that drug-conditioned attention can collapse to a drug-independent ranking while the
depletion AUROC still looks healthy. The second finding is worth printing whatever
happens next: it is a concrete failure mode for exactly the class of model the field is
building, caught by an external mechanistic reference and invisible to the metric those
models report.

It does **not** establish that the approach fails. 813 bags is too few, and the fair test
is the full 64-genome set. That needs the other 61 proteomes embedded — about seven days
on his CPU at the measured rate, or a few hours on any GPU.

If the full run also returns hit@k = 0, that is the paper's finding and it will be
written as one. It will not be dressed up as an AUROC.
