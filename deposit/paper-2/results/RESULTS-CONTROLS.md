# The two controls — results

Run 29 December 2026 under `PRESPEC-ADDENDUM-CONTROLS.md`, which was written before either
number existed. Script `run_controls.py`; machine-readable output `CONTROLS-RESULTS.json`.
Weights, embeddings and reference set are the ones the reported endpoints used; the frozen
scorer was not touched and no reported endpoint changes.

## 1. Enzyme ablation — prespecified, and it returns nothing

All 32 endpoint A rows scored in both variants, none missing.

| Variant | Median Δ_true | Largest \|Δ_true\| | Rows with p ≤ 0.05 |
|---|---|---|---|
| `drughead` | 0.000000 | 0.000008 | 0 of 32 |
| `attnonly` | 0.000000 | 0.000294 | 0 of 32 |

Δ_true is the fall in predicted depletion probability when the row's own reference proteins are
removed from the bag; the p-value is two-sided against 200 random ablations of the same size in
the same bag. **Removing the experimentally identified enzyme changes the prediction by less
than one part in a hundred thousand, and by no more than removing the same number of proteins
at random.** The predicted probabilities themselves are not small (0.42–1.00 for `drughead`,
0.15–1.00 for `attnonly`), so this is not a model sitting at an uninformative output.

What it establishes: the reference protein is **no more load-bearing in the prediction than an
arbitrary protein is**. What it does not establish: that some protein is. With bags of 2,037 to
4,645 instances and softmax attention, no single instance is decisive for any protein, and the
random control shows exactly that. The honest statement is the comparative one.

This settles a question the manuscript had left open. §4.2 offered, as an explanation it called
untested, that a bag-level objective can be satisfied without any instance carrying decisive
weight, so the attention is free to spread. The ablation is now evidence for that reading and
against the alternative — that the prediction depends on the true enzyme while the attention
fails to surface it. The attributions are not unfaithful to a dependence that exists; there is
no such dependence to be unfaithful to.

## 2. Positive control — the rows do carry signal, and the model does not use it

Post hoc, labelled as such. A logistic probe on the same frozen ESM-C vectors, trained to
separate the 26 reference proteins from every other protein in the same assemblies and
evaluated leave-one-row-out, over the same 32 rows and the same candidate sets.

| | probe | model (`drughead`) |
|---|---|---|
| hit@1 | 0.000 | 0.000 |
| hit@5 | 0.094 (3 of 32) | 0.000 |
| median best rank | **12** of 2,037–4,645 | — |
| median rank percentile | **0.31%** | 33.7% |

Thirty of the 32 rows place the true protein between rank 4 and rank 38; two rows (artemisinin
and phenazopyridine, both on `GCF_000011065.1`) sit at 3,682.

Two conclusions, and the second limits the first.

**The rows are not undetectable.** A ranker that carries protein-identity information places
the answer in the top 0.31% of the same candidate sets in which the model places it at the
33rd percentile — a hundredfold difference, on the same rows, with the same embeddings. The
zero is therefore a property of what the model learned, not of a benchmark that nothing could
pass. That was the objection this control exists to answer.

**Hit@1 is a demanding endpoint.** Even the supervised probe does not reach rank 1 on a single
row. A reader should take from this that hit@1 at protein identifier is a strict test, that the
rank distribution of §3.4 is the more informative reading, and that the model's zero is
established by the rank distribution rather than by the zero alone. We report this against our
own interest: it is the one number in this document that softens the headline.

The probe is supervised on the reference class, which the model never was. It bounds what these
rows can support; it is not a competitor and is never scored beside the model as if it were.
