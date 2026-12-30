# Addendum — the enzyme-ablation control, and a positive control

**Written 29 December 2026, before either control was computed.** Nothing below was chosen
after seeing a number from it. The endpoints, the 12/29 threshold, the matching ladder, the
four nulls and the frozen scorer are untouched; no result already reported changes, whatever
these return.

## Why now

`PRESPEC.md` names four controls — shuffled-label, decoy, enzyme-ablation and
attribution-stability. The manuscript declines all four on the ground that "with hit@k
identically zero on both endpoints there is no positive signal for them to attribute". That
reason holds for three of them. It does **not** hold for enzyme ablation, which does not read
the attribution at all: it asks whether the model's *prediction* depends on the reference
protein. Declining it was an error, and running it is executing the original plan rather than
adding to it.

The positive control is **not** in the original prespecification and is labelled post hoc
wherever it appears. It exists because a reader cannot otherwise separate "this model carries
no mechanistic signal" from "these rows cannot detect mechanistic signal by any method".

## Control 1 — enzyme ablation (prespecified, executed here)

**Rows.** Endpoint A's 32 (drug, assembly) rows, the same rows and the same reference
accessions as `REFERENCE-GOF.json`.

**Procedure, per row and per variant (`drughead`, `attnonly`).**
1. `p_full` — the model's predicted depletion probability for the bag as built.
2. `p_true` — the same bag with that row's reference proteins removed.
3. `p_random` — the same bag with the same *number* of proteins removed, drawn uniformly at
   random without replacement, 200 draws, seed 20261229.

**Statistic.** Per row, Δ_true = `p_full` − `p_true`, and the two-sided empirical p of Δ_true
against the 200 Δ_random values. Reported per row and summarised as the median Δ_true and the
number of rows with p ≤ 0.05.

**Declared in advance, and this is the point of the control.** A model whose prediction
depends on the reference enzyme gives Δ_true large relative to Δ_random. A model whose
prediction does not gives Δ_true inside the random distribution. **Either outcome is
reported.** If the prediction *does* depend on the reference protein while the attention never
ranks it, that is evidence the attribution is unfaithful rather than that the model has no
enzyme-level dependence — which would strengthen the paper's argument and weaken the
explanation §4.2 currently prefers. If it does not, §4.2's explanation is supported. We state
both readings here, before the number exists, so that neither can be chosen afterwards.

**No multiplicity correction is applied to the per-row p-values**, and they are descriptive:
32 rows over three assemblies are not independent.

## Control 2 — positive control (post hoc, labelled as such)

**Question.** Can anything place the true protein at the top of these candidate sets, so that
the benchmark is shown to be capable of returning a hit?

**Procedure.** A logistic probe on the frozen ESM-C vectors, trained to separate the 26
reference proteins from all other proteins in the same three assemblies, evaluated
**leave-one-row-out**: for each of the 32 rows, the probe is refitted with that row's
reference proteins excluded from training, and the row is then scored with the same hit@k
machinery and the same candidate set the model was scored on.

**What it establishes and what it does not.** A high hit@1 shows the endpoint can return a hit
when a ranker carries protein-identity information, i.e. the zero is a property of the model
and not of the rows. It does **not** show the model should have found the enzyme: the probe is
supervised on the answer's own class, which the model never was. It is a sensitivity check on
the instrument, it is reported with that sentence attached, and it is never compared with the
model as if the two were doing the same task.

**Prespecified reporting.** Both controls are reported whatever they return, in the same
section, with their row counts. Neither can meet or fail the 12/29 endpoint, which stays as it
was fixed on 16 December.
