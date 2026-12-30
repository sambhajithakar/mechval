# Paper 2 — endpoint B, computed for the first time, 28 December 2026

Endpoint B was prespecified on 16 December 2026 as a co-primary endpoint and had never
been computed. `08_score.py` emitted `"status": "NOT COMPUTED"` for it in every run,
including the full 64-genome run of 28 December. It now has a number.

Computed by `pipeline/08b_endpoint_b.py` against **MechVal v1.4**, scored by
`lib/mechval_score.py` unmodified, whose sha256 still matches `config.sh`
(`cd0aca8e…e2950986`). Raw output: `out/SCORES-ENDPOINT-B-{drughead,attnonly}.json`,
which carries every per-row match decision.

## The result

**hit@1 = 0.0000**, in both model variants and both coverage regimes — and not close:
pooled over 17,461 candidate families the true family's best rank has a median of
3,011 (`drughead`) and 1,729 (`attnonly`), the single best row reaching 125. "Zero" and
"zero, with the true family sitting around rank 2,000 of 17,461" are different findings,
and the second is the one this run supports.

| regime | variant | n rows | with a prediction | coverage | hit@1 | hit@3 | hit@5 |
|---|---|---|---|---|---|---|---|
| pooled | `drughead` | 29 | 24 | 0.828 | **0.0000** | 0.0000 | 0.0000 |
| pooled | `attnonly` | 29 | 24 | 0.828 | **0.0000** | 0.0000 | 0.0000 |
| strain-matched | `drughead` | 29 | 5 | 0.172 | **0.0000** | 0.0000 | 0.0000 |
| strain-matched | `attnonly` | 29 | 5 | 0.172 | **0.0000** | 0.0000 | 0.0000 |

**The prespecified primary endpoint is not met.** It requires hit@1 ≥ 12/29 (0.414)
*and* above the leave-one-row-out prior. The score is 0 and fails both conditions.

### Beside all four nulls, as §3 requires

| null (pooled) | k=1 | k=3 | k=5 |
|---|---|---|---|
| per-row uniform | 0.0000573 | 0.000172 | 0.000286 |
| constant ranker, in-sample | 0.2414 | 0.5862 | 0.7586 |
| constant ranker, leave-one-row-out | **0.2414** | 0.5862 | 0.6897 |
| permutation against the constant ranker | degenerate by construction, zero width | | |

The binding comparator is the leave-one-row-out constant ranker at **0.2414** — a
fixed guess of "beta-glucuronidase", every time, ignoring the drug. The model scores
zero against it.

This is the same shape as endpoint A, where the model scored 0 against a constant
ranker at 0.3659. **Both co-primary endpoints now return zero, and on both the model
is beaten by a ranker that does no work.** They were designed to be able to disagree;
they do not.

### How far off, not just that it missed

| variant | regime | median best rank | best | worst | candidates |
|---|---|---|---|---|---|
| `drughead` | pooled (24 rows) | 3,011 | 1,090 | 12,717 | 17,461 |
| `attnonly` | pooled (24 rows) | 1,729 | 125 | 9,627 | 17,461 |
| `drughead` | strain-matched (5 rows) | 1,564 | 804 | 4,086 | 4,231 |
| `attnonly` | strain-matched (5 rows) | 1,458 | 290 | 2,683 | 4,231 |

`attnonly` ranks the true family roughly twice as well as `drughead` and still never
places it first. A zero at k=1 here is not a near miss.

## Coverage, reported separately from the score, as §6 requires

Pooled coverage is **24 of 29**. The five rows with no prediction:

- **Rows 1, 2, 26, 28** — cardiac glycoside reductase, triazine hydrolase and dopamine
  dehydroxylase match no protein in any of the 64 proteomes. RefSeq annotates Cgr2 as a
  generic flavoprotein and Dadh as a molybdopterin oxidoreductase, and row 26 records
  its enzyme as unassigned. These rows are uncoverable, not missed.
- **Row 21** — regorafenib glucuronide has no structure in the deposit or in PubChem.

Strain-matched coverage is **5 of 29**, within the "≤ 8" §5 anticipated. Twenty-one of
the 29 rows name no organism at all.

## How the match was made, and why not by EC

PRESPEC §4 fixes the ladder: EC number where both sides give one, else gene symbol,
else enzyme-family name, case-folded.

**Tiers 1 and 2 cannot fire on this corpus.** Zero of 226,635 RefSeq protein headers
across the 64 proteomes carry an EC number, and none carries a gene symbol. Adding the
EC column to MechVal, which v1.4 does, supplies the benchmark side only.

So the score comes from **tier 3**, the case-folded family name. That tier was
prespecified on 16 December, before any score existed. `08_score.py`'s stated reason
for declining to compute endpoint B — that a product-name match is something "nobody
prespecified" — does not survive reading §4, and that is a correction to the record
rather than a change to the method.

The terms are in `MECHVAL-FAMILY-TERMS.json`, chosen from the panel's own product-name
vocabulary before any endpoint B score existed, with their coverage and their caveats
written beside them. Two caveats carry into any reading of the result:

- **Rows 13, 14 (sulfoxide reductase).** The matched set is dominated by dimethyl and
  methionine sulfoxide reductase, neither established as the catalyst. A hit there
  would have been a name-level hit, not a mechanistic one. There was no hit.
- **Row 29 (5-ASA).** The generic "GNAT family N-acetyltransferase" term was
  deliberately excluded: it covers 1,105 proteins and admitting it would have made a
  hit near-certain for a large non-specific family the row does not name.

Both exclusions were fixed before scoring, and both would have made a hit *easier*,
not harder, had they gone the other way.

## Amendment 4 to PRESPEC.md — drug structures

**Recorded before any endpoint B score existed, and the reason is coverage, not
score.**

The model featurises a drug as a Morgan fingerprint, radius 2, 2048 bits, from the
Zimmermann 2019 deposit's own SMILES column. Only **6 of the 29 scoreable MechVal
rows** name a drug present in that deposit. With that restriction endpoint B has a
ceiling of 6/29 = 0.207, and only 4 of those 6 rows have a family that matches anything
in the panel, giving a true ceiling of **4/29 = 0.138**. The 12/29 threshold would have
been unreachable by construction rather than by model performance, and a score reported
under that restriction would have measured the deposit's drug list, not the model.

Structures for the remaining rows were therefore taken from PubChem, by name, for the
chemical entity each row names as the **substrate** — the glucuronide where the row
names a glucuronide, not the parent drug. Every CID, returned title, query string and
molecular formula is recorded in `EXTRA-SMILES-PUBCHEM.json`, and every structure was
parsed and formula-checked with RDKit.

Nothing about the model changed: the featuriser is the same Morgan fingerprint, and
feeding it a drug it was not trained on is the unseen-drug regime step 07 already
reports.

**Final provenance over the 29 scoreable rows: 6 from the deposit, 22 from PubChem, 1
with no structure anywhere** (row 21, regorafenib glucuronide). The PubChem table holds
23 structures; the extra one is for row 15, which is not scoreable and is never scored.

## Where it now lives in the pipeline

Until today `08_score.py` reported endpoint B as `"status": "NOT COMPUTED"`, which after
MechVal v1.4 and the reading of §4 above had become a false statement in the pipeline's
own source. It has been replaced: the computation is in `lib/endpoint_b.py`, called from
step 08, and the only "not computed" left is the narrow `NOT COMPUTED IN THIS RUN`, which
fires when a run is not given the benchmark or the proteomes.

The model class is **not** re-declared in the new module — it is passed in — because
steps 07 and 08 already each declare it and the suite asserts those two agree; a third
copy would be a third thing to drift. Twenty-one tests were added and the suite passes at
52. Two of them exist specifically to stop the false claim returning, and two more pin the
GNAT exclusion and the three uncoverable families in place, so that a later edit cannot
quietly make a hit easier.

Writing those tests found a real bug in my own normalisation: RefSeq organism fields
nest their brackets (`[[Ruminococcus] torques]` marks a provisional genus), and a single
regex pass left ` torques` attached to the product name, splitting one family's label in
two and giving it two different ranks. Brackets are now stripped innermost-first until
the string stops changing, and **both variants were re-scored from the corrected code**;
the numbers in this document are the corrected ones.

## What this establishes

Both co-primary endpoints of Paper 2 are now computed on the full 64-genome set, and
both are zero.

- **Endpoint A**: 0 of 32, at k = 1, 3 and 5, against a constant ranker at 0.3659.
- **Endpoint B**: 0 of 29, at k = 1, 3 and 5, against a leave-one-row-out prior at
  0.2414.

PRESPEC §7 declared in advance that if hit@1 fails for every model tested, that is the
paper's result and is reported with the prominence a positive result would have had.
That condition is met. Two independent reference sets — one a gain-of-function screen
matched at protein identifier, the other a hand-curated mechanism benchmark matched at
enzyme family — agree, while the model's depletion AUROC sits at 0.89 on held-out
strains and 0.77 on held-out drugs.

That disagreement between the metric the field reports and the attribution two external
references can check is the paper's finding, and it is now carried by both endpoints
rather than one.
