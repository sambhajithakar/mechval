# Tier 1 of the matching ladder, computed for the first time — both variants, 28 December 2026

Prespecified in `PRESPEC-ADDENDUM-EC.md`, written before any tier-1 number existed. Companion:
`PRESPEC-ADDENDUM-COMPARATOR.md`. **This supersedes the first write-up of this file**, which
reported ranks out of 10,712 annotated proteins; the levels are sets of distinct EC numbers, so
a rank must be reported out of the number of distinct ECs. The protein denominator flattered the
rank, which is the error this paper exists to criticize. The superseded file is kept beside this
one as `RESULTS-TIER1.md.superseded-denominator`.

## What tier 1 can and cannot do

It is a **robustness analysis and nothing more.** It cannot meet or fail the prespecified
endpoint B threshold: at exact EC only 11 rows are scoreable, so even 11 hits give 11/29 = 0.379
against a threshold of 12/29 = 0.414. **Do not compare any number below with 12/29.** What it
answers is the single objection the addendum was written for: that endpoint B's zero is an
artifact of matching on case-folded enzyme-family names.

Every tier is on a different denominator and a different row count. Quote n beside every score:
family-name (tier 3, the published primary) **29 rows**, exact EC **11 rows**, sub-subclass
**15 rows**.

## Coverage

15 of 64 assemblies have indexed UniProtKB entries; **13,902 EC-annotated proteins** across
those 15, of which **10,712** fall in assemblies reachable in the `drughead` ranking export.
Those resolve to **1,597 distinct EC numbers** and **225 distinct EC sub-subclasses** — the two
candidate sets below. 16 of 29 rows carry an EC on the benchmark side; 11 are scoreable at exact
EC and 15 at sub-subclass.

## Result

| Level | n rows | hit@1 | hit@3 | hit@5 | candidate set | rank of the true label |
|---|---|---|---|---|---|---|
| **Exact EC number** | 11 | **0.000** | **0.000** | **0.000** | 1,597 distinct ECs | 19, 19, 19, 327, 328, 328, 337, 346, 360, 367, 504 |
| EC sub-subclass | 15 | **0.533** | 0.600 | 0.600 | 225 distinct classes | 1 ×8, 3, 17, 22, 44, 45, 46, 47 |

**Read the exact-EC row without ambiguity: the true enzyme's EC number was never ranked better
than 19th.** Three rows reach 19th place and the rest sit between 327th and 504th of 1,597. It is
a flat miss at every reported k, not a near miss out of several thousand.

**So the zero is not an artifact of name matching.** The objection the addendum was written to
meet is closed: given 10,712 EC-annotated proteins and truth taken from the benchmark's own EC
column, the model still places the right enzyme nowhere near the top.

## The 0.533 is reported first and explained second — and the explanation is decisive

Eight of the fifteen rows score a rank-1 hit, and **all eight are glycosidase rows**: EC 3.2.1.31
(β-glucuronidase) and 3.2.1.21 (β-glucosidase) share sub-subclass 3.2.1, which holds 486 of the
annotated proteins. Counted by distinct class rather than by row it is **1 of 4** — 3.2.1 hits
while 1.7.1 (azoreductase, ranks 44–47), 4.1.1 (17) and 2.4.2 (22) miss.

**Two controls settle what it means, and both say the hit carries no drug-conditioned
information.**

1. **Constancy across drugs.** The pooled rank of class 3.2.1 was computed for every one of the
   28 drug fingerprints: it is **rank 1 for 27 of them and rank 3 for the 28th**, including the
   azo dyes, levodopa, metronidazole and melamine, whose chemistry has nothing to do with a
   glycoside. The ordering puts a glycosidase first whatever drug is presented. The eight hits
   therefore come from a constant, not from attribution: they occur in exactly the rows whose
   true class happens to be 3.2.1. This is consistent with the independently measured degeneracy
   of this variant — mean pairwise rank correlation 0.9987 across the 28 fingerprints.
2. **A comparator in the model's own space** (`PRESPEC-ADDENDUM-COMPARATOR.md`): rank the
   candidate classes by how many annotated proteins carry them, descending, with no sight of the
   reference set. At exact EC it scores **0.000**, the same as the model, placing the true ECs at
   ranks 65 to 1,364. At sub-subclass it scores **0.000 at k = 1** — 3.2.1 is the panel's 5th most
   abundant class, not its first — and **0.600 at k = 5**, which is where the model also saturates.
   So abundance alone does not produce the rank-1 hits, but it reaches the model's ceiling by k = 5.

The honest summary: at exact EC the model and a do-nothing baseline both score zero, so the
zero is not a property of name matching and not a defeat by a trivial rule either. At
sub-subclass the model does place glycosidases first where abundance alone does not — but it
places them first for every drug, so the number measures a fixed preference in the ordering, not
an attribution.

## `attnonly` replicates it — scored the same way, same candidate sets

| Level | n | hit@1 | hit@3 | hit@5 | rank of the true label |
|---|---|---|---|---|---|
| **Exact EC number** | 11 | **0.000** | **0.000** | **0.000** | 9, 18, 26, 30, 85, 228, 328, 338, 399, 508, 525 of 1,597 |
| EC sub-subclass | 15 | 0.467 | 0.467 | 0.533 | 1 ×7, 5, 7, 9, 13, 14, 18, 45, 48 of 225 |

Class 3.2.1 is at pooled **rank 1 for 23 of the 28 drugs** (the rest at 3, 10, 13, 18 and 49), so
the constancy holds in the less degenerate variant too, if slightly less absolutely — as the
variant's 0.4622 mean rank correlation across fingerprints would predict.

**Both variants agree on both statements**: zero at exact EC, best rank never better than 9th of
1,597; and a non-zero at sub-subclass that is produced by a drug-independent preference for
glycosidases. The finding does not rest on the degenerate variant.

Scoring code: `score_tier1_both.py` (reads the exports in the Library; ranks reset per assembly,
pooled by minimum, unannotated proteins skipped rather than ranked last, a row with no relevant
label unscoreable rather than a miss).

## Regenerated to JSON, 29 December 2026 — and two definitions pinned while doing it

The numbers above were recomputed from the same exports and **every one reproduces**, in both
variants. They are now deposited as `TIER1-drughead.json` and `TIER1-attnonly.json`, written by
`score_tier1_v2.py`; the 28 December `TIER1-drughead.json` is kept beside them as
`.superseded-protein-denominator`, since its ranks were out of 10,712 proteins rather than out
of the distinct EC levels ranked, and there had never been an `attnonly` file at all.

Two definitions had to be settled to reproduce the published figures, and both are now in the
code rather than in anyone's head:

1. **The candidate set is the set of labels actually ranked — 1,597 distinct EC numbers.** Over
   all annotated proteins there are 1,599; two ECs (1.5.1.39 and 2.6.1.30) are carried only by
   proteins that never appear in a ranking export, so they are not candidates. Reporting 1,599
   would enlarge the denominator in the model's favour.
2. **The abundance comparator counts proteins, not EC occurrences**, over every annotated
   protein, ties broken alphabetically — the wording of `PRESPEC-ADDENDUM-COMPARATOR.md`. A
   protein carrying two ECs of one sub-subclass counts once for that class. Counting
   occurrences instead moves 3.2.1 from the panel's 5th most abundant class to its 6th and
   would have turned the comparator's 0.600 at k = 5 into 0.000 — in the paper's favour, which
   is why it is worth saying which rule was used.
