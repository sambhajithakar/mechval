# Four blind reviewers, merged — every P1 checked against the files

28 December 2026. Four reviewers were run independently, each given the manuscript and the
figures and no knowledge of the others: a scope reviewer, a methods and statistics reviewer, a
domain reviewer and a presentation reviewer. Verdicts: **reject**, **reject**, reject with
encouragement to resubmit, and major revision on presentation alone. Below, each P1 is marked
**VERIFIED** (checked against the code or the data files, not against the manuscript),
**UNRESOLVED**, or **FIXED** where the correction is already in the draft.

## P1 — verified against the files

**1. "Operates on exactly the same candidate set" was false. VERIFIED, FIXED.**
`lib/mechval_score.py` lines 206–251: `constant_ranker_insample` is handed the true families of
the scored rows and scores a hit when a row's own label is in the top k of that list. Its own
docstring says it "is a property of the reference set… NOT a baseline a predictor could achieve
without having seen the set." It therefore chooses among 11 enzyme families on endpoint B and 12
product names on endpoint A while the model ranks 17,461 labels. §4.2 now states this, says that
0.2414 is 7 of 29 β-glucuronidase rows, that leave-one-row-out does not remove the duplication
(six of seven remain), and that the prespecified leave-one-family-out form is identically zero
below 11 families and so cannot discriminate at all. The claim is narrowed in the abstract, §4.1,
the Conclusion and the cover letter rather than defended.

**2. The coverage rule was described backwards. VERIFIED, FIXED.**
`score_rows` (`mechval_score.py:143–172`): a row with no matched level "scores 0 and is counted
in n_missing", and `hit_at_k = sum(h)/len(h)` runs over every row. The text had claimed
uncovered rows were removed from the denominator, which would have raised the score. §2.4, §3.3
and §4.3 now say what the code does.

**3. "19 of 31 rows carry grades below A" was wrong, in our favour. VERIFIED, FIXED.**
Recomputed from `MechVal_v1.4.csv` across the four `_grade` axes: **30 of 31** rows are below A
on at least one axis and exactly **one** row is A on all four; 9 are grade A on the enzyme axis.
§4.5 now carries the corrected figure and says openly that the earlier number was wrong.

**4. Arithmetic in §2.2 and §2.3. VERIFIED, FIXED.** `STRAIN-ASSEMBLY-MAP.json`: 55 + 12 = 67
strains resolving to 64 distinct assemblies, with `GCF_000025985.1` claimed by four *B. fragilis*
strains. `PROTEOME-COUNTS.json`: median 3,523, not 3,531. `RESULTS-stage07-08-all64.md:15`: the
ESM-C limit is 2,046 residues; the 2,048 in the draft was the fingerprint `NBITS`.

**5. Park et al. were described as showing the opposite of what they report. VERIFIED, FIXED.**
Their case study places BT_4096, Cgr2 and AzoA at the 33rd–65th percentile. §1.1 now reports
that, credits their atom-level attention, and lets the novelty claim shrink accordingly.

**6. The deposited ranking files are from the superseded 813-bag run. VERIFIED, OPEN.**
Median rank percentile in `pipeline/out/ATTRIBUTION-RANKS-drughead.json` is 0.1497 against
0.3319 regenerated from the verified export, and the two files' sha256 differ. Detail and
regenerated summaries: `../deposit-rebuild/`. Must be replaced before any deposit.

**7. Figure 3 claimed "both endpoints" over the 813-bag run. VERIFIED, FIXED.** Endpoint B was
never computed on that run (PRESPEC Amendment 5). The annotation now reads "endpoint A: both
runs · endpoint B: 17,344-bag run · both variants", and the figure is re-rendered.

**8. CRCGMMeta's cross-validation figure was omitted while its headline was quoted. VERIFIED,
FIXED.** Its abstract reports 0.831 ± 0.068 under ten-fold cross-validation beside the 99% and
the 97% blind-set figure. §1.1 now gives all three.

## P1 — unresolved, and the reason

**9. §3.5's rank percentile does not reproduce from the deposited export.** The draft prints
33.7% and 51.5%; the verified export gives 33.19% and 50.61% under nine different definitions
of the statistic, none of which reproduces the printed pair. Nothing has been changed on the
strength of this. It must be re-derived on the machine that produced it. See
`../deposit-rebuild/README-DEPOSIT-REBUILD.md`.

## The scope reviewer's verdict, which is the one that decides the venue

The scope reviewer put desk rejection at 55–60% and recommended the Application Note type
instead, on the ground that the paper's reusable object is a benchmark and a metric rather than
a chemistry result, and that "general interest to the broad readership" is the clause JCIM has
already declined this author under. Nothing found since changes that estimate. The EC work
closes a referee objection; it does not move the paper closer to the journal's stated scope.

## Merged verdict

**Do not submit to JCIM in this state.** Two of four independent reviewers reject, the scope
risk is unimproved, one printed number does not reproduce, and the deposit does not match the
paper. The science is now in better order than it was this morning — the exact-EC result closes
the strongest methodological objection and the constancy control turns the one awkward non-zero
into evidence — but the three-legged test the author set (novelty, impact, scope) is still not
met on scope, and impact still rests on no third-party model having been scored.
