# Addendum of 28 December 2026: a comparator that runs in the model's own space

Written **before the comparator was computed**, and dated for that reason. Like the EC
addendum this is an addition, not a revision: no prespecified endpoint, no threshold and no
frozen scorer is changed, and `lib/mechval_score.py` is not touched. The existing
constant-ranker figures stay in the paper exactly as they are.

## Why

PRESPEC §4's constant ranker, as implemented in the frozen scorer, is handed the **true enzyme
labels of the rows being scored** and emits the most frequent of them. Its own docstring says
so: "it is a property of the reference set". It therefore chooses from 11 enzyme families on
endpoint B and 12 product names on endpoint A, while the model ranks 17,461 pooled family
labels or up to 4,645 proteins. The manuscript described these as operating on the same
candidate set. That was wrong, it has been corrected in the text, and the correction leaves a
gap: there is no reported baseline that is both drug-independent and confined to the
information the model actually has.

## The comparator

**Panel-frequency ranker.** A single drug-independent ranking of the model's own candidate
set: every candidate label ordered by the number of proteins in the 64-assembly panel that
carry it, descending, ties broken alphabetically so that no tie falls the comparator's way by
accident. It is given no part of the reference set — not its families, not its row counts.
It is scored on the same rows, with the same pooling rule (ranks reset per assembly, a row's
pooled rank is the minimum across assemblies), the same coverage treatment (an uncovered row
scores zero and stays in the denominator) and the same k values.

This is the comparator a reader means by "a ranker that does no work": it uses the proteome
panel, which the model also has, and nothing else.

## Committed before the number exists

1. Both comparators are reported, side by side, whatever they show. The reference-prior ranker
   is not removed, because it answers a different question (how much of the reference set its
   own marginal frequencies account for) and because removing a number after seeing another
   one is the behaviour this paper exists to object to.
2. If the panel-frequency ranker scores **zero**, then the honest statement is that on these
   rows no drug-independent rule in the model's own space reaches the true family either, and
   the manuscript's claim narrows from "the model is beaten by a trivial baseline" to "the
   model does not beat chance in a space where a trivial baseline also fails". That narrowing
   is written into the abstract, §3, §4.2, §4.4 and the Conclusion.
3. If it scores **above zero**, the comparison stands as the manuscript describes it, this time
   on a baseline that is genuinely in the same space, and that number becomes the binding one.
4. Either way the per-family macro average and the leave-one-family-out figure, both
   prespecified in PRESPEC §2 as secondary measures and neither previously reported, are
   computed and reported with it.
