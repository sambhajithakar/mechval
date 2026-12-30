# Paper 2 — prespecification

**Fixed 16 December 2026, before any model was run and before any score existed.**
Nothing in this file may be changed after the first score is computed. Any change
made later must be recorded as an amendment below, with its date and reason, and the
original text left in place. A prespecification that is edited silently is worth
less than none.

Benchmark version: **MechVal v1.2**, version DOI 10.5281/zenodo.25075019, 31 rows,
29 scoreable. Frozen.

Scorer: `submission/eodd/code/mechval_score.py`, unmodified, with its own test suite
(`test_mechval_score.py`) passing before use.

---

## 1. Primary endpoint

**Hit@1 over the 29 scoreable rows of MechVal v1.2.**

A positive result is declared only if both hold:

1. hit@1 ≥ **12/29 (0.414)** — the exact one-sided critical value at α = 0.05 against
   the in-sample frequency-prior null, as computed in Paper 1 §7.3; and
2. hit@1 exceeds the **leave-one-row-out** frequency prior computed on the same rows.

One endpoint, one k, one stratum. Chosen because it is the only configuration this
reference set has power for: over the nine grade-A rows significance at k = 1 needs 8
of 9, and at k ≥ 3 significance is unreachable at any score whatever.

## 2. Secondary measures — descriptive, no significance claimed

hit@3, hit@5; precision@k and recall@k as defined in Paper 1 §7.2; the grade-A
stratum; the therapeutic-and-in-scope stratum; per-family macro average;
leave-one-family-out; the evidence-unit cluster bootstrap. None of these may be
reported as a test result, and none may be promoted to primary after the fact.

## 3. Nulls — all four, every time

Per-row uniform (1 − C(n−m,k)/C(n,k), averaged **after** per-row computation, never
evaluated at a mean n); in-sample constant ranker; leave-one-row-out constant ranker;
permutation. Where the pooled candidate set of §5 enlarges n~i~, the uniform null is
recomputed from the pooled set — reusing a single-strain null would favour the model.

## 4. Matching and ranking rules

EC number where both sides give one, else gene symbol, else enzyme-family name,
case-folded. Every match decision written to the output file. Rankings collapsed to
**distinct enzyme families** before scoring, each family keeping its best position.
Ties resolved by expectation over uniform orderings within the tied block. k bounded
by candidate-list length; a k larger than the list is not reported as a separate
column.

## 5. Organism-resolution and pooling rule

Counted from the benchmark file and recorded in `ORGANISM-RESOLUTION.txt`: of the 29
scoreable rows, **5 name a species, 3 name a genus or list of genera, and 21 name no
organism**.

Two coverage regimes are reported side by side, and neither may be reported alone:

- **Strain-matched**: only rows naming an organism present in the model's strain panel.
  Expected n ≤ 8.
- **Pooled**: for every row, the model is run for that drug against all strains in the
  panel; each run is collapsed to enzyme families; a family's position is its best rank
  across strains. n = 29.

## 6. Coverage is reported separately from score

Every score is published with the number of rows it was computed on, in the same
sentence. A score without its denominator is not a result.

## 7. Declared in advance as negative-publishable

If hit@1 fails the primary endpoint for every model tested, that is the paper's
result and it is reported as such, with the same prominence a positive result would
have had. No additional k, stratum, pooling rule or model is added after seeing a
score in order to find one that passes.

---

## Amendments

### Amendment 1 — 17 December 2026: a second reference set

**Made after a score existed, and that has to be said first.** On 16 December the
Park et al. case series was computed (hit@1 = 1/2 at EC subclass, 0/1 at
sub-subclass, n = 2). This amendment is written the next day. Changing a
prespecification after seeing a number is exactly how endpoints get shopped, so the
grounds are set out in full and the original §1 above is left untouched.

**What changed in the world, not in the result.** The Zimmermann 2019 figshare deposit
was obtained on 17 December. Besides the depletion matrix it contains
`TableS13_gene_drug_matrix.csv`: **89 positive gene–drug attributions over 30 gene
products and 20 drugs**, each carrying a RefSeq locus tag, PATRIC ID, product name and
protein ID, from a gain-of-function screen. That set was not selected for giving a
better score — **no score has been computed on it, by us or by anyone** — and it was
not known to exist when §1 was written.

**The amendment.** A second, co-primary endpoint is added:

> **Hit@1 over the 89 positive gene–drug pairs of Zimmermann et al.'s Table S13**,
> matched at **protein identifier**, with the same four nulls, the same deduplication
> and tie rules, and coverage reported beside the score.

Both primary endpoints are reported, always together, and neither may be dropped for
the other after the fact. If they disagree, the disagreement is a result and is
reported as one.

**Why protein-level matching, and what it buys.** The digoxin row of the Park case
series was unscoreable at EC sub-subclass because Cgr2's cofactor class excludes the
model's EC 1.3.1 while no sub-subclass replaces it. Table S13 gives protein IDs, so
the granularity question does not arise at all on this endpoint, and it is therefore
the stricter of the two.

**Two limits that are printed wherever this endpoint is.** All 89 pairs come from a
**single primary source**, so in a cluster bootstrap over evidence units this entire
endpoint is one unit, and any interval must say so. And a gain-of-function screen
establishes that a gene is **sufficient when expressed**, not that it is the native
catalyst in its own organism — a weaker claim than MechVal grade A, and a different
one. These are not reasons to prefer this endpoint over MechVal; they are reasons to
report both.

### Handled elsewhere — the Paper 1 correction

The §7.3 census correction prepared in `PAPER-1-CORRECTION.md` is reported as approved
by Sambhaji and taken up by the Paper 1 thread. Nothing in `submission/eodd/` was
changed from here.

---

## Amendment 2 — 18 December 2026, post hoc diagnostics

Added **after** endpoint A returned hit@k = 0 at k = 1, 3 and 5. Two descriptive
diagnostics now run in `steps/08_score.py`, both labelled `POST HOC` in their own output:

1. the median over rows of the best true protein's rank as a fraction of its candidate
   set, against a within-row uniform null;
2. the number of distinct top-ranked proteins across the drugs sharing an assembly.

Neither is an endpoint and neither replaces hit@k. They exist because a zero at k ≤ 5
leaves two questions open — whether the ranking carries any signal further down, and
whether the attention is degenerate — and answering them is diagnosis, not scoring. The
first returned p = 0.004 on the `drughead` variant and that figure is recorded as **not
usable**, because diagnostic 2 showed only three independent rankings, so its effective n
is 3 and not 32. Both numbers are kept. Reporting only the unflattering one would be as
selective as reporting only the flattering one.

## Amendment 3 — 18 December 2026, a second architecture

Diagnostic 2 showed the first model's attention ordering was identical for every drug in
an assembly (Spearman 1.0000). A model whose attention does not depend on the drug cannot
test the hypothesis at all, so this is a **validity failure, not an outcome**. The direct
path from the drug vector to the bag classifier was removed, leaving the attention as the
only route from drug to prediction (`P2_DRUG_IN_HEAD=0`, variant `attnonly`).

Both variants are trained, scored and reported. The first is not withdrawn and its
numbers are not replaced. Changing a model after seeing a score is endpoint-shopping when
the change is made to improve the score; this one was made because the model failed a
precondition of the test, and it did not improve the score — hit@k stayed at 0.

## Amendment 4 — 28 December 2026, drug structures beyond the deposit

**Made before any endpoint B score existed.** Endpoint B had never been computed when
this was written; the reason for the change is coverage, and the coverage figures below
were all that was known at the time.

**What was found.** The model featurises a drug as a Morgan fingerprint (radius 2, 2048
bits) built from the SMILES column of the Zimmermann 2019 deposit, which is the drug
list the model was trained on. Only **6 of the 29 scoreable MechVal rows** name a drug
that appears in that deposit. Of those 6, only 4 name an enzyme family that matches any
protein in the 64-genome panel. Endpoint B computed under that restriction therefore has
a ceiling of **4/29 = 0.138**, and §1's threshold of 12/29 is unreachable **by
construction** rather than by anything about the model. A number reported under that
restriction would measure the deposit's drug list, not the attribution.

**The amendment.** Where a scoreable row's drug is absent from the deposit, its
structure is taken from PubChem by name, for the chemical entity the row names as the
**substrate** — the glucuronide where the row names a glucuronide, not the parent drug.
Every CID, returned title, query string and molecular formula is recorded in
`EXTRA-SMILES-PUBCHEM.json`, and every structure is parsed and formula-checked with
RDKit before use. Provenance is recorded per row in the endpoint's own output.

**What this does not change.** The featuriser, the model, the weights and the training
set are untouched. Presenting the model with a drug it was not trained on is the
unseen-drug regime step 07 already reports. Final provenance over the 29 scoreable rows:
**6 structures from the deposit, 22 from PubChem, 1 unavailable** (row 21, regorafenib
glucuronide, which resolves in neither and is reported as uncovered rather than as a
miss). The PubChem table holds 23 structures; the extra one is for row 15, which is not
scoreable and is never scored.

## Amendment 5 — 28 December 2026, endpoint B is computed, and at which tier

Endpoint B was prespecified in §1 on 16 December and remained **uncomputed for twelve
days**. `steps/08_score.py` emitted `"status": "NOT COMPUTED"` for it in every run on
two stated grounds: that enzyme-family labels required KofamScan against a host the
pipeline cannot reach, and that MechVal v1.2 carried no `ec_number` column. This
amendment records what happened to each.

**The second ground is removed.** MechVal **v1.4** adds `ec_number`, `ec_basis` and
`ec_note` to v1.2 and changes nothing else; the build asserts every pre-existing value
is identical and fails otherwise, and the archived v1.0–v1.3 CSVs are untouched. 16 of
the 31 rows carry an EC; the rest are empty with a recorded reason. The benchmark named
in this file's header is therefore read as **v1.2 plus a column**, not as a different
set of rows: the 31/29 counts, the grades and the 12/29 threshold all still mean what
§1 says they mean, and the test suite asserts those counts.

**The first ground is NOT removed, and the EC column does not remove it either.** Zero
of the 226,635 RefSeq protein headers across the 64-genome panel carry an EC number, and
none carries a gene symbol. Tiers 1 and 2 of the §4 ladder cannot fire on this corpus at
all. The EC is present on the benchmark side and absent on the model's side.

**So the score comes from §4's third tier**, "else enzyme-family name, case-folded",
which was fixed on 16 December before any score existed. Step 08's claim that this would
depend on "a text match nobody prespecified" **did not survive reading §4**, and is
withdrawn as a misreading of this file rather than as a change to it. The computation
now lives in `lib/endpoint_b.py`, called from step 08; scoring is still delegated to
`lib/mechval_score.py` unmodified, whose sha256 remains the one pinned in `config.sh`.

**What the family-name tier required, and the two calls made against the model.** The
terms identifying each family were chosen from the panel's own product-name vocabulary
and recorded in `MECHVAL-FAMILY-TERMS.json`, **before any endpoint B score existed**,
with each family's match count and caveats beside it. Two decisions there make a hit
harder, and both are deliberate:

- The generic `GNAT family N-acetyltransferase` term is **excluded** for the 5-ASA row.
  It covers 1,105 proteins in the panel, and admitting it would have made a hit
  near-certain for a large non-specific family the row does not name.
- The `sulfoxide reductase` match set is **dominated by dimethyl and methionine
  sulfoxide reductase**, neither established as the catalyst, so a hit on those rows
  would have been a name-level hit and not a mechanistic one. It is recorded as such.

Three families — cardiac glycoside reductase (Cgr), dopamine dehydroxylase (Dadh) and
triazine hydrolase — match no protein in any of the 64 proteomes. Those rows are
reported as **uncovered under §6**, not scored as misses.

**No threshold moved.** §1's 12/29 and the leave-one-row-out condition are unchanged.

**When each part of this was decided, stated exactly, because the reader's first
suspicion of a zero is that the matching was arranged to produce it.** The matching tier
was fixed in §4 on 16 December. The family terms, the GNAT exclusion and the
sulfoxide-reductase caveat were fixed in `MECHVAL-FAMILY-TERMS.json` before the endpoint
was first run, and all three make a hit harder rather than easier. MechVal v1.4 and
Amendment 4 were also written before any number existed. **This amendment's own text was
written after the score was known**, on the same day, and says so: it records decisions
that predate the number, but it is not itself a pre-registration, and the file's own rule
at the top is that nothing may be changed silently after the first score.

## Amendment 6 — 28 December 2026, the build reads MechVal v1.4 by default

**Configuration only. No endpoint, threshold, null or score changes, and none was
recomputed for this.**

`config.sh` pointed `MECHVAL_CSV` at Paper 1's published `MechVal_v1.2.csv`. The endpoint B
work of 28 December added three columns (`ec_number`, `ec_basis`, `ec_note`) as MechVal
v1.4, and the two tests that check those columns therefore failed on the default
configuration while passing whenever v1.4 was supplied by hand. That was the configuration
lagging the code, not a disagreement about data.

`MECHVAL_CSV` now names `mechval-v1.4/MechVal_v1.4.csv`. **Verified before the switch, by
reading both files:** 31 rows in each, the only column difference is the three added
columns, and **zero differences in any pre-existing value**. (The v1.4 release note makes
the same claim; this check was made independently of it, because the test suite asserts
only row counts and column presence, not per-value identity.)

v1.2 remains reachable as `MECHVAL_CSV_V1_2`, and stays the version every archived Paper 1
number refers to. `MECHVAL_VERSION` becomes `v1.4`; `MECHVAL_DOI` names the **v1.3** version
DOI, because v1.4 is not deposited — neither variable is read by any step, both are
recorded for provenance only.

**What this does not change.** The 12/29 threshold is prespecified and untouched. The nulls
in `NULLS.json` were computed on v1.2 and are keyed `mechval_v1_2`; since the data are
identical, re-running step 05 against v1.4 cannot move them, and they were not re-run.
`lib/mechval_score.py` is untouched and its sha256 still matches `SCORER_SHA256`.

---

## Amendment 7 — 29 December 2026, the Park arm's candidate set is theirs alone

Decided by Sambhaji on 29 December 2026, **before any Park-model score exists**, after reading
the upstream code. It settles the one thing `park-arm/PROTOCOL-AND-PRESPEC.md` left open.

**The decision.** The Park arm's `input.txt` carries **no `target protein:` line**. Each record
is the three required lines only: drug, drug SMILES, bacterial strain name.

**Why it is a prespecification and not a formatting detail.** `prediction.py` calls
`ko_filtering(bacteria_list, include_dict)`, and `utils/bacteria_rep_generate.py:ko_filtering`
builds each strain's candidate set as the union of (1) proteins carrying a KO listed in
`valid metabolism kos (260513).txt` and (2) the user-supplied proteins, which it adds "even if
they were dropped by the automatic filter". A `target protein:` line therefore changes the pool
the attention ranking is produced over, and it would do so **only on the rows where their filter
had excluded the right answer** — raising hit@k by altering the denominator, per row, in their
model's favour. That is the protocol defect this paper exists to object to, so it is not done to
the comparator either.

**What follows.**
- The candidate set is their published KO filter alone, and
  `protein_attention_ranking.csv` is scored as emitted, as the Park protocol already required.
- A row whose reference protein the KO filter drops is **uncoverable**: it is reported in the
  coverage denominator and is **not scored as a miss**, exactly as our own uncoverable rows are.
- Coverage is reported beside every Park-arm score with its own n.
- `park-arm/make_input.py` has no default for `--target-proteins`; this amendment fixes it at
  `none` for the reported run. The `gold` mode remains implemented, and any use of it would be a
  separate, clearly labelled sensitivity analysis, never the headline number.

**A denominator caveat that is reported with every comparison.** Their candidate pool is the
KO-filtered set (a few hundred proteins per strain); ours is the whole proteome (2,037–4,645).
The two hit@k figures are not on the same denominator, and neither arm's number is quoted beside
the other's without that sentence.

**Unchanged by this amendment:** the endpoints, the matching ladder, the four nulls, the
all-five-checkpoints rule, the frozen scorer, and the committed outcomes in
`park-arm/PROTOCOL-AND-PRESPEC.md`. The 12/29 threshold is ours and is still not applied to
Park's model.
