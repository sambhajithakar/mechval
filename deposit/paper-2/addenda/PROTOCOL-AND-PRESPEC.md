# The Park arm: scoring a published third-party model on our benchmark

Written 28 December 2026, **before any Park-model score exists**, for the same reason as the
other addenda. This is the single largest novelty lift available to Paper 2: it turns the paper
from "our model fails this test" into "a published model, run by us from its authors' own
released weights, fails this test too", which is a claim about the field rather than about our
architecture.

## What is actually available

`github.com/Jaehyeon-O-Ob/Bacteria-Specific_Drug_Metabolism`, cloned and inspected (85 MB).
It ships **five trained Bi-MHA checkpoints** (`multi modal bi mha {1-5}.pth`), **five XGBoost
models** (`xgb {1-5}.json`), `prediction.py`, `extract_representation.py`,
`utils/kegg_ko_to_ec (261105).tsv`, and an attention pipeline that writes
`protein_attention_ranking.csv`. The earlier project note that no weights were released
described the paper's text, not the repository.

## The cost, measured rather than guessed

`prediction.py` calls `utils/setup_dependencies.ensure_all_dependencies()`, which needs three
external pieces before a single protein is scored:

1. **ESM-C** (`esmc-600m`) — **this cost is already paid, and that is the finding that makes
   the arm affordable.** Read from their `utils/bacteria_rep_generate.py`: checkpoint
   `esmc_600m`, `MAX_SEQ_LEN = 2046`, and the per-protein vector is
   `outputs.embeddings[idx, 1 : truncate_len + 1].mean(dim=0)` — mean-pooled over residues with
   CLS and EOS excluded. That is the same checkpoint, the same truncation and the same pooling
   our stage 6 used, so **our existing 226,635-protein embedding set is constructed identically
   and is reusable as their `prot_emb`** (it is `torch.save`d as a plain dict keyed by record
   id, which is trivial to produce from ours). Verify dtype and a few vectors against a short
   re-run before relying on it, and say in the methods that the embeddings were reused rather
   than regenerated. Without this, the embedding step alone is 5 h 30 m on a Kaggle T4, or about
   **6.5 days** on this container's two cores at the measured 0.39 proteins/s.
2. **MolE** — `model.pth` from Zenodo record 10803099. Small; zenodo.org is 403 from this
   container, so it comes through his browser or from Kaggle.
3. **KofamScan + the KOfam HMM database** — `kofam_scan-1.3.0` plus `ko_list` and `profiles`
   from genome.jp (reachable, HTTP 200). The profiles are several GB and `hmmsearch` must run
   over every protein of every strain. This is the binding cost and it is why this arm has not
   run: a per-strain HMM pass over 226,635 proteins is a GPU-less, days-long job here.

**Route: the same Kaggle notebook pattern that completed stage 6**, which is already proven on
this project. Nothing about this arm needs his laptop. With the embeddings reused, the only
heavy step left is the KofamScan pass, and the arm becomes a job of hours rather than days.

**One caution that must not be lost.** `utils/bacteria_rep_generate.py` monkey-patches
`requests.Session.request` to `verify=False` and `setup_dependencies` downloads with
`wget --no-check-certificate` / `curl -fk`. **Do not run those paths as shipped.** Fetch each
dependency separately with verification on, place it where the code expects it, and let
`ensure_all_dependencies` find it already present. If the arm is reported in the paper, that
substitution is described in the methods, because it is a deviation from the published code.

## Prespecification — committed before any number exists

**Endpoints.** Exactly the two already prespecified for our own model, unchanged: endpoint A
(protein identifier, 32 rows) and endpoint B (enzyme family, 29 rows), scored by the frozen
scorer, with the same matching ladder, the same coverage rule and the same four nulls. The
12/29 threshold is **not** applied to Park's model: it was prespecified for ours and a threshold
borrowed across models would be meaningless.

**Ranking.** Their `protein_attention_ranking.csv` is the ranking, used as emitted. Where their
pipeline returns an EC via `kegg_ko_to_ec`, that is scored at tier 1; otherwise the ladder
proceeds as ours does. Ranks reset per assembly and pool by minimum, as ours do.

**Checkpoints.** All five are scored and all five reported. Reporting the best of five would be
the selection error this paper exists to object to.

**Committed outcomes, so that neither direction can be reframed afterwards:**
- If Park's model scores **zero or near zero**, that is the paper's strongest result and the
  abstract says so: the failure is not a property of our architecture.
- If it scores **above our model and above the comparators**, that is reported as prominently,
  the conclusion is rewritten to say that attribution is achievable and that our architecture
  is what failed, and the title's claim is narrowed accordingly. This is written down now,
  while the outcome is unknown, precisely because it is the outcome that would hurt.
- If it **cannot be run faithfully** — missing dependency, incompatible input, a step the
  published code does not support — the arm is reported as not run, with the reason, and no
  number from it appears anywhere. A partial run is not evidence.

**Coverage.** Reported beside every score, as ours is, with its own denominator and n.

**The shared-data confound, decided before any score exists.** Their model is trained on 19,241
drug–strain pairs from the same Zimmermann screen that supplies our depletion labels. So a zero
from their model is not independent evidence about attribution methods in general; it is
evidence about what this screen's supervision supports. The paper will say exactly that,
whichever way the number falls, in these terms: a concordant zero narrows the claim from
"attention attribution fails here" to "attribution trained on depletion labels from this screen
fails here, in two independently built architectures", and the way to separate the two
explanations is a model trained on different supervision, which neither we nor they have. If
their model instead scores above the comparators, the same confound cuts the other way and is
reported as a reason the comparison favours them: they are scored on a screen they were trained
on, as are we. Neither sentence is to be dropped once the number is known.

---

## Addendum, 29 December 2026 — corrections from reading the upstream code

Added, not edited into the text above, so that what was committed on 28 December stays legible.
Still before any Park-model score exists. Detail and evidence: `FINDINGS-2026-12-29.md`.

1. **§1's embedding-reuse claim is withdrawn.** Their vectors are `esmc_600m` (`protein_dim =
   1152` in `prediction.py`); ours are ESMC-300M at 960. They are also computed only over
   `{strain}_filtered_prots.fasta`, the KO-selected subset, and `extract_protein_sequence`
   rewrites the `.pt` on every run. Our 226,635-vector set is not reusable and does not need to
   be: over a few hundred proteins the step costs minutes. The arm's affordability survives; the
   stated reason for it does not. If the arm is reported, the methods say the embeddings were
   regenerated by their code, not reused.
2. **zenodo.org is reachable from the container** with verification on; MolE's `model.pth`
   (803,807,667 B) is fetched directly in the notebook. §2's "comes through his browser" no
   longer applies.
3. **The KOfam database belongs at `utils/kofam_db/`**, and the archive date is pinned to
   2026-01-01 to match their `KOFAM_ARCHIVE` default.
4. **That open decision is now closed — `PRESPEC.md` Amendment 7, 29 December 2026, his
   decision, before any Park-model score exists.** The `target protein:` line is **left out**:
   `ko_filtering` adds user-defined proteins to the candidate set even when the automatic KO
   filter dropped them, so that line would change the pool the ranking is made over, per row, in
   their model's favour. The candidate set is their published KO filter alone, the ranking is
   scored as emitted, and a row whose reference protein the filter drops is uncoverable and is
   reported in the coverage denominator rather than scored as a miss. `input.txt` is built, 32
   records, by `make_input.py --target-proteins none`.
5. **The candidate denominators differ between arms** — their KO-filtered set of a few hundred
   against our whole proteome of 2,037–4,645 — and every reported comparison says so.
