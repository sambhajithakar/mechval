# Per-study census — explanation practice in microbiome drug-metabolism models

This is the record behind Table 2 of the associated article and behind the claim that no
published study reports whether a learned model's attribution points at the enzyme that
performs the reaction.

It is a census of a small field, not a systematic review, and it is reported as such. The
eligibility rules were fixed before the studies were assessed.

## Eligibility

**Included** if the study either (a) trained a model on a drug–microbiota or drug–toxicity
endpoint and gave some account of why the model predicted what it did, or (b) supplied a data
resource on which such a model could be trained.

**Excluded** if the study trained no model, or if its feature set contained no microbial
variable. Two frequently cited toxicity models were excluded on that second ground, assessed
**at the level of their published feature lists** rather than their abstracts, because an
abstract does not settle what a model's inputs were.

English-language only. No lower date limit. Last search **19 December 2026**, across PubMed,
Europe PMC, the OpenAlex metadata index and publisher pages, with bioRxiv searched for
preprints. The searches run on that date, and the five records they added, are in Appendix D;
the earlier closing date was 10 December 2026. Reference
lists and citing articles of retained papers were followed in both directions until no further
eligible studies were found.

## What was recorded for each study

Model class; the microbial input, if any; the explanation method, if any; and — the column the
census exists for — **whether the explanation was validated against an independently
established mechanism**.

## The result

Of the studies retained, the final column is almost entirely negative. Methods in use are
permutation and impurity feature importance, SHAP, and attention weights. Where any follow-up
occurs at all, it is homology annotation and docking of a single top hit.

**Two studies report an attribution at a resolution that can be compared with an independently
established mechanism at all.** The first did so for one enzyme, examined post hoc, with no
metric, no negative control and no shuffled-label comparison; it is discussed in the article as
the one serious attempt, not as a failure. The second reports, descriptively, where three
experimentally established enzymes fall in its own per-pair protein ranking. Neither reports the
comparison as a metric against a null, which is the quantity the article defines.

Three knowledge-based systems in the table are scored on whether they **predict** the right
enzyme. That is a predictive-accuracy measurement on a task the system was built to perform,
and the distinction is the one the census turns on: **predicting an enzyme correctly is not the
same as a learned model's attribution pointing at the right enzyme**, and the second quantity
is unreported in this field.

## Limits of this census

- **Small denominator.** The field is small; the census is correspondingly small, and a claim
  of exhaustiveness would be unsafe. The claim made is that no retained study reports the
  quantity named above, not that no such study exists anywhere.
- **Abstract-level assessment is marked as such.** Where a full text could not be reached,
  the record says so and the study is not presented as audited. Publisher pages were not
  reachable from the analysis environment for several entries.
- **Preprints are identified as preprints** wherever they appear, in the census and in the
  article.
- **One grader.** As with the reference set, the assessments here were made by one person.

## Why it is in the article's body

Both review sets asked for the census to be surfaced rather than asserted, and they were
right: the article makes a universal negative claim, and a reader is entitled to check it
against the studies rather than take it. Table 2 of the article is the model census; Appendix B is the full screening record behind it and additionally carries records screened out as reviews or as carrying no learned model, which Table 2 does not list.

---

# Appendix A. Search strings

Two kinds of record are given below, and the difference between them is stated rather than
blurred. **A.1** holds the topic-search specification: the vocabulary blocks and the composed
strings as used to assemble the census. A per-tool query transcript was not retained from the
earlier sessions of this work, so these are published as the strings to repeat, not as a log of
keystrokes. **A.2** holds queries whose exact text *was* recorded, because they were run to
settle a specific grade or citation and the text is in the working record.

## A.1 Topic-search specification

Blocks, combined with `AND` across blocks and `OR` within a block.

- **B1 gut microbiota:** `"gut microbiota"[tiab] OR "gut microbiome"[tiab] OR "intestinal
  microbiota"[tiab] OR "gut bacteria"[tiab] OR pharmacomicrobiomics[tiab]`
- **B2 drug metabolism by microbes:** `biotransformation[tiab] OR "drug metabolism"[tiab] OR
  "xenobiotic metabolism"[tiab] OR "drug depletion"[tiab] OR glucuronidase[tiab] OR
  azoreductase[tiab] OR nitroreductase[tiab]`
- **B3 machine learning:** `"machine learning"[tiab] OR "deep learning"[tiab] OR "neural
  network"[tiab] OR "random forest"[tiab] OR "gradient boosting"[tiab] OR "graph neural"[tiab]`
- **B4 explanation:** `explainable[tiab] OR interpretab*[tiab] OR SHAP[tiab] OR "feature
  importance"[tiab] OR attention[tiab] OR attribution[tiab] OR "post hoc"[tiab]`
- **B5 host toxicity:** `toxicity[tiab] OR hepatotoxicity[tiab] OR "adverse drug"[tiab] OR
  enteropathy[tiab] OR "drug-induced liver injury"[tiab]`

Composed searches:

1. `(B1) AND (B2) AND (B3)` — the core model literature.
2. `(B1) AND (B2) AND (B3) AND (B4)` — the explanation subset; this is the search behind the
   claim that the validated-attribution column of Table 2 is almost entirely empty.
3. `(B1) AND (B2) AND (B5) AND (B3)` — the host-outcome search, which is what established that
   no public resource carries a microbial transformation and a host outcome on one row.
4. `(B3) AND (B4) AND (B5)` without B1 — the host-toxicity model literature, run so that those
   models could be screened on their feature lists rather than assumed to exclude microbes.
5. bioRxiv and medRxiv were searched by subject category and date for the same vocabulary;
   preprints are labelled as preprints everywhere they appear.

No lower date limit. English only. These five strings were last run on 10 December 2026; the 19 December 2026 amendment and its strings are in Appendix D. Reference lists and citing
articles of every retained record were followed in both directions until no further eligible
study appeared.

## A.2 Queries whose exact text is recorded

| Query, as run | Tool | Why | Result |
|---|---|---|---|
| `LoGuidice A[Author] AND beta-glucuronidase AND diclofenac` | PubMed | Locate the study that actually contains the diclofenac-glucuronide evidence attributed to a later paper | PMID 22328575; row 17's citation corrected |
| DOI lookup `10.1093/bib/bbag578` | PubMed, then PMC | Verify a record reported to contradict the claim that exactly one study publishes scoreable attributions | PMID 42894386 / PMC13677792; the claim was wrong and three statements were corrected |
| DOI lookup `10.7554/eLife.33953` | PubMed ID converter | Reach the Cgr2 full text to decide whether digitoxin was assayed | PMID 29761785 / PMC5953540; row 2 upgraded |
| DOI lookup `10.1126/science.aau6323` | PubMed ID converter | Decide whether Dadh was assayed as purified enzyme | PMID 31196984 / PMC7745125; row 28 enzyme grade downgraded |
| DOI lookup `10.1038/s41591-023-02217-7` | PubMed ID converter | Decide which acetyltransferase representatives were characterised | PMID 36823301 / PMC10928503; row 29 upgraded |
| DOI lookup `10.3109/00498254.2013.811314` | PubMed ID converter | Separate the indomethacin and ketoprofen evidence from the diclofenac evidence | PMID 23829165 / PMC3972617; row 19 host-outcome grade downgraded |
| DOI lookup `10.1080/19490976.2022.2107289` | PubMed ID converter | Check the direction of the regorafenib row | PMID 35953888 / PMC9377255 |
| DOI lookup `10.1126/scitranslmed.3005114` | PubMed ID converter | Reach the melamine full text | **No PMC record; full text not reachable. Row 26 left at grade B, `source_access = abstract only`** |
| DOI batches under `"Retracted Publication"[Publication Type]` and `"Expression of Concern"[Publication Type]` | PubMed | Retraction screen of every DOI in the reference list | Zero hits in both. A PubMed notice check, not a Retraction Watch query |

---

# Appendix B. Study-level screening decisions

Status codes match the **Status** column of Table 2 of the article.

- **E — eligible.** A learned model trained on a drug–microbiota or drug–toxicity endpoint that
  also gives some account of why it predicted what it did.
- **C — contextual.** Eligible on subject but assessed only at the level of published feature
  or output lists, or a knowledge-based comparator retained because the comparison it supports
  is the one the census turns on.
- **X — excluded, ground stated.** Retained *in the table* rather than dropped, because
  excluding a frequently cited model is a decision a reader is entitled to check.

| Record | Status | Decision and ground | Source access |
|---|---|---|---|
| McCoubrey et al. 2021 | E | Descriptor ensemble with impurity importance offered as interpretation | Full text |
| Elbadawi & Abdul Kafoor 2026 | E | One of two records whose attributions are published at a resolution the metric can score; model-level rather than per-drug | Full text |
| Park et al. 2026 | E | **Added 17 December 2026**, after the census closed. Cross-attention model whose attributions are per drug-strain pair and protein-level, and which reports where three experimentally established enzymes rank in its own output (33rd-65th percentile). The second record the metric can be applied to, and the only one resolved per drug. Also the only record reporting unseen-drug, unseen-bacteria and unseen-interaction splits separately | Full text, PMC13677792 |
| Wang B. et al. 2024 | E | Association prediction with attention weights; no chemical outcome | Full text |
| Xuan et al. 2024 | E | Hypergraph inference over known pairs | Full text |
| Wang S. et al. 2025 | E | Graph convolution; no explanation reported | Abstract and stated inputs |
| Maryam et al. 2024 | E | Graph networks over SMILES trained on depletion; no microbial input | Full text |
| Elmassry et al. 2021 | E | Enzyme-variant analysis, not an attribution method; retained because it is the only record reasoning about population distribution of one family | Full text |
| GutBug (Malwe et al. 2023) | C | Predicted enzyme is the **output**, so it is scored as prediction, not attribution | Full text |
| MicrobeRX (Ruiz-Moreno et al. 2025) | C | Rule-based comparator; same ground | Full text |
| Chum et al. 2025 | C | Rules plus a graph network; reports enzyme recall against curated sets, which is predictive accuracy | Abstract and stated evaluation |
| Cumbo et al. 2026 (preprint) | C | Mechanistic dynamic-FBA model, not a learned model trained on depletion; retained because it is a dated counter-instance to the strong form of the endpoint argument and narrows it | Preprint full text |
| Xiao et al. 2025 | X | **No microbial variable.** Inputs are LINCS L1000 expression over 978 landmark genes, a STRING graph and GO-derived gene frequencies, read from the published feature list | Full text |
| Bergen et al. 2025 | X | **No microbial variable.** Inputs are hepatocyte transcriptomics, plasma C~max~ and viability readouts, read from the published feature list | Full text |
| Kolodnitsky et al. 2026 | X (context) | A review, so no model; cited as the systematic survey of the same landscape and as the redundancy risk it represents | Full text |
| Mao et al. 2025 | X (context) | A review with no model, no attribution and no benchmark; cited as a supporting mechanism source | Abstract and scope |
| GUTchetp (Nabhan Homsi & von Bergen 2026) | C | **Added 19 December 2026.** Predicted enzyme class and species are the **output**, scored against a published benchmark of 95 metabolism events, so it is predictive accuracy on an enzyme-labelling task and not attribution. The most important addition in this amendment: it is the closest published object to the reference set, and the article now states the difference explicitly rather than claiming priority | Abstract and stated evaluation; PMC13577295 not read in full |
| BiotaPredictor (Naranjani et al. 2026) | E | **Added 19 December 2026.** Classical ML on molecular descriptors with no microbial input and no explanation reported. Retained because its label is defined as depletion by metabolism **or** bioaccumulation, which is a dated, decision-facing instance of the endpoint problem the article sets out | Abstract and stated inputs; PMC13679337 not read in full |
| CRCGMMeta (Palanisamy & Vidyalakshmi 2026) | C | **Added 19 December 2026.** Predicted enzyme and species are the output; same ground as GutBug and MicrobeRX. Noted separately because the reported 99% headline accuracy sits well above its own 0.831 ± 0.068 cross-validated accuracy | Abstract; no PMC record |
| Zhang K. et al. 2026 (crxnfp) | C (out of domain) | **Added 19 December 2026.** Environmental rather than gut biotransformation, so out of the census population; retained because it is the clearest existing demonstration that enzyme-class assignment can be validated experimentally, which is the measurement the article distinguishes attribution faithfulness from | Abstract; PMC13091653 not read in full |
| Zheng Q. 2026 | X (context) | **Added 19 December 2026.** A review, so no model; cited because it proposes a causal-validation ladder for microbiota-activated prodrugs that parallels the graded evidence standard of Section 8, arrived at independently | Abstract; PMC13807029 not read in full |

**Resources, screened separately from models** (Table 1): a resource was included if a model of
the kind in scope could be trained on it. The decisive finding is negative and is recorded as
such: no resource examined carries a microbial transformation and a host outcome on the same
row, and composed search 3 of Appendix A was run specifically to look for one.

# Appendix C. Source-access status of the reference set

The deposited CSV carries a `source_access` field on every row, with three values:

- `full text` — the primary source was read in full for this release. Five sources were read in
  full during the version 1.2 adjudication, and every grade change in `CHANGELOG-v1.2.md` cites
  the passage it rests on.
- `abstract only` — the full text is not reachable from this environment. **No grade was moved
  in either direction on the strength of an abstract.** The melamine row is the clearest case.
- `not re-read in this release` — the row carries its version 1.0 or 1.1 grade and the source
  was not re-opened. These rows are not presented as audited.


# Appendix D. Census amendment, 19 December 2026

The census was reopened before submission to check the novelty claims against work published
between January 2025 and December 2026. The searches below were run on **19 December 2026**.
Five records were added; none required a grade change, a data change or a code change, so the
reference set itself is unaffected and only this document and the article changed.

## Searches run

**PubMed.** `machine learning gut microbial drug metabolism prediction`;
`pharmacomicrobiomics artificial intelligence`;
`drug microbe interaction prediction deep learning`;
`microbiome drug biotransformation enzyme benchmark`;
`graph neural network biotransformation prediction metabolite`;
`explainable AI attribution faithfulness benchmark biology`;
`microbiome mediated drug toxicity prediction machine learning`;
`enzyme function prediction attention interpretability ground truth validation`;
`curated reference set microbial enzymes xenobiotic metabolism gut` (0 hits);
`gut microbiota drug activation prodrug azoreductase nitroreductase computational prediction
tool` (0 hits);
`gut microbiome drug interaction benchmark dataset evaluation negative controls` (0 hits).

**Europe PMC**, sorted by publication date descending.
`"gut microbiome" AND "drug metabolism" AND attribution`;
`"microbial biotransformation" AND benchmark AND "machine learning"`;
`"drug-microbe" AND interpretability`;
`"gut microbiome" AND "host toxicity" AND "machine learning"`;
`"drug depletion" AND "gut microbiota" AND "machine learning"`.

**bioRxiv and arXiv indexes**, for mechanism-annotated benchmarks, attribution scored against
curated ground truth, and null models for attribution ranking.

## What the amendment changed in the article

1. **The claim that MechVal is the first enzyme-annotated set of gut-microbial
   biotransformations is not made, and never was made in print.** GUTchetp's 95-event benchmark
   precedes it and is larger. Section 7.1 now states the difference — confidence grading,
   evidence units and host-outcome grading, which a null model and a cluster bootstrap require —
   instead of leaving a reader to find the comparison.
2. **The endpoint argument gained a current example** rather than resting on 2018–2024 work.
3. **Two reviews now in the citation list were checked for redundancy**: the computational
   census in a sibling journal, and the prodrug causal-validation ladder. Neither scores an
   attribution, and both are cited and positioned rather than ignored.

## What the amendment did not find

**No study was found that scores a drug–microbiome model's attributions against the enzyme that
performs the reaction, with a null model.** That combination remains open, and it is the
quantity the article defines. The design pattern itself is not new outside this field:
attribution scored against curated biology with explicit nulls is established in single-cell
perturbation benchmarking and in predictive genomics, both of which the article cites. The
contribution claimed is the instantiation in this domain, not the invention of the pattern.

# Appendix E. Full-text verification of the two `abstract only` grade-A rows, 25 December 2026

Two rows of the version 1.2 grade-A enzyme stratum carried `source_access = abstract only`:
row 16 (irinotecan / SN-38G), which is also the **only row in the set that reaches grade A on
the host outcome**, and row 20 (mycophenolate mofetil / MPAG). Both are β-glucuronidase rows,
the family that drives the 0.556 constant-ranker baseline, so an unverified grade here is the
single most consequential one in the set.

All three cited primary sources were reached in full text through PubMed Central on
**25 December 2026** and read. **No grade moved, so no analysis output, null, interval, power
figure or table value changes.** The archived version 1.2 CSV is therefore unaltered and
remains byte-identical to the release under DOI 10.5281/zenodo.25075019; the `source_access`
values in that file still read `abstract only`, which is what they were when it was archived.
This appendix is the verification record, and the field itself is corrected in version 1.3.

| Row | Source | PMCID | What the full text establishes | Grade |
|---|---|---|---|---|
| 16 | Wallace et al. 2010, *Science*, doi:10.1126/science.1191175 | PMC3110694 | Full-length *E. coli* β-glucuronidase was purified and shown to hydrolyse SN-38G to SN-38 in vitro (fig. S1), with crystal structures of the enzyme and of two inhibitor complexes, and a Δ360–376 "bacterial loop" deletion mutant. Oral Inhibitor 1 with intraperitoneal CPT-11 reduced diarrhoea and protected colonic glandular structure in Balb/cJ mice against a CPT-11-only arm that was euthanised by day 11. | `reaction` A and `enzyme` A on **purified assay**, gene-level; `host_outcome` A on **causal inhibitor rescue**. All three confirmed — these are two of the four named grade-A criteria, met directly. |
| 16 | Pollet et al. 2017, *Structure*, doi:10.1016/j.str.2017.05.003 | PMC5533298 | The GUS atlas: 3,013 total and 279 unique microbiome-encoded GUS proteins, Loop 1 defined as the "bacterial loop" of Wallace et al., and an in vitro panel of the commonest GUS proteins. | Supports the Loop 1 classification only. Two descriptive-field defects found — see below. |
| 20 | Simpson et al. 2022, *Gut Microbes*, doi:10.1080/19490976.2022.2107289 | PMC9377255 | A panel of GUS enzymes heterologously expressed in *E. coli* and purified was assayed for MPAG → MPA specific activity; two FMN-binding enzymes (Rh2GUS, RiGUS) were at least twofold faster than every other structural class (Tukey, *p* < .05), and removing the C-terminal domain of Rh2GUS (Stop644) cut activity eightfold. Host evidence is correlative: FMN-binding GUS abundance against ex vivo reactivation rate in nine donors (Wald, *p* = .013), with GI toxicity in about 45% of MMF recipients cited rather than measured. | `reaction` A and `enzyme` A on **purified assay plus heterologous expression**, family level — confirmed. `host_outcome` **B** is correct and was not upgraded: no causal host intervention is reported. |

## Two descriptive-field defects found in row 16, recorded for version 1.3

Neither touches a grade, a score, a null or any reported number. Both are recorded here rather
than patched, because version 1.2 is archived under a published DOI.

1. **`enzyme_or_gene` reads "loop-1 and FMN-binding classes".** The FMN-binding GUS class is
   **not** described in either cited source: Pollet et al. 2017 defines six structural
   categories and the string "FMN" does not occur in it. The FMN-binding class is a later
   finding and is cited correctly on row 20. Row 16's enzyme description should read Loop 1
   alone.
2. **`organism` lists *Clostridium perfringens*.** Wallace et al. 2010 assayed *E. coli*,
   *Bacteroides vulgatus* and *Clostridium ramosum*; *C. perfringens* appears in Pollet et al.
   2017 only as one of four GUS enzymes of known crystal structure used to seed the homology
   screen, not as an organism shown to hydrolyse SN-38G. The field should read *C. ramosum*.
