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

English-language only. No lower date limit. Last search 10 December 2026, across PubMed, the
OpenAlex metadata index and publisher pages, with bioRxiv searched for preprints. Reference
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

**One study validated an attribution against an independent mechanism at all**, and it did so
for one enzyme, examined post hoc, with no metric, no negative control and no shuffled-label
comparison. It is discussed in the article as the one serious attempt, not as a failure.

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
against the studies rather than take it. Table 2 of the article is this census.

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

No lower date limit. English only. Last run 10 December 2026. Reference lists and citing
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
