# Changelog — MechVal v1.2

Built from `MechVal_v1.1.csv` (md5 `69e9deed7a65164d2715ca6a31ae307e`) by `build_v1_2.py`. Output md5 `4a9e1f9aaf401d7d3b49ba85ebdba6ab`. v1.1 is not modified.

**What this release is.** A source-level adjudication of every row that claimed or was a candidate for grade A on the enzyme claim. Five primary sources were read in full text through PubMed Central. Two rows are upgraded, one is downgraded, one host-outcome grade is lowered, one citation is corrected to the paper that actually contains the evidence, and one row that was asked about is deliberately **not** changed because its full text could not be reached.

**No grade in this release moved on the strength of an abstract.**

## Effect on the grade-A stratum

| | v1.1 | v1.2 |
|---|---|---|
| Grade-A rows (enzyme claim) | 8 | **9** |
| Distinct enzyme families | 4 | **4** |
| Independent evidence units | 5 | **7** |

Families: beta-glucuronidase (GUS), cardiac glycoside reductase (Cgr), thiolase / acyl-CoA N-acyltransferase (5-ASA N-acetyltransferase), tyrosine decarboxylase (TyrDC).

The row count and the independence both improve; the **family count does not change**, because the upgraded digitoxin row falls in a family already represented and the downgraded dopamine row removes one. Saturation of the constant-ranker null on this stratum therefore still occurs at k = 4. That is stated here so the improvement is not read as more than it is.

## New columns

| Column | Why |
|---|---|
| `evidence_unit` | Rows sharing a primary source are one unit of evidence. v1.1 said so in a note; v1.2 makes it machine-readable so macro averages and leave-one-unit-out analyses need no parsing. |
| `enzyme_assignment_level` | `gene`, `family` or `none`. A family-level assignment is scoreable but is a weaker claim than a named gene. |
| `source_access` | Whether the grade rests on a source that was read in full text, read only as an abstract, or not re-read in this release. |
| `adjudication` | What was read, and what it showed. |

## Row-by-row

### Row 1 — Digoxin

| Field | v1.1 | v1.2 |
|---|---|---|
| `enzyme_assignment_level` | family | gene |
| `source_access` | not re-read in this release | full text |

Koppel 2018 identified Cgr2 in Eggerthella lenta, expressed it heterologously, and assayed the purified enzyme against a cardenolide panel. Grade A on the enzyme claim is earned at gene level. Host outcome stays B: digoxin inactivation in patients is long established clinically but this paper does not supply that evidence.

### Row 2 — Digitoxin

| Field | v1.1 | v1.2 |
|---|---|---|
| `enzyme_assignment_level` | family | gene |
| `enzyme_grade` | B | A |
| `reaction_grade` | B | A |
| `source` | Sousa et al. 2008; Spanogiannopoulos et al. 2016; Koppel et al. 2017 | Koppel N, Bisanz JE, Pandelia ME, Turnbaugh PJ, Balskus EP. eLife 2018;7:e33953 |
| `source_access` | not re-read in this release | full text |
| `source_doi` | 10.1016/j.ijpharm.2008.07.009; 10.1038/nrmicro.2016.17; 10.1126/science.aag2770 | 10.7554/eLife.33953 |
| `source_type` | compilation review | primary report |
| `upgrade_status` | GRADE-A CANDIDATE. Koppel 2018 expressed Cgr2 heterologously and reported strict specificity for digoxin and other cardenolides. If digitoxin is in that substrate panel, this row qualifies on the already-cited report with no new citation needed. Cheapest available upgrade; requires a figure-level check of the full text. |  |

UPGRADE, and it needed no new citation - the evidence was inside a paper already cited for row 1. Koppel 2018 lists digitoxin among the substrates purchased and assayed (Sigma D5878), reports that Cgr2 was active only toward cardenolides, and states in its discussion: 'we unambiguously show that the E. lenta protein, Cgr2, inactivates cardenolides, including the pharmaceutical agents digoxin and digitoxin'. v1.1 graded this row B/B on a review citation. Honest caveat, recorded because it matters for what the upgrade buys: this row shares both its enzyme family and its source with row 1, so it adds a row but neither a family nor an independent source. Host outcome stays C - there is no clinical digitoxin evidence here.

### Row 16 — Irinotecan (SN-38G)

| Field | v1.1 | v1.2 |
|---|---|---|
| `enzyme_assignment_level` | family | gene |
| `source_access` | not re-read in this release | abstract only |

Grade A retained unchanged from v1.1. The irinotecan/SN-38G row rests on the purified-enzyme and structural work on bacterial beta-glucuronidase, with a gene-level assignment. The sources were verified bibliographically but not re-read in full text in this release, and that is recorded rather than implied.

### Row 17 — Diclofenac acyl-glucuronide

| Field | v1.1 | v1.2 |
|---|---|---|
| `source` | Saitta et al. 2014 | LoGuidice A, Wallace BD, Bendel L, Redinbo MR, Boelsterli UA. J Pharmacol Exp Ther 2012;341(2):447-54 |
| `source_access` | not re-read in this release | full text |
| `source_doi` | 10.3109/00498254.2013.811314 | 10.1124/jpet.111.191122 |

CITATION CORRECTED, and the correction strengthens the row. v1.1 cited Saitta 2014 for diclofenac, but Saitta 2014 says in its own introduction that the diclofenac result is from the earlier LoGuidice 2012 study and that its own contribution is the extension to indomethacin and ketoprofen. LoGuidice 2012 is also the stronger evidence: it confirmed that diclofenac acyl glucuronide is a substrate for PURIFIED E. coli beta-D-glucuronidase, measured inhibition of that hydrolysis in vitro (IC50 about 164 nM), then showed in-vivo rescue with the bacteria-specific inhibitor and confirmed by pharmacokinetics that systemic diclofenac exposure was unchanged. Assignment level is family, not gene. Side effect of the correction: this row is no longer in the same evidence unit as rows 18 and 19, so the 'three grade-A rows on one study' problem becomes two.

### Row 18 — Indomethacin glucuronide

| Field | v1.1 | v1.2 |
|---|---|---|
| `source_access` | not re-read in this release | full text |

Grade A retained, under the inhibitor-rescue clause, and the evidence is better than the grade alone conveys: Saitta 2014 shows 90% and 89% reductions in indomethacin ulcer number and area with a bacteria-specific beta-glucuronidase inhibitor, and includes two negative controls that localise the effect to the gut lumen - the inhibitor did not alter hepatobiliary glucuronide export in cannulated mice, and did not protect hepatocytes from diclofenac cytotoxicity in vitro. Assignment is family level. The authors' own conclusion is hedged ('compatible with the hypothesis', 'presently limited to the mouse model') and the hedge is carried.

### Row 19 — Ketoprofen glucuronide

| Field | v1.1 | v1.2 |
|---|---|---|
| `host_outcome_grade` | B | C |
| `source_access` | not re-read in this release | full text |

Enzyme grade A retained on the same inhibitor-rescue evidence, but HOST OUTCOME DOWNGRADED to C. Saitta 2014 reports that ketoprofen alone caused only mild jejunal ulceration and that 5 of 10 mice were non-responders. A host outcome demonstrated in half the animals of one mouse experiment is not grade B evidence, and v1.1 graded it as though the three NSAID rows were interchangeable.

### Row 20 — Mycophenolate mofetil (substrate: MPAG)

| Field | v1.1 | v1.2 |
|---|---|---|
| `source_access` | not re-read in this release | abstract only |

Grade A retained unchanged from v1.1, at family level. Not re-read in full text in this release.

### Row 26 — Melamine

| Field | v1.1 | v1.2 |
|---|---|---|
| `source_access` | not re-read in this release | abstract only |

NOT UPGRADED, and the reason is recorded rather than left to look like an oversight. The post-revision assessment asked for this row to be reassessed against original experimental evidence. Zheng 2013 is not in PubMed Central and the publisher page is not reachable from the preparation environment, so only the abstract could be read. No upgrade is made on an abstract. The row keeps grade B on reaction and enzyme; the family assignment stays hedged, because no hydrolase was identified in the gut isolate. Separately, the PubMed abstract carries a '[corrected]' marker, so a published correction notice must be checked before citation.

### Row 27 — Levodopa

| Field | v1.1 | v1.2 |
|---|---|---|
| `enzyme_assignment_level` | family | gene |
| `source_access` | not re-read in this release | full text |

Grade A confirmed, in contrast to row 28 from the same paper. Maini Rekdal 2019 used PURIFIED E. faecalis TyrDC in competition experiments and in inhibitor assays with a reported IC50, so the decarboxylation step does meet the purified-assay criterion where the dehydroxylation step does not. The same paper therefore supports one grade-A and one grade-B enzyme assignment, which is the kind of distinction a single collapsed grade could not make.

### Row 28 — Dopamine (from row 27)

| Field | v1.1 | v1.2 |
|---|---|---|
| `enzyme_assignment_level` | family | gene |
| `enzyme_grade` | A | B |
| `source_access` | not re-read in this release | full text |

DOWNGRADE on the enzyme claim, and this is the clearest finding of the adjudication. The grade-A criterion requires knockout, heterologous expression, purified assay or causal inhibitor rescue. Maini Rekdal 2019 states: 'Heterologous expression of >20 constructs in multiple hosts failed to provide active enzyme, prompting us to pursue native purification', and the in-vitro activity reported is that of 'Dadh-containing fractions purified from E. lenta A2' - an activity-guided enriched native fraction, supported by molybdenum dependence (tungstate substitution) and a natural-variant association. That is strong evidence for the reaction and for molybdenum dependence; it is not purified-enzyme or heterologous-expression evidence for a single protein. Reaction grade A is retained.

### Row 29 — 5-ASA

| Field | v1.1 | v1.2 |
|---|---|---|
| `enzyme_assignment_level` | family | gene |
| `enzyme_family` | microbial acetyltransferase | thiolase / acyl-CoA N-acyltransferase (5-ASA N-acetyltransferase) |
| `enzyme_grade` | B | A |
| `enzyme_or_gene` | Microbial acetyltransferases (thiolase and acyl-CoA N-acyltransferase superfamilies); arylamine N-acetyltransferase | Firmicutes CAG:176 thiolase (FcTHL, UniRef90 R6CZ24); Faecalibacterium prausnitzii acyl-CoA N-acetyltransferase (FpGNAT, UniRef90 C7H1G6) |
| `host_outcome_grade` | C | B |
| `reaction_grade` | B | A |
| `source_access` | not re-read in this release | full text |
| `upgrade_status` | GRADE-A CANDIDATE. Mehta 2023 characterises representatives of both acetyltransferase superfamilies in vitro. Promote once the full text confirms which representatives were assayed with 5-ASA as substrate. Adds a family absent from the grade-A subset. |  |

UPGRADE, and the most valuable one in the set, because it is the only grade-A row in a family that is not already represented. Mehta 2023 synthesised codon-optimised genes, expressed them in E. coli BL21 and purified them by cobalt affinity, then ran an in vitro mass-spectrometry assay which 'confirmed the ability of the Firmicutes CAG:176 thiolase and the F. prausnitzii acyl-CoA N-acetyltransferase to acetylate 5-ASA using acetyl-CoA', at over 25% conversion in a physiologic time frame. Km 1.88 +/- 0.46 mM. Specificity was tested: no acetylation of 4-ASA, isoniazid, procainamide or hydralazine. A 1.9 A crystal structure of FcTHL shows the conserved Cys-His-Cys triad. Host outcome B rather than A: the paper reports that N-acetyl 5-ASA lacks anti-inflammatory activity in placebo-controlled trials and that higher microbial acetylation associates with 5-ASA treatment failure, which is loss of efficacy evidenced by association, not a demonstrated toxicity.

## Not deposited yet

**v1.2 has no version DOI.** The archived record holds v1.1. Until v1.2 is deposited by the authors, the manuscript cites v1.1's version identifier for what is archived and the concept identifier for the current version, and the deposit of v1.2 is a listed, blocking author action. Nothing in this package states that v1.2 is publicly archived.

