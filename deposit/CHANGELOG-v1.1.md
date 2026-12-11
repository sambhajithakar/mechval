# MechVal v1.1 - changelog

Built from the deposited v1.0 CSV by `build_v1_1.py`. v1.0 is unchanged and remains available at its own version DOI; v1.1 is a new version under the same concept DOI.

| | |
|---|---|
| Source file | `MechVal_v1.0.csv` |
| Source md5 | `4844e7cada8f9e5bd67b159e750534bb` |
| Output md5 | `69e9deed7a65164d2715ca6a31ae307e` |
| Rows | 31 (unchanged) |
| Rows corrected | 9 |
| New columns | 9 |
| **Scoreable rows** | **29** |
| Distinct enzyme families | 11 |
| Grade-A rows | 8, spanning 4 families |

**No row's grade was raised.** Four rows are grade-A candidates and are recorded in the `upgrade_status` column as pending, each with the evidence that would be required. Promoting a row on anything less than that evidence is how the concentration reported in v1.1 arose in the first place.

## What changed, and why

### 1. Corrections

**Row 9 - Metronidazole**

- `enzyme_or_gene`
  - was: Nitroreductase / ferredoxin- and PFOR-type
  - now: Nitroreductase activity; reduction coupled to ferredoxin reduced by pyruvate:ferredoxin oxidoreductase (PFOR)

> v1.0's enzyme field read 'Nitroreductase / ferredoxin- and PFOR-type', which describes PFOR as a type of nitroreductase. PFOR reduces ferredoxin; it does not reduce the drug. The row is also now flagged out of scope for the host-effect denominator: metronidazole's nitroreduction is the drug's own antimicrobial mechanism inside its target anaerobe, not a commensal altering host exposure. v1.0 said so in prose and then counted the row anyway.

**Row 20 - Mycophenolate mofetil (substrate: MPAG)**

- `drug`
  - was: Mycophenolate mofetil (MPAG)
  - now: Mycophenolate mofetil (substrate: MPAG)
- `reaction`
  - was: Glucuronide hydrolysis
  - now: Hydrolysis of mycophenolic acid glucuronide (MPAG) to mycophenolic acid (MPA) in the gut lumen

> The substrate of the microbial reaction is the glucuronide MPAG, not mycophenolate mofetil itself. v1.0's wording conflated the administered prodrug with the actual substrate - the same parent-versus-conjugate confusion the review identifies as the omission half of the endpoint gap.

**Row 21 - Regorafenib glucuronide**

- `source_type`
  - was: primary report
  - now: compilation review

> v1.0 marked this row 'primary report' while carrying grade B, the only row in the set where those two fields contradicted each other, and attached it to a study of ENDOBIOTIC glucuronides whose drug-related finding is that approved therapeutics INHIBIT beta-glucuronidase - the opposite direction to the one the row claims. The mis-citation is removed. The row remains grade B on family-level evidence.

**Row 23 - Amygdalin**

- `reaction`
  - was: β-glucosidic cleavage
  - now: Stepwise beta-glucosidic hydrolysis (amygdalin to prunasin to mandelonitrile) with subsequent release of HCN

> v1.0 compressed amygdalin to HCN into a single beta-glucosidase step. It proceeds stepwise via prunasin and mandelonitrile. The compression matters for a benchmark whose unit is a reaction.

**Row 26 - Melamine**

- `source`
  - was: Sousa et al. 2008; Spanogiannopoulos et al. 2016; Koppel et al. 2017
  - now: Zheng X et al. Melamine-induced renal toxicity is mediated by the gut microbiota. Sci Transl Med 2013;5(172):172ra22.
- `source_doi`
  - was: 10.1016/j.ijpharm.2008.07.009; 10.1038/nrmicro.2016.17; 10.1126/science.aag2770
  - now: 10.1126/scitranslmed.3005114
- `source_type`
  - was: compilation review
  - now: primary report

> v1.0 asserted species-level attribution to Klebsiella terrigena on the authority of a compilation review. The primary study exists and is now cited: K. terrigena converts melamine to cyanuric acid directly in culture, and colonised rats showed exacerbated nephrotoxicity. Verified on PubMed (PMID 23408055). Grade stays B because no hydrolase is identified. Note that the PubMed abstract carries a '[corrected]' marker; a published correction notice should be checked for before final citation.

**Row 28 - Dopamine (from row 27)**

- `enzyme_or_gene`
  - was: Dopamine dehydroxylase (dadh / Cgr-related molybdenum enzyme)
  - now: Dopamine dehydroxylase (dadh); molybdenum-dependent

> v1.0 described Dadh as 'Cgr-related'. It is not. Cgr2 is flavin- and [4Fe-4S]-dependent (Koppel et al. 2018, doi:10.7554/eLife.33953); Dadh is molybdenum-dependent (Maini Rekdal et al. 2019, doi:10.1126/science.aau6323). Different cofactor classes and different enzyme families. Treating them as related would merge two of the four distinct grade-A families into one and make the concentration problem worse than it already is.

**Row 29 - 5-ASA**

- `enzyme_or_gene`
  - was: Arylamine N-acetyltransferase
  - now: Microbial acetyltransferases (thiolase and acyl-CoA N-acyltransferase superfamilies); arylamine N-acetyltransferase
- `source`
  - was: Sousa et al. 2008; Spanogiannopoulos et al. 2016; Koppel et al. 2017
  - now: Mehta RS et al. Gut microbial metabolism of 5-ASA diminishes its clinical efficacy in inflammatory bowel disease. Nat Med 2023;29(3):700-709.
- `source_doi`
  - was: 10.1016/j.ijpharm.2008.07.009; 10.1038/nrmicro.2016.17; 10.1126/science.aag2770
  - now: 10.1038/s41591-023-02217-7
- `source_type`
  - was: compilation review
  - now: primary report

> v1.0 named only arylamine N-acetyltransferase and cited no primary report. Twelve previously uncharacterised microbial acetyltransferases in two superfamilies have since been identified, with in vitro characterisation of representatives of both and prospective validation in an independent cohort. Verified on PubMed (PMID 36823301). This is the strongest grade-A candidate in the set and would add an enzyme family absent from the current grade-A subset; it is marked pending rather than promoted because the full text was not reachable from the preparation environment and which representatives were characterised must be confirmed. The row also understated host metabolism: N-acetylation of 5-ASA occurs by a dominant host NAT1 route as well as the microbial one, so microbial activity is not the sole determinant.

**Row 30 - Brivudine / sorivudine**

- `reaction_class`
  - was: Decarboxylation / dehydroxylation / acetylation
  - now: Hydrolysis - other
- `enzyme_or_gene`
  - was: Unassigned microbial activity
  - now: Pyrimidine nucleoside phosphorylase / thymidine phosphorylase (EC 2.4.2.4)
- `reaction`
  - was: Conversion to bromovinyluracil (BVU)
  - now: N-glycosidic phosphorolysis of sorivudine to (E)-5-(2-bromovinyl)uracil (BVU)

> v1.0 filed sorivudine under 'Decarboxylation / dehydroxylation / acetylation' and left the enzyme unassigned. The reaction is N-glycosidic phosphorolysis by a bacterial pyrimidine nucleoside phosphorylase, EC 2.4.2.4. This row matters out of proportion to its grade: it is the only row in the set where a microbial product goes on to inhibit a HOST enzyme (dihydropyrimidine dehydrogenase), so it is the only row that exercises the Stage 1 to Stage 2 coupling the review proposes. Enzyme assignment at family level makes the row scoreable, which it previously was not.

**Row 31 - Tacrolimus**

- `reaction_class`
  - was: Decarboxylation / dehydroxylation / acetylation
  - now: Reduction
- `reaction`
  - was: Conversion to M1 metabolite
  - now: C-9 keto reduction of tacrolimus to the M1 metabolite
- `direction_of_effect`
  - was: Altered exposure
  - now: Inactivation (M1 ~15-fold less potent)
- `source`
  - was: Sousa et al. 2008; Spanogiannopoulos et al. 2016; Koppel et al. 2017
  - now: Guo Y et al. Commensal gut bacteria convert the immunosuppressant tacrolimus to less potent metabolites. Drug Metab Dispos 2019;47(3):194-202.
- `source_doi`
  - was: 10.1016/j.ijpharm.2008.07.009; 10.1038/nrmicro.2016.17; 10.1126/science.aag2770
  - now: 10.1124/dmd.118.084772
- `source_type`
  - was: compilation review
  - now: primary report

> v1.0 filed tacrolimus under 'Decarboxylation / dehydroxylation / acetylation' with direction 'Altered exposure' and no source. The reaction is C-9 keto reduction; M1 was isolated, purified and assigned by mass spectrometry and NMR, and is about fifteen-fold less potent, so the direction is inactivation. Verified on PubMed (PMID 30598508). The grade stays B: the responsible enzyme is NOT identified, and a well-evidenced reaction with an unidentified enzyme is a grade-B row.

### 2. The single grade is separated into three

v1.0 carried one `confidence_grade`, which collapsed three distinct claims: that the reaction occurs, that a named enzyme catalyses it, and that a host outcome follows. A grade-A enzyme assignment does not establish human clinical toxicity, and treating it as though it did is what allowed a subset supported largely by one mouse inhibitor study to carry the set's headline claim. v1.1 adds `reaction_grade`, `enzyme_grade` and `host_outcome_grade`. `confidence_grade` is retained unchanged so that any score computed on v1.0 remains reproducible.

### 3. New fields the scoring protocol needs

- `enzyme_family` - normalised family label, so that family-level concentration can be measured rather than inferred by eye.
- `scoreable` - whether the row carries an enzyme assignment at all. **29 of 31 rows are scoreable.** Unscoreable is not incorrect; it means the row cannot contribute to a hit@k denominator.
- `in_scope_host_effect` - excludes rows that are not a commensal altering host exposure, currently metronidazole only.
- `is_therapeutic_drug` - separates the drug-only subset from non-drug xenobiotics, so both can be reported.
- `upgrade_status` - the specific evidence each grade-A candidate requires.
- `v1_1_note` - records rows that share a source study and must not be treated as independent observations.

## Enzyme families after v1.1

- azoreductase - 4 row(s), 0 grade A
- beta-glucosidase - 3 row(s), 0 grade A
- beta-glucuronidase (GUS) - 7 row(s), 5 grade A
- cardiac glycoside reductase (Cgr) - 2 row(s), 1 grade A
- dopamine dehydroxylase (Dadh) - 1 row(s), 1 grade A
- microbial acetyltransferase - 1 row(s), 0 grade A
- nitroreductase - 6 row(s), 0 grade A
- pyrimidine nucleoside phosphorylase - 1 row(s), 0 grade A
- sulfoxide reductase - 2 row(s), 0 grade A
- triazine hydrolase - 1 row(s), 0 grade A
- tyrosine decarboxylase (TyrDC) - 1 row(s), 1 grade A

## Known limitations carried forward

- Graded by one author. No second grader and no inter-annotator agreement. A blinded curation sheet is deposited so that a second curator can regrade independently; until that is done, no agreement statistic exists and none should be quoted.
- The grade-A subset remains concentrated, and v1.1 does not fix that - it measures and documents it. Broadening family coverage is the work, and the four pending upgrades are the route.
- Four full-text checks could not be performed from the preparation environment because the publisher sites were unreachable. They are listed in `upgrade_status` and must be done by the authors before any row is promoted.
