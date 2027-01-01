# Pancreatic survival after case review

**The original association depends on which specimens are called ductal adenocarcinoma.** Changing only the included cases reduces the archived pancreatic summary HR from 1.233 to 1.176 when the published TCGA specimen review and CPTAC ductal diagnoses are used. Both the effect size and precision changed. Crossing a significance threshold is not a test of the difference between estimates. A modest adverse association remains compatible with these intervals.

## Cohort reconstruction and sensitivity

We linked all 170 TCGA and 134 CPTAC rows by patient and sample identifiers to the public clinical records. Age, event and recorded follow-up matched in all 304 rows to the original precision. CPTAC months equal follow-up days divided by 30.4375 to four decimals. This verifies the conversion. Comparability of the time origins across studies is not established. Identifiers and row-level outcomes are excluded from the new result tables.

* **Published review.** [Nicolle et al., Cancers 2019, Table S1](https://www.mdpi.com/2072-6694/11/1/126) distinguishes the biological nature of TCGA samples. We require RNA availability and an exact PDAC label. We match the first 15 barcode characters, with 12-character case matching only for rows where S1 lists the case. Of 170 records, 147 meet this definition. The other 23 include eight neuroendocrine tumors and seven atrophic specimens. Excluded specimens need not imply absence of cancer in the donor. See [histology.csv](histology.csv).
* **Study labels.** The TCGA sample field TUMOR_TYPE gives 141 ductal cases. Of those, 132 also satisfy Table S1. These are alternative definitions with overlapping memberships. The CPTAC patient field HISTOLOGY_DIAGNOSIS identifies 129 ductal and five adenosquamous tumors among the 134 selected cases. [Cao et al., Cell 2021](https://pubmed.ncbi.nlm.nih.gov/34534465/) described 140 tumors in the parent study. [Input records and requests](sources.json) document the exact retrievals.
* **Adjustment.** The original TCGA Cox model uses age, KRAS and MTAP, whereas CPTAC uses age alone. All estimates use the supplied INHBA z scores unchanged after restriction. Harmonized models include age, recorded sex and node-positive status (N1, N1B, N2 versus N0), or two indicators for stage II and III/IV relative to I. Unknown status is excluded only for the relevant model. Editions of staging systems and availability of treatment data differ. In CPTAC, a separate stromal sensitivity excludes ambiguous multi-value percentages. Only 66 ductal records with all required fields remain.
* **Analysis.** Efron ties, Wald intervals and two-sided tests follow the [survival implementation](../survival/README.md). The [plan](PLAN.md) preceded the new subgroup fits but was informed by the release. The additional [pooled sensitivity](pooled_sensitivity.csv) was computed after seeing subgroup fits. Each row combines just two log hazard ratios by inverse variance, assuming a common effect on the supplied z scales. These comparisons overlap, are exploratory and have no claim of error control across the entire research project.

| TCGA selection | CPTAC selection | Adjustment | Cases / deaths | HR (95% CI) | Nominal p |
|---|---|---|---:|---:|---:|
| Source | Source | Original | 304 / 166 | 1.233 (1.045–1.455) | 0.0131 |
| Table S1 | Ductal | Original | 276 / 155 | 1.176 (0.979–1.412) | 0.0832 |
| Study ductal | Ductal | Original | 270 / 154 | 1.131 (0.944–1.355) | 0.1812 |
| Table S1 | Ductal | Age, sex, nodes | 269 / 150 | 1.184 (0.979–1.430) | 0.0811 |
| Study ductal | Ductal | Age, sex, nodes | 263 / 149 | 1.149 (0.954–1.383) | 0.1422 |

[All individual fits](clinical.csv) include the full selection, both definitions and their intersection. These retrospective estimates do not represent relative benefit from a treatment.

## Transfer into CPTAC

Using study ductal labels, 140 TCGA and 123 CPTAC cases have evaluable node status. We froze the TCGA coefficients, centering and Breslow baseline. The clinical reference gave C = 0.550 and adding INHBA gave C = 0.568. The paired increment was 0.018 (95% percentile interval −0.023 to 0.058). The 12-month Brier score changed by −0.0021 (−0.0066 to 0.0027). Predicted mean survival exceeded the observed 66.6% by 7.1 percentage points in the augmented model. Using stage instead gives C = 0.472 versus 0.484. [All 18 estimates](clinical_transfer.csv) include 5,000 paired test-patient bootstrap draws conditional on training and original scaling. A useful model would need both discrimination and calibration against a clinical comparator in a new population.

## Four additional overall-survival series

[Series flow and probe IDs](geo_flow.csv) and [all 16 models](geo_cox.csv) are available. Use the deposited normalized expression without a second log transform. For GPL4133 and GPL6244 use the NCBI annotation with a single distinct symbol. For GPL15048 use GeneSymbol. GSE71729 is already collapsed to symbols. Take the within-sample median of eligible probes and standardize among included tumors, using sample standard deviation. Scores therefore describe relative expression within each series. Reported event flags use 1 for death or the literal DEAD. GSE62452 uses a numeric survival status without an explicit legend in the matrix, so that interpretation is an assumption.

| GEO source | Eligible / deaths | HR per SD (95% CI) | BH q | Inclusion and secondary adjustment |
|---|---:|---:|---:|---|
| [GSE21501](https://www.ncbi.nlm.nih.gov/geo/query/acc.cgi?acc=GSE21501) | 102 / 66 | 0.961 (0.746–1.238) | 0.759 | 102 of 132 have time and event, numeric T and N stage |
| [GSE57495](https://www.ncbi.nlm.nih.gov/geo/query/acc.cgi?acc=GSE57495) | 63 / 42 | 1.318 (0.921–1.886) | 0.525 | All 63, stage IIA and IIB vs I |
| [GSE62452](https://www.ncbi.nlm.nih.gov/geo/query/acc.cgi?acc=GSE62452) | 65 / 49 | 1.152 (0.848–1.567) | 0.553 | 69 tumors, 65 complete, IIB and above IIB vs earlier |
| [GSE71729](https://www.ncbi.nlm.nih.gov/geo/query/acc.cgi?acc=GSE71729) | 123 / 83 | 1.098 (0.877–1.374) | 0.553 | 145 primary, 125 known outcomes, two nonpositive times excluded, basal and activated-stroma indicators |

There are 353 analyzable rows and 240 events. Cross-study person overlap is unknown. GSE62452 and GSE71729 were already referenced for another hypothesis in [the prior project](https://github.com/FindPrint/tlogNext-pdac-phase2). These four unadjusted tests form one BH family. Twelve secondary comparisons adding annotation variables, the mean of standardized COL1A1 and POSTN, or both, form another. The latter proxy correlates with INHBA at r = 0.76–0.83. Estimates can move in either direction with correlated predictors. No secondary q is below 0.05. Some GSE71729 secondary time-dependence diagnostics fall below 0.05. Constant hazard ratios are simplifications. Separate studies were not pooled.

## Reproduction

The local research bundle places the 12 source files listed in [sources.json](sources.json) in a separate inputs directory. The script checks every digest before reading clinical records. A more recent API response may be reordered or revised. Preserve the snapshot and document any update separately. Table S1 is the spreadsheet inside a 7z container with a .zip suffix. The file-level hash is for the extracted spreadsheet.

```bash
python -B audit_independent/pancreas/run.py ../inputs
python -B audit_independent/pancreas/crosscheck.py ../inputs
```

The second command uses statsmodels PHReg 0.15.0, checks the INHBA coefficient, standard error and two-sided p value against the independent implementation for each of 42 fits, and stops on an absolute error above 1e-7. The largest observed difference was 5.13e-11 or less. It uses the same extraction code, so it cannot independently validate sample selection, gene mapping or censoring assumptions.
