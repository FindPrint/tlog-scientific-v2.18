# Does INHBA improve survival prediction outside TCGA?

**No convincing improvement emerged in the external pancreatic cohort.** A model fitted in TCGA and applied to CPTAC gained 0.032 in concordance when INHBA was added to age. The 95% interval spans −0.046 to +0.110. At 12 months, this model predicted average survival of 75.0% while the external Kaplan–Meier estimate was 65.2%. These retrospective results support further research only. No treatment comparison or estimate of treatment benefit is available.

## Reproduce the audit

From the root containing `data`, `results` and `audit_independent`, use the project Python environment and run

```bash
python audit_independent/survival/reanalyse.py
python -B -m pytest -p no:cacheprovider -q audit_independent/survival/test_reanalyse.py
```

The script uses no network and writes seven aggregate CSV files beside itself. Tested with Python 3.11.9, NumPy 2.4.6, pandas 2.3.3, SciPy 1.17.1 and pytest 9.2.0. The five tests cover a tied-event likelihood, patient-level resampling, censoring weights, multiplicity and regression against the archived analysis. Compare floating-point outputs at stated precision.

Inputs are the [five frozen survival tables](../../data/biomed_evidence/) and, solely for comparison, the [archived C2 summary](../../results/voletC2_monolithe_survie_4cancers_tcga.csv). We solve the partial score with explicit risk sets and SciPy's hybrid root solver, independently of the monolith. Efron's method handles death ties. Model-based Wald intervals and two-sided tests use observed information. All 140 checked rounded fields across the 13 rows agree, including repeated estimates of the same models. These checks cover Cox coefficients for INHBA, its standard error, all reported hazard ratios and Wald p values, and asymptotic log-rank statistics and p values. They do not rerun the monolith's permutation tests or five-fold validation.

## What replicated numerically

The inputs contain 889 rows and 485 deaths. Each table has unique patient and sample identifiers, complete fields and positive follow-up times. The outcome is overall survival in months with `os_event=1` for a recorded death. Hazard ratios refer to a one-unit increase on the supplied INHBA z scale, holding the listed covariates fixed.

| Cohort label in archive | Patients / deaths | Adjustment besides INHBA | HR (95% CI) | p | BH q, four TCGA tests |
|---|---:|---|---:|---:|---:|
| TCGA PAAD | 170 / 90 | Age, MTAP, KRAS | 1.353 (1.064–1.720) | 0.01374 | 0.01832 |
| TCGA GBM | 100 / 71 | Age, MTAP | 0.900 (0.652–1.243) | 0.52403 | 0.52403 |
| TCGA MESO | 84 / 72 | Age, MTAP | 1.650 (1.263–2.154) | 0.000235 | 0.000941 |
| TCGA BLCA | 401 / 176 | Age, MTAP, KRAS | 1.267 (1.074–1.494) | 0.00491 | 0.00981 |
| CPTAC pancreatic | 134 / 76 | Age | 1.134 (0.903–1.425) | 0.27939 | Separate evaluation |

MTAP denotes the supplied homozygous deletion indicator and KRAS the mutation indicator. Cohort names retain the original labels for reproducibility. The survival CSVs lack histology, stage and treatment fields. **The 304 pancreatic records cannot all be called histologically confirmed PDAC from these files alone.** Published analyses document the need to curate the [TCGA pancreatic cohort](https://pmc.ncbi.nlm.nih.gov/articles/PMC6357157/). The [CPTAC source study](https://pmc.ncbi.nlm.nih.gov/articles/PMC8654574/) included 135 ductal adenocarcinomas and five adenosquamous carcinomas among 140 pancreatic tumors. The retained subset requires separate linkage to establish its composition. Missingness or selection before construction of these tables remains possible.

**Multiplicity.** We recomputed Benjamini–Hochberg (BH) values from unrounded p values. The archived pipeline rounded to five decimal places first. For MESO, the resulting INHBA q changes from 0.00096 to 0.000941, and the MTAP log-rank q from 0.00120 to 0.00125. We also show BH adjustments across eight TCGA marker coefficients and across 26 TCGA tests (14 coefficients including clinical covariates plus 12 log-ranks). These exploratory sensitivity families do not cover earlier marker selection, every pipeline analysis or the new diagnostics. A nonsignificant GBM estimate cannot establish a null effect.

**Pancreatic pooling.** The original fixed-effect summary mixes two adjustment sets. Standardizing the adjustment set across cohorts still produces a positive pooled association. The pooled estimate reuses the discovery patients. A heterogeneity p value of 0.297 from only two cohorts is weak evidence about consistency.

| Inverse-variance model | Pooled HR (95% CI) | p | Heterogeneity p |
|---|---:|---:|---:|
| Archived covariates | 1.233 (1.045–1.455) | 0.01310 | 0.297 |
| Age in both cohorts | 1.277 (1.085–1.504) | 0.00327 | 0.144 |
| Age and KRAS in both | 1.237 (1.048–1.460) | 0.01190 | 0.287 |

Only five CPTAC records have KRAS coded as zero, with three deaths. The comparable count in TCGA PAAD is 61, with 23 deaths. This imbalance limits comparisons involving KRAS. The supplied expression scales may also have different reference populations.

The [clinical extension](../pancreas/README.md) subsequently checked sample composition and patient-level follow-up against cBioPortal and Table S1. After histology restriction, the pooled interval includes one.

## Sensitivity checks

* **MTAP in MESO.** All 28 patients with MTAP deletion also have CDKN2A deletion. Only 11 have CDKN2A deletion alone and 45 have neither. Adding CDKN2A to the Cox model changes the MTAP estimate from 2.047 (1.217–3.444) to 0.834 (0.406–1.712), p = 0.620. The conditional comparison depends on a small discordant group. These observations do not isolate a causal contribution from either gene.
* **Expression context.** The archived `stroma_score` is the mean of INHBA, COL1A1 and POSTN to rounding precision. To avoid adjusting for a score containing the marker, we used the mean of COL1A1 and POSTN alone. This unvalidated proxy correlates with INHBA in BLCA (r = 0.754). The adjusted BLCA HR falls to 1.174 (0.919–1.499), p = 0.199. The corresponding HRs in PAAD and MESO are 1.554 (1.047–2.306) and 1.515 (1.081–2.123). Correlated predictors widen intervals and change the question being estimated.
* **Time dependence.** A score test for a coefficient varying with log event time gives nominal p = 0.0146 for INHBA in the original PAAD model and p = 0.0882 jointly for all terms. We computed the score under the constant-coefficient model and removed the information attributable to main effects. A post hoc 12-month split yields PAAD HRs 1.200 (0.835–1.722) through month 12 and 1.481 (1.071–2.048) thereafter. Corresponding CPTAC estimates are 1.247 (0.908–1.711) and 1.020 (0.730–1.424). The later interval is conditional on ongoing follow-up and survival past month 12. The split is descriptive. It establishes neither a change point nor a difference between cohorts.

## Frozen-coefficient transfer

We refitted comparable models on TCGA PAAD only. For each model we froze coefficients, training means and the Breslow baseline hazard before predicting CPTAC survival. The precomputed INHBA z values were used without rescaling. This design tests transport of the fitted coefficients on existing cohort-level scales. A future individual patient assay would require a locked normalization reference. The published CPTAC five-fold C of 0.5073 uses internal refitting and answers a different question.

| External assessment | Age | Age + INHBA | Paired difference (95% bootstrap CI) |
|---|---:|---:|---:|
| Harrell C, higher is better | 0.5203 | 0.5519 | +0.0316 (−0.0463 to +0.1100) |
| 12-month Brier score, lower is better | 0.2379 | 0.2359 | −0.0021 (−0.0157 to +0.0118) |
| 18-month Brier score, lower is better | 0.2667 | 0.2706 | +0.0038 (−0.0181 to +0.0257) |

Adding INHBA to age and KRAS changes C by +0.0351 (−0.0323 to +0.1045). The external Cox slope for the age plus INHBA linear predictor is 0.211 (−0.277 to 0.699), with 1 the ideal. This slope is a diagnostic only. Predictions were left unchanged.

* Harrell C counts strictly earlier observed deaths against later follow-up and gives half credit for tied predictions.
* Brier scores use inverse probability of censoring weights. We estimate censoring by Kaplan–Meier in the evaluation cohort and in each resample, just before each death or through the prediction horizon. Marginal weighting assumes independent censoring. The training Kaplan–Meier survival alone yields Brier scores of 0.2360 and 0.2509 at 12 and 18 months.
* Percentile intervals use 5,000 paired bootstrap resamples of CPTAC patients, seed 20261231. Training estimates and supplied z values remain fixed. These intervals condition on this training sample and exclude uncertainty from marker selection and batch preprocessing.
* The external data were already examined in the archived work. This retrospective exercise cannot substitute for a prospectively specified evaluation in an untouched cohort. Future studies should report eligibility, assay calibration, stage, treatment and follow-up, then evaluate discrimination, calibration and clinical utility against a credible clinical baseline. See the [REMARK reporting recommendations](https://journals.plos.org/plosmedicine/article?id=10.1371%2Fjournal.pmed.1001216) and [Riley et al. on external validation](https://www.bmj.com/content/384/bmj-2023-074820).

## Output guide

| File | Contents |
|---|---|
| [cohorts.csv](cohorts.csv) | Counts, coding distributions and expression correlations |
| [cox.csv](cox.csv) | All fitted coefficients, Wald intervals, adjusted p values and time diagnostics |
| [logrank.csv](logrank.csv) | Two-group tests with risk-set variances and BH values |
| [meta.csv](meta.csv) | Three pancreatic fixed-effect summaries |
| [time_split.csv](time_split.csv) | Exploratory early and late interval fits |
| [transfer.csv](transfer.csv) | Concordance, Brier scores, survival estimates and paired intervals |
| [transfer_slopes.csv](transfer_slopes.csv) | Training coefficients and external slope diagnostics |
