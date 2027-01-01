# Proposed study decisions • no prospective registration has been filed

## A. Pancreatic cancer

**Question for an independent team.** Among adults with centrally confirmed resected pancreatic ductal adenocarcinoma, does baseline tumor INHBA improve 12-month survival prediction beyond routine pathology and independently assessed stromal content? The current results justify checking specificity, without establishing clinical utility. The [prior activin study](https://pmc.ncbi.nlm.nih.gov/articles/PMC8042028/) already considered stromal and epithelial compartments separately. Bulk RNA, tissue protein and circulating activin must remain separate measurements.

| Decision to freeze before opening a new cohort | Proposed rule |
|---|---|
| Population and outcome | Record date of resection as time zero, death from any cause as event, and last known living follow-up as censoring. Record prior therapy separately. Exclude non-ductal diagnoses and review the submitted specimen. Publish a flow table. |
| Sampling | One eligible assay per patient according to a fixed quality rule. Check cross-cohort duplicates under authorized governance. Reserve entire centers and a later calendar period. Do not use any cohort from this audit as a confirmatory test set. |
| Clinical reference | Predefine age, recorded sex, nodal status, tumor size, grade, resection margin, pretreatment and site handling. Align staging editions. Use only information available at the intended prediction time. |
| Tissue reference | Add a blinded, independently assessed stromal fraction or tissue cellularity measure. Evaluate the continuous marker after that adjustment. Calibrate the assay in development data only. Freeze preprocessing, missing-value handling, coefficients and baseline hazard. |
| Primary comparison | Paired difference in 12-month inverse-censoring-weighted Brier score between the augmented and tissue-reference models. Lower is better. Define a clinically worthwhile reduction and its precision with clinical partners before enrollment. Determine the required sample from event frequency, censoring and that precision. No numerical threshold is selected from the current results. |
| Evaluation | Prespecify censoring assumptions and sensitivity to deviations. Report calibration curves, calibration in the large, slope, C with uncertainty, and subject and site counts. Examine non-proportional hazards. For several sites report heterogeneity. Use a paired patient bootstrap accounting for clustering at center level when feasible. |
| Stop criterion | If the confidence interval fails to support the prespecified improvement or calibration is inadequate, do not advance to clinical use. Publish inconclusive and negative findings with the same tables. |

A treatment question needs a separate design. If suitable randomized data are available with baseline measurements, prespecify a treatment-by-continuous-marker interaction, a clinical outcome, adverse events, relevant competing events and absolute effects by marker level. Control multiplicity. A prognostic coefficient alone cannot identify treatment responders. [Early MTAP-selected phase I evidence](https://pubmed.ncbi.nlm.nih.gov/39293516/) addresses a different hypothesis. Clinical care requires an oncology team and up-to-date evidence such as the [NCI PDQ](https://www.cancer.gov/types/pancreatic/hp/pancreatic-treatment-pdq).

## B. A direct test of TLog

The scale, dimension estimator, support, sign convention, reference R, measurement times and outcome must be defined independently of the outcomes before validation. Use genuinely repeated measurements. Do not order genes, patients or tissue sections by outcome and then treat the ranking as elapsed time.

1. Freeze segmentation, scale grid and quality rules. Hold all channels and windows of a participant together. Keep sites and acquisition devices represented in both groups or reserve matched external samples. Include a device-only negative control.
2. Compare a clinical reference, standard signal descriptors, an unconstrained empirical trend, and the proposed TLog model on identical eligible observations. At a fixed scale a linear rescaling of D contains no additional information over D. Test a genuine out-of-sample implication of the flow across scales.
3. Fit all parameters in development data only. Predict reserved follow-up or reserved scales without refitting. Report paired forecast errors, calibration, missing segments, bootstrap uncertainty by participant, and results in individual sites. Check sensitivity to acquisition resolution, time drift and multiple simulation seeds.
4. Declare failure if the proposed relationship does not improve the predefined forecast criterion over simpler comparators or fails outside one acquisition setting. Publish the scope of any positive finding without claiming universality.

## C. Other conditions

Prioritize replication of the MESO INHBA association in an independent mesothelioma cohort with histology, stage and covariates. Separate the MTAP and CDKN2A question and require informative discordant groups. For ALS, an exploratory comparison on 13 cases cannot support a clinical rule. Validate a locked set of features against ordinary stride variability and demographic features on a new age-matched set. Atrial fibrillation, Parkinson disease, Huntington disease and heart failure should each have their own prespecified endpoint. Do not combine the heterogeneous tasks into a universal diagnostic score.

Methodological references include [REMARK](https://journals.plos.org/plosmedicine/article?id=10.1371/journal.pmed.1001216) and [external validation of prediction models](https://doi.org/10.1136/bmj-2023-074820).
