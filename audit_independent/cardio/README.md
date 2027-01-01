# A5 audit of heart rhythm, gait and the surrogate control

**The nonlinear features do not show a robust improvement over the reference features.** A classifier trained on ten records reached a heart failure AUC of 0.781 on 83 records from two other databases. Adding the Monolithe features yielded 0.754. The difference is uncertain. A simple measurement artifact separates all ten training subjects. These post hoc analyses support further methodological tests only.

## What changed

The release refits its models within the 83-record dataset, leaving one subject out each time. It evaluates the method in new data. To test transfer of actual coefficients, this audit estimates all scaling and coefficients in the 10 A5b records only, then scores all 83 A5d records without refitting. Both datasets have already been examined. This is a retrospective sensitivity analysis.

**A5b → A5d results.** The first analysis follows the available release windows, with three 400-beat windows per training subject and the first 400 beats per test subject. The two interval columns show 95% bootstrap percentile ranges for paired AUC differences.

| Comparison | AUC | Reference AUC | Difference | Resample test subjects | Resample both cohorts and refit |
|---|---:|---:|---:|---:|---:|
| Lin + Mono vs Lin | 0.754 | 0.781 | −0.027 | [−0.113, 0.051] | [−0.142, 0.111] |
| Lin + C7/C8 vs Lin | 0.689 | 0.781 | −0.092 | [−0.162, −0.029] | [−0.276, 0.029] |
| Mono vs two entropies | 0.710 | 0.501 | +0.209 | [0.052, 0.363] | [−0.073, 0.384] |

The bootstrap resamples whole subjects within each class, using the same draws across models. There are 10,000 test-only draws and 5,000 joint draws. Joint draws carry all three training windows together. Five training subjects per class limit coverage, even with thousands of draws. All intervals are exploratory, conditional on the sampled databases and feature extractions, without multiplicity adjustment.

**Window sensitivity.** With one window per person in each dataset, Lin reached 0.810 and Lin + Mono reached 0.752. With three windows per person and mean test probability, Lin reached 0.830 and Lin + Mono reached 0.836. Removing the duplicate lag-1 predictor reduced this last combination to 0.816. All windows start at offsets 0, 600 or 1200 within the archived 2,000-beat slices.

## Two measurement checks

1. **Acquisition resolution.** We measured the fraction of the first 400 RR intervals more than 0.501 milliseconds from the nearest multiple of 1/128 seconds. This tolerance accommodates rounding to milliseconds. The fraction was 70–99.75% for all five training cases and zero for all five training controls. Its AUC was 1.000 in A5b and 0.500 in A5d, where every fraction was zero. PhysioNet documents the [A5b source databases](https://physionet.org/content/chaos-heart-rate/1.0.0/) and [250 Hz acquisition for the CHF source](https://physionet.org/content/chfdb/1.0.0/). The external [29 heart failure records](https://physionet.org/content/chf2db/1.0.0/) and [54 sinus rhythm controls](https://physionet.org/content/nsr2db/1.0.0/) share a 128 Hz grid. In A5d every case comes from one database and every control from another. Disease and source effects cannot be separated here. The probe demonstrates the opportunity for confounding. It does not establish that a fitted predictor uses the artifact. The four source datasets differ and cross-database subject identities cannot be independently linked.
2. **Simulation sensitivity.** Re-extracting the same 30 training windows with a different random stream for the 39 null samples changed C7/C8 alone from 0.326 to 0.683 on the unchanged test features. The deterministic Lin and Mono AUCs were stable. Rounding the training intervals to the 128 Hz grid with that same new stream yielded 0.665 for C7/C8 and 0.769 for Mono. The grid operation is a perturbation, not a reconstruction of the original acquisition. Two random streams cannot characterize the full simulation error. A future study should assess stability across many seeds and larger null samples before choosing a model.

## Within-dataset validation

Leave-pair-out fits a new model for each positive–negative pair after excluding both people. The two predictions used in each comparison therefore share the same fitted model and training prevalence. This avoids comparing probabilities across folds with different prevalences, a concern with pooled leave-one-out AUC in small samples. [Airola et al., 2009](https://proceedings.mlr.press/v8/airola10a.html)

| Task | Records | Lin | Lin + C7/C8 | Lin + Mono |
|---|---:|---:|---:|---:|
| A5b heart failure | 10 | 0.840 | 0.560 | 0.760 |
| A5b atrial fibrillation | 10 | 1.000 | 1.000 | 1.000 |
| A5c Parkinson disease | 31 | 0.846 | 0.833 | 0.775 |
| A5c Huntington disease | 36 | 0.888 | 0.872 | 0.831 |
| A5c amyotrophic lateral sclerosis | 29 | 0.904 | 0.889 | 0.885 |
| A5c any of these three conditions | 64 | 0.895 | 0.885 | 0.840 |
| A5d heart failure | 83 | 0.802 | 0.798 | 0.766 |

The A5b comparison uses only the first window per subject. Gait comparisons share the same 16 controls from [PhysioNet gaitndd](https://physionet.org/content/gaitndd/1.0.0/). The combined row reuses those participants. Pairs share training subjects and are dependent. No independent-pair confidence interval is implied.

**Demographic imbalance matters.** The Parkinson group averaged 66.8 years and controls averaged 39.3 years. Age and recorded sex alone achieved AUC 0.913 for Parkinson disease and 0.897 for amyotrophic lateral sclerosis. In the Parkinson comparison, adding Lin gave 0.917 and further adding the nonduplicated Mono columns gave 0.883. These small case–control datasets cannot establish that a classifier will discriminate the conditions in a population with different demographics. The additional Demo rows in the CSV use age and recorded sex for gait and age alone for A5d, since sex is missing for 21 of the 29 heart failure cases.

## Control and multiplicity audit

The [BIDMC recordings](https://physionet.org/content/bidmc/1.0.0/) include both PLETH and lead II ECG. The released A5a patient key includes the channel, splitting two channels of one recording across training and test. Grouping by the six recording IDs gives AUC 0.569 for Lin, 0.910 for Lin + Mono and 0.903 for Lin + the two entropies. This task distinguishes observed segments from synthetic surrogates. All 12 pairs differed in spectral entropy by more than 1e−10.

We jointly exchanged the real and surrogate labels for both channels of each recording, refitting both models under each of the 64 patterns. Two patterns yielded a difference at least as large as observed. This diagnostic assumes exchangeability under the swap null, which is uncertain for generated surrogates. It tests a different null from equal performance of two models. The published adjusted value of 0.020 belongs to the original grouping.

The released code applies Benjamini–Hochberg separately to four sets of ten discovery comparisons. It then reports each of four A5d contrasts as a single test. Applying one four-test family to the reported A5d values yields 0.341 for Lin + Mono vs Lin and 0.820 for Lin + C7/C8 vs Lin. Both comparisons with the two entropies yield 0.008. This arithmetic check cannot validate the input tail probabilities. The released bootstrap holds cross-validated scores fixed, uses 500 draws and floors small values near 0.002. It omits uncertainty in model training.

## Reproduce

From the repository root, with the release data, results and Python dependencies installed, run

```sh
python -B audit_independent/cardio/audit_a5.py
```

- [Transfer results](frozen_transfer.csv) include every scenario and paired difference. Each scenario name gives training and test window counts. The reseed and grid scenarios recompute the training features.
- [Pair-out results](pair_out.csv) include pooled leave-one-subject-out AUC for comparison.
- [Checks and joint intervals](control_checks.json) include the six-record control, source counts and grid diagnostic.

The script uses the released A5 features for the main analyses, checks RR slice means, and calls the original feature extractor for additional windows and perturbations. It independently fits logistic regression by Newton iteration with training-set standardization, an unpenalized intercept and an L2 penalty of half the squared slope norm added to the summed log loss. AUC counts ties as half and retains score direction. No threshold was tuned. Random seed 420217 drives test resampling and the extra feature streams, with 420218 for joint resampling.

Lin denotes the repository baseline of mean, coefficient of variation, lag-1 correlation, spectral entropy and CUSUM. In the surrogate control variance replaces mean and coefficient of variation. NL2 uses sample and permutation entropy. C78 uses the two conditional distance features. Mono uses seven released features, including lag-1 again. Under L2 regularization the duplicate changes the effective penalty. The unique variant retains lag-1 only once.

The next informative evaluation would use an untouched cohort with cases and controls from each recording site, the same equipment and preprocessing, a fixed window rule, and a single predefined incremental comparison against a competitive baseline. AUC alone cannot establish calibration, diagnostic utility or treatment benefit.
