# What TLog v2.22.0 tests

**The release reproduces a collection of software checks, signal comparisons and observational summaries. The link between its mathematical flow and clinical outcomes remains untested.** This audit covers the mathematical archive, modules 0, A1–A4, the A5a signal control, B and C. The companion cardiac and survival reviews address predictive performance and outcome models.

The scientific baseline is [10e9d60](https://github.com/FindPrint/tlog-scientific-v2.18/tree/10e9d601cba6875623afbab882cc72b6d914ca79). The historical baseline is [081cea8](https://github.com/FindPrint/theoreme-tlog-archive/tree/081cea8bef562e988782c4854aeb471bd650396b). All new sensitivity analyses were developed after seeing the original results. They are exploratory.

## Reproduce this review

From the scientific repository with the release dependencies installed, run

~~~sh
python -B audit_independent/foundations/check.py
~~~

The script reads the existing release data, source files and results offline. It writes [checks.json](checks.json) only. To write elsewhere, add `--output PATH`. Floating-point details can vary with platform and library version. See [the script](check.py) for the exact definitions. The optional historical comparison requires both a local copy of the archive repository and the original ZIP. The paths below assume sibling directories.

~~~sh
python -B audit_independent/foundations/check.py --archive ../theoreme-tlog-archive --source-zip "../Archive/ThéorèmeTlog.zip"
python -B ../theoreme-tlog-archive/scripts/verify_archive.py
python -B monolithe/Monolithe_2_17_0_Theoreme_Tlog.py --verify
python -B monolithe/Monolithe_2_17_0_Theoreme_Tlog.py --selftest
~~~

**Historical integrity.** The local archive matched 26/26 manifest entries. All 19 payloads matched the ZIP as a multiset of content hashes. The scientific copy of the monolith has the expected archived SHA-256 beginning with `dab8ea82`. Its internal seal check returned `NON_VERIFIE`, and its standalone self-test returned exit code 1 with 27/28 checks passing. Only `verify_propre` failed. The archive verifier checks the archived file hash and reports the seal separately. These facts can coexist with a passing pipeline test suite. The cause and extent of the discrepancy with the original seal remain unknown. Preserve the existing bytes and seek the original sealed source for a comparison.

## Mathematical findings

The archived formal note, *Formalisation du paramètre de tension logarithmique Tlog*, version 2.16.2, pp. 1–3, is the source of the three statements. The [source code](../../monolithe/Monolithe_2_17_0_Theoreme_Tlog.py) implements version 2.17.0.

### 1. Uniqueness needs one additional hypothesis

The note requires continuity in scale $b$ and states A3 as addition in the centered variable $D-R$. The proof additionally invokes continuity or local monotonicity in $D$. **Add continuity of $D\mapsto F(e,D)$ at $R$** to the statement, or explicitly assume real affinity. The corrected proof is short.

For each fixed $D$, the continuous additive function $t\mapsto F(e^t,D)$ equals $t F(e,D)$. Set $h(x)=F(e,R+x)$. A3 makes $h$ additive. Continuity at zero extends $h(q)=sq$ from rational numbers to real numbers, giving $F(b,D)=s(D-R)\ln b$. Without this extra regularity, take a basis of the reals over the rationals containing $1$ and $\sqrt{2}$. A rational-linear map with $h(1)=s\ne0$ and $h(\sqrt{2})=0$ gives a counterexample via $F(b,D)=h(D-R)\ln b$.

The monolith describes dimension additivity at line 17042, then tests inversion of scale under the name A3 at line 17068. The new script tests the actual dimension identity on 96 examples with maximum absolute residual $2.67\times 10^{-15}$ or less. A finite grid checks the implemented formula. The proof above addresses uniqueness.

**Support matters.** With $s>0$ and $b>1$, a genuine upper bound $D\le R$ implies $T_{\log}\le0$. Equality is possible at the endpoint. With range $[1,2]$ and $R=D=2$, the software declares a strictly negative sign and computes zero. A negative slope reverses the inequalities. Also, three of the ten bridge rows report Higuchi estimates above 2, specifically 2.0406, 2.0791 and 2.0033. The theoretical range of an ideal dimension requires a separate check against the implemented finite-sample estimator. None of these three values exceeds 4. Dividing by $\ln b$ removes explicit scale dependence for fixed $D$ but cannot remove sample-size bias in an estimated $D$.

### 2. A scalar average can erase differences

For $k\ge2$ the averaging map has rank one and nullity $k-1$. A vector with first coordinates $\sqrt{k/2}$ and $-\sqrt{k/2}$ and all other coordinates zero has zero mean and unit root-mean-square length. Scaling this vector gives any required separation with unchanged mean. This is an existence result on the entire vector space. Whether observed systems populate such pairs is a separate question. The reported loss ratio 0.5772 describes an example comparing a persistent AR(1) process with a logistic map, using six components. It does not quantify patient information loss. The ratio also needs an explicit convention for an exactly zero difference vector.

### 3. The flow is conditional on the chosen differential equation

Write $k=s(R-D)$ and $\ell=\ln(b/b_0)$. For $u_0,a,s>0$, the equation $u'=ku-au^2$ becomes $(1/u)'=-k/u+a$. Its solution tends to zero exponentially in $\ell$ for $k<0$, decays as $1/(a\ell)$ for $k=0$, and tends to $k/a$ for $k>0$. On the positive half-line the first two regimes have the same limiting equilibrium and distinct rates. The full real-valued system has two equilibrium branches exchanging stability.

The release checks its analytic formula numerically, with reported RK4 discrepancy about $2.47\times 10^{-9}$. The [bridge](../../src/tlog_monolithe_bridge.py#L174) compares two formula implementations at 25 scale-dimension pairs. [The theorem output](../../results/volet0_theoreme_tlog_monolithe.json) contains a null out-of-sample flow validation field. No held-out patient trajectory test of this equation appears there. The survival route at line 13666 fits time-to-event models through separate code. Neither a Cox coefficient nor an anchor-based classifier tests a universal reference at $R=4$.

**Numerical stress test.** At $b=2$, $D=4-1.5\times10^{-12}$ and the remaining defaults, the monolith yielded 0.1870354221 against 0.1870356749 from a 60-digit calculation using the same floating-point inputs. Absolute error was $2.53\times10^{-7}$ on this machine. Around zero, replace subtraction of nearly equal exponentials with `expm1` in the next version. This matched the reference to displayed precision in this case. No downstream cancer outcome effect is inferred from this edge case.

## Signal studies

| Component | Observation | Interpretation |
|---|---|---|
| [A1](../../results/voletA1_physionet_bidmc_reel.csv) | 42 series from 12 people. The stationarity flag fires in 15 of 24 low-rate series. | Channel counts are repeated measurements. The flag is a diagnostic heuristic. |
| [A2](../../results/voletA2_ablation_lopo_bidmc.csv) | 6 people contributed the waveforms and 12 contributed the numerical channels. All four reported improvement intervals include zero. | The task distinguishes channels. It has no disease endpoint. |
| [A3](../../results/voletA3_ablation_lopo_neurodegeneratif.csv) | 64 participants, including 16 shared controls. Parkinson, Huntington and ALS analyses reuse controls and explore several baseline sets. | Patient-level exclusion is useful. Age distributions differ markedly and the bootstrap resamples existing predictions without refitting. |
| [A4](../../results/voletA4_synthetique_multimaladies.csv) | 30 simulations per process. C7 rejects 11/30 stationary AR(1) runs, while C8 rejects 0/30. | C7 uses Gaussian white noise as its reference. AR(1) is outside that null. C8 uses approximate spectral surrogates. These counts establish neither clinical sensitivity nor general type-I error control. |

A1–A4 use the [six compact descriptors](../../src/tlog_longitudinal.py#L120). The bridge checks direct agreement on confinement, lag-one correlation and variance. Four other compact components are proxies. C7 and C8 compute tail ranks using subtly different reference sizes for observations and pseudo-observations. The combined statistic pairs independent white-noise draws with data-conditioned surrogates by row. Its joint null distribution needs its own calibration. With 49 surrogates, the attainable rank threshold at nominal 0.05 is 0.04. The [synthetic control AUC](../../src/run_all.py#L254) is set to 0.5 by code.

### New sensitivity analysis of gait

The [released features](../../results/voletA3_physionet_gaitndd_64patients.csv) contain one row per participant. Mean ages are 39.3 years in controls, 66.8 in Parkinson disease, 46.7 in Huntington disease and 55.6 in ALS. For each case-control pair, fit a single model excluding both participants, then score whether the case ranks above the control. Ties earn half a point. This avoids comparing scores from fits with different class counts. All continuous inputs are standardized in training. Logistic regression minimizes the sum of negative log likelihoods plus half the squared slope norm. The intercept has no penalty. The independent Newton solver checks convergence on every fit.

| Cases versus the same 16 controls | Age only | Stride CV only | Base | Base + C7/C8 | Age + base | Age + base + C7/C8 |
|---|---:|---:|---:|---:|---:|---:|
| Parkinson disease, 15 | 0.888 | 0.950 | 0.846 | 0.817 | 0.896 | 0.867 |
| Huntington disease, 20 | 0.656 | 0.981 | 0.888 | 0.884 | 0.859 | 0.853 |
| ALS, 13 | 0.762 | 0.851 | 0.904 | 0.942 | 0.889 | 0.957 |
| Any of the three, 48 | 0.757 | 0.936 | 0.895 | 0.897 | 0.876 | 0.902 |

CV is the coefficient of variation. The base model uses mean, CV, lag-one correlation, spectral entropy and maximum CUSUM. C7/C8 adds the two raw distances from A3. The estimates are internal AUCs under leave-pair-out validation. The 208 ALS comparisons involve only 29 people. Pairs share participants and training samples, so a binomial confidence interval across pairs would be misleading. This is a post hoc sensitivity check. The ALS difference is a reason to test a locked classifier in an independent cohort with comparable age distributions. It is insufficient to claim clinical accuracy. For all diseases pooled, stride CV alone ranked cases better than either multivariable model with added distances.

### A5a spectral control

The script recreates the 27 surrogate pairs using the [release random stream](../../src/tlog_nonlinear_benchmark.py#L212) and checks the reported spectral entropy of every surrogate to within $10^{-10}$. All sorted time-domain values match exactly. The non-DC Fourier magnitudes differ. For each pair the diagnostic is the Euclidean error of the one-sided Fourier magnitude vector divided by its original Euclidean norm, with the zero-frequency term dropped.

| Source | Pairs | Median relative spectral error | Range |
|---|---:|---:|---:|
| BIDMC | 12 | 5.00% | 1.18–18.73% |
| Cardiac RR | 15 | 3.32% | 1.85–16.87% |

This establishes approximate spectral matching. It leaves open the possibility that some discrimination reflects spectral mismatch. The 12 BIDMC pair labels encode channel as well as person. Six people contributed two channels each. A defensible positive control holds out both channels together and reports residual spectra. [The release table](../../results/voletA5_banc_nonlineaire_4bras_complet.csv) also shows 0.9167 for the BIDMC baseline plus the two entropy features versus 0.8889 for baseline plus the monolith features. The published p-value for the latter compares it with the smaller baseline.

## Cancer datasets and evidentiary limits

### B. Probe selection changes the rank

The [GSE71989 table](../../data/omics_package/gene_diff_ranked_with_symbols.csv) contains 54,675 precomputed probe contrasts and 20,684 nonempty distinct symbol strings after trimming. Three probes annotated INHBA give +6.258713, +4.446851 and +0.372154. Applying the same rule to every symbol gives the following descending ranks.

| Probe aggregation | INHBA contrast | Rank |
|---|---:|---:|
| [Largest absolute contrast](../../src/tlog_omics_invariant.py#L183), preserving its sign | +6.259 | 1 |
| Median | +4.447 | 8 |
| Mean | +3.693 | 24 |

The positive direction is consistent here. The first-place ranking depends on aggregation. The supplied table lacks the sample matrix needed to estimate between-person uncertainty or adjust for tissue composition. A sensitivity analysis across probe summaries cannot recover those quantities.

The [paired GSE75741 audit](../../src/tlog_omics_invariant.py#L230) detects sorting by absolute difference and correctly illustrates why apparent time dependence is unreliable. Its four input vectors each have a single value column. Pairing cannot be verified by probe ID from those files. The [sign permutations](../../src/tlog_omics_invariant.py#L268) exchange gene-level rows, which are not independent experimental units. The two variance p-values reported as 0.005 reach the 1/201 simulation floor. They do not establish replication across biological samples or patients. The release describes these samples as a breast cell line. Keep that analysis separate from pancreatic tissue evidence.

### C. The summary tables require their own provenance

* **Cohort counts.** Nine aggregate rows sum to 3,993 profiles. The release reads a precomputed JSON summary. It cannot establish participant uniqueness across the survival and genomic tables. Do not add the two totals.
* **Prioritization.** The [tier function](../../src/tlog_therapeutic_audit.py#L26) assigns several categories and rationales directly by gene name. A pancreas tissue name filter underlies the pancreatic dependency summary. The code supplies no patient-level adverse-event comparison, healthy-tissue safety experiment or treatment benefit estimate. Treat these labels as author judgements and remove claims that toxicity or safety is proven.
* **Registry coverage.** The [table](../../results/voletC_clinical_trials_pdac_mtap.csv) contains 81 query-study rows covering 67 distinct trial identifiers. One [snapshot](../../data/biomed_evidence/ct_pdac_kras_recruiting.json) stores 30 of 62 advertised studies and has a next-page token. The [export](../../src/tlog_therapeutic_audit.py#L239) keeps at most four intervention names per row. The [zero-trial statement](../../src/tlog_therapeutic_audit.py#L301) appears as literal prose. The release does not compute an exhaustive intersection. These observations apply only to the bundled snapshots. An updated registry claim would require dated queries, complete pagination, alias mapping and manual adjudication.
* **Source records.** All ten requested ChEMBL identifiers were present in their snapshot files. The [fallback](../../src/tlog_therapeutic_audit.py#L181) would choose the first returned record if an identifier were absent. Fail explicitly on mismatch in future releases.
* **Structure.** The [pipeline](../../src/run_all.py#L394) reads a summary JSON. Its reproduction command does not recompute the distances from raw coordinates. Geometry alone cannot establish therapeutic synergy, exposure, safety or clinical benefit.

### Reproducibility priorities

1. Keep archival integrity, mathematical proofs, software checks, empirical validation and clinical evidence as separate status fields. Pin versions for reference outputs and use explicit numerical tolerances for cross-platform checks.
2. Publish the extraction and transformation code, dated queries, input versions and exclusions for all cohorts. The [bundled downloader](../../data/download_data.py) downloads selected BIDMC and gait files and prints references for other sources. Offline replay and independent source reconstruction are different milestones.
3. If the intended scientific claim concerns the flow equation, define measurable scale, dimension and response variables before inspecting outcomes. Use a disjoint holdout and compare a locked flow model with simpler alternatives. A survival analysis from the same executable answers a different research question.
