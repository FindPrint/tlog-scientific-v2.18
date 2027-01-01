# Prospective Protocol `v2.24.0` — Study H1 Pancreatic Cancer (English Version)

> **Status: PROSPECTIVE DRAFT — FEASIBILITY GATE OPEN (`PROSPECTIVE_DRAFT_FEASIBILITY_GATE_OPEN`, revision `r2`)**  
> **No new survival outcome data have been opened or analyzed; no request has been sent to any data custodian.** Historical results from [`v2.23.1`](../ENGLISH.md) and exploratory sensitivity checks from `TLog_ContreAudit_2231` provide methodological context only and can **never** serve as confirmatory validation.  
> **French protocol**: [`H1_PROTOCOL_v2.24.0_FR.md`](H1_PROTOCOL_v2.24.0_FR.md) · **Feasibility, Power vs Precision & PRODIGE-24**: [`H1_FEASIBILITY_AND_SAMPLE_SIZE_v2.24.0.md`](H1_FEASIBILITY_AND_SAMPLE_SIZE_v2.24.0.md) · **Unsent PRODIGE-24 Inventory Draft**: [`PRODIGE24_FEASIBILITY_INVENTORY_REQUEST_DRAFT_FR_EN.md`](PRODIGE24_FEASIBILITY_INVENTORY_REQUEST_DRAFT_FR_EN.md) · **TRIPOD+AI Checklist**: [`H1_TRIPOD_AI_CHECKLIST_v2.24.0.md`](H1_TRIPOD_AI_CHECKLIST_v2.24.0.md) · **H3 Scale-vs-Time Theory**: [`H3_SCALE_VS_TIME_THEORY_v2.24.0.md`](H3_SCALE_VS_TIME_THEORY_v2.24.0.md).

---

## 1. Primary Scientific Question & Epistemic Scope

> **Among patients undergoing surgical resection for pancreatic ductal adenocarcinoma (PDAC), does a prespecified measure of `INHBA` expression improve prediction of 12-month overall survival beyond clinical covariates and an independently measured histological stromal fraction?**

- **Meaning of "independent"**: measured by a **separate assay modality** from RNA profiling (blinded H&E histopathology review or locked digital pathology segmentation, blinded to survival and RNA). It does **not** imply statistical independence.
- **Strict distinction between two questions (Counter-Audit `v2.23.1`, Section C)**:
  1. **Primary H1 question (`C` vs `B`)**: incremental prognostic value of `INHBA` *beyond* clinical covariates and independently measured histological stroma.
  2. **Secondary distinct question (`C` vs `A` and `D+` vs `A`)**: combined contribution of microenvironment + `INHBA` relative to clinical covariates `A` alone (motivated by the exploratory `TLog_ContreAudit_2231` finding where adding `COL1A1+POSTN+INHBA` to `M0` yielded four small negative point estimates in `E-MTAB-6134` — `−0.00113`, `−0.00192`, `−0.00052`, `−0.00150` — all with 95% CIs including `0` and overlapping training folds).
- **Epistemic boundaries**: This protocol evaluates **observational prognostic prediction**; it estimates **no treatment effect, establishes no cure, and does not prove cellular causality**.

---

## 2. Mathematical Invariance Control (Fundamental Modification of H1)

Let $X$ denote the clinical and stromal covariate matrix and $I$ continuous `INHBA` expression. Forming a linear residual $R = I - \hat{a} - X\hat{b}$ in development and fitting an unpenalized Cox model on $(X, R)$ yields:

$$X\theta + \gamma R = X(\theta - \gamma\hat{b}) + \gamma I - \gamma\hat{a}.$$

Because $-\gamma\hat{a}$ is absorbed into the Breslow baseline hazard $H_0(t)$ and the linear map is invertible, both unpenalized Cox models span the **exact same prediction space**.

- **Automated synthetic verification** ([`v2_24_h1_design_and_invariance.py`](v2_24_h1_design_and_invariance.py) → [`h1_cox_invariance_verification.json`](design_artifacts/h1_cox_invariance_verification.json), zero real patient data):
  - Validation $\max|\hat{S}_{(X,I)}(12\text{m}) - \hat{S}_{(X,R)}(12\text{m})| =$ **`3.33 × 10⁻¹⁶`**.
  - $|\text{Brier}_{12\text{m}}(X, I) - \text{Brier}_{12\text{m}}(X, R)| =$ **`2.78 × 10⁻¹⁷`** (`strict_invariance_verified_1e_11 = true`).
  - **Expected non-equivalence controls**: under $L_2$ ridge penalization ($\lambda = 10$), survival probabilities diverge (`0.0153`); replacing RNA stroma by an independent orthogonal histological fraction $S_{\text{hist}} \notin \mathrm{span}(X)$ substantially changes predictions (`0.2943`).
- **Design rule**: linear residualization is retained strictly as an **automated mathematical invariance check**, whereas the genuine new scientific information in H1 comes from **independent histological stroma $S_{\text{hist}}$** and **untouched external cohorts**.

---

## 3. Prespecified `INHBA` Assay Rule & Analytical Probe Audit

In exploratory leave-one-probe-out checks on historical `E-MTAB-6134` (`GPL13667`), the two `INHBA` probes yielded differing point estimates (`11731496_at` alone: `HR 0.8155 [0.6474–1.0272], p = 0.0833, ΔBrier = −0.00588`; `11746931_a_at` alone: `HR 1.0145 [0.8069–1.2754], p = 0.9019, ΔBrier = −0.00015`; both compatible with the null).

Purely analytical inspection of `NCBI GPL13667` annotations ([`gpl13667_12probes_annotation_qc.json`](design_artifacts/gpl13667_12probes_annotation_qc.json), zero survival data) confirms:
- `11731496_at` is a unique `_at` probeset targeting canonical RefSeq `NM_002192.2` (`ENSG00000122641`, `Hs.583348.1`, `154` sequences);
- `11746931_a_at` is an `_a_at` probeset targeting legacy clone `M13436.1` (`Hs.583348.2`, `5` sequences);
- `11760635_at` (`COL1A1`, recovered in `v2.23.1`) lacks an Ensembl annotation (`---`) in `GPL13667`.

**Prospective assay rule locked prior to outcome access**:
1. **No probe may ever be selected based on historical $p$-value or survival performance.**
2. **Preferred H1 assay**: gene-level RNA-seq quantification for **`ENSG00000122641` (`INHBA`)** as $\log_2(\text{TPM} + 1)$ (or development-frozen VST).
3. If an array platform must be used, probe aggregation (median of unique `_at` probesets mapped to canonical `NM_002192` / `ENSG00000122641`) must be fixed purely from molecular annotation before accessing survival outcomes.

---

## 4. Candidate Models & Statistical Analysis Plan (SAP)

| Model | Predictors | Role |
|---|---|---|
| **A** | Sex, nodal status (`pN+`), tumor stage (`pT3/4`), surgical margin (`R1`), histologic grade (`G2`, `G3`) — matching B1 coding (+ continuous age if present in both splits, fixed before lock) | Clinical continuity reference |
| **B** | **A** + independently measured **histological stromal fraction $S_{\text{hist}}$** | **Primary reference model** |
| **C** | **B** + standardized continuous `INHBA` expression ($\mu, \sigma$ frozen in development) | **Primary candidate model** |
| **D** | **A** + RNA `COL1A1/POSTN` stroma proxy with (`D+`) and without (`D0`) `INHBA` | Secondary bridge to B1 when all 3 genes exist |

1. **Population, time zero ($t_0$), & treatment estimand**:
   - Upfront surgically resected, histologically confirmed ductal PDAC (excluding PNET, acinar, non-invasive IPMN, `R2` resections; documenting adenosquamous cases and neoadjuvant/adjuvant therapy). One index episode per patient.
   - **Time-zero distinction**: in a surgical cohort, $t_0$ is resection date; in an adjuvant randomized trial such as **`PRODIGE-24 / CCTG PA6`**, **survival from randomization** and **survival from surgery** are **not the same estimand** (postoperative selection / immortal time between surgery and randomization). A **single estimand** (`randomization`, `surgery`, or fixed postoperative `landmark`) must be fixed and justified before lock.
   - **Treatment-arm distinction**: prognostic prediction under a given care policy (adjusting/stratifying on adjuvant arm `gemcitabine` vs `mFOLFIRINOX`, raising $p$ to `10`) is **distinct** from a biomarker × treatment interaction (`INHBA × arm`, raising $p$ to `11`), which addresses therapeutic benefit and requires its own protocol and sizing.
2. **Independent histology ($S_{\text{hist}}$)**: Prespecified unit (stromal area / total tumor area $\in [0, 1]$), blinded reading protocol (blinded to survival and RNA), inter-rater reliability (ICC / Bland–Altman), and ungradable-slide rule fixed prior to lock.
3. **Strict separation & zero overlap**: Strictly disjoint development and external evaluation cohorts with automated overlap rejection against all historical datasets (`TCGA-PAAD`, `CPTAC-3`, `E-MTAB-6134`, `GSE85916`, `GSE21501`, `GSE57495`, `GSE62452`, `GSE183795`, `GSE28735`, `GSE71729`, `GSE71989`) via [`h4_data_contract.py`](h4_data_contract.py). All transforms, coefficients, Breslow baseline $\hat{H}_0(12\text{m})$, and missing-data rules frozen in development.
4. **Single primary endpoint**: Paired censoring-weighted (IPCW) 12-month Brier score difference on identical patients:
   $$\Delta\text{Brier}_{12\text{m}} = \text{Brier}_{12\text{m}}(C) - \text{Brier}_{12\text{m}}(B).$$
   Negative values indicate error reduction. Mandatory reporting of deaths $\le 12\text{m}$, survivors $> 12\text{m}$, early censoring $\le 12\text{m}$, tie handling, IPCW weight distribution, and conditional-censoring sensitivity analysis.
5. **Uncertainty & secondary endpoints**: Nonparametric paired bootstrap stratified by center (resample with replacement separately within each center; $B = 5\,000$ draws; fixed seed); re-estimate censoring survival $\hat{G}(t)$ in each draw, keep development models frozen, and use a **two-sided 95% percentile interval** for $\Delta\text{Brier}_{12\text{m}}$ (linearly interpolated $q_{0.025}$ / $q_{0.975}$ quantiles). This interval convention is explicitly set in draft r4; r3 did not specify the interval type. Report valid and failed draws. Secondary metrics (never used to redefine success): calibration slope, 12-month O/E ratio, calibration curve, equal-profile Harrell C, `C` vs `A` and `D+` vs `A` contrasts, and center-specific estimates.
6. **Decision rule, candidate margin $\delta$, & precision vs power**:
   - **Candidate margin justified independently of B1**: **$\delta = 0.010$** on $\Delta\text{Brier}_{12\text{m}}$ (at baseline 12-month Brier $\approx 0.19$ for $S(12\text{m}) \approx 0.72$, $\delta = 0.010$ represents $\approx 5.3\%$ relative Brier Skill Score improvement). **If clinicians do not formally validate $\delta = 0.010$ prior to lock, remove $\delta$ from the decision rule** and report continuous estimation with 95% CIs.
   - **Useful gain supported** iff $\text{CI}_{95\%,\text{upper}}(\Delta\text{Brier}_{12\text{m}}) < -\delta$ **AND** external calibration meets prespecified bounds (`O/E` $\in [0.85, 1.15]$, calibration slope $\in [0.80, 1.25]$).
   - **Minimal useful gain ruled out** if $\text{CI}_{95\%,\text{lower}}(\Delta\text{Brier}_{12\text{m}}) > -\delta$.
   - **Inconclusive** otherwise; any deterioration ($\Delta > 0$) must be reported in full.
   - **Power warning (r3/r4 simulations)**: r3 used Wald intervals; the synthetic r4 audit compares this method with a center-stratified percentile bootstrap that re-estimates $G(t)$. At the `Δ_true = −0.010` boundary, bootstrap Brier false success ranges from `1.6–3.5%` across N. Under `Δ_true = −0.015`, bootstrap power is `11.8%` at `N=309` and `52.6%` at `N=2,500`; under `−0.020`, it reaches `82.7%` at `N=1,500`. `N_val = 350` and `750` remain **exploratory precision floors**, not adequate power. These simulations are conditional on independent censoring, six balanced centers, and frozen development models; they do not establish confirmatory clinical sample size.

---

## 5. Pre-Lock Gate Requirements & Amendment Policy

Before opening any survival outcomes:
1. Name overlap-audited, access-approved development ($N_{\text{dev}} \ge 560$ participants for $p=8$, up to `769` for $p=11$) and external evaluation cohorts meeting explicit **power** targets (not merely exploratory precision floors `350`/`750` — see [`H1_FEASIBILITY_AND_SAMPLE_SIZE_v2.24.0.md`](H1_FEASIBILITY_AND_SAMPLE_SIZE_v2.24.0.md)). **`PRODIGE-24 / CCTG PA6`** (`n = 309` RNA+H&E reported, previously published) qualifies only as a **secondary external validation** if overlap, access, and estimand checks pass.
2. Obtain clinical sign-off on $\delta$ (or remove it), the time-zero/treatment estimand, and calibration bounds.
3. Publish the finalized protocol, data hashes (or independent custodian hashing protocol upon delivery), and H4 validation scripts in a dedicated timestamped, tagged commit (`v2.24.0-protocol-locked`) strictly prior to outcome access.
4. Any subsequent change must be appended as a dated **Amendment** without altering prior tags (`v2.24.0-protocol-draft`, `v2.24.0-protocol-draft-r2`).

---

## 6. Primary Methodological & Cohort References

- Puleo F. et al., *Gastroenterology* 2018; PMID [`30165049`](https://pubmed.ncbi.nlm.nih.gov/30165049/).
- Riley R. D. et al., *Statistics in Medicine* 2019; PMID [`30357870`](https://pubmed.ncbi.nlm.nih.gov/30357870/) (development total participants $n$).
- Riley R. D. et al., *Statistics in Medicine* 2022; DOI `10.1002/sim.9275`, PMID [`34915593`](https://pubmed.ncbi.nlm.nih.gov/34915593/) (precision principles for external validation of survival models).
- GemPred / PRODIGE-24, *Journal of Clinical Oncology* 2024; PMID [`37963313`](https://pubmed.ncbi.nlm.nih.gov/37963313/) (`350` FFPE RNA-seq specimens: `167` gemcitabine, `183` mFOLFIRINOX).
- PANCpAInt / PRODIGE-24, *Journal of Clinical Oncology* 2026; DOI `10.1200/JCO-26-00327`, PMID [`42507965`](https://pubmed.ncbi.nlm.nih.gov/42507965/) (`313` evaluable H&E, `309` RNA+H&E).
- Collins G. S. et al., **TRIPOD+AI**, *BMJ* 2024; DOI [`10.1136/bmj-2023-078378`](https://www.bmj.com/lookup/doi/10.1136/bmj-2023-078378).
- Collins G. S. et al., *BMJ* 2024; DOI [`10.1136/bmj-2023-074820`](https://www.bmj.com/content/384/bmj-2023-074820).
