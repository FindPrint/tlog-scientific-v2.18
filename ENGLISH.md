# T_log Scientific Pipeline — Research Reference `v2.24.1` (English Overview)

[![CI Reproducible Pipeline](https://github.com/FindPrint/tlog-scientific-v2.18/actions/workflows/ci.yml/badge.svg)](https://github.com/FindPrint/tlog-scientific-v2.18/actions/workflows/ci.yml)
![Version](https://img.shields.io/badge/version-2.24.1-blue)
![Monolithe](https://img.shields.io/badge/Monolithe-2.17.0_intact-green)
![License](https://img.shields.io/badge/license-MIT-lightgrey)

This **corrective software and documentary release `v2.24.1`** preserves `v2.24.0` (`e8ff45d`), `v2.23.1` (`9cf7286`), `v2.23.0` (`ed74c31`), `v2.22.0` (`10e9d60`), and the intact canonical **Monolithe 2.17.0** (`SHA-256 dab8ea82...`). It hardens **H4** identifier validation, clarifies **H3b** comparator wording, separates **H1** primary (`INHBA`) and secondary (`COL1A1`/`POSTN`) external feasibility populations (adding an unsent APGI Markdown draft), adds the **H5 Gate 0** spatial-scale note with an exact-rational `16×16` counterexample, and synchronizes release/citation metadata to **`2.24.1`**.

> **Bottom line (No Clinical Cure or Forecasting Superiority Established)**
> - **Pancreatic cancer (`E-MTAB-6134`, `n = 284` complete / `309`, `177` OS deaths; held-out `Belgium` `n = 79`, `57` OS deaths including `19` by 12 months; canonical complete EBI `258 MB` matrix with `5/5` `COL1A1` probes)**: `INHBA` correlates strongly with the independent `COL1A1/POSTN` stroma proxy (`r = 0.7490`; `0.7416` on the truncated `4/5` `v2.23.0` file). Additional prognostic/predictive utility beyond clinical covariates and stroma remains **not demonstrated under the conditions studied** (`M1 HR = 0.8923 [0.7027–1.1331], p = 0.3499`; `ΔBrier_12m = −0.00255 [−0.01012, +0.00377]`; exploratory 4-center rotation: `4/4` 95% CIs include `0`).
> - **$T_{\log}$ differential flow (`PhysioNet ltstdb`, `n = 74` eligible 24 h Holters)**: forecasting `4–6 h` future `u(32, 64)` on the 3-lead `s3` acquisition configuration (`n = 14`), the flow (`RMSE = 0.12281`) performs **`+0.01245 [+0.00085, +0.02544]` (`+11.3%` higher error)** worse than linear OLS on the exact same `(D, u(16))` inputs (`0.11035`), and worse than `(age, sex, u(16))` (`0.09730`). Whole-record ischemia discrimination on `s3` is **`not_estimable_single_class`** (`14/14` positive for definitions A, B, and C).
> - **Hardware control (`PhysioNet autonomic-aging-cardiovascular`)**: PhysioNet codes **`0 = men`**, **`1 = women`**. The original `v2.23.0` filter (`Sex == 1`) analyzed **30 women** (`pair-out AUC = 0.3556–0.5289`); `v2.23.1` preserves and relabels women and adds **30 men** (`Sex == 0`, `0.3911–0.6267`). All six AUCs are below `0.70`, which **does not fully exclude hardware bias** (first 15 eligible per device is not strict 1:1 matching).
> - **H2 — timed ST episodes (PhysioNet LTSTDB)**: retrospective exploratory analysis of `80` records, with `79` scored. TLog detected `3/665` evaluable events versus `1/665` for the linear residual; the difference is `+0.30` percentage points in sensitivity (`95% patient-bootstrap CI [0, +0.76] points`). The very low recall and interval including zero do not establish clinical predictive utility. Labels are ECG ST-episode annotations, not myocardial infarction diagnoses. [Full bilingual report](study_c/H2_LTSTDB_TIMED_ST_RESULTS_FR_EN_v2.24.0.md).
> - **H2 closeout in r10.** The [window and alarm audit](study_c/H2_AUDIT_R10_FR_EN.md#english) gives a ceiling of **329/665** with perfect foresight. TLog detected **3/665** with 13 false alerts and the linear comparator **1/665** with 7. The [r9 correction](study_c/H2_R8_COUNTERREVIEW_FR_EN_v2.24.0.md) documents lead times and the active upper bound on `R` in 25/25 fits.
> - **H3 r11 (synthetic simulations).** At the observed time, the flow reconstructs outputs at other scales when its law holds. Its temporal forecast equals persistence in noiseless scenarios, reduces error by `0.00805` under output noise alone and increases error by `0.01923` for the off-model generator. With no effect of `D`, it loses to both the D-free model and OLS. [Plan published before computation, proof, results, limitations and reproduction](study_c/H3_RESULTS_R11_FR_EN.md). No clinical finding or remedy follows.
> - **H3b r12 (matched budget).** With 4,096 training paths per method and 4,096 test paths, forecast anchor extrapolation reduces RMSE by `0.01398` under regular drift and cannot anticipate a break. Under output noise, a generic polynomial augmentation of the shared 14-column history achieves nearly the same RMSE as the alternative TLog augmentation (`Δ = −0.000011 [−0.000026, +0.000004]`; this does not test adding TLog onto `poly3`). [Plan published before computation, code, comparators, intervals and FR/EN results](study_c/H3B_RESULTS_R12_FR_EN.md).
> - **H1 — external feasibility.** The access gate remains open. APGI describes a large tissue and clinical resource with some H&E images, but the linked, independent and authorised H1 sample size is unknown. [Updated access-route review, FR/EN](study_c/H1_EXTERNAL_COHORT_UPDATE_2027_FR_EN.md). No custodian was contacted and no individual data were accessed.
> - **H5 Gate 0 (spatial-scale note).** Proposes multiscale stromal-fraction variance on digitised slides as a falsifiable candidate and proves via an exact-rational `16×16` synthetic mask that spatial geometry alone does not guarantee the four-scale flow identity (`136/15` predicted vs `16` actual). [EN](study_c/H5_GATE_0_EN.md) · [FR](study_c/H5_PORTE_0_FR.md).
> - **Clinical scope.** The analyses establish no cure, diagnostic utility, treatment benefit or general predictive superiority.
> - **Immutable historical references**: [`v2.24.0` (`e8ff45d`)](https://github.com/FindPrint/tlog-scientific-v2.18/tree/v2.24.0), [`v2.23.1` (`9cf7286`)](https://github.com/FindPrint/tlog-scientific-v2.18/releases/tag/v2.23.1), [`v2.23.0` (`ed74c31`)](https://github.com/FindPrint/tlog-scientific-v2.18/releases/tag/v2.23.0), [`v2.22.0` (`10e9d60`)](https://github.com/FindPrint/tlog-scientific-v2.18/releases/tag/v2.22.0), and [`theoreme-tlog-archive` (`081cea8`)](https://github.com/FindPrint/theoreme-tlog-archive) remain untouched.

## Quick Navigation
- **French README**: [`README.md`](README.md)
- **Bilingual research synthesis (`v2.24.0`)**: [`LIVRE_BLANC_TLOG_v2.24.0.md`](LIVRE_BLANC_TLOG_v2.24.0.md)
- **Historical White Paper and corrective erratum (`v2.23.1`)**: [`LIVRE_BLANC_TLOG_v2.23.1.md`](LIVRE_BLANC_TLOG_v2.23.1.md) · [`ERRATUM_ET_VERSIONS_v2.23.1.md`](ERRATUM_ET_VERSIONS_v2.23.1.md)
- **Full Erratum, Version Reconciliation (`v2.22.0 ↔ v2.23.0 ↔ v2.23.1`) & `v2.24.0` Roadmap**: [`ERRATUM_ET_VERSIONS_v2.23.1.md`](ERRATUM_ET_VERSIONS_v2.23.1.md)
- **Protocol Status Note (dated protocol vs public preregistration)**: [`study_b/PROTOCOL_STATUS_v2.23.1.md`](study_b/PROTOCOL_STATUS_v2.23.1.md)
- **Prospective `v2.24.0` Package (H1 Protocol EN/FR, Feasibility & Riley Sizing, TRIPOD+AI, H3 Theory, H4 Data Contract — zero new outcomes opened)**: [`study_c/H1_PROTOCOL_v2.24.0_EN.md`](study_c/H1_PROTOCOL_v2.24.0_EN.md) · [`study_c/H1_FEASIBILITY_AND_SAMPLE_SIZE_v2.24.0.md`](study_c/H1_FEASIBILITY_AND_SAMPLE_SIZE_v2.24.0.md) · [`study_c/H3_SCALE_VS_TIME_THEORY_v2.24.0.md`](study_c/H3_SCALE_VS_TIME_THEORY_v2.24.0.md)
- **Retrospective H2 LTSTDB timed ST episode results & reproduction**: [`study_c/H2_LTSTDB_TIMED_ST_RESULTS_FR_EN_v2.24.0.md`](study_c/H2_LTSTDB_TIMED_ST_RESULTS_FR_EN_v2.24.0.md) · [`study_c/run_h2_ltstdb_timed_st.py`](study_c/run_h2_ltstdb_timed_st.py)
- **H2 r8 counter-review, CSV correction and r9 diagnostics (FR/EN)**: [`study_c/H2_R8_COUNTERREVIEW_FR_EN_v2.24.0.md`](study_c/H2_R8_COUNTERREVIEW_FR_EN_v2.24.0.md)
- **H2 r10 closeout** — [Report and proof](study_c/H2_AUDIT_R10_FR_EN.md#english) · [Script](study_c/audit_h2_ltstdb.py) · [Aggregate results](study_c/design_artifacts/h2_r9_audit.json)
- **H3 r11, proof, simulations, comparator results and reproduction (FR/EN)** — [Report](study_c/H3_RESULTS_R11_FR_EN.md) · [dated plan](study_c/H3_PLAN_R11_FR_EN.md) · [analytic proof](study_c/H3_PROOF_R11_FR_EN.md) · [tests](tests/test_h3_synthetic.py)
- **H3b r12, matched-budget benchmark (FR/EN)** — [Results](study_c/H3B_RESULTS_R12_FR_EN.md) · [plan published before computation](study_c/H3B_PLAN_R12_FR_EN.md) · [code](study_c/run_h3b_matched_benchmark.py) · [tests](tests/test_h3b_matched.py)
- **H1 pancreatic cancer, external feasibility (FR/EN)** — [PRODIGE-24 / PA.6](study_c/H1_PRODIGE24_FEASIBILITY_R11_FR_EN.md) · [updated access routes](study_c/H1_EXTERNAL_COHORT_UPDATE_2027_FR_EN.md) · [unsent APGI request draft](study_c/APGI_FEASIBILITY_INVENTORY_REQUEST_DRAFT_FR_EN.md) · [unsent PRODIGE-24 request draft](study_c/PRODIGE24_FEASIBILITY_INVENTORY_REQUEST_DRAFT_FR_EN.md)
- **H5 Gate 0 (multiscale spatial geometry, FR/EN)** — [EN](study_c/H5_GATE_0_EN.md) · [FR](study_c/H5_PORTE_0_FR.md) · [exact-rational 16×16 counterexample](study_c/h5_gate0_counterexample.py) · [tests](tests/test_h5_gate0_counterexample.py)
- **Exact Git Data Scope & Licenses (`889` historical TCGA/CPTAC rows vs excluded Stage B/C sources)**: [`data/biomed_evidence/DATA_SCOPE_AND_LICENSES.md`](data/biomed_evidence/DATA_SCOPE_AND_LICENSES.md)
- **Theorem ↔ Monolithe 2.17.0 ↔ Code Mapping**: [`TABLE_CORRESPONDANCE_THEOREME_MONOLITHE.md`](TABLE_CORRESPONDANCE_THEOREME_MONOLITHE.md)
- **Independent `v2.22.0` Audit**: [`audit_independent/README.md`](audit_independent/README.md)

## Full Reproduction (Main + Stages B and C)

> **Exact Git Data Scope**: Individual source files for Stage B (`inputs_stage_b/`) and prospective `v2.24.0` (`study_c/`) are strictly excluded from Git. Five historical de-identified public TCGA/CPTAC survival tables (`889` study rows) remain in `data/biomed_evidence/` for `v2.21–v2.23` reproducibility and are documented with sources and reuse terms in [`data/biomed_evidence/DATA_SCOPE_AND_LICENSES.md`](data/biomed_evidence/DATA_SCOPE_AND_LICENSES.md).
```bash
python3 -m venv .venv
.venv/bin/python -m pip install -r requirements.txt
.venv/bin/python -m pip install -e ".[h2]"
sha256sum -c SHA256SUMS.txt
rm -rf results/* && .venv/bin/python reproduce.py && .venv/bin/python -m pytest -v
.venv/bin/python scripts/verify_ci_contract.py --manifest RESULTS_SHA256SUMS_v2.23.0.txt --target-dir results --label MainResults
.venv/bin/python study_b/fetch_stage_b_sources.py
rm -rf study_b/results/* && .venv/bin/python study_b/run_stage_b1_pancreas_emtab6134.py && .venv/bin/python study_b/run_stage_b2_tlog_flow_ltstdb.py
.venv/bin/python scripts/verify_ci_contract.py --manifest STAGE_B_SHA256SUMS_v2.23.1.txt --target-dir study_b/results --label StageB
.venv/bin/python study_c/run_h2_ltstdb_timed_st.py
.venv/bin/python scripts/verify_ci_contract.py --manifest STAGE_C_SHA256SUMS_v2.24.0.txt --target-dir study_c/results --label StageC
.venv/bin/python -B study_c/audit_h2_ltstdb.py --check
.venv/bin/python -B study_c/run_h3_synthetic.py --check
.venv/bin/python -B -m pytest -q tests/test_h3_synthetic.py
.venv/bin/python -B study_c/run_h3b_matched_benchmark.py --check
.venv/bin/python -B -m pytest -q tests/test_h3b_matched.py
.venv/bin/python -B study_c/h5_gate0_counterexample.py
```

## Key Scientific Attribution & Data Licenses
BioStudies/ArrayExpress `E-MTAB-6134` (Puleo et al., *Gastroenterology* 2018, PMID `30165049`), NCBI GEO (`GPL13667`, `GSE71989`, `GSE75741`), PhysioNet (`ltstdb v1.0.0`, `autonomic-aging-cardiovascular v1.0.0`, `BIDMC v1.0.0`, `gaitndd v1.0.0`, `chaos-heart-rate`, `chf2db`, `nsr2db`), cBioPortal TCGA/CPTAC, Open Targets/DepMap, ChEMBL, ClinicalTrials.gov (snapshot `2026-12-31`), and RCSB PDB (`9ZL4`, `8VEY`).
