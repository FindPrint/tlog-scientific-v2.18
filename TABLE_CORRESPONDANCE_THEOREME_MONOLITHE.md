# Table de correspondance explicite — Théorème $T_{\log}$ ↔ Monolithe 2.17.0 ↔ Modules `src/` & `study_b/` ↔ Tests & Résultats (v2.23.0)

Ce document relie **ligne par ligne** chaque équation du Théorème $T_{\log}$, chaque route exécutable du Monolithe original (`monolithe/Monolithe_2_17_0_Theoreme_Tlog.py`) et les deux études de l'**Étape B** (protocole daté `2026-12-31`, erratum `v2.23.1`) aux modules de `src/` / `study_b/`, aux tests de non-régression automatisés et aux fichiers de résultats vérifiés.

> **Distinction méthodologique essentielle** : L'exécution du Monolithe CLI `--survie` (Volet C2) ajuste des modèles classiques de survie (Kaplan-Meier, Log-rank, Cox Efron, Harrell C, Brier IPCW) ; elle constitue une **analyse de survie clinique classique** exécutée via le Monolithe et **non** une validation dynamique du flot $T_{\log}$. Le **test empirique direct du flot différentiel $T_{\log}$** sur trajectoires répétées et horodatées est réalisé séparément dans l'**Étape B2** (`study_b/run_stage_b2_tlog_flow_ltstdb.py`).

---

## 1. Architecture unifiée (Monolithe 2.17.0 au centre des Volets 0, A5 et C2)

```text
Note formelle (3 Théorèmes T_log)
        │
        ▼
monolithe/Monolithe_2_17_0_Theoreme_Tlog.py   (référence canonique intacte, 853 Ko, SHA-256 dab8ea82...)
        │
        ├──▶ [Volet 0] src/tlog_monolithe_bridge.py
        │        • Exécute directement `--theoreme-tlog --enable-theoreme-tlog --mode complet`
        │        • Exécute directement `--ancres` sur vraie série clinique (BIDMC PLETH)
        │        • Prouve l'équivalence numérique exacte (< 1e-12) sur les opérateurs partagés
        │
        ├──▶ [Volets A1–A4] src/tlog_longitudinal.py + src/tlog_ablation_lopo.py
        │        • Ablation LOPO rapide sur 12 patients ICU (BIDMC) + 64 patients neurodégénératifs (gaitndd)
        │
        ├──▶ [Volet A5 + A5d — Option 1 & Répl. ext.] src/tlog_nonlinear_benchmark.py
        │        • Appelle DIRECTEMENT les 7 fonctions canoniques du Monolithe (C1, Higuchi, PermEn, TwoNN,
        │          C4, Levina-Bickel, SampleEn) + FDR Benjamini-Hochberg (m=10 découverte) + réplication externe
        │          cardiologique A5d (chf2db 29 CHF + nsr2db 54 NSR = 83 patients, total 174 sujets humains)
        │
        ├──▶ [Volet B] src/tlog_omics_invariant.py
        │        • Protège le Monolithe contre les tableaux omiques triés (GSE71989 & |post-pre| GSE75741)
        │
        ├──▶ [Volet C] src/tlog_therapeutic_audit.py
        │        • Audit TCGA 9 cancers (N=3 993), Open Targets/DepMap, ChEMBL (recherche stricte KeyError) et ClinicalTrials.gov
        │
        ├──▶ [Volet C2 — Option 2 & Répl. ext.] src/tlog_survival_monolithe.py
        │        • Exécute DIRECTEMENT `Monolithe 2.17.0 --survie` (L. 13666) sur 4 cohortes TCGA (N=755) + CPTAC-3 PDAC (N=134)
        │        • AUDIT INDÉPENDANT `audit_independent/` : sensibilité histologique TCGA+CPTAC & 4 cohortes GEO (N=353)
        │
        ├──▶ [Étape B1 — Protocole daté, erratum v2.23.1] study_b/run_stage_b1_pancreas_emtab6134.py
        │        • Spécificité d'INHBA vs COL1A1/POSTN & VAF sur E-MTAB-6134 (N=309/284, Belgium réservé, correctif equal_profiles, rotation 4 centres)
        │
        └──▶ [Étape B2 — Protocole daté, erratum v2.23.1] study_b/run_stage_b2_tlog_flow_ltstdb.py
                 • `mono.higuchi_fd` + flot de Bernoulli `expm1` sur PhysioNet ltstdb (74 Holters 24h, s2/s3, ischémie .cnt) + contrôle matériel 2 sexes autonomic-aging (30 femmes + 30 hommes)
```

---

## 2. Table de correspondance complète (Équation / Route ↔ Monolithe ↔ Module ↔ Test ↔ Résultat)

| Concept / Équation / Route du Monolithe | Fonction & ligne exacte dans `Monolithe_2_17_0_Theoreme_Tlog.py` | Module `src/` correspondant | Niveau d'équivalence numérique | Test de non-régression (`tests/`) | Sortie vérifiée (`results/`) |
|---|---|---|---|---|---|
| **Théorème 1 — Forme canonique** $T_{\log}(b, D; R, s) = s(D - R)\ln b$ | `tlog_canonique` (L. 16946), `theoreme_tlog_axiomes` (L. 17032) | `tlog_monolithe_bridge.py` (`--theoreme-tlog`) | **Exacte (`< 1e-12`)** | `test_monolithe_bridge_exact_equivalence` | `volet0_theoreme_tlog_monolithe.json` |
| **Proposition 1a — Densité intensive** $\tau_{\log}(D; R, s) = s(D - R)$ | `tlog_intensif` (L. 16963) | `tlog_monolithe_bridge.py` | **Exacte (`< 1e-12`)** | `test_monolithe_bridge_exact_equivalence` | `volet0_theoreme_tlog_monolithe.json` |
| **Proposition 1b — Garde topologique de support** ($R \notin (d_{\min}, d_{\max})$) | `theoreme_tlog_axiomes` (L. 17032, `garde_support_estimateur`) | Direct Monolithe CLI `--theoreme-tlog` | **Direct (Monolithe natif)** | `test_monolithe_theoreme_cli_verified` | `volet0_theoreme_tlog_monolithe.json` |
| **Théorème 2 — Non-injectivité de la moyenne** ($\dim \ker M = k - 1$) | `theoreme_tlog` (L. 17871) + `ancres_classes_base` (L. 4888) | Direct Monolithe CLI `--theoreme-tlog` | **Direct ($\rho_{\text{perte}} = 0.5772$)** | `test_monolithe_theoreme_cli_verified` | `volet0_theoreme_tlog_monolithe.json` |
| **Théorème 3 — Bifurcation transcritique du flot** $\frac{du}{d\ln b} = s(R - D)u - a u^2$ | `flot_bernoulli_exact` (L. 17302), RK4 vs Bernoulli | `tlog_monolithe_bridge.py` | **Exacte (`< 1e-12`, RK4 `2.47e-9`)** | `test_monolithe_bridge_exact_equivalence` | `volet0_theoreme_tlog_monolithe.json` |
| **Ancre C1 — Confinement** | `c1_confinement` (L. 4834) | `tlog_longitudinal.py` & `tlog_nonlinear_benchmark.py` | **Exacte (`< 1e-12`)** | `test_monolithe_bridge_exact_equivalence` | `volet0_*.csv`, `voletA5*.csv` |
| **Ancre C2 — Dimension fractale de Higuchi & PermEn** | `higuchi_fd` (L. 549), `permutation_entropy` (L. 703) | `tlog_nonlinear_benchmark.py` (appel direct Monolithe) | **Direct + exact vs `ancres_classes_base` (`< 1e-12`)** | `test_voletA5_direct_monolithe_anchors_match_ancres_classes_base` | `voletA5_banc_nonlineaire_4bras_complet.csv` |
| **Ancre C3 — Dimension intrinsèque TwoNN** | `two_nn_series` (L. 1058) | `tlog_nonlinear_benchmark.py` (appel direct Monolithe) | **Direct + exact vs `ancres_classes_base` (`< 1e-12`)** | `test_voletA5_direct_monolithe_anchors_match_ancres_classes_base` | `voletA5_banc_nonlineaire_4bras_complet.csv` |
| **Ancre C4 — Ralentissement (`lag-1`, variance, $\tau$)** | `c4_ralentissement` (L. 4861) | `tlog_longitudinal.py` & `tlog_nonlinear_benchmark.py` | **Exacte (`< 1e-12`)** | `test_monolithe_bridge_exact_equivalence` | `volet0_*.csv`, `voletA5*.csv` |
| **Ancre C5 — Dimension intrinsèque Levina-Bickel** | `levina_bickel_series` (L. 1200) | `tlog_nonlinear_benchmark.py` (appel direct Monolithe) | **Direct + exact vs `ancres_classes_base` (`< 1e-12`)** | `test_voletA5_direct_monolithe_anchors_match_ancres_classes_base` | `voletA5_banc_nonlineaire_4bras_complet.csv` |
| **Ancre C6 — Sample Entropy** | `sample_entropy` (L. 1613) | `tlog_nonlinear_benchmark.py` (appel direct Monolithe) | **Direct + exact vs `ancres_classes_base` (`< 1e-12`)** | `test_voletA5_direct_monolithe_anchors_match_ancres_classes_base` | `voletA5_banc_nonlineaire_4bras_complet.csv` |
| **Espace nul C7 (bruit blanc) & C8 (IAAFT) en Mahalanobis LOO** | Méthode LOO bloc-diagonale ($\lambda = 0.20$) | `tlog_longitudinal.py` + `tlog_nonlinear_benchmark.py` (AR(1) conditionnel) | **Même géométrie LOO, comparée aux vraies ancres (Bras 3 vs Bras 4)** | `test_voletA5_all_10_tasks_and_isospectral_positive_control` | `voletA1..A5*.csv` |
| **Route clinique `--survie` (KM, RMST, Log-rank perm., Cox, CV-5 Harrell & Brier IPCW + FDR BH)** | `route_survie` (L. 13666), `_survie_km` (L. 12916), `_survie_logrank` (L. 12991), `_survie_cox` (L. 13033), `_survie_concordance` (L. 13202), `_survie_brier_ipcw` (L. 13239) | `tlog_survival_monolithe.py` (appel subprocess direct `--survie` + FDR BH + méta-analyse PDAC) | **Exécution CLI 100 % native du Monolithe (13 runs : 4 TCGA + CPTAC-3 PDAC externe, `N = 889`)** | `test_voletC2_monolithe_survie_tcga_cptac3_fdr_complete` | `voletC2_monolithe_survie_4cancers_tcga.csv`, `voletC2_monolithe_survie_*pdac*.json` |
| **Stabilité `expm1` & additivité sur $D$ (96 cas)** | Solution de Bernoulli proche du point critique ($D \to R$) + $\sum_i s(D_i - R_i)\ln b$ | `tlog_monolithe_bridge.py` (`_modular_bernoulli`, `_audit_theoreme_precision_et_additivite`) | **Exacte vs Decimal 60 chiffres (`< 1e-12`, additivité `2.66e-15`)** | `test_v223_theorem_expm1_additivity_and_chembl_strict_lookup` | `volet0_theoreme_tlog_monolithe.json` |
| **Garde anti-artefact d'ordre sur tableaux omiques** | Route `--ancres` (exige qualification d'ordre) | `tlog_omics_invariant.py` (`detect_monotonic_sort`, `detect_paired_diff_sort`) | **Extension de sécurité v2.20+ bloquant tri simple et apparié `\|post-pre\|`** | `test_sort_detection_catches_gse71989`, `test_paired_diff_sort_guard_catches_gse75741` | `voletB_omique_comparatif_ancien_vs_invariant.csv` |
| **Étape B1 — Spécificité PDAC multicentrique (`equal_profiles`)** | Cox Efron & Brier IPCW sans fuite multicentrique (`E-MTAB-6134`) | `study_b/run_stage_b1_pancreas_emtab6134.py` | **Protocole daté `v2.23.1` (`N = 284` PDAC, `Belgium N = 79`, `0` égalité brisée)** | `test_v2231_b1_pred_linear_equal_profiles_and_row_permutation_invariance` | `study_b/results/stageB1_emtab6134_summary.json` |
| **Étape B2 — Test empirique direct du flot $T_{\log}$ + ischémie + contrôle matériel 2 sexes** | `higuchi_fd` (Monolithe) + flot `expm1` + comparateurs `OLS_D_u16`/`flow_frozen_T0` + `.cnt` | `study_b/run_stage_b2_tlog_flow_ltstdb.py` | **Protocole daté `v2.23.1` (`ltstdb N = 74`, `aa = 30F + 30H`)** | `test_stage_b_preregistered_emtab6134_and_ltstdb_artifacts` | `study_b/results/stageB2_flow_and_device_summary.json` |

---

## 3. Commandes directes pour exécuter le Monolithe 2.17.0 soi-même

```bash
# 1. Vérifier les 3 théorèmes T_log directement depuis le Monolithe original
python monolithe/Monolithe_2_17_0_Theoreme_Tlog.py --theoreme-tlog --enable-theoreme-tlog --mode complet --seed 20261231

# 2. Exécuter une analyse de survie clinique TCGA PDAC directement avec le Monolithe
python monolithe/Monolithe_2_17_0_Theoreme_Tlog.py --survie --input data/biomed_evidence/tcga_paad_pdac_survival.csv --duree os_months --evenement os_event --groupe group_inhba --id patient_id --covariables inhba_z,mtap_homdel,kras_mut,age --folds 5 --n-perm 199 --exchangeability iid --seed 20261231

# 3. Exécuter le pipeline unifié complet (Volets 0, A1–A5, B, C, C2 + 26 tests + SHA-256)
python reproduce.py
```
