# Table de correspondance explicite — Théorème $T_{\log}$ ↔ Monolithe 2.17.0 ↔ Modules `src/` ↔ Tests & Résultats

Ce document répond à une exigence fondamentale d'auditabilité scientifique : **relier ligne par ligne chaque équation du Théorème $T_{\log}$ à son implémentation exacte dans le Monolithe original (`monolithe/Monolithe_2_17_0_Theoreme_Tlog.py`), aux modules légers de `src/`, aux tests de non-régression automatisés et aux fichiers de résultats vérifiés.**

---

## 1. Architecture unifiée : pourquoi le Monolithe ET les modules sont tous deux présents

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
        │        • Exporte côte à côte les ancres canoniques du Monolithe et les proxies rapides
        │
        ├──▶ [Volets A1–A4] src/tlog_longitudinal.py + src/tlog_ablation_lopo.py
        │        • Ablation LOPO rapide sur 12 patients ICU (BIDMC) + 64 patients neurodégénératifs (gaitndd)
        │        • Pré-blanchiment AR(1), garde de stationnarité, bootstrap patient IC95 %
        │
        ├──▶ [Volet B] src/tlog_omics_invariant.py
        │        • Protège le Monolithe contre l'usage illégitime d'opérateurs temporels sur tableaux omiques
        │        • Garde de tri simple (GSE71989) et apparié |post-pre| (GSE75741) + biologie génique PDAC
        │
        └──▶ [Volet C] src/tlog_therapeutic_audit.py
                 • Traduction biomédicale auditable : TCGA 9 cancers (3 993 patients), Open Targets/DepMap,
                   ChEMBL et ClinicalTrials.gov
```

---

## 2. Table de correspondance complète (Équation ↔ Monolithe ↔ Module ↔ Test ↔ Résultat)

| Concept / Équation du Théorème $T_{\log}$ | Fonction & ligne exacte dans `Monolithe_2_17_0_Theoreme_Tlog.py` | Module `src/` correspondant | Niveau d'équivalence numérique | Test de non-régression (`tests/`) | Sortie vérifiée (`results/`) |
|---|---|---|---|---|---|
| **Théorème 1 — Forme canonique** $T_{\log}(b, D; R, s) = s(D - R)\ln b$ | `tlog_canonique` (L. 16946), `theoreme_tlog_axiomes` (L. 17032) | `tlog_monolithe_bridge.py` (`--theoreme-tlog` + `_modular_tlog`) | **Exacte (`< 1e-12`)** | `test_monolithe_bridge_exact_equivalence` | `volet0_theoreme_tlog_monolithe.json` |
| **Proposition 1a — Densité intensive** $\tau_{\log}(D; R, s) = s(D - R)$ | `tlog_intensif` (L. 16963) | `tlog_monolithe_bridge.py` (`_modular_tau_log`) | **Exacte (`< 1e-12`)** | `test_monolithe_bridge_exact_equivalence` | `volet0_theoreme_tlog_monolithe.json` |
| **Proposition 1b — Garde topologique de support** ($R \notin (d_{\min}, d_{\max}) \Rightarrow$ signe figé sur C2 $[1, 2]$) | `theoreme_tlog_axiomes` (L. 17032, `garde_support_estimateur`) | Exécuté directement via Monolithe CLI `--theoreme-tlog` | **Direct (Monolithe natif)** | `test_monolithe_theoreme_cli_verified` | `volet0_theoreme_tlog_monolithe.json` |
| **Théorème 2 — Non-injectivité de la moyenne** ($\dim \ker M = k - 1$, perte $\rho_{\text{perte}}$ sur C1–C8) | `theoreme_tlog` volet 2 (L. 17871) + `ancres_classes_base` (L. 4888) | Exécuté directement via Monolithe CLI `--theoreme-tlog` | **Direct (Monolithe natif, $\rho_{\text{perte}} = 0.5772$)** | `test_monolithe_theoreme_cli_verified` | `volet0_theoreme_tlog_monolithe.json` |
| **Théorème 3 — Bifurcation transcritique du flot** $\frac{du}{d\ln b} = s(R - D)u - a u^2$ | `flot_bernoulli_exact` (L. 17302), vérification RK4 vs Bernoulli | `tlog_monolithe_bridge.py` (`_modular_bernoulli`) | **Exacte (`< 1e-12`, RK4 `2.47e-9`)** | `test_monolithe_bridge_exact_equivalence` | `volet0_theoreme_tlog_monolithe.json` |
| **Ancre C1 — Confinement** ($-\ln(\sigma_{\text{dernier quart}} / \sigma_{\text{premier quart}})$) | `c1_confinement` (L. 4834, clé `moins_log_ratio_ecart_type`) | `tlog_longitudinal.py` (`tlog_features_6[0]`) | **Exacte (`< 1e-12`) sur 10 séries réelles** | `test_monolithe_bridge_exact_equivalence` | `volet0_correspondance_monolithe_vs_modules.csv` |
| **Ancre C4 — Ralentissement critique (`lag-1`)** | `c4_ralentissement` (L. 4861, clé `lag1`) | `tlog_longitudinal.py` (`tlog_features_6[2]`) | **Exacte (`< 1e-12`) sur 10 séries réelles** | `test_monolithe_bridge_exact_equivalence` | `volet0_correspondance_monolithe_vs_modules.csv` |
| **Ancre C4 — Susceptibilité (variance)** | `c4_ralentissement` (L. 4861, clé `susceptibilite_variance`) | `tlog_longitudinal.py` (`baseline_variance`) | **Exacte (`< 1e-12`) sur 10 séries réelles** | `test_monolithe_bridge_exact_equivalence` | `volet0_correspondance_monolithe_vs_modules.csv` |
| **Ancre C4 — Temps intégré $\tau$** | `c4_ralentissement` (L. 4861, `tau_integre`) | Audit comparatif `tlog_omics_invariant.py` (`legacy_tau_geyer`) | **Documenté** (somme jusqu'au 1er zéro vs paires Geyer ; tous deux sensibles à l'ordre) | `test_monolithe_catches_gse71989_sort_collapse` | `volet0_correspondance_monolithe_vs_modules.csv` |
| **Ancres C2 / C3 / C5 / C6 (Higuchi, TwoNN, Levina-Bickel, SampleEn)** | `ancres_classes_base` (L. 4888, via `batterie_champs`) | **Distinction transparente** : `tlog_features_6` utilise des proxies rapides (`C2_roughness`, `C5_sq`, `C6_asym`, `C6_vol`) pour le LOPO | **Proxies rapides ≠ estimateurs lourds** (exportés côte à côte dans le CSV Volet 0) | `test_monolithe_ancres_cli_on_real_bidmc` | `volet0_correspondance_monolithe_vs_modules.csv` & `volet0_monolithe_ancres_cli_bidmc01_pleth.json` |
| **Espace nul C7 (bruit blanc) & C8 (IAAFT) en Mahalanobis LOO** | Note méthodologique 2.17.0 (`Metrique Vecteur Tension (2).py`) | `tlog_longitudinal.py` (`evaluate_c7_c8_loo`) + `tlog_ablation_lopo.py` | **Même géométrie bloc-diagonale LOO** ($\lambda = 0.20$), appliquée aux 6 proxies rapides | `test_c7_c8_runs_on_white_noise`, `test_lopo_cv_separates_clean_groups` | `voletA1_*.csv`, `voletA2_*.csv`, `voletA3_*.csv` |
| **Garde anti-artefact d'ordre sur tableaux omiques (non temporels)** | Route `--ancres` (exige qualification d'ordre) | `tlog_omics_invariant.py` (`detect_monotonic_sort`, `detect_paired_diff_sort`) | **Extension de sécurité v2.20.0** bloquant le tri simple (GSE71989) et apparié `\|post-pre\|` (GSE75741) | `test_sort_detection_catches_gse71989`, `test_paired_diff_sort_guard_catches_gse75741` | `voletB_omique_comparatif_ancien_vs_invariant.csv` |

---

## 3. Commandes directes pour exécuter le Monolithe 2.17.0 soi-même

```bash
# 1. Vérifier les 3 théorèmes T_log directement depuis le Monolithe original
python monolithe/Monolithe_2_17_0_Theoreme_Tlog.py --theoreme-tlog --enable-theoreme-tlog --mode complet --seed 20261231

# 2. Auditer les routes et le sceau du Monolithe original
python monolithe/Monolithe_2_17_0_Theoreme_Tlog.py --verify

# 3. Exécuter le pipeline unifié complet (Volet 0 Monolithe + Volets A, B, C + tests + SHA-256)
python reproduce.py
```
