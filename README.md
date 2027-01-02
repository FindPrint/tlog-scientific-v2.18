# T_log Scientific Pipeline — Référence de recherche (`v2.24.1`)

[![CI Reproducible Pipeline](https://github.com/FindPrint/tlog-scientific-v2.18/actions/workflows/ci.yml/badge.svg)](https://github.com/FindPrint/tlog-scientific-v2.18/actions/workflows/ci.yml)
![Version](https://img.shields.io/badge/version-2.24.1-blue)
![Monolithe](https://img.shields.io/badge/Monolithe-2.17.0_intact-green)
![Tests](https://img.shields.io/badge/pytest-128%2F128_passed-brightgreen)
![License](https://img.shields.io/badge/license-MIT-lightgrey)

**English readers**: see **[`ENGLISH.md`](ENGLISH.md)** and the bilingual research synthesis **[`LIVRE_BLANC_TLOG_v2.24.0.md`](LIVRE_BLANC_TLOG_v2.24.0.md)**.

Cette **révision corrective logicielle et documentaire `v2.24.1`** préserve intégralement `v2.24.0` (`e8ff45d`), `v2.23.1` (`9cf7286`), `v2.23.0` (`ed74c31`), `v2.22.0` (`10e9d60`) et le **Monolithe canonique 2.17.0** intact. Elle corrige la validation des identifiants dans le contrat **H4**, précise la formulation des comparateurs alternatifs **H3b**, sépare les populations principale (`INHBA`) et secondaire (`COL1A1`/`POSTN`) de faisabilité **H1** (avec brouillon APGI Markdown non envoyé), introduit la **Porte 0 mathématique H5** (géométrie spatiale multi-échelle + contre-exemple rationnel exact `16×16`) et harmonise les métadonnées de diffusion/citation en **`2.24.1`**.

> **Conclusion claire (aucun remède ni supériorité prédictive démontrés)**
> - **Pancréas (`E-MTAB-6134`, `284` PDAC complets / `309`, `177` décès ; `Belgium` `79`, `57` OS dont `19 ≤ 12 mois` ; matrice EBI canonique complète `258 Mo`, `5/5` sondes `COL1A1`)** : `INHBA` corrèle à `r = 0.7490` (`0.7416` en `v2.23.0` tronquée `4/5`) avec le stroma `COL1A1/POSTN` ; son utilité prédictive additionnelle au-delà de la clinique et du stroma reste **non démontrée dans les conditions étudiées** (`HR = 0.8923 [0.7027–1.1331], p = 0.3499` ; `ΔBrier_12m = −0.00255 [−0.01012; +0.00377]`, rotation exploratoire 4 centres : `4/4` IC95 % incluant `0`).
> - **Flot $T_{\log}$ (`PhysioNet ltstdb`, `74` Holters 24 h)** : en prédiction future `4–6 h` sur la configuration `s3` (`3` dérivations, `n = 14`), le flot (`RMSE = 0.12281`) fait **`+0.01245 [+0.00085; +0.02544]` (`+11.3 %` d'erreur)** face à `OLS_D_u16` (`0.11035`) utilisant exactement les mêmes entrées, et `0.09730` pour `(âge, sexe, u(16))`. L'ischémie sur enregistrement entier est **`not_estimable_single_class`** sur `s3` (`14/14` positifs).
> - **Contrôle matériel (`autonomic-aging-cardiovascular`)** : PhysioNet code **`0 = hommes`, `1 = femmes`**. La sélection originale `v2.23.0` (`Sex == 1`) portait sur **30 femmes** (`0.3556–0.5289`) ; la `v2.23.1` conserve ce groupe réétiqueté et ajoute **30 hommes** (`Sex == 0`, `0.3911–0.6267`). Aucune des 6 AUC ne dépasse `0.70`, sans exclure totalement un biais matériel (non-appariement individuel strict).
> - **H2 — épisodes ST horodatés (PhysioNet LTSTDB)** : étude rétrospective exploratoire sur `80` dossiers, dont `79` scorés. TLog détecte `3/665` événements évaluables contre `1/665` pour le résidu linéaire; la différence est `+0,30` point de sensibilité (`IC95 % bootstrap [0; +0,76]` point). Le faible rappel et l'IC qui inclut zéro ne démontrent pas d'utilité prédictive clinique. Les labels sont des annotations ECG d'épisodes ST, pas des diagnostics d'infarctus. [Rapport détaillé FR/EN](study_c/H2_LTSTDB_TIMED_ST_RESULTS_FR_EN_v2.24.0.md).
> - **Clôture H2 r10.** L’[audit des fenêtres et des alertes](study_c/H2_AUDIT_R10_FR_EN.md) retrouve un maximum théorique de **329/665** avec connaissance du futur. Le modèle TLog détecte **3/665** avec 13 fausses alertes, le modèle linéaire **1/665** avec 7. La [correction r9](study_c/H2_R8_COUNTERREVIEW_FR_EN_v2.24.0.md) documente les délais et la borne active de `R` dans 25/25 ajustements.
> - **H3 r11 (simulations synthétiques).** À l’instant mesuré, le flot reconstruit les sorties aux autres échelles lorsque sa loi est correcte. Sa prévision temporelle égale la persistance dans les cas sans bruit, améliore l’erreur de `0,00805` sous bruit de sortie seul, et la dégrade de `0,01923` pour le générateur hors modèle. Dans le scénario sans effet de `D`, le flot perd contre le modèle sans `D` et l’OLS. [Plan publié avant calcul, preuve, résultats, limites et reproduction FR/EN](study_c/H3_RESULTS_R11_FR_EN.md). Aucun constat clinique ou remède.
> - **H3b r12 (budget apparié).** Avec 4 096 chemins d’entraînement par méthode et 4 096 chemins de test, une ancre extrapolée améliore la RMSE de `0,01398` en dérive régulière et n’anticipe pas la rupture. La base polynomiale générique retrouve presque tout le petit gain d’une régression enrichie par TLog sous bruit. [Plan antérieur au calcul, code, comparateurs, intervalles et résultats FR/EN](study_c/H3B_RESULTS_R12_FR_EN.md).
> - **H1 — étape externe.** La porte d’accès reste ouverte. L’APGI annonce une grande ressource tissulaire et clinique avec quelques images H&E disponibles, mais l’effectif H1 apparié, indépendant et autorisé reste inconnu. [Mise à jour des voies d’accès FR/EN](study_c/H1_EXTERNAL_COHORT_UPDATE_2027_FR_EN.md). Aucun contact ni aucune donnée individuelle n’ont été consultés.
> - **Portée clinique.** Les analyses rapportées ne démontrent ni remède, ni utilité diagnostique, ni bénéfice thérapeutique, ni supériorité prédictive générale.

---

## Pour commencer — Navigation

| Besoin | Document |
|---|---|
| **Lire la synthèse bilingue de référence `v2.24.0`** | 👉 **[LIVRE_BLANC_TLOG_v2.24.0.md](LIVRE_BLANC_TLOG_v2.24.0.md)** |
| **Consulter le Livre Blanc et l’erratum historiques `v2.23.1`** | [LIVRE_BLANC_TLOG_v2.23.1.md](LIVRE_BLANC_TLOG_v2.23.1.md) · [ERRATUM_ET_VERSIONS_v2.23.1.md](ERRATUM_ET_VERSIONS_v2.23.1.md) |
| **Consulter les 9 corrections (`P0–P8`), la réconciliation `v2.22 ↔ v2.23` et la feuille `v2.24.0`** | 👉 **[ERRATUM_ET_VERSIONS_v2.23.1.md](ERRATUM_ET_VERSIONS_v2.23.1.md)** |
| **Programme prospectif `v2.24.0` (H1 protocole FR/EN, faisabilité, TRIPOD+AI, théorie H3, contrat H4)** | 👉 **[study_c/H1_PROTOCOL_v2.24.0_FR.md](study_c/H1_PROTOCOL_v2.24.0_FR.md)** · **[study_c/H1_FEASIBILITY_AND_SAMPLE_SIZE_v2.24.0.md](study_c/H1_FEASIBILITY_AND_SAMPLE_SIZE_v2.24.0.md)** · **[study_c/H3_SCALE_VS_TIME_THEORY_v2.24.0.md](study_c/H3_SCALE_VS_TIME_THEORY_v2.24.0.md)** |
| **Résultats H2 LTSTDB, analyse rétrospective bilingue & reproduction** | 👉 **[study_c/H2_LTSTDB_TIMED_ST_RESULTS_FR_EN_v2.24.0.md](study_c/H2_LTSTDB_TIMED_ST_RESULTS_FR_EN_v2.24.0.md)** · [`study_c/run_h2_ltstdb_timed_st.py`](study_c/run_h2_ltstdb_timed_st.py) |
| **Contre-revue H2 r8, correction du CSV et diagnostics r9 (FR/EN)** | 👉 **[study_c/H2_R8_COUNTERREVIEW_FR_EN_v2.24.0.md](study_c/H2_R8_COUNTERREVIEW_FR_EN_v2.24.0.md)** |
| **Clôture H2 r10, audit des fenêtres et plafond exact (FR/EN)** | [Rapport et preuve](study_c/H2_AUDIT_R10_FR_EN.md) · [Script](study_c/audit_h2_ltstdb.py) · [Résultats agrégés](study_c/design_artifacts/h2_r9_audit.json) |
| **H3 r11, preuve, simulations, comparateurs et reproduction (FR/EN)** | [Rapport](study_c/H3_RESULTS_R11_FR_EN.md) · [Plan daté](study_c/H3_PLAN_R11_FR_EN.md) · [Preuve analytique](study_c/H3_PROOF_R11_FR_EN.md) · [Tests](tests/test_h3_synthetic.py) |
| **H3b r12, benchmark à budget égal (FR/EN)** | [Résultats](study_c/H3B_RESULTS_R12_FR_EN.md) · [Plan publié avant calcul](study_c/H3B_PLAN_R12_FR_EN.md) · [Code](study_c/run_h3b_matched_benchmark.py) · [Tests](tests/test_h3b_matched.py) |
| **H1 pancréas, faisabilité externe (FR/EN)** | [PRODIGE-24 / PA.6](study_c/H1_PRODIGE24_FEASIBILITY_R11_FR_EN.md) · [voies d’accès mises à jour](study_c/H1_EXTERNAL_COHORT_UPDATE_2027_FR_EN.md) · [brouillon APGI non envoyé](study_c/APGI_FEASIBILITY_INVENTORY_REQUEST_DRAFT_FR_EN.md) · [brouillon PRODIGE-24 non envoyé](study_c/PRODIGE24_FEASIBILITY_INVENTORY_REQUEST_DRAFT_FR_EN.md) |
| **H5 Porte 0, géométrie spatiale multi-échelle (FR/EN)** | [Note FR](study_c/H5_PORTE_0_FR.md) · [Gate 0 EN](study_c/H5_GATE_0_EN.md) · [Contre-exemple exact 16×16](study_c/h5_gate0_counterexample.py) · [Tests](tests/test_h5_gate0_counterexample.py) |
| **Inventaire exact du périmètre des données en Git & licences** | 👉 **[data/biomed_evidence/DATA_SCOPE_AND_LICENSES.md](data/biomed_evidence/DATA_SCOPE_AND_LICENSES.md)** |
| **Standalone English overview** | 👉 **[ENGLISH.md](ENGLISH.md)** |
| **Vérifier le statut daté du protocole Étape B (`3d9bbe5`)** | 👉 **[study_b/PROTOCOL_STATUS_v2.23.1.md](study_b/PROTOCOL_STATUS_v2.23.1.md)** |
| **Vérifier le lien Théorème ↔ Monolithe 2.17.0 ↔ Code ↔ Tests** | 👉 **[TABLE_CORRESPONDANCE_THEOREME_MONOLITHE.md](TABLE_CORRESPONDANCE_THEOREME_MONOLITHE.md)** |
| **Versions historiques préservées (immuables)** | 👉 **[v2.24.0 (`e8ff45d`)](https://github.com/FindPrint/tlog-scientific-v2.18/tree/v2.24.0)** · **[v2.23.1 (`9cf7286`)](https://github.com/FindPrint/tlog-scientific-v2.18/releases/tag/v2.23.1)** · **[v2.23.0 (`ed74c31`)](https://github.com/FindPrint/tlog-scientific-v2.18/releases/tag/v2.23.0)** · **[v2.22.0 (`10e9d60`)](https://github.com/FindPrint/tlog-scientific-v2.18/releases/tag/v2.22.0)** · **[theoreme-tlog-archive](https://github.com/FindPrint/theoreme-tlog-archive)** |

---

## Reproduire intégralement (pipeline principal + Étapes B et C)

> **Périmètre exact des données en Git** : les données sources individuelles des études B1/B2 (`inputs_stage_b/`) et du programme prospectif H1 sont strictement exclues de Git. Cinq extractions publiques historiques dé-identifiées TCGA/CPTAC (`889` lignes avec identifiants d'étude) restent conservées dans `data/biomed_evidence/` pour la reproductibilité des versions `v2.21–v2.23` et sont documentées avec leurs licences dans [`DATA_SCOPE_AND_LICENSES.md`](data/biomed_evidence/DATA_SCOPE_AND_LICENSES.md).

```bash
# Linux / macOS (.venv)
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
```

```powershell
# Windows (.venv)
python -m venv .venv
.venv\Scripts\python.exe -m pip install -r requirements.txt
.venv\Scripts\python.exe -m pip install -e ".[h2]"
Remove-Item -Force results\*
.venv\Scripts\python.exe reproduce.py
.venv\Scripts\python.exe -m pytest -v
.venv\Scripts\python.exe scripts\verify_ci_contract.py --manifest RESULTS_SHA256SUMS_v2.23.0.txt --target-dir results --label MainResults
.venv\Scripts\python.exe study_b\fetch_stage_b_sources.py
Remove-Item -Force study_b\results\*
.venv\Scripts\python.exe study_b\run_stage_b1_pancreas_emtab6134.py
.venv\Scripts\python.exe study_b\run_stage_b2_tlog_flow_ltstdb.py
.venv\Scripts\python.exe scripts\verify_ci_contract.py --manifest STAGE_B_SHA256SUMS_v2.23.1.txt --target-dir study_b/results --label StageB
.venv\Scripts\python.exe study_c\run_h2_ltstdb_timed_st.py
.venv\Scripts\python.exe scripts\verify_ci_contract.py --manifest STAGE_C_SHA256SUMS_v2.24.0.txt --target-dir study_c/results --label StageC
.venv\Scripts\python.exe -B study_c\audit_h2_ltstdb.py --check
.venv\Scripts\python.exe -B study_c\run_h3_synthetic.py --check
.venv\Scripts\python.exe -B -m pytest -q tests\test_h3_synthetic.py
.venv\Scripts\python.exe -B study_c\run_h3b_matched_benchmark.py --check
.venv\Scripts\python.exe -B -m pytest -q tests\test_h3b_matched.py
```

---

## Organisation du dépôt (`v2.24.1`)

```text
tlog-scientific-v2.18/
├── README.md / ENGLISH.md                       # Points d'entrée FR et EN
├── LIVRE_BLANC_TLOG_v2.24.0.md                  # Synthèse bilingue de référence H1–H4
├── LIVRE_BLANC_TLOG_v2.23.1.md                  # Livre Blanc historique + table maîtresse
├── ERRATUM_ET_VERSIONS_v2.23.1.md               # Les 9 corrections (P0–P8) + réconciliation v2.22/v2.23 + H1–H4
├── TABLE_CORRESPONDANCE_THEOREME_MONOLITHE.md   # Équations ↔ Monolithe 2.17.0 ↔ Code ↔ Tests
├── METHODOLOGIE_ET_LIMITES.md                   # Fondements, confusions & séparation épistémique
├── audit_independent/                           # Audit externe complet de la v2.22.0 (référence 10e9d60)
├── study_b/                                     # fetch_stage_b_sources.py, scripts B1/B2 corrigés, results/ (12), historical/
├── study_c/                                     # H1 accès/faisabilité, H2 LTSTDB, H3/H3b synthétique, H4, H5 Porte 0
├── scripts/verify_ci_contract.py                # Vérificateur strict (SHA-256 de référence, entiers/catégories exacts + max_rel_raw)
├── monolithe/Monolithe_2_17_0_Theoreme_Tlog.py  # Monolithe 2.17.0 original intact (SHA-256 dab8ea82...)
├── SHA256SUMS.txt                               # Empreintes amont strictes
├── RESULTS_SHA256SUMS_v2.23.0.txt               # 26 sorties principales results/
├── STAGE_B_SHA256SUMS_v2.23.1.txt               # 12 sorties agrégées study_b/results/
├── STAGE_C_SHA256SUMS_v2.24.0.txt               # 3 sorties agrégées study_c/results/
└── tests/                                        # Tests automatisés (Stages A–C, H1–H5 & cohérence des métadonnées)
```
