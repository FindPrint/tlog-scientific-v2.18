# T_log Scientific Pipeline & Audited Revision (`v2.23.0`)

[![CI Reproducible Pipeline](https://github.com/FindPrint/tlog-scientific-v2.18/actions/workflows/ci.yml/badge.svg)](https://github.com/FindPrint/tlog-scientific-v2.18/actions/workflows/ci.yml)
![Version](https://img.shields.io/badge/version-2.23.0-blue)
![Monolithe](https://img.shields.io/badge/Monolithe-2.17.0_intact-green)
![Tests](https://img.shields.io/badge/pytest-33%2F33_passed-brightgreen)
![License](https://img.shields.io/badge/license-MIT-lightgrey)

Ce dépôt évalue de façon transparente et reproductible le cadre théorique **$T_{\log}$**, son **Monolithe canonique 2.17.0**, l'**audit indépendant complet (`audit_independent/`)** et **deux études préenregistrées sur des cohortes externes vierges (`study_b/`)**.

> **Conclusion claire (FR / EN)** :
> - **FR — Aucun remède ni prédicteur clinique démontré** : la hausse tumorale d'`INHBA` dans les tumeurs pancréatiques par rapport au tissu adjacent/normal est reproductible sur 3 matrices GEO, mais son signal de survie s'atténue après restriction histologique canalaire (`HR 1.233 → 1.131`) et disparaît dans notre nouvelle étude préenregistrée **`E-MTAB-6134` (`284` PDAC complets sur `309`)** après ajustement pour le stroma `COL1A1/POSTN` (`r = 0.742`, `HR = 0.863`, $p = 0.221$ ; transfert `Belgium` `ΔBrier_12m = −0.00335`). En séries temporelles **`PhysioNet ltstdb` (`74` Holters 24 h)**, le flot différentiel $T_{\log}$ reste non supérieur à une régression linéaire `(âge, sexe, u(16))`.
> - **EN — Summary** : No new clinical cure, biomarker utility, or forecasting superiority over simple linear baselines is established. Bulk tumor `INHBA` overexpression reflects stromal co-expression (`r = 0.742` with `COL1A1/POSTN` in untouched multicenter PDAC cohort `E-MTAB-6134`), adding `ΔBrier_12m = −0.00335 [−0.0121, +0.0042]` on held-out Belgium centers; timestamped `T_log` Bernoulli flow fails to beat `(age, sex, u(16))` OLS on `ltstdb` (`N=74`) across scales and `4–6 h` epochs.

> **Livre Blanc complet (« Rien Caché »)** : 👉 **[LIVRE_BLANC_TLOG_v2.23.0.md](LIVRE_BLANC_TLOG_v2.23.0.md)** *(version bilingue FR/EN, toutes les tables de sensibilité, résultats négatifs et limites)*

---

## Pour commencer — Comment naviguer

| Besoin | Fichier / Lien |
|---|---|
| **Lire la synthèse auditée complète & Étape B (FR + EN)** | 👉 **[LIVRE_BLANC_TLOG_v2.23.0.md](LIVRE_BLANC_TLOG_v2.23.0.md)** |
| **Consulter l'audit externe indépendant complet de la v2.22.0** | 👉 **[audit_independent/README.md](audit_independent/README.md)** & **[audit_independent/NEXT_STUDY.md](audit_independent/NEXT_STUDY.md)** |
| **Inspecter les études préenregistrées sur cohortes vierges (`E-MTAB-6134`, `ltstdb`)** | 👉 **[study_b/PREREGISTRATION_STAGE_B.md](study_b/PREREGISTRATION_STAGE_B.md)** & **[study_b/results/](study_b/results/)** |
| **Vérifier la correspondance Théorème ↔ Monolithe 2.17.0 ↔ Code ↔ Tests** | 👉 **[TABLE_CORRESPONDANCE_THEOREME_MONOLITHE.md](TABLE_CORRESPONDANCE_THEOREME_MONOLITHE.md)** |
| **Consulter l'archive théorique historique intacte (`19/19`) & Release `v2.22.0` gelée** | 👉 **[theoreme-tlog-archive](https://github.com/FindPrint/theoreme-tlog-archive)** · **[Release v2.22.0 (`10e9d60`)](https://github.com/FindPrint/tlog-scientific-v2.18/releases/tag/v2.22.0)** |

---

## Tableau de synthèse (Affirmation ↔ Code ↔ Population ↔ Résultat ↔ Limite)

| Étude / Axe | Code | Population (`N` / événements) | Résultat principal (+ IC95 % / $q_{\text{BH}}$) | Limite / Statut honnête |
|---|---|---|---|---|
| **Théorème & Monolithe `2.17.0`** | [`src/tlog_monolithe_bridge.py`](src/tlog_monolithe_bridge.py) | `96` cas $D$-additivité + `10` séries | Equivalence `< 1e-12`, `expm1` `0.0` (vs `2.53e-7`), additivité `3.55e-15` | Hypothèse continuité $D$ requise dans Th. 1 ; autotest Monolithe `27/28` ; `higuchi_fd > 2` ; `--survie` $\neq$ flot $T_{\log}$ |
| **PDAC TCGA + CPTAC sensibilité + 4 GEO** (`Étape A`) | [`src/tlog_survival_monolithe.py`](src/tlog_survival_monolithe.py), [`audit_independent/pancreas/`](audit_independent/pancreas/README.md) | `304` -> `276` -> `270` -> `263` ; `4 GEO = 353` (`240` décès) | Poolé `1.233` (`304`) -> **`1.176`** (`276`, $p=0.083$) -> **`1.131`** (`270`, $p=0.181$) -> **`1.149`** (`263`, $p=0.142$) ; `0/4 GEO` $q_{\text{BH}}<0.05$ | Label `304 PDAC` contenait 23 non-PDAC/atrophiques + 5 adénosquameux ; transfert `+0.018 [-0.023,+0.058]`, calib. `+7.1` pts |
| **PDAC vierge `E-MTAB-6134`** (`Étape B1 préenregistrée`) | [`study_b/run_stage_b1_pancreas_emtab6134.py`](study_b/run_stage_b1_pancreas_emtab6134.py) | **`309` -> `284` complets (`177` décès)** ; réservé `Belgium = 79` (`57` décès) | **`r(INHBA, COL1A1/POSTN) = 0.742`**. `M1` (+stroma) : **`HR = 0.863 [0.681–1.093], p=0.221`**. Transfert `Belgium`: **`ΔBrier_12m = −0.00335 [−0.0121; +0.0042]`** | **Infirmé** : `INHBA` colinéaire au stroma, zéro gain prédictif externe (OS ni DFS) |
| **Différence tissulaire `INHBA`** (`Volet B`) | [`src/tlog_omics_invariant.py`](src/tlog_omics_invariant.py) | `GSE71989`, `GSE62452` (`60` paires), `GSE71729` | Expression moyenne tumorale supérieure (`49/60` paires `+1.407 [1.03–1.79]` ; rang `#1/#8/#24`) | Constat tissulaire stromal (littérature `PMC8042028`), ni diagnostic ni traitement |
| **`MESO`, `BLCA`, `GBM`** (`Volet C2`) | [`audit_independent/survival/`](audit_independent/survival/README.md) | `84 MESO`, `401 BLCA`, `100 GBM` | `MESO` `MTAP HR 2.047 -> 0.834` (+ `CDKN2A`) ; `BLCA` `INHBA HR 1.267 -> 1.174` (+ stroma) | Co-délétion `28/28 MTAP+CDKN2A` dans `MESO` (`11` discordants) ; `BLCA` atténué par stroma ; `GBM` nul |
| **Flot $T_{\log}$ direct `PhysioNet ltstdb` & Contrôle matériel** (`Étape B2 préenregistrée`) | [`study_b/run_stage_b2_tlog_flow_ltstdb.py`](study_b/run_stage_b2_tlog_flow_ltstdb.py) | **`80` -> `74` Holters 24h** (`60 s2*`, `14 s3*`) + `30` `autonomic-aging` | `CV5` même époque : flot `0.0710` vs `emptrend 0.0998` (`Δ=−0.0288`), **vs `clin 0.0674` (`Δ=+0.0036`)**. `s3*` futur `T1` (`4–6h`): **`0.1228 vs clin 0.0973`** (pente `−0.137`). Contrôle matériel `pair_out = 0.356–0.529` | **Non démontré** : ne surpasse pas `(âge, sexe, u(16))` linéaire ; aucun biais matériel |
| **Cœur `BIDMC` / `A5b` / `A5d` & Marche `gaitndd`** (`Volets A1–A5`) | [`src/tlog_nonlinear_benchmark.py`](src/tlog_nonlinear_benchmark.py) | `12` paires `BIDMC`, `10` `A5b`, `83` `A5d`, `64` `gaitndd` | `BIDMC` IAAFT: `0.583 -> 0.889` ($q=0.020$). Transfert `10->83` : Lin `0.781` vs Lin+Mono `0.754` | `A5b` grille `1/128s` = `AUC 1.000` ; `A5d` base=diagnostic + âge ; Parkinson **âge+sexe = `0.913`** ; SLA `n=13` ; BIDMC `6` patients |
| **Registre `ClinicalTrials.gov` & PDB `9ZL4`/`8VEY`** | [`src/tlog_therapeutic_audit.py`](src/tlog_therapeutic_audit.py) | `1 260` essais actifs (`31 déc. 2026`), `9ZL4` (`1.95 Å`), `8VEY` (`2.44 Å`) | 0 essai conjoint activine + PRMT5/RAS dans le criblage du `31 déc. 2026` ; contact `MTA ↔ PRMT5i` `3.50–3.52 Å` | Piste `MTAP/PRMT5` déjà en Phase I chez l'humain ([`PMID 39293516`](https://pubmed.ncbi.nlm.nih.gov/39293516/)) ; géométrie 3D $\neq$ synergie ni bénéfice clinique |

---

## Reproduire proprement en local & vérifier le contrat CI

Les données patient individuelles brutes de l'Étape B (`~400 Mo`) ne sont **pas** versionnées sur Git ; `study_b/` contient uniquement le préenregistrement, les scripts reproductibles vérifiés par `SHA-256` PhysioNet/EBI et les sorties agrégées anonymes.

```powershell
# Windows (.venv)
python -m venv .venv
.venv\Scripts\python.exe -m pip install -r requirements.txt
Remove-Item -Force results\*
.venv\Scripts\python.exe reproduce.py
.venv\Scripts\python.exe -m pytest -v
.venv\Scripts\python.exe scripts\verify_ci_contract.py
```

```bash
# Linux / macOS (.venv)
python3 -m venv .venv
.venv/bin/python -m pip install -r requirements.txt
sha256sum -c SHA256SUMS.txt
rm -rf results/*
.venv/bin/python reproduce.py
.venv/bin/pytest -v
.venv/bin/python scripts/verify_ci_contract.py
```

---

## Organisation du dépôt (`v2.23.0`)

```text
tlog-scientific-v2.18/
├── LIVRE_BLANC_TLOG_v2.23.0.md                  # Bilan scientifique transparent FR/EN + table maîtresse
├── TABLE_CORRESPONDANCE_THEOREME_MONOLITHE.md   # Équations ↔ Monolithe 2.17.0 ↔ Code ↔ Tests
├── METHODOLOGIE_ET_LIMITES.md                   # Fondements, confusions & séparation épistémique
├── audit_independent/                           # Audit externe complet de la v2.22.0 (référence 10e9d60)
├── study_b/                                     # Étapes B1 (E-MTAB-6134 N=309) & B2 (ltstdb N=80 + contrôle)
├── scripts/verify_ci_contract.py                # Contrat amont strict + 26 sorties depuis results/ vide + zéro fuite chemin
├── monolithe/Monolithe_2_17_0_Theoreme_Tlog.py  # Monolithe 2.17.0 original intact (SHA-256 dab8ea82...)
├── src/                                         # Modules audités (OPENBLAS/MKL/OMP=1, expm1, chemins portables)
├── data/                                        # 242 fichiers vérifiés (6 sources ouvertes + DATA_MANIFEST.json)
├── results/                                     # 26 artefacts CSV/JSON déterministes générés depuis dossier vide
├── SHA256SUMS.txt / RESULTS_SHA256SUMS_v2.23.0.txt
└── tests/test_invariance_and_pipeline.py        # 33 tests automatisés (Stage A + Audit fixes + IAAFT stability + Stage B)
```
