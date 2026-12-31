# T_log Scientific Pipeline — v2.20.0

[![CI Reproducible Pipeline](https://github.com/FindPrint/tlog-scientific-v2.18/actions/workflows/ci.yml/badge.svg)](https://github.com/FindPrint/tlog-scientific-v2.18/actions/workflows/ci.yml)

Dépôt scientifique complet, reproductible bit-à-bit et auditable à l'international réunissant **à la fois** :
1. **Le Monolithe canonique 2.17.0 intact et les trois théorèmes $T_{\log}(b, D; R, s) = s(D - R)\ln b$** exécutés directement en CI (`Volet 0`, `monolithe/Monolithe_2_17_0_Theoreme_Tlog.py`) avec preuve numérique de non-régression (`< 1e-12`) face aux modules légers ;
2. **Des cohortes physiologiques et cliniques humaines réelles** (`76` sujets : PhysioNet BIDMC 12 patients ICU + PhysioNet `gaitndd` 64 patients Parkinson / Huntington / SLA vs Contrôles sains) évaluées en validation croisée **Leave-One-Patient-Out (LOPO)** stricte ;
3. **Un module omique strictement invariant par permutation** avec garde de tri simple et apparié `|post - pre|` + biologie génique réelle PDAC (`GSE71989`, `GSE75741`) ;
4. **Un audit thérapeutique & sécurité reproductible PDAC / Pan-Cancer** (`Volet C`) fondé sur des snapshots SHA-256 vérifiés de **TCGA PanCancer Atlas (`N = 3 993` patients, 9 cancers)**, **Open Targets + DepMap CRISPR**, **ChEMBL** et **ClinicalTrials.gov**.

- **Dépôt scientifique (ce dépôt)** : https://github.com/FindPrint/tlog-scientific-v2.18
- **Archive théorique historique intacte (19/19 fichiers)** : https://github.com/FindPrint/theoreme-tlog-archive
- **Table de correspondance Théorème ↔ Monolithe ↔ Modules ↔ Tests** : [TABLE_CORRESPONDANCE_THEOREME_MONOLITHE.md](TABLE_CORRESPONDANCE_THEOREME_MONOLITHE.md)
- **Rapport scientifique complet (v2.20.0)** : [reports/RAPPORT_COMPLET_v2.20.0.md](reports/RAPPORT_COMPLET_v2.20.0.md)
- **Audit technique & corrections forensiques** : [reports/AUDIT_TECHNIQUE_ET_CORRECTIONS.md](reports/AUDIT_TECHNIQUE_ET_CORRECTIONS.md)
- **Discipline épistémique et limites** : [METHODOLOGIE_ET_LIMITES.md](METHODOLOGIE_ET_LIMITES.md)

> **Avertissement scientifique** : Ce dépôt est un instrument de recherche méthodologique, statistique et de priorisation biomédicale sur données ouvertes. Il ne constitue ni un outil de diagnostic médical, ni une recommandation thérapeutique, ni la découverte d'un remède clinique prouvé.

---

## Reproduire en 1 commande (`.venv` isolé & CI stricte)

### Linux / macOS
```bash
python3 -m venv .venv
.venv/bin/python -m pip install -r requirements.txt
.venv/bin/python reproduce.py
sha256sum -c SHA256SUMS.txt
```

### Windows (PowerShell)
```powershell
python -m venv .venv
.venv\Scripts\python.exe -m pip install -r requirements.txt
.venv\Scripts\python.exe reproduce.py
```

`reproduce.py` exécute dans l'ordre : (1) le pipeline déterministe complet `src/run_all.py` (**Volets 0, A1–A4, B, C**), (2) la suite de **22 tests unitaires** (`tests/test_invariance_and_pipeline.py`), et (3) la vérification cryptographique bit-à-bit de **`SHA256SUMS.txt`**.

### Exécuter directement le Monolithe 2.17.0
```bash
python monolithe/Monolithe_2_17_0_Theoreme_Tlog.py --theoreme-tlog --enable-theoreme-tlog --mode complet --seed 20261231
python monolithe/Monolithe_2_17_0_Theoreme_Tlog.py --verify
```

---

## Synthèse des résultats clés (v2.20.0)

### 1. Volet 0 — Pont direct Monolithe 2.17.0 & Théorème $T_{\log}$
- `--theoreme-tlog --enable-theoreme-tlog` : **`THEOREME_VERIFIE`** (Volet 1 axiomes `1.78e-15` + garde C2 ; Volet 2 non-injectivité $\rho_{\text{perte}} = 0.5772$ ; Volet 3 flot de Bernoulli RK4 `2.47e-09`).
- **Preuve de non-régression sur 10 séries réelles** : écart max Monolithe 2.17.0 vs modules `src/` = **`0.0`** (`T_log`, `tau_log`, `variance`), **`2.22e-16`** (`C1`), **`3.89e-15`** (`C4 lag-1`), **`4.44e-16`** (flot de Bernoulli).
- Les ancres canoniques lourdes du Monolithe (`Higuchi`, `TwoNN`, `LevinaBickel`, `SampleEn`) et les proxies rapides de `tlog_longitudinal.py` sont exportés côte à côte dans `results/volet0_correspondance_monolithe_vs_modules.csv`.

### 2. Volet A — Séries cliniques & physiologiques réelles (`76` sujets humains, LOPO strict)
- **PhysioNet BIDMC v1.0.0** (12 patients ICU, canaux `PLETH/ECG` et `HR/RESP`) : le pré-blanchiment AR(1) corrige les dérives 1 Hz (`62.5 % → 29.2 %` non stationnaires) et relève `C7/C8` seul (`0.444 → 0.701`), mais sans gain significatif au-dessus des baselines ($p \ge 0.304$).
- **PhysioNet `gaitndd` v1.0.0** (64 sujets réels : 16 Contrôles, 15 Parkinson, 20 Huntington, 13 SLA/ALS) :
  - Baselines classiques seules (`mean, CV, lag-1, entropie spectrale, CUSUM`) : **`AUC = 0.833–0.885`**.
  - Ajout de `C7/C8` brut : SLA `0.885 → 0.933` (`ΔAUC = +0.048`, $p = 0.356$, non significatif) ; Global `0.876 → 0.885` (`ΔAUC = +0.009`, $p = 0.684$).
  - **Découverte méthodologique** : appliquer le pré-blanchiment AR(1) aveuglément sur `gaitndd` (séries majoritairement stationnaires) **dégrade significativement** Huntington (`ΔAUC = −0.0594`, $p = 0.024$) en effaçant la mémoire longue portée qui constitue le biomarqueur de la maladie. **Conclusion** : le pré-blanchiment doit être conditionné à la garde de stationnarité.

### 3. Volet B — Audit omique invariant & biologie PDAC (`GSE71989`, `GSE75741`)
- **`GSE71989` (PDAC, 54 675 sondes)** : tri décroissant détecté (`lag-1` : `0.999982 → 0.000295`). Top gène PDAC : **`INHBA` (+6.259)** suivi du programme desmoplastique (`COL1A1`, `POSTN`, `COL1A2`, `SULF1`).
- **`GSE75741` (sein MDA-MB-231)** : la nouvelle garde `detect_paired_diff_sort` révèle un **tri décroissant 100 % monotone sur `|post - pre|`** dans `wdr77` et `prmt5` (réfutant les anciens $\Delta \log \tau$).

### 4. Volet C — Audit thérapeutique PDAC & 9 cancers (`TCGA N = 3 993` + Open Targets/DepMap + ChEMBL + ClinicalTrials.gov)
- **Convergence unique du PDAC (`TCGA PAAD`, `N = 178`)** : `22.5 %` de délétion homozygote `MTAP` dont **`85.0 %` co-mutés `KRAS`** (`19.1 %` des PDAC, **5,8×** plus que LUAD `3.3 %`).
- **Triage sécurité DepMap** : 6 cibles de la shortlist historique (`PHF5A`, `PLK1`, `CDK1`, `ATP6V1A`, `CDC5L`, `NRF1`) sont des gènes **pan-essentiels toxiques** (essai PDAC `NCT06398587` retiré). Seuls `KRAS` (sélectivité PDAC `-2.08` vs `-0.52`), l'axe synthétique létal **`MTAP`-null → `PRMT5`/`WDR77`/`MAT2A`** (via inhibiteurs MTA-coopératifs de 2e gén., déjà en Phase 2/3 `NCT07076121`, `NCT06922591`, `NCT07492680`), et l'axe stromal/cachexie non essentiel **`INHBA` (Activine A, #1 dans `GSE71989`, 0 essai combiné actif)** offrent une fenêtre thérapeutique rationnelle.

---

## Structure complète du dépôt

```text
tlog-scientific-v2.18/
├── .github/workflows/ci.yml                     # CI stricte : .venv + reproduce.py + pytest + sha256sum -c
├── .gitattributes                               # Protection binaire (-text) du Monolithe et des données brutes + LF strict
├── TABLE_CORRESPONDANCE_THEOREME_MONOLITHE.md   # Table Équations ↔ Monolithe ↔ Modules ↔ Tests ↔ Résultats
├── METHODOLOGIE_ET_LIMITES.md                   # Séparation épistémique en 3 niveaux de preuve
├── CHANGELOG.md / CITATION.cff / LICENSE / pyproject.toml / requirements.txt
├── reproduce.py                                 # Point d'entrée unique (pipeline + 22 tests + SHA-256)
├── SHA256SUMS.txt                               # Empreintes SHA-256 complètes vérifiées en CI
├── monolithe/
│   └── Monolithe_2_17_0_Theoreme_Tlog.py        # Monolithe 2.17.0 intact (SHA-256 dab8ea82...)
├── src/
│   ├── tlog_monolithe_bridge.py                 # Volet 0 : exécution directe Monolithe + preuve d'équivalence
│   ├── tlog_longitudinal.py                     # Volets A : C7/C8 Mahalanobis LOO + baselines + stationnarité
│   ├── tlog_ablation_lopo.py                    # Volets A2–A3 : LOPO strict + AR(1) sur BIDMC & gaitndd (64 pat.)
│   ├── tlog_omics_invariant.py                  # Volet B : gardes de tri simple/apparié + invariance + biologie PDAC
│   ├── tlog_therapeutic_audit.py                # Volet C : TCGA 9 cancers + Open Targets/DepMap + ChEMBL + CT.gov
│   └── run_all.py                               # Orchestrateur bit-déterministe (Volets 0, A1–A4, B, C)
├── data/
│   ├── DATA_MANIFEST.json / download_data.py    # Provenance complète (DOI, licences, tailles, SHA-256)
│   ├── raw_physionet_bidmc/                     # 12 patients ICU réels (ODC-By 1.0)
│   ├── raw_physionet_gaitndd/                   # 64 patients neurodégénératifs réels (ODC-By 1.0, SHA-256 vérifié)
│   ├── omics_package/                           # GSE71989 (PDAC), GSE75741 (sein), GSE161365
│   └── biomed_evidence/                         # Snapshots JSON vérifiés (TCGA, Open Targets, ChEMBL, ClinicalTrials)
├── results/                                     # 16 artefacts CSV/JSON déterministes générés par reproduce.py
├── reports/                                     # Rapports scientifiques v2.18, v2.19, v2.20 & audit forensique
└── tests/
    └── test_invariance_and_pipeline.py          # 22 tests automatisés (Monolithe, invariance, gardes, LOPO, Volet C)
```

---

## Attributions et licences des données ouvertes
- **PhysioNet BIDMC v1.0.0** (DOI `10.13026/C2208R`, ODC-By 1.0) & **PhysioNet `gaitndd` v1.0.0** (DOI `10.13026/C27G6C`, ODC-By 1.0)
- **NCBI GEO** (`GSE71989`, `GSE75741`, `GSE161365`)
- **cBioPortal / TCGA PanCancer Atlas 2018** (https://www.cbioportal.org/)
- **Open Targets Platform** (https://platform-docs.opentargets.org/licence)
- **ChEMBL Database** (https://www.ebi.ac.uk/chembl/ — https://chembl.gitbook.io/chembl-interface-documentation/about)
- **ClinicalTrials.gov** (https://clinicaltrials.gov/)
