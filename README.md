# T_log Scientific Pipeline — v2.21.0 (Livre Blanc « Rien Caché »)

[![CI Reproducible Pipeline](https://github.com/FindPrint/tlog-scientific-v2.18/actions/workflows/ci.yml/badge.svg)](https://github.com/FindPrint/tlog-scientific-v2.18/actions/workflows/ci.yml)

Dépôt scientifique complet, reproductible bit-à-bit et auditable à l'international réunissant **à la fois** :
1. **Le Monolithe canonique 2.17.0 intact exécuté directement en CI** (`monolithe/Monolithe_2_17_0_Theoreme_Tlog.py`, SHA-256 `dab8ea82...`) sur **trois routes natives** : `--theoreme-tlog` (`Volet 0`), les vraies ancres canoniques `C1–C6` (`Volet A5`), et `--survie` (`Volet C2`), avec preuve numérique de non-régression (`< 1e-12`) ;
2. **Option 1 (`Volet A5`) — Banc non linéaire pré-enregistré à 4 bras** sur **`91` sujets humains réels** (`12` BIDMC ICU + `64` `gaitndd` neurodégénératifs + `15` `chaos-heart-rate` cardiologiques NSR/CHF/AF) + contrôle positif iso-spectral IAAFT, comparant baselines linéaires, `SampleEn`/`PermEn`, proxies `C7/C8` avec AR(1) conditionnel et **vraies ancres du Monolithe 2.17.0** ;
3. **Un module omique strictement invariant par permutation (`Volet B`)** avec garde de tri simple (`GSE71989`) et apparié `|post - pre|` (`GSE75741`) + biologie génique réelle PDAC ;
4. **Option 2 (`Volets C & C2`) — Survie clinique réelle via `Monolithe 2.17.0 --survie` (`N = 755` patients TCGA sur 4 cancers : PDAC, MESO, BLCA, GBM)** + génomique 9 cancers (`N = 3 993`) + triage sécurité Open Targets/DepMap + ChEMBL + ClinicalTrials.gov + **audit structural expérimental 3D RCSB PDB (`9ZL4` `1.95 Å` & `8VEY` `2.44 Å`)** du complexe humain PRMT5:WDR77 + MTA.

- **Livre Blanc complet (« Rien Caché », v2.21.0)** : [**LIVRE_BLANC_TLOG_v2.21.0.md**](LIVRE_BLANC_TLOG_v2.21.0.md)
- **Dépôt scientifique (ce dépôt)** : https://github.com/FindPrint/tlog-scientific-v2.18
- **Archive théorique historique intacte (19/19 fichiers)** : https://github.com/FindPrint/theoreme-tlog-archive
- **Table de correspondance Théorème ↔ Monolithe ↔ Modules ↔ Tests** : [TABLE_CORRESPONDANCE_THEOREME_MONOLITHE.md](TABLE_CORRESPONDANCE_THEOREME_MONOLITHE.md)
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

`reproduce.py` exécute dans l'ordre : (1) le pipeline déterministe complet `src/run_all.py` (**Volets 0, A1–A5, B, C, C2**), (2) la suite de **26 tests unitaires** (`tests/test_invariance_and_pipeline.py`), et (3) la vérification cryptographique bit-à-bit de **`SHA256SUMS.txt`**.

---

## Synthèse des résultats clés (v2.21.0 — positifs ET négatifs sans filtre)

### 1. Volet 0 — Monolithe 2.17.0 & Théorème $T_{\log}$
- `--theoreme-tlog --enable-theoreme-tlog` : **`THEOREME_VERIFIE`** (axiomes `1.78e-15`, non-injectivité $\rho_{\text{perte}} = 0.5772$, flot de Bernoulli RK4 `2.47e-09`, `reference4_universelle_demontree = false`).
- **Preuve de non-régression** : écart max `< 1e-12` entre le Monolithe 2.17.0 et les modules `src/` (y compris équivalence exacte `< 1e-12` des 6 ancres appelées dans le Volet A5 avec `mono.ancres_classes_base`).

### 2. Option 1 (Volets A1–A5) — Banc non linéaire 4 bras (`91` sujets humains réels, LOPO strict)
- **Contrôle positif iso-spectral BIDMC (`A5a`, 12 paires vs IAAFT)** : linéaires au hasard (`AUC = 0.5833`), **Monolithe canonique seul `0.8194`** (`Levina-Bickel 0.833`, `SampleEn 0.889`, `C8 0.785`, `TwoNN 0.750`) et **`Lin + Monolithe = 0.8889`** (**`ΔAUC = +0.3056`**, $p = 0.0020$). Sur 15 paires RR courtes (`350` battements), tous les bras échouent (`0.458–0.627`, $p = 0.396$).
- **Cardiologie réelle `PhysioNet chaos-heart-rate` (`A5b`, 15 patients NSR/CHF/AF, 45 segments)** :
  - **`CHF vs NSR`** (où les linéaires échouent à `0.5378`) : les **vraies ancres du Monolithe 2.17.0** atteignent **`0.7378`** (contre `0.3378` pour les 6 proxies `C7/C8` et `0.2444` pour `SampleEn+PermEn` ; `Lin + Monolithe = 0.6400`, `Δ = +0.1022`, $p = 0.0160$).
  - **`CHF+AF vs NSR`** : **Monolithe seul = `0.8044`** (meilleur bras individuel vs linéaires `0.7311`). *Limite : $N = 10$–$15$ patients, signal exploratoire à répliquer sur $N > 80$.*
- **Neurodégénératif réel `PhysioNet gaitndd` (`A5c`, 64 patients)** : `CV` linéaire domine déjà (`AUC = 0.936` seul ; bras linéaire `0.833–0.885`). Même avec les **vraies ancres du Monolithe 2.17.0**, aucun gain LOPO (`0/4`, dilution `Δ = −0.053`, $p = 0.032$ sur `All48`). En revanche, le **pré-blanchiment AR(1) conditionnel** corrige la dégradation sur Huntington (`−0.0594, p = 0.024 → −0.0250, p = 0.720` NS).

### 3. Volet B — Omique invariant & biologie PDAC (`GSE71989`, `GSE75741`)
- **`GSE71989` (PDAC)** : artefact de tri bloqué (`lag-1: 0.999982 → 0.000295`). Top gène sur-exprimé : **`INHBA` (+6.259)** suivi de la signature stromale (`COL1A1`, `POSTN`, `COL1A2`, `SULF1`).
- **`GSE75741` (sein MDA-MB-231)** : garde appariée détectant un **tri décroissant 100 % monotone sur `|post - pre|`** dans `wdr77` et `prmt5`.

### 4. Option 2 (Volets C & C2) — Survie `Monolithe --survie` (`N = 755`), TCGA (`N = 3 993`) & Structure 3D PDB (`9ZL4`/`8VEY`)
- **Survie clinique réelle via `Monolithe 2.17.0 --survie` (12 exécutions qualifiées, `N = 755` patients TCGA)** :
  - **`PDAC` (`PAAD`, `N = 170`)** : **`inhba_z` continu est pronostique indépendant en Cox** (**`HR = 1.353 [1.06; 1.72]`, $p = 0.0137$**), ajusté sur `kras_mut` (`HR = 1.895`, $p = 0.0102$), `age` ($p = 0.0056$) et `mtap_homdel` ($p = 0.501$) ; log-rank médian 50/50 non significatif ($p = 0.151$).
  - **`Mésothéliome` (`MESO`, `N = 84`)** : double signal massif — **`MTAP homdel`** (`11.5 m` vs `23.3 m`, log-rank **$p = 0.00010$**, Cox `HR = 2.047`, $p = 0.00696$) et **`INHBA`** (`13.6 m` vs `23.6 m`, log-rank **$p = 0.00083$**, Cox `HR = 1.650`, $p = 0.00024$) ; double risque `MTAP_del+INHBA_high` = **`10.9 m` vs `20.7 m`** ($p = 0.00128$).
  - **`Vessie` (`BLCA`, `N = 401`)** : réplication de `inhba_z` (**`HR = 1.267`, $p = 0.00491$**) et `kras_mut` (`HR = 2.319`, $p = 0.00886$).
  - **`Glioblastome` (`GBM`, `N = 100`, contrôle négatif propre)** : ni `INHBA` ($p = 0.524$) ni `MTAP` ($p = 0.507$) ne sont pronostiques.
- **Audit structural 3D RCSB PDB (`9ZL4` `1.95 Å`, `8VEY` `2.44 Å`)** : contact coopératif direct **MTA ↔ TNG456/TNG908 = `3.50–3.52 Å`** dans la poche catalytique PRMT5 (`PHE327`, `GLU435`, `GLU444`, `LYS333`, `TRP579`), situé à **`43.5–44.6 Å`** de la vaste interface PRMT5–WDR77/MEP50 (`308` contacts atomiques).
- **Triage sécurité DepMap & ClinicalTrials.gov** : 6 cibles historiques (`PHF5A`, `PLK1`, `CDK1`, `ATP6V1A`, `CDC5L`, `NRF1`) sont pan-essentielles toxiques ; l'axe `PRMT5i` MTA-coopératif + `RAS(ON)` est en Phase 2/3, tandis que la combinaison avec le blocage **`INHBA` (Activine A)** reste à **0 essai actif** (hypothèse préclinique falsifiable).

---

## Structure complète du dépôt

```text
tlog-scientific-v2.18/
├── LIVRE_BLANC_TLOG_v2.21.0.md                  # Livre Blanc transparent complet (« Rien Caché »)
├── TABLE_CORRESPONDANCE_THEOREME_MONOLITHE.md   # Table Équations ↔ Monolithe ↔ Modules ↔ Tests ↔ Résultats
├── METHODOLOGIE_ET_LIMITES.md                   # Séparation épistémique en 3 niveaux de preuve
├── .github/workflows/ci.yml                     # CI stricte : .venv + reproduce.py + pytest + sha256sum -c
├── .gitattributes                               # Protection binaire (-text) du Monolithe et des données brutes + LF strict
├── CHANGELOG.md / CITATION.cff / LICENSE / pyproject.toml / requirements.txt
├── reproduce.py                                 # Point d'entrée unique (Volets 0, A1–A5, B, C, C2 + 26 tests + SHA-256)
├── SHA256SUMS.txt                               # Empreintes SHA-256 vérifiées en CI
├── monolithe/
│   └── Monolithe_2_17_0_Theoreme_Tlog.py        # Monolithe 2.17.0 intact (SHA-256 dab8ea82...)
├── src/
│   ├── tlog_monolithe_bridge.py                 # Volet 0 : exécution directe Monolithe + preuve < 1e-12
│   ├── tlog_longitudinal.py                     # Volets A : C7/C8 Mahalanobis LOO + baselines + stationnarité
│   ├── tlog_ablation_lopo.py                    # Volets A2–A3 : LOPO strict + AR(1) sur BIDMC & gaitndd (64 pat.)
│   ├── tlog_nonlinear_benchmark.py              # Volet A5 (Option 1) : banc 4 bras + vraies ancres Monolithe (91 sujets)
│   ├── tlog_omics_invariant.py                  # Volet B : gardes de tri simple/apparié + invariance + biologie PDAC
│   ├── tlog_therapeutic_audit.py                # Volet C : TCGA 9 cancers + Open Targets/DepMap + ChEMBL + CT.gov
│   ├── tlog_survival_monolithe.py               # Volet C2 (Option 2) : `Monolithe --survie` (4 cancers TCGA, N=755)
│   └── run_all.py                               # Orchestrateur bit-déterministe (Volets 0, A1–A5, B, C, C2)
├── data/
│   ├── DATA_MANIFEST.json / download_data.py    # Provenance complète (155 fichiers, DOI, licences, SHA-256)
│   ├── raw_physionet_bidmc/                     # 12 patients ICU réels (ODC-By 1.0)
│   ├── raw_physionet_gaitndd/                   # 64 patients neurodégénératifs réels (ODC-By 1.0)
│   ├── raw_physionet_chaos_hr/                  # 15 patients cardiaques réels NSR/CHF/AF (ODbL v1.0)
│   ├── omics_package/                           # GSE71989 (PDAC), GSE75741 (sein), GSE161365
│   └── biomed_evidence/                         # TCGA (9 cancers + 4 survies), Open Targets, ChEMBL, CT.gov, PDB 9ZL4/8VEY
├── results/                                     # 24 artefacts CSV/JSON déterministes générés par reproduce.py
├── reports/                                     # Rapports historiques v2.18–v2.20 & audit forensique
└── tests/
    └── test_invariance_and_pipeline.py          # 26 tests automatisés (Monolithe, invariance, A5, C2, PDB 3D)
```

---

## Attributions et licences des données ouvertes
- **PhysioNet BIDMC v1.0.0** (DOI `10.13026/C2208R`, ODC-By 1.0), **`gaitndd` v1.0.0** (DOI `10.13026/C27G6C`, ODC-By 1.0), **`chaos-heart-rate` v1.0.0** (DOI `10.13026/C23S3T`, ODbL v1.0)
- **NCBI GEO** (`GSE71989`, `GSE75741`, `GSE161365`)
- **cBioPortal / TCGA PanCancer Atlas 2018** (https://www.cbioportal.org/)
- **Open Targets Platform** (https://platform-docs.opentargets.org/licence)
- **ChEMBL Database** (https://www.ebi.ac.uk/chembl/ — CC BY-SA 3.0)
- **ClinicalTrials.gov** (https://clinicaltrials.gov/)
- **RCSB Protein Data Bank (`9ZL4`, `8VEY`)** (https://www.rcsb.org/pages/usage-policy — CC0 1.0)
