# T_log Scientific Pipeline & Livre Blanc (`v2.22.0`)

[![CI Reproducible Pipeline](https://github.com/FindPrint/tlog-scientific-v2.18/actions/workflows/ci.yml/badge.svg)](https://github.com/FindPrint/tlog-scientific-v2.18/actions/workflows/ci.yml)
![Version](https://img.shields.io/badge/version-2.22.0-blue)
![Monolithe](https://img.shields.io/badge/Monolithe-2.17.0_intact-green)
![Tests](https://img.shields.io/badge/pytest-29%2F29_passed-brightgreen)
![License](https://img.shields.io/badge/license-MIT-lightgrey)

Ce dépôt évalue rigoureusement le cadre théorique **$T_{\log}$** et son **Monolithe canonique 2.17.0** sur des données biomédicales réelles ouvertes (**`174` sujets humains** en séries temporelles, **`889` patients** en survie clinique multi-cancers, **`3 993` tumeurs** en génomique TCGA et **2 structures cristallographiques 3D PDB**). Tout y est reproductible en une commande, audité avec correction de tests multiples (**FDR Benjamini-Hochberg**), réplications externes indépendantes et empreintes cryptographiques **SHA-256** vérifiées en CI.

> **Avertissement scientifique** : Ce dépôt est un instrument de recherche méthodologique et de priorisation biomédicale sur données ouvertes. Il ne constitue ni un outil de diagnostic médical, ni une recommandation thérapeutique, ni la démonstration d'un remède clinique prouvé.

> **Livre Blanc complet (« Rien Caché »)** : Pour le bilan intégral, transparent et chiffré — incluant tous les résultats positifs, les résultats nuls/négatifs, les artefacts corrigés, les corrections FDR ($q_{\text{BH}}$) et les réplications externes — lire **[LIVRE_BLANC_TLOG_v2.22.0.md](LIVRE_BLANC_TLOG_v2.22.0.md)**.

---

## Pour commencer — Comment naviguer dans ce dépôt

| Votre objectif | Par où commencer |
|---|---|
| **Lire le bilan scientifique complet en 5 minutes** (positifs, négatifs, limites) | 👉 **[LIVRE_BLANC_TLOG_v2.22.0.md](LIVRE_BLANC_TLOG_v2.22.0.md)** |
| **Vérifier le lien exact Théorème ↔ Monolithe 2.17.0 ↔ Code ↔ Tests** | 👉 **[TABLE_CORRESPONDANCE_THEOREME_MONOLITHE.md](TABLE_CORRESPONDANCE_THEOREME_MONOLITHE.md)** |
| **Reproduire 100 % des calculs, tests et empreintes SHA-256 localement** | 👉 Lancer `python reproduce.py` (voir section ci-dessous) |
| **Consulter l'archive théorique brute intacte (`19/19` fichiers originaux)** | 👉 **[FindPrint/theoreme-tlog-archive](https://github.com/FindPrint/theoreme-tlog-archive)** |

---

## Résumé visuel des résultats clés (`v2.22.0` — avec FDR & réplications externes)

| Axe évalué | Jeu de données réel | Résultat principal (avec $p$ et **$q_{\text{BH}}$ FDR**) | Statut épistémique |
|---|---|---|---|
| **Théorème & Monolithe 2.17.0** (`Volet 0`) | 3 théorèmes + 10 séries réelles | `THEOREME_VERIFIE` ; équivalence exacte Monolithe ↔ modules **`< 1e-12`** | **Démontré** |
| **Signal non linéaire iso-spectral** (`Volet A5a`) | 12 paires BIDMC (PPG/ECG) vs IAAFT | Linéaires `0.583` → **`Lin + Monolithe = 0.889`** (`Δ = +0.306`, $p = 0.0020$, **$q_{\text{BH}} = 0.0200$**) | **Démontré** (en régime iso-spectral) |
| **Cardiologie réelle + Réplication externe** (`Volets A5b & A5d`) | Découverte `N = 15` (`chaos-hr`) + **Réplication `N = 83`** (`chf2db`+`nsr2db`) | Monolithe seul généralise (`AUC = 0.738 → 0.743`) et bat `SampleEn+PermEn` (`0.414`, $p = 0.002$), **mais ne bat pas les linéaires sur `N = 83`** (`0.743` vs `0.777`, $p = 0.256$ ; découverte `N = 10` : $p = 0.016$, $q_{\text{BH}} = 0.0533$) | **Réplication négative** vs linéaires (positif vs entropies seules) |
| **Marche neurodégénérative** (`Volets A3 & A5c`) | PhysioNet `gaitndd` (`N = 64` : Parkinson, Huntington, SLA) | `CV` linéaire domine (`0.936` ; bras linéaire `0.833–0.885`) ; **0/4 gains** pour le Monolithe ; AR(1) conditionnel répare Huntington ($p = 0.720$) | **Non démontré** (linéaire supérieur) |
| **Omique trié & biologie PDAC** (`Volet B`) | `GSE71989` (PDAC) & `GSE75741` (sein `MDA-MB-231`) | Tri `100 %` monotone sur `\|post-pre\|` bloqué ; top gène PDAC : **`INHBA` (`+6.259`)** + programme stromal (`COL1A1`, `POSTN`) | **Artefact réfuté** + signal biologique vérifié |
| **Survie clinique via `Monolithe --survie`** (`Volet C2`) | **4 TCGA (`N = 755`)** + **CPTAC-3 PDAC externe (`N = 134`)** | **Cox `inhba_z`** survit à FDR < 0,02 dans **MESO** (`HR 1.65`, $q = 0.00096$), **BLCA** (`HR 1.27`, $q = 0.0098$) et **TCGA PAAD** (`HR 1.35`, $q = 0.0183$) ; contrôle négatif propre **GBM** ($q = 0.524$). **CPTAC-3 externe** : même sens (`HR 1.134`), non significatif seul ($p = 0.279$) ; **méta-analyse PDAC (`N = 304`) : `HR = 1.233`, $p = 0.0131$** ($p_{\text{het}} = 0.297$). Dans **MESO**, `MTAP homdel` divise la médiane par 2 (`11.5 m` vs `23.3 m`, log-rank $q = 0.0012$). | **Démontré** (TCGA + méta PDAC `N=304`) / **Atténué** (CPTAC-3 seul) |
| **Structure 3D & sécurité cibles** (`Volets C & C2-3D`) | RCSB PDB **`9ZL4`** (`1.95 Å`) & **`8VEY`** (`2.44 Å`), TCGA (`N = 3 993`), DepMap | Contact coopératif direct **`MTA ↔ PRMT5i` = `3.50–3.52 Å`** ; interface `PRMT5–WDR77` (`308` contacts) à **`43.5–44.6 Å`** ; 6 cibles historiques DepMap pan-essentielles toxiques ; **0 essai actif** combinant `INHBA` + `PRMT5i`/`KRASi`. | **Démontré** (structural/triage) / **Hypothèse préclinique** (tri-axe) |

> **Note statistique (AUC < 0,5 en LOPO)** : Les valeurs d'AUC LOPO très inférieures à `0,5` observées sur certains descripteurs univariés faibles sur petits effectifs (`N = 10–31`) reflètent un biais classique d'anti-corrélation Leave-One-Out (inversion de pente sur signal nul) et **non** une inversion biologique.

---

## Architecture unifiée (Monolithe 2.17.0 au centre)

```mermaid
flowchart LR
    M["Monolithe 2.17.0 intact<br/>(SHA-256 dab8ea82...)"]
    M -->|"--theoreme-tlog & --ancres"| V0["Volet 0<br/>Preuve < 1e-12"]
    M -->|"7 ancres canoniques C1-C6"| VA5["Volet A5 + A5d<br/>4 bras + FDR BH (174 sujets)"]
    M -->|"--survie (Cox, KM, RMST, Brier)"| VC2["Volet C2<br/>4 TCGA + CPTAC-3 (889 pat.) + PDB 3D"]
    V0 --> R["reproduce.py<br/>29 tests pytest + 274 SHA-256"]
    VA5 --> R
    VC2 --> R
    VB["Volet B<br/>Omique invariant + gardes tri"] --> R
    VC["Volet C<br/>TCGA 3 993 + DepMap + ChEMBL + CT.gov"] --> R
```

---

## Reproduire en 1 commande (`.venv` isolé)

```bash
# Linux / macOS
python3 -m venv .venv
.venv/bin/python -m pip install -r requirements.txt
.venv/bin/python reproduce.py
sha256sum -c SHA256SUMS.txt
```

```powershell
# Windows (PowerShell)
python -m venv .venv
.venv\Scripts\python.exe -m pip install -r requirements.txt
.venv\Scripts\python.exe reproduce.py
```

### Exécuter directement le Monolithe 2.17.0
```bash
python monolithe/Monolithe_2_17_0_Theoreme_Tlog.py --theoreme-tlog --enable-theoreme-tlog --mode complet --seed 20261231
python monolithe/Monolithe_2_17_0_Theoreme_Tlog.py --survie --input data/biomed_evidence/tcga_paad_pdac_survival.csv --duree os_months --evenement os_event --groupe group_inhba --id patient_id --covariables inhba_z,mtap_homdel,kras_mut,age --folds 5 --n-perm 199 --exchangeability iid --seed 20261231
```

---

## Organisation du dépôt

```text
tlog-scientific-v2.18/
├── LIVRE_BLANC_TLOG_v2.22.0.md                  # Livre Blanc transparent complet (« Rien Caché »)
├── TABLE_CORRESPONDANCE_THEOREME_MONOLITHE.md   # Correspondance exacte Équations ↔ Monolithe ↔ Code ↔ Tests
├── METHODOLOGIE_ET_LIMITES.md                   # Discipline épistémique en 3 niveaux de preuve
├── .zenodo.json / CITATION.cff / CHANGELOG.md   # Métadonnées de citation & archivage DOI Zenodo
├── reproduce.py / SHA256SUMS.txt                # Point d'entrée unique + empreintes vérifiées en CI
├── monolithe/Monolithe_2_17_0_Theoreme_Tlog.py  # Monolithe 2.17.0 original intact (SHA-256 dab8ea82...)
├── src/                                         # 8 modules auditables (Volets 0, A1–A5d, B, C, C2)
├── data/                                        # 242 fichiers vérifiés (6 sources ouvertes + DATA_MANIFEST.json)
├── results/                                     # 26 artefacts CSV/JSON déterministes générés par reproduce.py
├── reports/                                     # Historique v2.18–v2.20 & audit forensique
└── tests/test_invariance_and_pipeline.py        # 29 tests automatisés (Monolithe, FDR, réplications, PDB 3D)
```

---

## Licences et attributions des données ouvertes
- **PhysioNet** : BIDMC v1.0.0 (`10.13026/C2208R`, ODC-By 1.0), `gaitndd` v1.0.0 (`10.13026/C27G6C`, ODC-By 1.0), `chaos-heart-rate` v1.0.0 (`10.13026/C23S3T`, ODbL v1.0), `chf2db` v1.0.0 (`10.13026/C29G60`, ODC-By 1.0) & `nsr2db` v1.0.0 (`10.13026/C2S881`, ODC-By 1.0).
- **NCBI GEO** (`GSE71989`, `GSE75741`, `GSE161365`) · **cBioPortal / TCGA PanCancer Atlas 2018 & CPTAC-3 Cell 2021** (https://www.cbioportal.org/) · **Open Targets & DepMap** (https://platform-docs.opentargets.org/licence) · **ChEMBL** (https://www.ebi.ac.uk/chembl/, CC BY-SA 3.0) · **ClinicalTrials.gov** (https://clinicaltrials.gov/) · **RCSB PDB `9ZL4` & `8VEY`** (https://www.rcsb.org/pages/usage-policy, CC0 1.0).
