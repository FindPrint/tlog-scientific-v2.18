# Inventaire exact du périmètre des données en Git & licences (`data/biomed_evidence/`)

> **Clarification documentaire (contre-audit `v2.23.1`, Section H)** : le dépôt sépare strictement les **données sources des nouvelles études** (jamais committées dans Git) des **extractions publiques historiques TCGA / CPTAC** conservées pour la reproductibilité des versions `v2.21.0`–`v2.23.1`.

---

## 1. Données strictement EXCLUES de Git (téléchargées localement & vérifiées SHA-256)

- **Étape B1 (`E-MTAB-6134` + `GPL13667`)** : aucune ligne individuelle de `E-MTAB-6134.sdrf.txt` (`309` sujets) ni matrice d'expression `ProcessedExpression.tsv` (`258 465 074` octets) n'est suivie par Git (`inputs_stage_b/` est ignoré via `.gitignore`). Seules les tables agrégées et empreintes (`study_b/results/`) sont suivies.
- **Étape B2 (`PhysioNet ltstdb v1.0.0` + `autonomic-aging-cardiovascular v1.0.0`)** : aucun enregistrement Holter individuel (`240` fichiers `.hea/.atr/.cnt`) ni tracé `autonomic-aging` (`120` fichiers `.hea/.dat` + `subject-info.csv`) n'est suivi par Git.
- **Étude H2 `v2.24.0` (PhysioNet LTSTDB)** : les signaux ECG, annotations `.sta`, fichiers de battements `.atr` et en-têtes `.hea` restent dans le cache local ignoré `inputs_stage_b/`. Le dépôt suit uniquement trois sorties agrégées : bilan de faisabilité avec noms publics de fichiers et empreintes sources, métriques globales et tableau par configuration/plis. Aucun tracé ECG, série RR par fenêtre ni score/prédiction patient-fenêtre n'est suivi.
- **Autres volets `v2.24.0` (`study_c/`)** : aucune nouvelle cohorte clinique ou donnée de survie individuelle n'est stockée dans Git.

---

## 2. Extractions publiques historiques suivies dans `data/biomed_evidence/` (`889` lignes dé-identifiées)

Cinq tables historiques issues de l'API publique **cBioPortal** contiennent des observations individuelles **dé-identifiées** (identifiants d'étude publics TCGA/CPTAC, durées de survie, statut vital, covariables cliniques et z-scores d'expression publics), conservées intactes afin de garantir la reproductibilité des versions historiques `v2.21.0`, `v2.22.0`, `v2.23.0` et `v2.23.1` :

| Fichier suivi dans `data/biomed_evidence/` | Lignes | Source publique primaire | Licence / Conditions de réutilisation |
|---|---:|---|---|
| `tcga_paad_pdac_survival.csv` | `170` | cBioPortal `paad_tcga_pan_can_atlas_2018` (TCGA PanCancer Atlas 2018) | Open-access TCGA clinical/mRNA summary data (NCI GDC / TCGA Data Use Policy ; zéro donnée nominative ; citation TCGA Research Network requise). |
| `tcga_gbm_survival.csv` | `100` | cBioPortal `gbm_tcga_pan_can_atlas_2018` (TCGA PanCancer Atlas 2018) | Open-access TCGA clinical/mRNA summary data (NCI GDC / TCGA Data Use Policy). |
| `tcga_meso_survival.csv` | `84` | cBioPortal `meso_tcga_pan_can_atlas_2018` (TCGA PanCancer Atlas 2018) | Open-access TCGA clinical/mRNA summary data (NCI GDC / TCGA Data Use Policy). |
| `tcga_blca_survival.csv` | `401` | cBioPortal `blca_tcga_pan_can_atlas_2018` (TCGA PanCancer Atlas 2018) | Open-access TCGA clinical/mRNA summary data (NCI GDC / TCGA Data Use Policy). |
| `cptac_2021_pdac_external_survival.csv` | `134` | cBioPortal `paad_cptac_2021` (Cao et al., *Cell* 2021, PMID `34534465`) | Open-access CPTAC-3 public summary table (NCI CPTAC Data Use Policy ; zéro donnée nominative ; attribution Cao et al. 2021 requise). |
| **Total historique** | **`889`** | **Extractions publiques dé-identifiées** | **Préservées pour non-régression `v2.21–v2.23` — ne pas réutiliser comme validation externe vierge en `v2.24.0`.** |

---

## 3. Autres ressources publiques dans `data/`

- **Séries physiologiques publiques historiques** (`data/raw_physionet_bidmc/`, `data/raw_physionet_gaitndd/`, `data/raw_physionet_chaos_hr/`, `data/raw_physionet_chf_nsr_external/`) : extraites de PhysioNet sous licence **ODC-By 1.0** / PhysioNet Open Data, vérifiées par empreintes SHA-256 officielles PhysioNet.
- **Snapshots biomédicaux agrégés** (`data/biomed_evidence/*.json`) : résumés agrégés publics cBioPortal (9 cancers TCGA, `N = 3 993`), Open Targets / DepMap, ChEMBL, ClinicalTrials.gov (snapshot `2026-12-31`), et audit structural 3D RCSB PDB (`9ZL4`, `8VEY`).
- **Sorties de recherche suivies** : `results/` (`26`) et `study_b/results/` (`12`) restent les sorties des versions historiques; `study_c/results/` contient uniquement les trois artefacts H2 agrégés et les empreintes de sources publiques. Les flux ECG et prédictions par fenêtre n'y figurent pas.
