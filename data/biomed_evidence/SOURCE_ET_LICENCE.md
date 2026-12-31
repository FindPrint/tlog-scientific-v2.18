# Sources et licences — Snapshots biomédicaux vérifiés (`data/biomed_evidence/`, v2.21.0)

Tous les fichiers JSON et CSV de ce répertoire sont des extractions déterministes datées du **31 décembre 2026**, archivées avec empreintes SHA-256 dans `data/DATA_MANIFEST.json` et `SHA256SUMS.txt` afin de permettre une reproductibilité hors-ligne intégrale et auditable.

1. **cBioPortal / TCGA PanCancer Atlas 2018** (`tcga_pancancer_9cancers_mtap_kras.json` + 4 tables de survie clinique `tcga_paad_pdac_survival.csv`, `tcga_gbm_survival.csv`, `tcga_meso_survival.csv`, `tcga_blca_survival.csv`)
   - URL : https://www.cbioportal.org/
   - Études (Volet C, `N = 3 993`) : `paad_tcga_pan_can_atlas_2018`, `gbm_tcga_pan_can_atlas_2018`, `meso_tcga_pan_can_atlas_2018`, `luad_tcga_pan_can_atlas_2018`, `lusc_tcga_pan_can_atlas_2018`, `blca_tcga_pan_can_atlas_2018`, `coadread_tcga_pan_can_atlas_2018`, `brca_tcga_pan_can_atlas_2018`, `skcm_tcga_pan_can_atlas_2018`.
   - Études survie complète sans biais de sélection (Volet C2, `N = 755` patients dans l'intersection officielle CNA ∩ Mutations ∩ RNA-seq + OS_MONTHS/OS_STATUS) : PAAD (`N = 170`), GBM (`N = 100`), MESO (`N = 84`), BLCA (`N = 401`).
   - Licence : Données ouvertes TCGA / cBioPortal (attribution : Hoadley et al., *Cell* 2018 ; Cerami et al., *Cancer Discov* 2012).

2. **Open Targets Platform & DepMap CRISPR** (`ot_*.json`)
   - URL & Licence : https://platform-docs.opentargets.org/licence
   - Contenu : Essentialité pan-cancer et PDAC (DepMap), contrainte génétique gnomAD (LoF o/e), druggability (small molecule & antibody), safety liabilities et scores d'association PDAC (`MONDO_0005184`) pour 15 cibles.

3. **ChEMBL Database** (`ch_*.json`)
   - URL & Licence : https://www.ebi.ac.uk/chembl/ — https://chembl.gitbook.io/chembl-interface-documentation/about (CC BY-SA 3.0)
   - Contenu : Propriétés physicochimiques (MW, ALogP, TPSA, HBD/HBA, Ro5, QED) et SMILES canoniques des candidats cliniques/précliniques PRMT5, MAT2A, KRAS/RAS(ON) et PLK1.

4. **ClinicalTrials.gov API v2** (`ct_*.json`)
   - URL & Conditions : https://clinicaltrials.gov/ (domaine public / gouvernement fédéral US)
   - Contenu : Essais cliniques enregistrés en cancer du pancréas (PDAC) et tumeurs `MTAP`-délétées pour PRMT5, MAT2A, KRAS, PLK1, Activine A / Bimagrumab et WDR77.

5. **RCSB Protein Data Bank (PDB)** (`pdb_prmt5_wdr77_structural_audit.json`)
   - URL & Politique d'utilisation : https://www.rcsb.org/pages/usage-policy (CC0 1.0 Public Domain Dedication)
   - Requête exécutée : structures expérimentales humaines (*Homo sapiens*) contenant « PRMT5 » et « MTA » dans le titre, triées par meilleure résolution cristallographique.
   - Structures analysées : **`9ZL4`** (1.95 Å, complexe PRMT5:WDR77/MEP50 + MTA + TNG456 `A1C4I`) et **`8VEY`** (2.44 Å, complexe PRMT5:WDR77/MEP50 + MTA + TNG908 `A1AAV`). Contenu : contacts atomiques exacts ($\le 4.0\text{ Å}$) MTA–inhibiteur, poches catalytiques et interface protéine-protéine PRMT5–WDR77.
