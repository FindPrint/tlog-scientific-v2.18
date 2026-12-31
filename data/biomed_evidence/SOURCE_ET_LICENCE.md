# Sources et licences — Snapshots biomédicaux vérifiés (`data/biomed_evidence/`, v2.20.0)

Tous les fichiers JSON de ce répertoire sont des extractions déterministes datées du **31 décembre 2026**, archivées avec empreintes SHA-256 dans `data/DATA_MANIFEST.json` et `SHA256SUMS.txt` afin de permettre une reproductibilité hors-ligne intégrale et auditable.

1. **cBioPortal / TCGA PanCancer Atlas 2018** (`tcga_pancancer_9cancers_mtap_kras.json`)
   - URL : https://www.cbioportal.org/
   - Études : `paad_tcga_pan_can_atlas_2018`, `gbm_tcga_pan_can_atlas_2018`, `meso_tcga_pan_can_atlas_2018`, `luad_tcga_pan_can_atlas_2018`, `lusc_tcga_pan_can_atlas_2018`, `blca_tcga_pan_can_atlas_2018`, `coadread_tcga_pan_can_atlas_2018`, `brca_tcga_pan_can_atlas_2018`, `skcm_tcga_pan_can_atlas_2018` (`N = 3 993` patients complets CNA + mutations).
   - Licence : Données ouvertes TCGA / cBioPortal (attribution recommandée : Hoadley et al., *Cell* 2018 ; Cerami et al., *Cancer Discov* 2012).

2. **Open Targets Platform & DepMap CRISPR** (`ot_*.json`)
   - URL & Licence : https://platform-docs.opentargets.org/licence
   - Contenu : Essentialité pan-cancer et PDAC (DepMap), contrainte génétique gnomAD (LoF o/e), druggability (small molecule & antibody), safety liabilities et scores d'association PDAC (`MONDO_0005184`) pour 15 cibles.

3. **ChEMBL Database** (`ch_*.json`)
   - URL & Licence : https://www.ebi.ac.uk/chembl/ — https://chembl.gitbook.io/chembl-interface-documentation/about (CC BY-SA 3.0)
   - Contenu : Propriétés physicochimiques (MW, ALogP, TPSA, HBD/HBA, Ro5, QED) et SMILES canoniques des candidats cliniques/précliniques PRMT5, MAT2A, KRAS/RAS(ON) et PLK1.

4. **ClinicalTrials.gov API v2** (`ct_*.json`)
   - URL & Conditions : https://clinicaltrials.gov/ (domaine public / gouvernement fédéral US)
   - Contenu : Essais cliniques enregistrés en cancer du pancréas (PDAC) et tumeurs `MTAP`-délétées pour PRMT5, MAT2A, KRAS, PLK1, Activine A / Bimagrumab et WDR77.
