# Changelog — T_log Scientific Pipeline

## [2.20.0] — 2026-12-31 (Unification Monolithe 2.17.0, multi-maladies réel & Volet C thérapeutique)
### Ajouté
- **Volet 0 — Intégration directe du Monolithe 2.17.0 & Théorème $T_{\log}$ (`monolithe/Monolithe_2_17_0_Theoreme_Tlog.py`, `src/tlog_monolithe_bridge.py`, `TABLE_CORRESPONDANCE_THEOREME_MONOLITHE.md`)** :
  - Exécution directe en CI de `--theoreme-tlog --enable-theoreme-tlog --mode complet` (Théorèmes 1, 2, 3 et flot de Bernoulli) et de `--ancres` sur vraie série clinique BIDMC.
  - Preuve numérique de non-régression côte à côte (`< 1e-12`) sur les opérateurs partagés (`T_log`, `tau_log`, flot de Bernoulli, `C1`, `C4 lag-1`, `variance`) sur 10 séries réelles, et export transparent des ancres canoniques du Monolithe (`C2 Higuchi`, `C3 TwoNN`, `C5 Levina-Bickel`, `C6 SampleEn`) face aux proxies rapides du module LOPO.
- **Volet A3 — Cohorte clinique réelle multi-maladies neurodégénératives (`PhysioNet gaitndd v1.0.0`, DOI `10.13026/C27G6C`, ODC-By 1.0)** : 64 sujets humains réels (16 contrôles sains, 15 Parkinson, 20 Huntington, 13 SLA/ALS) vérifiés contre le `SHA256SUMS.txt` officiel de PhysioNet, évalués en ablation LOPO stricte (brut vs pré-blanchi AR(1), baselines dynamiques et complètes).
- **Volet B — Garde de tri apparié (`detect_paired_diff_sort`) + biologie génique réelle `GSE71989`** : détection automatique du tri décroissant 100 % monotone sur `|post - pre|` dans les paires `GSE75741` (`wdr77` et `prmt5`), et extraction des top gènes PDAC (`INHBA` #1 à `+6.259`, signature stromale `COL1A1`/`POSTN`/`COL1A2`/`SULF1`).
- **Volet C — Audit thérapeutique & sécurité PDAC / Pan-Cancer (`src/tlog_therapeutic_audit.py`)** fondé sur des snapshots JSON vérifiés par SHA-256 :
  - **cBioPortal TCGA PanCancer Atlas 2018** : 3 993 patients réels sur 9 cancers (`MTAP`/`CDKN2A`/`KRAS`/`TP53`/`SMAD4`), établissant la convergence unique `MTAP + KRAS` du PDAC (`19.1 %`, soit `85.0 %` des PDAC `MTAP`-délétés).
  - **Open Targets Platform + DepMap CRISPR** : triage de sécurité, essentialité et druggability des 15 cibles PDAC (identification de 6 pièges pan-essentiels à haut risque de toxicité).
  - **ChEMBL Database** : profilage physicochimique de 10 candidats (PRMT5 1re vs 2e gén. MTA-coopérative, MAT2A, RAS(ON)/KRAS, PLK1).
  - **ClinicalTrials.gov API v2** : cartographie des essais actifs Phase 1–3 et analyse rigoureuse des lacunes cliniques.
- **Reproductibilité bit-à-bit & packaging international** : `.gitattributes`, `pyproject.toml`, `CITATION.cff`, `LICENSE`, environnement isolé `.venv`, suite de **18 tests automatisés**, et rapport forensique `reports/AUDIT_TECHNIQUE_ET_CORRECTIONS.md`.

### Corrigé
- **Suppression complète des stubs `PLACEHOLDER` sur GitHub** : tous les modules `src/`, `tests/`, `data/`, `results/`, `reports/` et `SHA256SUMS.txt` sont désormais complets et versionnés.
- **Correction de la CI factice (`.github/workflows/ci.yml`)** : retrait des contournements `|| true` et des tests ignorés ; exécution stricte de `python reproduce.py`, `pytest -v` et `sha256sum -c SHA256SUMS.txt`.
- **Déterminisme SHA-256 en CI** : retrait de `elapsed_seconds` du JSON maître haché afin que `sha256sum -c SHA256SUMS.txt` réussisse systématiquement *après* ré-exécution complète du pipeline.
- **Correction du biais de pliage AUC** : remplacement du pliage `max(auc, 1-auc)` par `auc_mann_whitney_signed` dans `src/tlog_longitudinal.py` et documentation transparente des 6 proxies rapides vs les estimateurs du monolithe v2.17.
- **Renommage honnête du Volet A4 synthétique** : retrait des fausses étiquettes cliniques (`PDAC`, `Cancer_sein`, `Diabete`) sur les équations jouets AR(1)/GARCH/logistique/marche aléatoire.

## [2.19.0] — 2026-12-31
- Élargissement PhysioNet BIDMC (12 patients 1 Hz, 6 patients 12,5 Hz), ajout du module LOPO + pré-blanchiment AR(1), correction `NaN` sur séries constantes. (Dépôt GitHub initialement poussé de manière partielle avec stubs — corrigé intégralement en v2.20.0.)

## [2.18.0] — 2026-12-31
- Création du pipeline initial Volet A (BIDMC 6 patients + synthétique) et Volet B (`tlog_omics_invariant.py`).

## [2.17.0] — Archive originale (`Tlog_PDAC_Package_2026-12-31.zip`)
- Version initiale du package PDAC avec monolithe v2.17.0.
