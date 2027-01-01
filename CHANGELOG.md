# Changelog — T_log Scientific Pipeline

## [2.23.1] — 2027-01-01 (Erratum scientifique correctif suite à la contre-expertise de `v2.23.0`)
### Préservation historique
- `v2.23.0` (`ed74c31`), `v2.22.0` (`10e9d60`), `theoreme-tlog-archive` (`081cea8`), `Monolithe_2_17_0_Theoreme_Tlog.py` (`dab8ea82...`), `src/` et les 26 sorties principales `results/` restent strictement inchangés.

### Corrigé & ajouté (Priorités 1 à 8 de `TLog_ContreAudit_223`)
- **P1 — Manifestes & CI double OS (`ubuntu-latest` + `windows-latest`)** : ajout de `STAGE_B_SHA256SUMS_v2.23.1.txt` (`12` sorties `study_b/results/`), `study_b/fetch_stage_b_sources.py` (EBI/NCBI/PhysioNet SHA-256), exécution CI propre depuis dossier vide pour B1 + B2, égalité stricte des entiers/catégories et rapport séparé de `max_rel_raw` vs `max_rel_above_abs_tol` dans `scripts/verify_ci_contract.py`.
- **P2 — Correctif numérique B1 (`equal_profiles`)** : calcul d'un unique score `math.fsum` par profil clinique distinct dans `_pred_linear` (`0` égalité brisée sur `146` paires exactes ; `C_ref = 0.661830` ; `5/5` sorties B1 centrales identiques à l'octet à `grouped.json`).
- **P3 — Erreur de codage `Sex` (`autonomic-aging-cardiovascular`)** : PhysioNet code `0 = hommes`, `1 = femmes` ; le groupe `v2.23.0` (`Sex == 1`) est conservé et réétiqueté `women` (`0.3556–0.5289`), le groupe `Sex == 0` `men` est ajouté (`0.3911–0.6267`). Verdict remplacé par `BELOW_0_70_CUTOFF_NOT_EXCLUDED` (non-appariement individuel strict).
- **P4 — Pancréas (`B1`)** : formulation corrigée (« utilité prédictive additionnelle non démontrée dans les conditions étudiées »), `19` décès belges (`4` censurés) à 12 mois explicités, portée regroupée de la DFS clarifiée, rotation exploratoire des 4 centres ajoutée (`4/4` IC95 % incluant `0`).
- **P5 — Comparateurs `B2` (`ltstdb`)** : ajout de `dev_mean`, `OLS_u16`, `OLS_D_u16` (`0.11035` vs `tlog_flow 0.12281` à `4–6 h`, `Δ = +0.01245 [+0.00085; +0.02544]`), `persistence_same_scale`, et `flow_frozen_T0` (`0.12397`). `s2`/`s3` qualifiés de configurations à `2` et `3` signaux ECG.
- **P6 — Critère d'ischémie `.cnt` (`ltstdb`)** : `80` fichiers `.cnt` vérifiés SHA-256 ; `s3` contient `14/14` positifs (`0` négatif) pour A/B/C → `not_estimable_single_class`, AUC vide (jamais `0.5`). CV interne exploratoire `10 × 5-fold` sur `s2` ajoutée.
- **P7 & P8 — Réconciliation historique & statut du protocole** : `study_b/historical/versions_reconciliation_v2_22_v2_23.json` documente les `2` cellules `dM_C8_cond` modifiées entre `v2.22.0` et `v2.23.0` (`A5b`, `A5c`) ; `study_b/PROTOCOL_STATUS_v2.23.1.md` précise le statut de « protocole daté » (commit `3d9bbe5`).
- **Bilingue FR/EN** : ajout de `ENGLISH.md`, `LIVRE_BLANC_TLOG_v2.23.1.md`, `ERRATUM_ET_VERSIONS_v2.23.1.md`, et `36` tests automatisés.

## [2.23.0] — 2026-12-31 (Révision scientifique auditée « Rien Caché » + Étape B préenregistrée sur cohortes vierges)
### Étape A — Intégration intégrale de l'audit indépendant (`audit_independent/`)
- **Préservation historique stricte** : la Release [`v2.22.0`](https://github.com/FindPrint/tlog-scientific-v2.18/releases/tag/v2.22.0) (`10e9d60`) et `monolithe/Monolithe_2_17_0_Theoreme_Tlog.py` (`SHA-256 dab8ea82...`) restent strictement immuables.
- **Pancréas (sensibilité histologique, transfert & GEO)** : publication côte à côte de la sensibilité `HR 1.233 [1.045–1.455], p=0.0131` (`304`) → `1.176 [0.979–1.412], p=0.0832` (`147` Table S1 + `129` CPTAC canalaires) → `1.131 [0.944–1.355], p=0.1812` (`141+129` canalaires) → `1.149 [0.954–1.383], p=0.1422` (`263` harmonisés) ; `0/4` cohortes GEO (`N=353`, `240` décès) à $q_{\text{BH}} < 0.05$ ; transfert `TCGA 140 → CPTAC 123` (`ΔC = +0.018 [−0.023, +0.058]`, surestimation `+7.1` pts à 12 m) ; sensibilité de rang `GSE71989` (`#1 / #8 / #24`) et paires `GSE62452` (`49/60`, `+1.407`).
- **Témoins, confusions & registre** : documentation proéminente de `MESO MTAP+CDKN2A` (`28/28` co-délétions ; `HR 2.047 → 0.834` ajusté `CDKN2A`), `BLCA INHBA` (`1.267 → 1.174 [0.919–1.499]` ajusté `COL1A1/POSTN`), grille `1/128 s` en `A5b` (`AUC = 1.000`), confusion base=diagnostic en `A5d`, transfert `0.781` vs `0.754`, `Parkinson âge+sexe = 0.913` (`gaitndd`), `SLA n=13`, erreur spectrale IAAFT (`5 %`/`3.3 %`), et bornage exact de `ClinicalTrials.gov` (`31 déc. 2026`, `1 260` essais actifs, `30/62` en snapshot local, Phase I `PMID 39293516`).
- **Fondements mathématiques & reproductibilité CI** : hypothèse de continuité en $D$ du Théorème 1, vérification d'additivité sur $D$ sur 96 cas (`max_abs_err = 3.55e-15`), stabilisation `expm1` au point critique (`0.0` vs `2.53e-7`), stabilisation `iaaft_surrogate` (`unit_phase` sur modes nuls + `kind="stable"`) et `_rank_normal_z` (`rtol=atol=1e-11` sur égalités ULP des séries entières `1 Hz`), bornes discrètes `higuchi_fd > 2`, séparation `--survie` vs flot $T_{\log}$, `KeyError` strict ChEMBL, suppression du chemin absolu local dans les ancres JSON, mono-thread forcé `OPENBLAS/MKL/OMP=1`, et vérification CI complète depuis `results/` vide (`scripts/verify_ci_contract.py` + `34` tests `pytest`).

### Étape B — Deux études préenregistrées sur cohortes externes jamais touchées (`study_b/`)
- **B1 (`E-MTAB-6134`, `309` PDAC réséqués multicentriques)** : sur `284` patients complets (`177` décès), **`INHBA` corrèle à `r = 0.7416` avec le stroma `COL1A1/POSTN`**. Après ajustement clinique + stroma (`M1`), **`HR(inhba_z) = 0.8629 [0.681–1.093], p = 0.2209`** (`M2 +VAF+classe`: `0.842, p=0.197` ; `DFS`: `0.960, p=0.721`). Sur le centre externe réservé `Belgium` (`N = 79`), **`ΔBrier_12m = −0.00335 [−0.01209; +0.00420]`**, `ΔC = −0.0157` — utilité pronostique incrémentale **infirmée**.
- **B2 (`PhysioNet ltstdb` `80` Holters 24h + contrôle matériel `autonomic-aging` `30` appariés)** : sur `74` patients éligibles, le flot $T_{\log}$ bat la tendance empirique log-linéaire libre (`ΔRMSE = −0.0288`), mais reste **non supérieur ou inférieur** au comparateur linéaire `(âge, sexe, u(16))` sur même époque (`0.0710 vs 0.0674`) comme en prédiction future `4–6 h` sur le site externe `s3*` (`0.1228 vs 0.0973`, pente `−0.137`). Le contrôle matériel pur confirme l'absence de biais d'instrument en `leave-pair-out` (`AUC 0.356–0.529`).

## [2.22.0] — 2026-12-31 (Release publiable : FDR Benjamini-Hochberg, réplications externes N=83 + CPTAC-3 N=134, refonte README & Zenodo)
### Ajouté
- **Correction de tests multiples Benjamini-Hochberg (FDR / $q_{\text{BH}}$)** :
  - `Volet A5` (`m = 10` tâches découverte) : `A5a BIDMC vs IAAFT` survit à FDR < 0,05 ($q_{\text{BH}} = 0.0200$) ; `A5b CHF vs NSR` ($N = 10$) se place à la frontière ($p = 0.0160$, $q_{\text{BH}} = 0.0533$).
  - `Volet C2` (`m = 12` log-ranks TCGA + `m = 4` modèles Cox indépendants) : `inhba_z` survit à FDR < 0,02 dans **MESO** ($q = 0.00096$), **BLCA** ($q = 0.00982$) et **PAAD/PDAC** ($q = 0.01832$), contrôle négatif **GBM** ($q = 0.524$) ; dans **MESO**, les 3 log-ranks tiennent à $q \le 0.0051$ et Cox `mtap_homdel` à $q = 0.0278$.
- **Réplication cardiologique externe `Volet A5d` (`PhysioNet chf2db` 29 CHF + `nsr2db` 54 NSR = `83` patients réels)** : le Monolithe seul généralise (`0.7378 → 0.7433`) et bat nettement `SampleEn+PermEn` (`0.4138`, $p = 0.0020$), mais ne bat pas les baselines HRV linéaires sur `N = 83` (`0.7765`, $p = 0.256$). Total des sujets humains en séries temporelles : **`174`**.
- **Réplication PDAC externe `CPTAC-3 Cell 2021` (`paad_cptac_2021`, `N = 134`, `76` décès, `43.3 %` censurés)** via `Monolithe 2.17.0 --survie` + **méta-analyse PDAC combinée (`N = 304`)** : direction concordante (`HR = 1.134`, non significatif isolément $p = 0.2794$), et méta-analyse à effets fixes significative (**`HR = 1.233 [1.045; 1.455]`, $p = 0.0131$**, $p_{\text{het}} = 0.297$). Total survie clinique : **`889` patients**.
- **Refonte complète du `README.md`** pour lisibilité humaine en 10 secondes (accroche courte, Livre Blanc mis en avant, guide « Pour commencer », tableau synthétique visuel avec $p$ et $q_{\text{BH}}$, diagramme Mermaid, mise en garde LOO AUC < 0,5) + **`.zenodo.json`** pour archivage DOI.
- **Suite étendue à 29 tests automatisés** vérifiant FDR BH, réplications externes `A5d` (`N = 83`) et `CPTAC-3` (`N = 134`) et méta-analyse PDAC.

## [2.21.0] — 2026-12-31 (Livre Blanc « Rien Caché » : Option 1 Banc non linéaire 4 bras + Option 2 Survie Monolithe `--survie` & Structure 3D PDB)
### Ajouté
- **Livre Blanc transparent complet (`LIVRE_BLANC_TLOG_v2.21.0.md`)** : synthèse intégrale sans omission de toute la trajectoire v2.15 → v2.21.0, résultats positifs, négatifs, limites statistiques (biais d'anti-corrélation LOO sur petit N) et séparation épistémique en 3 niveaux.
- **Option 1 — Volet A5 (`src/tlog_nonlinear_benchmark.py`)** : banc non linéaire pré-enregistré à **4 bras** utilisant **directement les 7 fonctions canoniques du Monolithe 2.17.0** (`c1_confinement`, `higuchi_fd`, `permutation_entropy`, `two_nn_series`, `c4_ralentissement`, `levina_bickel_series`, `sample_entropy`) + pré-blanchiment AR(1) **conditionnel** à la garde de stationnarité, sur :
  - `A5a` : contrôle positif iso-spectral (`27` paires réelles vs IAAFT : `BIDMC` linéaires `0.583` → `Lin + Monolithe = 0.889`, `Δ = +0.306`, $p = 0.002$) ;
  - `A5b` : nouvelle cohorte cardiologique réelle **PhysioNet `chaos-heart-rate` v1.0.0** (`15` patients : NSR, CHF, AF ; `45` segments, SHA-256 vérifié) où les vraies ancres du Monolithe atteignent `0.738` sur `CHF vs NSR` (`Lin + Monolithe +0.102`, $p = 0.016$) et `0.804` sur `CHF+AF vs NSR` (surclassant les 6 proxies `C7/C8`) ;
  - `A5c` : réévaluation des `64` patients `gaitndd` avec les vraies ancres du Monolithe (confirmant honnêtement l'absence de gain au-dessus de `CV = 0.936` et la guérison de la dégradation Huntington par AR(1) conditionnel).
- **Option 2 — Volet C2 (`src/tlog_survival_monolithe.py`)** : exécution **directe de `Monolithe 2.17.0 --survie`** (L. 13666) sur **4 cohortes TCGA PanCancer Atlas 2018 complètes sans biais de sélection (`N = 755` patients : PAAD 170, GBM 100, MESO 84, BLCA 401)** × 3 stratifications (12 runs qualifiés). Établit `inhba_z` comme facteur pronostique péjoratif indépendant en Cox multivarié dans **PDAC** (`HR = 1.353`, $p = 0.0137$), **MESO** (`HR = 1.650`, $p = 0.00024$) et **BLCA** (`HR = 1.267`, $p = 0.00491$), un double signal massif `MTAP + INHBA` dans **MESO** (`10.9 m` vs `20.7 m`, $p = 0.00128$), et un contrôle négatif propre dans **GBM** ($p = 0.524$).
- **Audit structural expérimental 3D RCSB PDB (`data/biomed_evidence/pdb_prmt5_wdr77_structural_audit.json`)** : analyse atomique des complexes humains `PRMT5:WDR77 + MTA + TNG456` (**`9ZL4`**, `1.95 Å`) et `+ TNG908` (**`8VEY`**, `2.44 Å`), mesurant le contact coopératif direct `MTA ↔ inhibiteur` à `3.50–3.52 Å` et la séparation de `43.5–44.6 Å` avec l'interface `PRMT5–WDR77` (`308` contacts atomiques).
- **Suite de 26 tests automatisés** (dont équivalence `< 1e-12` entre les appels directs du Volet A5 et `mono.ancres_classes_base`, assertions Volet A5, Volet C2 `--survie` et PDB 3D).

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
