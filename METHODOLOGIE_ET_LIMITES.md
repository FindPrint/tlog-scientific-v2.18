# Méthodologie et limites scientifiques (v2.20.0)

Ce document applique une **séparation épistémique stricte** entre trois niveaux de preuve afin de garantir une auditabilité internationale sans aucune sur-revendication.

---

## 1. Ce qui est démontré numériquement et vérifié en CI (`python reproduce.py`)

### A. Invariance omique et détection d'artefacts d'ordre (Volet B)
- **Invariance de permutation exacte** : tous les descripteurs de `src/tlog_omics_invariant.py` sont strictement invariants par permutation des gènes (`max_abs_diff <= 1e-10`, mesuré `7.11e-15` sur `GSE71989`).
- **Artefact de tri monotone simple (`GSE71989`, PDAC, 54 675 sondes)** : le fichier `gene_diff_ranked_with_symbols.csv` est trié en ordre décroissant strict (`monotonic_step_fraction = 1.0`), ce qui crée un faux signal temporel `lag-1 = 0.999982` ($\tau = 883.24$) qui s'effondre à `0.000295` ($\tau = 1.00$) après mélange.
- **Artefact de tri apparié sur `|post - pre|` (`GSE75741`, sein MDA-MB-231 — découverte de l'audit v2.20.0)** : les deux couples `wdr77_pre/post` et `prmt5_pre/post` (27 710 lignes sans identifiants géniques) sont chacun **triés de façon 100 % monotone décroissante selon `|post - pre|`** (`monotonic_step_fraction = 1.0`). Cela explique simultanément la corrélation quasi nulle entre témoins (`0.0309`) et le fait que les anciens $\Delta \log \tau$ (`-0.293` vs `+1.482`) soient des artefacts purs de l'ordre des lignes. La garde `detect_paired_diff_sort` bloque désormais automatiquement ces tableaux.
- **Effet invariant sur `GSE75741`** : la variation de variance globale est modeste mais reproductible et invariante d'ordre (**WDR77 KD : −4,97 %** ; **PRMT5 KD : +4,58 %**, $p_{\text{perm,var}} = 0.005$), mais provient d'une lignée de cancer du sein (`MDA-MB-231`, `MTAP` peu fréquemment co-délété en BRCA : `3.3 %`), et ne constitue pas une preuve d'efficacité thérapeutique en PDAC.
- **Biologie génique réelle de `GSE71989` (PDAC vs pancréas normal)** : `INHBA` (Activine A) est le gène #1 sur-exprimé (`diff = +6.259`), suivi par un programme desmoplastique/stromal massif (`COL1A1`, `POSTN`, `COL1A2`, `SULF1`, `CTHRC1`, `COL3A1`), en miroir de la perte des gènes acinaires exocrines (`PNLIPRP1`, `CPA1`, `CTRL`, `CELA2B`, `SYCN`).

### B. Séries physiologiques et cliniques réelles (Volets A1–A3)
- **Transparence des descripteurs `tlog_features_6`** : les 6 descripteurs rapides utilisés pour le benchmark LOPO (`C1_confinement`, `C2_roughness = std(diff)/std`, `C4_lag1`, `C5_sq`, `C6_asym`, `C6_vol`) sont des proxies compacts à coût contrôlé, distincts des estimateurs géométriques lourds du monolithe v2.17 (`Higuchi`, `TwoNN`, `Levina-Bickel`, `SampleEn`).
- **PhysioNet BIDMC v1.0.0** (12 patients ICU réels, 42 séries) : le pré-blanchiment `AR(1)` corrige la non-stationnarité sur `1 Hz` (`62.5 % -> 29.2 %`) et relève fortement l'AUC de `C7/C8` seul (`0.444 -> 0.701`), mais sur cet effectif (`6` à `12` patients) le gain net $\Delta\text{AUC}$ ajouté aux baselines scalaires reste **non significatif** ($p \ge 0.304$). De plus, BIDMC évalue la discrimination de *canaux physiologiques* (`PLETH` vs `ECG`, `HR` vs `RESP`), pas un diagnostic de maladie.
- **PhysioNet `gaitndd` v1.0.0** (64 sujets humains réels : 16 contrôles sains, 15 Parkinson, 20 Huntington, 13 SLA/ALS) : première validation clinique *maladie vs contrôle sain* en LOPO strict sans fuite patient. Les résultats exacts (positifs ou négatifs) sont rapportés sans sélection dans `results/voletA3_ablation_lopo_neurodegeneratif.csv` et `reports/RAPPORT_COMPLET_v2.20.0.md`.

### C. Preuves biomédicales publiques et triage de sécurité PDAC / Pan-Cancer (Volet C)
- **TCGA PanCancer Atlas 2018 (3 993 patients réels, 9 cancers)** : le PDAC présente `22.5 %` de délétion homozygote `MTAP` (40/178), dont **`85.0 %` sont co-mutés `KRAS`** (`19.1 %` de toute la cohorte PDAC — soit `5.8×` plus que le second cancer, LUAD `3.3 %`).
- **Triage de sécurité DepMap / Open Targets sur la shortlist PDAC** : 6 cibles de la shortlist historique (`PHF5A`, `PLK1`, `CDK1`, `ATP6V1A`, `CDC5L`, `NRF1`) sont des gènes **pan-essentiels** (`coreEss = True`, `DepMap <= -1.09` sans gain de sélectivité PDAC), exposant à une toxicité systémique majeure (confirmée par le retrait de l'essai PDAC `NCT06398587` pour l'inhibiteur PLK1 onvansertib). À l'inverse, `KRAS` présente une sélectivité PDAC massive (`DepMap PDAC -2.08` vs `pan-cancer -0.52`), `PRMT5`/`WDR77`/`MAT2A` ne disposent d'une fenêtre sélective **que** via le mécanisme MTA-coopératif dans les tumeurs `MTAP`-délétées, et `INHBA` est non essentiel en cellules saines (`DepMap +0.03`).

---

## 2. Ce qui reste une hypothèse testable (non prouvée ici)

- **Hypothèse translationnelle H2 (tri-axe PDAC)** : l'association du ciblage intrinsèque biomarqué (`PRMT5i` MTA-coopératif + `RAS(ON)i` en PDAC `MTAP-del / KRAS-mut`) avec un blocage stromal/anti-cachexie de l'axe `INHBA` / Activine A (gène #1 sur-exprimé dans `GSE71989`, zéro essai combiné actif sur ClinicalTrials.gov) reste une **hypothèse préclinique rationnelle** nécessitant une validation *in vitro* (co-cultures organoïdes PDAC + CAF) et *in vivo* (modèles syngéniques/PDX `MTAP`-null `KRAS`-mutés).
- **Utilité clinique prospective de T_log** : aucune prédiction prospective de rechute ou de résistance thérapeutique sur séries longitudinales cliniques (ex. `ctDNA`, ECG continu, CGM) n'est encore démontrée hors échantillon.

---

## 3. Ce qui n'est PAS démontré (limites absolues)

- **Aucun diagnostic médical ni aucune recommandation thérapeutique clinique** ne doit être tiré de ce dépôt.
- **Aucun nouveau remède clinique prouvé** n'est revendiqué par T_log ou par cet audit computationnel.
- **Le Volet A4 (`voletA4_synthetique_multimaladies.csv`) est 100 % synthétique** (équations mathématiques contrôlées : AR(1), rampe CSD, GARCH(1,1), logistique, marche aléatoire) et ne représente jamais des dossiers patients réels.
