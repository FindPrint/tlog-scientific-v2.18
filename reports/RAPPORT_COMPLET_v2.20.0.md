# Rapport scientifique complet — T_log Scientific Pipeline v2.20.0

**Date** : 31 décembre 2026 | **Graine déterministe** : `20261231` | **Tests automatisés** : `22/22 OK` | **NaN** : `0` | **Déterminisme SHA-256** : vérifié bit-à-bit

> **Avertissement épistémique international** : Ce rapport sépare strictement (1) les résultats mathématiques et numériques démontrés et rejouables par `python reproduce.py`, (2) les preuves biomédicales issues de bases publiques ouvertes (TCGA, Open Targets/DepMap, ChEMBL, ClinicalTrials.gov, PhysioNet, NCBI GEO), et (3) les hypothèses précliniques ou méthodologiques testables. **Aucun remède clinique prouvé ni aucun outil de diagnostic médical n'est revendiqué.**

---

## Volet 0 — Exécution directe du Monolithe 2.17.0 et preuve de non-régression avec les modules `src/`

Le Monolithe original (`monolithe/Monolithe_2_17_0_Theoreme_Tlog.py`, 853 599 octets, SHA-256 `dab8ea820beacd763d5d1efbf6a36b56b46466c311dc6764c131cb169f614667`, identique octet-pour-octet à `ThéorèmeTlog.zip`) est désormais exécuté directement dans le pipeline principal via `src/tlog_monolithe_bridge.py` :

1. **Vérification officielle des 3 théorèmes $T_{\log}$ (`--theoreme-tlog --enable-theoreme-tlog --mode complet`)** :
   - Statut global : **`THEOREME_VERIFIE`** (`reference4_universelle_demontree: false`, `verdict_regime: null`).
   - **Volet 1 (Unicité axiomatique + garde de support)** : **`AXIOMES_VERIFIES`** (erreur max A1–A5 = `1.78e-15`) ; les 7 estimateurs de classe C2 (`Higuchi`, `Katz`, `Petrosian`, `Sevcik`, `BoxCounting`, `DFA_Dim`, `PermutationEntropy`) sont formellement prouvés incompatibles avec $R = 4$ (signe négatif figé par topologie).
   - **Volet 2 (Non-injectivité de la moyenne sur C1–C8)** : **`SEPARATION_NON_CONVERGENTE_DEMONTREE`** ; preuve algébrique ($\rho_{\text{perte}} = 1.0$) et paire canonique `AR(1)` vs chaos logistique ($\rho_{\text{perte}} = 0.5772$, soit `57.7 %` d'information perdue par moyenne scalaire).
   - **Volet 3 (Bifurcation transcritique du flot $\frac{du}{d\ln b} = s(R - D)u - a u^2$)** : **`THEOREME_ANALYTIQUE_VERIFIE`** (erreur max RK4 vs solution exacte de Bernoulli = `2.47e-09` sur $D \in \{2, 3, 4, 5, 6\}$).
2. **Preuve numérique d'équivalence exacte Monolithe 2.17.0 vs modules `src/` (10 séries réelles)** :
   - `T_log(b, D; R, s)` : écart max = **`0.0`**
   - `tau_log(D; R, s)` : écart max = **`0.0`**
   - `flot_bernoulli_exact` : écart max = **`4.44e-16`**
   - `C1` confinement (`moins_log_ratio_ecart_type`) : écart max = **`2.22e-16`**
   - `C4` ralentissement (`lag1`) : écart max = **`3.89e-15`**
   - `C4` susceptibilité (`variance`) : écart max = **`0.0`**
3. **Transparence complète sur les 4 proxies rapides du module LOPO** : les ancres canoniques complètes du Monolithe (`C2 Higuchi`, `C3 TwoNN`, `C4 tau intégré`, `C5 Levina-Bickel`, `C6 SampleEn`) sont exportées côte à côte avec les proxies rapides de `tlog_longitudinal.py` (`C2_roughness`, `C5_sq`, `C6_asym`, `C6_vol`) dans `results/volet0_correspondance_monolithe_vs_modules.csv` et cartographiées ligne par ligne dans [TABLE_CORRESPONDANCE_THEOREME_MONOLITHE.md](../TABLE_CORRESPONDANCE_THEOREME_MONOLITHE.md).

---

## Volet A — Séries temporelles physiologiques et cliniques réelles (76 sujets humains réels)

### A1 & A2 — PhysioNet BIDMC v1.0.0 (12 patients ICU réels, 42 séries, DOI `10.13026/C2208R`, ODC-By 1.0)
> **Nature exacte** : discrimination de *canaux physiologiques* (non-maladie) — sert de banc de calibration technique pour le pré-blanchiment `AR(1)` en LOPO strict.

| Tâche BIDMC (canaux) | Signal | Seg. / Pat. | `C7/C8` seul | Baselines seules | Combiné | ΔAUC net [IC95 %] | $p_{\text{boot}}$ | Non-stat. | Verdict |
|---|---|---:|---:|---:|---:|---:|---:|---:|---|
| `PLETH` vs `ECG II` (12,5 Hz) | Brut | 24 / 6 | 0,5486 | 0,9097 | 0,9236 | +0,0139 [0,0000 ; 0,0417] | 0,784 | 0,0 % | Gain non significatif |
| `PLETH` vs `ECG II` (12,5 Hz) | Pré-blanchi AR(1) | 24 / 6 | **0,7222** | 0,9097 | 0,9236 | +0,0139 [0,0000 ; 0,0417] | 0,784 | 4,2 % | Gain non significatif |
| `HR` vs `RESP` (1 Hz) | Brut | 24 / 12 | 0,4444 | 0,5764 | 0,6042 | +0,0278 [−0,1319 ; 0,1528] | 0,940 | 62,5 % | Gain non significatif |
| `HR` vs `RESP` (1 Hz) | Pré-blanchi AR(1) | 24 / 12 | **0,7014** | 0,5764 | 0,6528 | +0,0764 [−0,0556 ; 0,2745] | 0,304 | **29,2 %** | Gain non significatif |

### A3 — NOUVEAU : Cohorte clinique réelle multi-maladies neurodégénératives (`PhysioNet gaitndd v1.0.0`, 64 sujets réels, DOI `10.13026/C27G6C`, ODC-By 1.0)
Première validation clinique **maladie vs contrôle sain** en LOPO strict (zéro fuite inter-patients) sur 64 sujets réels : **16 contrôles sains, 15 Parkinson, 20 Huntington, 13 SLA (ALS)**. Baselines complètes = `mean, CV, lag-1, entropie spectrale, CUSUM`.

| Comparaison clinique réelle (LOPO strict) | Signal | $N$ (Mal. / Sain) | `C7/C8` seul | Baselines complètes | Combiné | ΔAUC net [IC95 %] | $p_{\text{boot}}$ | Non-stat. | Verdict |
|---|---|---:|---:|---:|---:|---:|---:|---:|---|
| **Parkinson vs Contrôle** | Brut | 31 (15 / 16) | 0,1125 | **0,8333** | 0,8042 | −0,0292 [−0,0877 ; 0,0000] | 0,184 | 3,2 % | Aucun gain ajouté |
| **Parkinson vs Contrôle** | Pré-blanchi AR(1) | 31 (15 / 16) | 0,1667 | **0,8333** | 0,8083 | −0,0250 [−0,1167 ; 0,0321] | 0,544 | 0,0 % | Aucun gain ajouté |
| **Huntington vs Contrôle** | Brut | 36 (20 / 16) | **0,7312** | **0,8719** | 0,8562 | −0,0156 [−0,0917 ; 0,0610] | 0,756 | 2,8 % | Aucun gain ajouté |
| **Huntington vs Contrôle** | Pré-blanchi AR(1) | 36 (20 / 16) | 0,4969 | **0,8719** | 0,8125 | **−0,0594 [−0,1352 ; −0,0048]** | **0,024** | 0,0 % | **Dégradation significative** |
| **SLA (ALS) vs Contrôle** | Brut | 29 (13 / 16) | 0,6779 | 0,8846 | **0,9327** | +0,0481 [−0,0515 ; 0,1734] | 0,356 | 6,9 % | Gain num. non significatif |
| **SLA (ALS) vs Contrôle** | Pré-blanchi AR(1) | 29 (13 / 16) | 0,6202 | 0,8846 | 0,8125 | −0,0721 [−0,1850 ; 0,0055] | 0,092 | 0,0 % | Aucun gain ajouté |
| **Toutes Neurodégén. vs Contrôle** | Brut | 64 (48 / 16) | 0,6432 | 0,8763 | 0,8854 | +0,0091 [−0,0557 ; 0,0671] | 0,684 | 6,3 % | Gain num. non significatif |
| **Toutes Neurodégén. vs Contrôle** | Pré-blanchi AR(1) | 64 (48 / 16) | 0,3424 | 0,8763 | 0,8451 | −0,0312 [−0,0694 ; 0,0013] | 0,084 | 0,0 % | Aucun gain ajouté |

**Deux enseignements scientifiques majeurs (Volet A)** :
1. **Résultat négatif honnête sur la supériorité prédictive** : sur **20 évaluations LOPO réelles** (4 BIDMC + 16 `gaitndd`, `N = 76` sujets humains), l'ajout de `C7/C8` aux baselines scalaires simples n'atteint **aucun gain positif statistiquement significatif** (`0/20`, $p \ge 0.304$ dès que $\Delta\text{AUC} > 0$). Les baselines classiques seules atteignent déjà `AUC = 0.83–0.88` sur les 3 maladies neurodégénératives.
2. **Découverte méthodologique sur le pré-blanchiment AR(1)** : le pré-blanchiment AR(1) est **bénéfique** lorsque les séries sont dominées par des dérives non stationnaires (BIDMC 1 Hz : `62.5 %` non stationnaires, `C7/C8` seul `0.444 → 0.701`), mais **détruit le signal biologique** lorsqu'il est appliqué aveuglément à des rythmes stationnaires dont la corrélation longue portée *est* le biomarqueur de la maladie (`gaitndd` Huntington : `C7/C8` `0.731 → 0.497`, dégradation significative $\Delta\text{AUC} = -0.0594$, $p = 0.024$). Le pré-blanchiment doit donc être **conditionné à la garde de stationnarité**.

### A4 — Stress-test synthétique contrôlé (strictement `SYNTHETIQUE_CALIBRE_NON_CLINIQUE`)
Les étiquettes cliniques trompeuses de v2.18/v2.19 ont été retirées au profit des noms mathématiques exacts (`AR1`, `CSD_rampe`, `GARCH11`, `Logistique_r395`, `Oscillateur_asymetrique`, `Marche_aleatoire`), et l'AUC est désormais signée (sans pliage optimiste). Voir `results/voletA4_synthetique_multimaladies.csv`.

---

## Volet B — Omique invariant par permutation, garde de tri apparié et biologie PDAC (`GSE71989`, `GSE75741`)

1. **Artefact de tri monotone simple (`GSE71989`, PDAC vs normal, 54 675 sondes, PMID `27363020`)** :
   - Détecté automatiquement (`is_sorted = True`, `direction = decroissant`). L'ancien `lag-1` passe de **`0,999982`** à **`0,000295`** après mélange (confirmé directement sur `c4_ralentissement` du Monolithe en Volet 0). Invariance exacte vérifiée (`max_abs_diff = 7,11e-15`).
2. **NOUVEAU — Artefact de tri apparié sur `|post - pre|` (`GSE75741`, sein MDA-MB-231, PMID `28977470`)** :
   - L'audit v2.20.0 démontre que les deux paires `wdr77_pre/post` et `prmt5_pre/post` (27 710 lignes sans IDs géniques) sont chacune **triées à 100,0 % en ordre décroissant strict de `|post - pre|`** (`detect_paired_diff_sort` : `|post-pre|:decroissant`, fraction = `1.0`).
   - Cela réfute définitivement l'interprétation antérieure des $\Delta \log \tau$ (`−0,293` vs `+1,482`) comme signal de ralentissement critique. L'effet invariant de variance globale (**WDR77 KD : −4,97 %** ; **PRMT5 KD : +4,58 %**, $p_{\text{perm,var}} = 0,005$) est réel numériquement mais provient d'une lignée de cancer du sein (`BRCA`, où `MTAP` n'est délété que dans `3.3 %` des cas), non du PDAC.
3. **Biologie génique réelle de `GSE71989` (PDAC vs pancréas normal)** :
   - **Top sur-exprimés (programme stromal/desmoplastique & cachexie)** : **`INHBA` (+6,259, gène #1 sur 54 675 sondes)**, `COL1A1` (+5,840), `POSTN` (+5,687), `COL1A2` (+5,337), `SULF1` (+5,321), `CTHRC1` (+5,174), `S100P` (+5,155), `COL3A1` (+4,808).
   - **Top sous-exprimés (perte d'identité acinaire exocrine)** : `ALB` (−6,717), `SYCN` (−6,163), `PNLIPRP1` (−6,060), `CTRL` (−6,058), `CPA1` (−6,042), `CUZD1` (−5,991), `CELA2B` (−5,978), `GCG` (−5,962).

---

## Volet C — Audit thérapeutique, sécurité et pistes rationnelles (PDAC & 9 cancers, `N = 3 993` patients TCGA)

### C1 — Cartographie génomique Pan-Cancer (`cBioPortal TCGA PanCancer Atlas 2018`, `N = 3 993` patients complets)

| Cancer (TCGA PanCancer Atlas) | $N$ complets | `MTAP` homdel | `CDKN2A` homdel | `KRAS` muté | **`MTAP` homdel + `KRAS` muté** | Allèles `KRAS` dominants |
|---|---:|---:|---:|---:|---:|---|
| **PDAC (Pancréas, `PAAD`)** | **178** | **22,47 % (40)** | 29,21 % | **65,73 %** | **19,10 % (34 — 85 % des `MTAP`-del !)** | G12D (49), G12V (33), G12R (25) |
| **GBM (Glioblastome)** | 380 | **43,68 % (166)** | 56,05 % | 0,53 % | 0,53 % | G12D (2) |
| **MESO (Mésothéliome)** | 86 | **32,56 % (28)** | 45,35 % | 1,16 % | 0,00 % | G12C (1) |
| **BLCA (Vessie)** | 407 | **26,04 % (106)** | 31,94 % | 3,69 % | 1,97 % | G12D (6) |
| **SKCM (Mélanome)** | 363 | 19,83 % (72) | 30,85 % | 2,48 % | 0,00 % | G12D (2) |
| **LUSC (Poumon épidermoïde)** | 484 | 19,42 % (94) | 26,24 % | 1,45 % | 0,21 % | V14I (1) |
| **LUAD (Poumon adénocarc.)** | 511 | 12,13 % (62) | 16,83 % | 30,72 % | 3,33 % (17) | G12C (67), G12V (36), G12D (19) |
| **BRCA (Sein)** | 1 052 | 3,33 % (35) | 4,37 % | 0,57 % | 0,00 % | G12V (3) |
| **COADREAD (Colorectal)** | 532 | 1,13 % (6) | 1,13 % | 40,79 % | 0,56 % | G12D (57), G12V (49), G13D (37) |

**Constat clé** : Le **PDAC** est de très loin le cancer humain où convergent le plus fortement la délétion homozygote `MTAP` (9p21) et la mutation oncogénique `KRAS` (**`19,1 %`** de la cohorte TCGA, soit **`85 %`** des PDAC `MTAP`-délétés — **5,8×** plus que le second cancer, LUAD à `3,3 %`).

### C2 — Triage de sécurité, essentialité DepMap et druggability (Open Targets Platform + DepMap CRISPR)

L'audit des 15 cibles (shortlist PDAC historique + axes `KRAS`/`MTAP`/`PRMT5`/`MAT2A`/`INHBA`) révèle un résultat critique qui évite des impasses toxiques :

| Tier translationnel | Gènes | DepMap Pan-Cancer → PDAC | Diagnostic sécurité & fenêtre thérapeutique |
|---|---|---|---|
| **Tier 1 — Oncogène sélectif PDAC** | **`KRAS`** | `-0,519` → **`-2,084`** ($\Delta = -1,565$) | Sélectivité PDAC massive ; 62 essais `KRAS` recrutant en PDAC dont **Phase 3** `daraxonrasib` (`NCT07491445`) et `zoldonrasib` (`NCT07621718`). |
| **Tier 1 — Létalité synthétique conditionnée `MTAP`-null** | **`PRMT5`, `WDR77`, `MAT2A`** | `-1,21 à -1,36` → `-1,33 à -1,57` | **Tous trois sont `coreEss = True`** : une inhibition systémique non sélective échoue par toxicité hématologique (1re gén. `pemrametostat` `CHEMBL4466233`, `onametostat` `CHEMBL4249337`). Fenêtre sélective **uniquement via inhibiteurs MTA-coopératifs** (`MRTX1719/navlimetostat` `CHEMBL5075255`, `TNG462/vopimetostat` `CHEMBL6160758`) dans les tumeurs `MTAP`-délétées (`22,5 %` PDAC, `43,7 %` GBM, `32,6 %` MESO, `26,0 %` BLCA). |
| **Tier 2 — Axe stromal / cachexie non essentiel** | **`INHBA`** (Activine A) | **`+0,028` → `+0,033`** (`coreEss = False`) | **Gène #1 sur-exprimé dans `GSE71989` PDAC (`+6,259`)**, zéro toxicité housekeeping, axe anticorps/ActRIIB en Phase 3/4, **0 essai actif** combiné avec `PRMT5i`/`RAS(ON)i`. |
| **Biomarqueurs de sélection (perte 9p21)** | `MTAP`, `CDKN2A` | `+0,019` à `+0,150` | Suppresseurs / métabolisme perdus en 9p21 : servent à stratifier les patients (`22,5 %` PDAC). |
| **Tier 3 — Sélectivité faible, non ciblés** | `ZBTB17`, `E4F1` | `-0,46 à -0,58` → `-0,50 à -0,64` | Dépendance modeste et plate ; 0 candidat clinique ; pas de fenêtre thérapeutique prouvée. |
| **Tier 4 — Pièges pan-essentiels toxiques (à dé-prioriser)** | **`PHF5A`, `PLK1`, `CDK1`, `ATP6V1A`, `CDC5L`, `NRF1`** | **`-1,09 à -2,83`** (identique partout) | **6 cibles de la shortlist historique tuent toutes les cellules saines et tumorales sans sélectivité** (essai Phase 2 PDAC `NCT06398587` sur `PLK1` onvansertib **retiré**). |

### C3 — Paysage clinique 2026 (`ClinicalTrials.gov`) & Hypothèses rigoureusement graduées

- **H1 — Validation clinique convergente (déjà en Phase 1–3, non « nouvelle découverte »)** : l'axe `MTAP`-délété (`PRMT5`/`WDR77`) + `RAS(ON)` / `MAT2A` est déjà activement testé en clinique internationale : **`NCT07076121`** (Phase 2/3 Navlimetostat + Gemcitabine/Nab-paclitaxel en PDAC), **`NCT07492680`** (Phase 2 Navlimetostat + Daraxonrasib), **`NCT06922591`** (Phase 1/2 TNG462 + RMC-9805/RMC-6236 en PDAC & NSCLC), **`NCT06188702`** & **`NCT07277413`** (`PRMT5i + MAT2Ai`), **`NCT07382544`** (`MRTX1719 + Olaparib`), **`NCT06883747`** & **`NCT07485049`** (GBM `MTAP`-délété).
- **H2 — Hypothèse préclinique testable sur une lacune vérifiée (non prouvée cliniquement)** : combiner dans le sous-groupe **`MTAP`-délété + `KRAS`-muté** (`19,1 %` des PDAC) le ciblage intrinsèque (`PRMT5i` MTA-coopératif + `RAS(ON)i`) avec un blocage **stromal / anti-cachexie de l'axe `INHBA` (Activine A / ActRIIB)** — le signal #1 de `GSE71989` (`+6,259`), non essentiel dans les cellules saines, pour lequel **0 essai combiné actif** n'existe sur ClinicalTrials.gov. Protocole de test minimal : co-culture organoïdes PDAC `MTAP`-null `KRAS`-G12D + fibroblastes CAF, mesure viabilité + remodelage ECM (`COL1A1`/`POSTN`) + modèle murin de cachexie PDAC.
- **H3 — Remède technique prouvé pour l'instrument `T_log` (démontré numériquement en v2.20.0)** :
  1. Garde de tri simple + garde de tri apparié `|post - pre|` bloquant les faux signaux omiques ;
  2. Pré-blanchiment `AR(1)` **conditionné à la garde de stationnarité** (bénéfique sur dérives BIDMC 1 Hz, à proscrire sur rythmes stationnaires `gaitndd`) ;
  3. Pont de non-régression automatisé verrouillant le Monolithe 2.17.0 et les modules `src/` à `< 1e-12` ;
  4. Reproductibilité bit-à-bit vérifiée en CI stricte sans aucun contournement `|| true`.
