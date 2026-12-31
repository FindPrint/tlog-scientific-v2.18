# Livre Blanc Scientifique $T_{\log}$ — v2.21.0 (« Rien Caché »)

**Audit méthodologique complet, unification du Monolithe 2.17.0, banc non linéaire pré-enregistré à 4 bras (`91` sujets humains réels), omique invariant par permutation, survie clinique TCGA (`N = 755` via `--survie`) et biologie structurale 3D (`PRMT5:WDR77 + MTA`, PDB `9ZL4` & `8VEY`)**

- **Version** : `2.21.0-whitepaper-nonlinear-survival` (date de référence : `2026-12-31`, graine déterministe : `20261231`)
- **Dépôt scientifique reproductible** : https://github.com/FindPrint/tlog-scientific-v2.18
- **Archive théorique historique intacte (19/19 fichiers)** : https://github.com/FindPrint/theoreme-tlog-archive
- **Référence canonique exécutée directement** : [`monolithe/Monolithe_2_17_0_Theoreme_Tlog.py`](monolithe/Monolithe_2_17_0_Theoreme_Tlog.py) (`853 599` octets, SHA-256 `dab8ea820beacd763d5d1efbf6a36b56b46466c311dc6764c131cb169f614667`)
- **Table de correspondance ligne par ligne** : [`TABLE_CORRESPONDANCE_THEOREME_MONOLITHE.md`](TABLE_CORRESPONDANCE_THEOREME_MONOLITHE.md)

> **Engagement de transparence absolue (« Rien Caché »)** : Ce Livre Blanc consigne **intégralement** les succès, les résultats nuls, les résultats négatifs, les artefacts découverts en cours de route, les erreurs méthodologiques corrigées et les limites d'échantillon. Aucune tâche pré-enregistrée n'a été retirée a posteriori. Ce document est un travail de recherche méthodologique et de priorisation translationnelle sur données publiques ouvertes ; **il ne revendique aucun diagnostic médical ni aucun « remède clinique prouvé »**.

---

## 1. Synthèse exécutive : ce qui est démontré, ce qui est exploratoire, ce qui est réfuté

| Niveau épistémique | Résultat précis et vérifiable | Source & Preuve dans le dépôt |
|---|---|---|
| **1. DÉMONTRÉ (Mathématique, Informatique, Structural & Clinique observationnel)** | Les 3 théorèmes formels de $T_{\log}(b, D; R, s) = s(D - R)\ln b$ passent l'exécution directe du Monolithe 2.17.0 (`THEOREME_VERIFIE` : axiomes `1.78e-15`, perte de projection $\rho_{\text{perte}} = 0.5772$, flot de Bernoulli RK4 `2.47e-9`). Les modules `src/` reproduisent les opérateurs partagés du Monolithe à **`< 1e-12`**. | `Volet 0` — `results/volet0_theoreme_tlog_monolithe.json`, `volet0_correspondance_monolithe_vs_modules.csv` |
| **1. DÉMONTRÉ** | Sur un **contrôle positif iso-spectral réel** (12 paires PPG/ECG BIDMC vs substituts IAAFT conservant spectre et distribution), les baselines linéaires échouent par construction (`AUC = 0.5833`), tandis que les **vraies ancres du Monolithe 2.17.0** atteignent **`0.8194`** seules (`Levina-Bickel 0.833`, `SampleEn 0.889`, `C8 0.785`, `TwoNN 0.750`) et **`Lin + Monolithe = 0.8889`** (**`ΔAUC = +0.3056`**, IC95 `[+0.181; +0.431]`, **$p = 0.0020$**). | `Volet A5a` — `results/voletA5_banc_nonlineaire_4bras_complet.csv` |
| **1. DÉMONTRÉ** | En **survie clinique réelle** exécutée **directement par `Monolithe 2.17.0 --survie`** sur **`N = 755` patients TCGA PanCancer Atlas** (4 cancers, 12 exécutions qualifiées), **`INHBA` (Activine A, gène #1 sur-exprimé dans `GSE71989` PDAC à `+6.259`)** est un **facteur pronostique péjoratif indépendant** en Cox multivarié dans **3 cancers épithéliaux/mésothéliaux** : **PDAC (`HR = 1.353 [1.06; 1.72]`, $p = 0.0137$)**, **Mésothéliome MESO (`HR = 1.650 [1.26; 2.15]`, $p = 0.00024$)** et **Vessie BLCA (`HR = 1.267 [1.07; 1.49]`, $p = 0.00491$)**, avec un **contrôle négatif propre en Glioblastome GBM (`HR = 0.900`, $p = 0.524$)** confirmant la spécificité stromale/tissulaire. Dans **MESO**, `MTAP homdel` divise la médiane de survie par deux (**`11.5 m` vs `23.3 m`**, log-rank **$p = 0.00010$**, Cox `HR = 2.047`, $p = 0.00696$). | `Volet C2` — `results/voletC2_monolithe_survie_4cancers_tcga.csv`, `voletC2_monolithe_survie_paad_pdac_*.json` |
| **1. DÉMONTRÉ** | En **biologie structurale expérimentale 3D** (RCSB PDB **`9ZL4`** à `1.95 Å` et **`8VEY`** à `2.44 Å`), le métabolite **MTA** (accumulé dans les tumeurs `MTAP`-délétées : `22.5 %` des TCGA PAAD dont `85.0 %` co-mutés `KRAS`) établit un **contact atomique coopératif direct à `3.50–3.52 Å`** avec les inhibiteurs PRMT5 de 2e génération (`TNG456`, `TNG908`) au sein de la poche catalytique (`PHE327`, `GLU435`, `GLU444`, `LYS333`, `TRP579`). L'interface protéine-protéine **PRMT5–WDR77/MEP50** (`308` contacts $\le 4.0\text{ Å}$) se situe à **`43.5–44.6 Å`** de la poche inhibitrice : inhibition catalytique MTA-coopérative et rupture d'échafaudage WDR77 sont deux mécanismes géométriquement distincts. | `Volet C2 (3D)` — `data/biomed_evidence/pdb_prmt5_wdr77_structural_audit.json` |
| **2. EXPLORATOIRE (Signal prometteur, petit N ou hypothèse préclinique)** | Sur la cohorte cardiologique réelle **PhysioNet `chaos-heart-rate`** (`15` patients : 5 NSR, 5 CHF, 5 AF ; `45` segments), les **vraies ancres du Monolithe 2.17.0** séparent **`CHF vs NSR`** à **`AUC = 0.7378`** (contre `0.5378` pour les linéaires, `0.3378` pour les 6 proxies `C7/C8`, `0.2444` pour `SampleEn+PermEn` ; **`Lin + Monolithe = 0.6400`**, `Δ = +0.1022`, $p = 0.0160$) et **`CHF+AF vs NSR`** à **`0.8044`** (meilleur bras individuel). **Limite majeure** : $N = 10$–$15$ patients seulement — doit être répliqué sur des cohortes > 80 patients avant toute conclusion clinique. | `Volet A5b` — `results/voletA5_banc_nonlineaire_4bras_complet.csv`, `voletA5b_physionet_chaos_hr_45segments.csv` |
| **2. EXPLORATOIRE** | **Hypothèse translationnelle tri-axe PDAC** : combiner le blocage de l'axe stromal/cachexie **`INHBA` (Activine A)** — non essentiel en lignées saines (`DepMap +0.03`), #1 dans `GSE71989`, pronostique indépendant en PDAC (`p = 0.0137`), MESO (`p = 0.00024`) et BLCA (`p = 0.00491`) — avec les axes intrinsèques **`PRMT5i` MTA-coopératif (`MTAP`-del)** et/ou **`RAS(ON)i` (`KRAS`-mut)**. `ClinicalTrials.gov` confirme **0 essai actif** sur cette combinaison. Hypothèse falsifiable à tester sur organoïdes/modèles murins PDAC. | `Volet C` & `Volet C2` — `voletC_pdac_target_safety_druggability_triage.csv`, `voletC_clinical_trials_pdac_mtap.csv` |
| **3. RÉFUTÉ / NON DÉMONTRÉ (Rien caché)** | **(a) Omique trié** : `GSE71989` (`lag-1 = 0.999982 → 0.000295`) et `GSE75741` (tri **100 % monotone sur `\|post - pre\|`** dans `wdr77` et `prmt5`) invalident totalement les anciens $\Delta \log \tau$ sur tableaux de gènes.<br>**(b) Marche neurodégénérative `gaitndd` (`64` patients)** : ni les 6 proxies `C7/C8` (`0/16` gains significatifs), ni les **vraies ancres du Monolithe 2.17.0** (`0/4` gains, dilution `Δ = −0.053`, $p = 0.032$ sur `All48`) ne battent les baselines linéaires déjà dominées par la variabilité de foulée (`CV` seul = `AUC 0.936`).<br>**(c) Pré-blanchiment AR(1) aveugle** : dégrade significativement Huntington (`Δ = −0.0594`, $p = 0.024$) ; corrigé par pré-blanchiment **conditionnel** (`Δ = −0.025`, $p = 0.720$ NS).<br>**(d) Cibles pan-essentielles PDAC** : 6 gènes de l'ancienne shortlist (`PHF5A`, `PLK1`, `CDK1`, `ATP6V1A`, `CDC5L`, `NRF1`) ont `DepMap <= −1.09` (risque toxique majeur ; essai PLK1 PDAC `NCT06398587` retiré).<br>**(e) PDAC log-rank dichotomique seul** : un découpage médian 50/50 de `INHBA` ($p = 0.151$) ou `MTAP` ($p = 0.306$) n'est PAS significatif en log-rank univarié sur `N = 170` ; seul `inhba_z` continu en Cox multivarié l'est ($p = 0.0137$).<br>**(f) `A5a` RR cardiaque court (350 battements) vs IAAFT** : aucun bras ne sépare proprement (`AUC = 0.458–0.627`, $p = 0.396$). | `Volets A2, A3, A5a, A5c, B, C, C2` |

---

## 2. Chronique forensique transparente (de v2.15 à v2.21.0)

Pour qu'un auditeur externe comprenne exactement comment ce travail a été construit et corrigé, voici la chronologie sans omission :

1. **Audit initial de `ThéorèmeTlog.zip` et `Tlog_PDAC_Package` (v2.17.0)** :
   - Vérification forensique du Monolithe original `Monolithe 2 17 0` (`853 599` octets, `0` CRLF / `18 739` LF, SHA-256 `dab8ea82...`) : `--verify` renvoie `NON_VERIFIE` (`auto_sceau_correspond: false`, `auto_sceau_reference_externe_correspond: false`) et `--selftest` réussit **27/28 tests** (seul `verify_propre` échoue — modification post-scellement documentée dans `theoreme-tlog-archive/AUDIT_INTEGRITE.md`).
   - Découverte des artefacts omiques sur `GSE71989` (fichier déjà trié de `+6.26` à `−5.52`) et `GSE75741` (lignée cancer du sein `MDA-MB-231`, et **non** PDAC, triée à 100 % sur `|post - pre|`).
2. **Séparation en modules isolés & premiers tests PhysioNet (v2.18–v2.19)** :
   - Extraction des modules légers (`tlog_omics_invariant.py`, `tlog_longitudinal.py`, `tlog_ablation_lopo.py`) et premiers tests sur PhysioNet BIDMC (`6` puis `12` patients ICU).
   - **Problèmes détectés lors de notre audit du dépôt GitHub v2.19** : 5 fichiers `src/` et `tests/` étaient des **stubs `PLACEHOLDER`**, la CI masquait les échecs via `|| true`, le JSON maître contenait `elapsed_seconds` (cassant le SHA-256 en CI), `auc_mann_whitney` pliait `max(auc, 1-auc)` (biais optimiste), et le Volet A4 appliquait de fausses étiquettes cliniques (`PDAC`, `Diabete`) à des équations synthétiques.
3. **Refonte auditable & Pont Monolithe (v2.20.0)** :
   - Restauration de `19/19` fichiers intacts dans `theoreme-tlog-archive` (CI verte) et suppression totale des placeholders/bypasses dans `tlog-scientific-v2.18`.
   - Intégration directe du Monolithe 2.17.0 intact (`Volet 0`, équivalence `< 1e-12`), ajout de PhysioNet `gaitndd` (64 patients neurodégénératifs réels), garde de tri apparié `|post - pre|`, et Volet C thérapeutique (`TCGA N = 3 993`, Open Targets/DepMap, ChEMBL, ClinicalTrials.gov).
   - **Découverte clé de v2.20.0** : le pré-blanchiment AR(1) aveugle dégrade Huntington (`−0.0594`, $p = 0.024$) → règle du **pré-blanchiment conditionnel**.
4. **Livre Blanc complet — Option 1 + Option 2 via Monolithe 2.17.0 (v2.21.0, présente version)** :
   - **Option 1 (`Volet A5`)** : banc non linéaire pré-enregistré à **4 bras** testant directement les **vraies ancres canoniques du Monolithe 2.17.0** (`C1`, `C2 Higuchi`, `C3 TwoNN`, `C4 lag-1`, `C5 Levina-Bickel`, `C6 SampleEn`, `C6_vol`) face aux baselines linéaires, à `SampleEn`/`PermEn` seuls et aux 6 proxies `C7/C8` avec pré-blanchiment AR(1) conditionnel, sur un contrôle positif iso-spectral IAAFT (`A5a`), une nouvelle cohorte cardiologique réelle **PhysioNet `chaos-heart-rate`** (`15` patients, `A5b`) et les `64` patients **`gaitndd`** (`A5c`).
   - **Option 2 (`Volet C2` + 3D PDB)** : exécution **directe de `Monolithe 2.17.0 --survie`** sur **4 cohortes TCGA complètes sans biais de sélection (`N = 755` : PAAD 170, GBM 100, MESO 84, BLCA 401)** + analyse structurale expérimentale 3D des complexes humains **PRMT5:WDR77 + MTA + TNG456 / TNG908** (RCSB PDB `9ZL4` `1.95 Å` et `8VEY` `2.44 Å`).
   - **Bug d'extraction cBioPortal détecté et corrigé en cours de construction v2.21.0** : l'endpoint `discrete-copy-number/fetch` omet les patients non altérés (`0`), ce qui biaisait la première extraction PAAD à `N = 58` (`64 %` `MTAP`-del). Corrigé par intersection officielle des listes `all_cases_with_cna_data ∩ all_cases_with_mutation_data ∩ all_cases_with_mrna_rnaseq_data` → cohortes non biaisées `N = 170 / 100 / 84 / 401` (`MTAP homdel` PAAD = `21.8 %`, conforme au `22.5 %` de Volet C).

---

## 3. Volet 0 — Fondements formels $T_{\log}$ et preuve de non-régression du Monolithe 2.17.0

Le Monolithe original `monolithe/Monolithe_2_17_0_Theoreme_Tlog.py` est exécuté en boîte blanche dans chaque run de `reproduce.py` et en CI GitHub Actions :

- **Commande CLI `--theoreme-tlog --enable-theoreme-tlog --mode complet --seed 20261231`** :
  - **Théorème 1 (Forme canonique)** : $T_{\log}(b, D; R, s) = s(D - R)\ln b$ — `AXIOMES_VERIFIES` (résidu max `1.78e-15`), incluant la garde topologique de support sur C2 (`[1, 2]`, où $R = 4$ fige le signe et rend `reference4_universelle_demontree = false`).
  - **Théorème 2 (Non-injectivité de la moyenne)** : `SEPARATION_NON_CONVERGENTE_DEMONTREE` ($\rho_{\text{perte}} = 0.5772$ sur C1–C8).
  - **Théorème 3 (Flot local de Bernoulli)** : $\frac{du}{d\ln b} = s(R - D)u - a u^2$ — `THEOREME_ANALYTIQUE_VERIFIE` (écart RK4 vs solution exacte = `2.47e-9`).
- **Preuve de non-régression (`results/volet0_correspondance_monolithe_vs_modules.csv`, 10 séries réelles)** :
  - Écarts maximaux Monolithe 2.17.0 vs modules `src/` : `T_log = 0.0`, `tau_log = 0.0`, `variance = 0.0`, `C1 = 2.22e-16`, `C4 lag-1 = 3.89e-15`, `flot_bernoulli = 4.44e-16`.
  - Équivalence exacte (`< 1e-12`, testée dans `test_voletA5_direct_monolithe_anchors_match_ancres_classes_base`) entre l'appel direct des 6 fonctions canoniques du Monolithe utilisées dans le Volet A5 (`c1_confinement`, `higuchi_fd`, `two_nn_series`, `c4_ralentissement`, `levina_bickel_series`, `sample_entropy`) et la sortie agrégée `mono.ancres_classes_base(x)`.

---

## 4. Option 1 (Volet A5) — Banc non linéaire pré-enregistré à 4 bras (`91` sujets humains réels)

### 4.1 Protocole anti-cherry-picking
Dix tâches ont été pré-enregistrées avant calcul, couvrant trois domaines complémentaires, toutes évaluées en **validation croisée Leave-One-Patient-Out (LOPO) stricte** (standardisation et régression logistique $L_2 = 1.0$ apprises **uniquement** sur les patients d'entraînement, IC95 % et p-valeur par bootstrap apparié sur les patients, $B = 500$) :

1. **Bras 1 (Linéaires scalaires)** : `lag-1`, `variance`, `entropie spectrale`, `CUSUM` (plus `mean`, `CV` sur tâches cliniques réelles).
2. **Bras 2 (Baselines non linéaires classiques)** : `SampleEn` seul (2a), `PermEn` seul (2b), `SampleEn + PermEn` (2c).
3. **Bras 3 (6 proxies rapides `C7/C8` avec pré-blanchiment AR(1) conditionnel)** : le pré-blanchiment AR(1) n'est appliqué **que** lorsque la garde de stationnarité (`trend_r2 > 0.25` ou `|mean_shift| > 1.0`) se déclenche.
4. **Bras 4 (Vraies ancres canoniques du Monolithe 2.17.0)** : `mono_C1` (L. 4834), `mono_C2_Higuchi` (L. 549), `mono_C3_TwoNN` (L. 1058), `mono_C4_lag1` (L. 4861), `mono_C5_LB` (L. 1200), `mono_C6_SampleEn` (L. 1613) + `C6_vol`.

### 4.2 Tableau complet des 10 tâches pré-enregistrées (`results/voletA5_banc_nonlineaire_4bras_complet.csv`)

| Tâche pré-enregistrée (`N` pat. / seg.) | AR(1) cond. | Arm 1 Linéaires | Arm 2a `SampleEn` | Arm 2c `SampEn+PermEn` | Arm 3 `C7/C8` cond. | **Arm 4 Monolithe** | **Lin + Monolithe** | **Δ (Lin+Mono − Lin) [IC95 %]** | **$p$** | **Δ (Mono − NL2)** ($p$) |
|---|---:|---:|---:|---:|---:|---:|---:|---:|---:|---:|
| **A5a — BIDMC 12 paires vs IAAFT** (`12 / 24`) | `4.2 %` | `0.5833` | `0.8542` | `0.8542` | `0.7083` | **`0.8194`** | **`0.8889`** | **`+0.3056` `[+0.181; +0.431]`** | **`0.0020`** | `−0.0347` (`0.740`) |
| **A5a — CardiacRR 15 paires vs IAAFT** (`15 / 30`) | `33.3 %` | `0.6267` | `0.5956` | `0.5778` | `0.5644` | `0.4578` | `0.5022` | `−0.1244` `[−0.373; +0.129]` | `0.3960` | `−0.1200` (`0.360`) |
| **A5a — All 27 paires vs IAAFT** (`27 / 54`) | `20.4 %` | `0.5309` | `0.6982` | `0.6749` | `0.6653` | `0.6639` | `0.6447` | `+0.1139` `[−0.009; +0.249]` | `0.0640` | `−0.0110` (`0.728`) |
| **A5b — Cardiac CHF vs NSR** (`10 / 30`) | `33.3 %` | `0.5378` | `0.3644`\* | `0.2444`\* | `0.3378` | **`0.7378`** | **`0.6400`** | **`+0.1022` `[+0.014; +0.234]`** | **`0.0160`** | **`+0.4933` (`0.0080`)**\* |
| **A5b — Cardiac AF vs NSR** (`10 / 30`) | `20.0 %` | **`1.0000`** | `0.7378` | `0.8622` | `0.6933` | `0.9067` | `0.9956` | `−0.0044` `[−0.028; 0.000]` | `1.0000` | `+0.0444` (`0.772`) |
| **A5b — Cardiac CHF+AF vs NSR** (`15 / 45`) | `24.4 %` | `0.7311` | `0.1800`\* | `0.6022` | `0.1222`\* | **`0.8044`** | `0.6933` | `−0.0378` `[−0.119; +0.034]` | `0.3333` | **`+0.2022` (`0.0241`)** |
| **A5c — Neuro Parkinson vs Ctrl** (`31 / 31`) | `3.2 %` | **`0.8333`** | `0.0083`\* | `0.1750`\* | `0.2667`\* | `0.5833` | `0.7625` | `−0.0708` `[−0.197; +0.024]` | `0.1440` | `+0.4083` (`0.0040`)\* |
| **A5c — Neuro Huntington vs Ctrl** (`36 / 36`) | `2.8 %` | **`0.8719`** | `0.6312` | `0.6406` | `0.7156` | `0.7594` | `0.7969` | `−0.0750` `[−0.163; −0.008]` | `0.0160` | `+0.1188` (`0.204`) |
| **A5c — Neuro ALS vs Ctrl** (`29 / 29`) | `6.9 %` | **`0.8846`** | `0.4231` | `0.3269` | `0.6731` | `0.4615` | `0.8558` | `−0.0288` `[−0.131; +0.067]` | `0.5600` | `+0.1346` (`0.400`) |
| **A5c — Neuro All48 vs Ctrl16** (`64 / 64`) | `6.3 %` | **`0.8763`** | `0.5091` | `0.4701` | `0.6419` | `0.5938` | `0.8229` | `−0.0534` `[−0.114; −0.007]` | `0.0320` | `+0.1237` (`0.168`) |

> \* **Note de rigueur statistique (biais d'anti-corrélation LOO sur petit N)** : les AUC LOPO très inférieures à `0.50` sur un descripteur quasi nul (`PermEn` `0.0267` sur CHF, `SampleEn` `0.0083` sur Parkinson, `C7/C8` `0.1222` sur CHF+AF) ne signifient pas une « prédiction inversée parfaite », mais un effet connu de la validation Leave-One-Out sur petit échantillon lorsqu'un descripteur a une séparation réelle proche de `0.50` (retirer un patient positif au-dessus de la moyenne fait passer la moyenne des positifs d'entraînement sous celle des négatifs et inverse la pente logistique). En conséquence, **seuls les scores nettement au-dessus de `0.50` et les comparaisons face à une baseline fonctionnelle doivent être interprétés comme un gain réel**.

### 4.3 Anatomie mécaniste par ancre individuelle (pourquoi le Monolithe gagne là où il gagne, et perd ailleurs)

L'inspection univariée (AUC symétrique de Mann-Whitney) explique sans mystère les résultats ci-dessus :

1. **Contrôle positif iso-spectral BIDMC (`A5a`)** : par construction IAAFT, les baselines linéaires sont strictement au hasard (`mean = 0.500`, `CV = 0.504`, `lag-1 = 0.507`, `entropie spectrale = 0.549`). Les ancres géométriques et d'entropie du Monolithe détectent la structure de phase non linéaire réelle : **`mono_C6_SampleEn` (`0.8889`)**, **`mono_C5_LB` Levina-Bickel (`0.8333`)**, **`dM_C8_cond` (`0.7847`)**, **`mono_PermEn` (`0.7569`)** et **`mono_C3_TwoNN` (`0.7500`)**. Cependant, sur cette tâche, le Monolithe (`0.8194`) ne dépasse pas significativement `SampleEn + PermEn` (`0.8542`, $p = 0.740$).
2. **Cardiologie réelle `chaos-heart-rate` (`A5b`)** : sur `CHF vs NSR` et `CHF+AF vs NSR`, le bras linéaire échoue sur `CHF vs NSR` (`0.5378`) car `mean` est non informatif (`0.524`) et `CV` varie en sens opposés entre `CHF` (chute `0.084 → 0.050`) et `AF` (explosion). En revanche, les ancres du Monolithe **pointent toutes dans une direction géométrique cohérente** vers une perte de structure / hausse de dimension effective : sur `AllPathology vs NSR`, `mono_C4_lag1` (`0.891`), `mono_C2_Higuchi` (`0.827`), `mono_C6_vol` (`0.816`), `mono_C5_LB` (`0.807`), `mono_C3_TwoNN` (`0.782`). Cela permet au **Monolithe canonique seul (`0.7378` CHF vs NSR ; `0.8044` CHF+AF vs NSR)** de **surclasser nettement** les 6 proxies rapides `C7/C8` (`0.3378` / `0.1222`) et les entropies seules (`0.2444` / `0.6022`), tout en améliorant `Lin` sur `CHF vs NSR` (`+0.1022`, $p = 0.016$). **Restriction stricte** : $N = 10$–$15$ patients impose une réplication sur cohorte large (`N > 80`).
3. **Neurodégénératif réel `gaitndd` (`A5c`, `N = 64`)** : `CV` seul atteint déjà **`AUC = 0.9362`** sur `All48 vs Control16`. Bien que `mono_C2_Higuchi` (`0.7435`) et `dM_C8_cond` (`0.7031`) captent un vrai signal dynamique, empiler 7 dimensions supplémentaires dans un modèle logistique sur 29–64 patients dilue le signal dominant de `CV` (`Δ = −0.053`, $p = 0.032$). En revanche, le **pré-blanchiment AR(1) conditionnel** (déclenché sur seulement `2.8 %–6.9 %` des patients `gaitndd`) **guérit complètement** la dégradation sur Huntington observée en v2.20.0 (`Δ = −0.0250`, $p = 0.720$ NS, contre `−0.0594`, $p = 0.024$ en pré-blanchiment aveugle).
4. **Rappel synthétique (`Volet A4`, non clinique)** : AR(1) stationnaire reste calibré (`C7 = 3.3 %`, `C8 = 6.7 %`), chaos logistique/oscillateur asymétrique atteignent `C8 = 100 %`, tandis que la marche aléatoire est correctement marquée `100 %` non stationnaire par la garde (et `C8 = 70 %` de faux positifs non stationnaires si la garde est ignorée).

---

## 5. Volet B — Audit omique invariant par permutation et biologie génique PDAC

| Jeu de données (NCBI GEO) | Tissu réel | Garde d'ordre (`detect_*_sort`) | Ancien `lag-1` / $\Delta \log \tau$ (sensible à l'ordre) | Après mélange / Invariant par permutation | Conclusion |
|---|---|---|---|---|---|
| **`GSE71989`** (`54 675` sondes) | **PDAC humain** (tumeur vs normal) | **BLOQUÉ** : tri décroissant `99.998 %` | `lag-1 = 0.999982` | `lag-1 = 0.000295` ; invariance `0.0e+00` | Artefact de tri confirmé ; seuls les descripteurs invariants + biologie génique sont valides. |
| **`GSE75741` (`WDR77_KD`)** (`19 049` gènes) | **Cancer du sein `MDA-MB-231`** (et NON PDAC) | **BLOQUÉ** : tri `100.0 %` monotone sur **`\|post - pre\|`** | $\Delta \log \tau = +0.587$ (invalide) | `ΔVar = −3.27 %`, `Wasserstein = 0.145`, `perm_p = 0.005`, invariance `OK` | Les anciens scores temporels mesuraient l'ordre de tri `\|post - pre\|` du CSV, pas une dynamique biologique. |
| **`GSE75741` (`PRMT5_KD`)** (`19 049` gènes) | **Cancer du sein `MDA-MB-231`** (et NON PDAC) | **BLOQUÉ** : tri `100.0 %` monotone sur **`\|post - pre\|`** | $\Delta \log \tau = +1.055$ (invalide) | `ΔVar = −3.37 %`, `Wasserstein = 0.156`, `perm_p = 0.005`, invariance `OK` | Même artefact ; corrélation inter-témoins `r = 0.999968`. |

**Signal biologique réel extrait de `GSE71989` (PDAC vs pancréas sain)** :
- **Gène #1 sur-exprimé** : **`INHBA`** (Activine A, sous-unité $\beta_A$, **`+6.259`**), suivi immédiatement par la signature stromale desmoplastique **`COL1A1` (`+5.875`)**, **`POSTN` (`+5.696`)**, **`COL1A2` (`+5.661`)**, **`SULF1` (`+5.616`)**, **`CTHRC1` (`+5.412`)**, **`COL3A1` (`+5.349`)**.
- **Gènes les plus sous-exprimés** : enzymes acinaires pancréatiques (`PNLIPRP1 −8.497`, `PNLIP −7.890`, `CELA2B −7.781`), signant la perte du parenchyme exocrine.

---

## 6. Option 2 (Volets C & C2) — Survie clinique réelle via `Monolithe 2.17.0 --survie`, génomique TCGA (`N = 3 993`), sécurité DepMap et biologie structurale 3D (`PDB 9ZL4` / `8VEY`)

### 6.1 Survie clinique réelle exécutée directement par `Monolithe 2.17.0 --survie` (`N = 755` patients, 4 cohortes TCGA PanCancer Atlas 2018)

Chaque cohorte provient de l'intersection non biaisée officielle cBioPortal (`CNA ∩ Mutations ∩ RNA-seq + OS_MONTHS/OS_STATUS`) et a été analysée directement en ligne de commande par **`monolithe/Monolithe_2_17_0_Theoreme_Tlog.py --survie`** (Kaplan-Meier, RMST, log-rank asymptotique + 199 permutations, Cox multivarié pur NumPy, validation croisée 5-fold Harrell C-index & Brier IPCW). Les **12 exécutions** sont **`qualifie = True`** et **`cox_statut = CALCULE`** (`results/voletC2_monolithe_survie_4cancers_tcga.csv`) :

| Cohorte TCGA (`N` / décès) | Stratification log-rank | Médianes KM (mois) | Log-rank $p_{\text{asymp}}$ ($p_{\text{perm}}$) | **Cox `inhba_z` HR [IC95 %] ($p$)** | **Cox `mtap_homdel` HR [IC95 %] ($p$)** | **Cox `kras_mut` HR [IC95 %] ($p$)** | CV-5 Harrell C-index | CV-5 Brier Cox vs KM |
|---|---|---|---:|---:|---:|---:|---:|---:|
| **PDAC (`PAAD`, `170` / `90`)** | `MTAP_homdel` (`37`) vs `WT` (`133`) | `16.8` vs `21.7` | `0.3059` (`0.300`) | **`1.353 [1.06; 1.72]` (`0.0137`)** | `1.192 [0.71; 1.99]` (`0.501`) | **`1.895 [1.16; 3.09]` (`0.0102`)** | `0.6098` | `0.1939` vs `0.2031` |
| **PDAC (`PAAD`, `170` / `90`)** | `INHBA_high` (`85`) vs `low` (`85`) | `19.6` vs `21.7` | `0.1515` (`0.110`) | **`1.353 [1.06; 1.72]` (`0.0137`)** | `1.192 [0.71; 1.99]` (`0.501`) | **`1.895 [1.16; 3.09]` (`0.0102`)** | **`0.6121`** | `0.2004` vs `0.2039` |
| **PDAC (`PAAD`, `170` / `90`)** | `MTAP_del+INHBA_high` (`22`) vs Autres | `17.9` vs `21.4` | `0.3743` (`0.400`) | **`1.353 [1.06; 1.72]` (`0.0137`)** | `1.192 [0.71; 1.99]` (`0.501`) | **`1.895 [1.16; 3.09]` (`0.0102`)** | `0.5997` | `0.2025` vs `0.2045` |
| **Mésothéliome (`MESO`, `84` / `72`)** | **`MTAP_homdel` (`28`) vs `WT` (`56`)** | **`11.5` vs `23.3`** | **`0.00010` (`0.005`)** | **`1.650 [1.26; 2.15]` (`0.00024`)** | **`2.047 [1.22; 3.44]` (`0.00696`)** | *(n.a.)* | **`0.6500`** | **`0.2064` vs `0.2404`** |
| **Mésothéliome (`MESO`, `84` / `72`)** | **`INHBA_high` (`42`) vs `low` (`42`)** | **`13.6` vs `23.6`** | **`0.00083` (`0.005`)** | **`1.650 [1.26; 2.15]` (`0.00024`)** | **`2.047 [1.22; 3.44]` (`0.00696`)** | *(n.a.)* | **`0.6503`** | `0.2196` vs `0.2450` |
| **Mésothéliome (`MESO`, `84` / `72`)** | **`MTAP_del+INHBA_high` (`22`) vs Autres** | **`10.9` vs `20.7`** | **`0.00128` (`0.010`)** | **`1.650 [1.26; 2.15]` (`0.00024`)** | **`2.047 [1.22; 3.44]` (`0.00696`)** | *(n.a.)* | `0.6413` | `0.2280` vs `0.2471` |
| **Vessie (`BLCA`, `401` / `176`)** | `INHBA_high` (`201`) vs `low` (`200`) | `28.2` vs `56.5` | `0.0658` (`0.065`) | **`1.267 [1.07; 1.49]` (`0.00491`)** | `1.077 [0.77; 1.51]` (`0.667`) | **`2.319 [1.24; 4.35]` (`0.00886`)** | **`0.6158`** | `0.1716` vs `0.1822` |
| **Glioblastome (`GBM`, `100` / `71`)** | `MTAP_homdel` (`41`) vs `WT` (`59`) | `15.8` vs `12.8` | `0.3032` (`0.275`) | `0.900 [0.65; 1.24]` (`0.524`) | `0.842 [0.51; 1.40]` (`0.507`) | *(n.a.)* | `0.6205` (âge) | `0.2232` vs `0.2383` |

**Enseignements cliniques honnêtes du Volet C2** :
- **Réplication inter-cancers de `INHBA` (Activine A)** : indépendamment de l'âge, de `MTAP` et de `KRAS`, une expression élevée de `INHBA` (z-score continu) prédit une mortalité accrue dans **PDAC** (`+35 %` de risque par écart-type, $p = 0.0137$), **MESO** (`+65 %`, $p = 0.00024$) et **BLCA** (`+27 %`, $p = 0.00491$), tout en améliorant le score de Brier IPCW hors-échantillon par rapport à la baseline Kaplan-Meier dans les 4 cohortes.
- **Double signal majeur dans le Mésothéliome (`MESO`)** : les patients cumulant `MTAP homdel + INHBA high` (`22/84`, `26.2 %`) ont une médiane de survie effondrée à **`10.9 mois` contre `20.7 mois`** ($p = 0.00128$), désignant le mésothéliome — autant que le PDAC — comme cohorte prioritaire pour une stratégie `PRMT5i` MTA-coopératif + anti-Activine A.
- **Contrôle négatif propre dans le Glioblastome (`GBM`)** : malgré `41.0 %` de `MTAP homdel`, ni `INHBA` ($p = 0.524$) ni `MTAP` ($p = 0.507$) ne sont pronostiques dans le parenchyme cérébral (seul l'âge l'est, $p = 0.0056$). Cela réfute l'hypothèse d'un artefact pan-cancer générique et confirme la spécificité du microenvironnement stromal/desmoplastique.
- **Distinction pronostique vs prédictif dans le PDAC** : `MTAP homdel` seul n'est PAS significativement pronostique en survie globale spontanée dans TCGA PAAD (`16.8 m` vs `21.7 m`, $p = 0.306$, Cox $p = 0.501$) ; son rôle clinique majeur est **prédictif** (sélection de vulnérabilité synthétique létale aux inhibiteurs PRMT5 MTA-coopératifs).

### 6.2 Convergence génomique Pan-Cancer (`N = 3 993`, 9 cancers) & triage sécurité Open Targets / DepMap
- **Spécificité PDAC (`TCGA PAAD`, `N = 178`)** : `22.5 %` `MTAP homdel` (`97.5 %` co-délété avec `CDKN2A`), dont **`85.0 %` co-mutés `KRAS`** (`19.1 %` de tous les PDAC, **5,8×** plus élevé que `LUAD` `3.3 %`).
- **Triage sécurité DepMap (`15` cibles)** : 6 gènes de l'ancienne shortlist (`PHF5A −2.38`, `CDC5L −2.16`, `PLK1 −2.03`, `ATP6V1A −1.97`, `CDK1 −1.81`, `NRF1 −1.09`) sont des gènes **pan-essentiels sans fenêtre sélective PDAC** (risque toxique clinique confirmé par le retrait de `NCT06398587` Onvansertib/PLK1 en PDAC). Seuls `KRAS` (sélectivité PDAC `−2.08` vs `−0.52`), l'axe **MTAP-null → `PRMT5`/`WDR77`/`MAT2A`** (via inhibiteurs MTA-coopératifs de 2e gén. déjà en Phase 2/3 : `NCT07076121`, `NCT07492680`, `NCT06922591`) et **`INHBA`** (`DepMap +0.03`, non essentiel, cible anticorps/piège ligand) présentent une fenêtre rationnelle.

### 6.3 Preuve structurale expérimentale 3D — Complexe humain PRMT5:WDR77 (MEP50) + MTA (RCSB PDB `9ZL4` & `8VEY`)

Requête exécutée sur RCSB PDB (politique d'utilisation : https://www.rcsb.org/pages/usage-policy) : structures expérimentales *Homo sapiens* contenant « PRMT5 » et « MTA » dans le titre, triées par meilleure résolution cristallographique (`data/biomed_evidence/pdb_prmt5_wdr77_structural_audit.json`) :

| Structure PDB | Résolution | Sous-unités humaines | Inhibiteur 2e gén. (code) | Contact atomique min **MTA ↔ Inhibiteur** | Résidus clés partagés poche catalytique | Interface **PRMT5 ↔ WDR77 (MEP50)** ($\le 4.0\text{ Å}$) | Distance **Inhibiteur ↔ WDR77** |
|---|---:|---|---|---:|---|---:|---:|
| **`9ZL4`** | **`1.95 Å`** | Chaîne A `PRMT5` (622 aa) + Chaîne B `WDR77` (300 aa) | **TNG456** (`A1C4I` A:701) + `MTA` (A:702) | **`3.52 Å`** | `PHE327`, `GLU435` (partagés) ; `GLU444`, `LYS333`, `SER578`, `TRP579`, `PHE580` | **`308` contacts atomiques** (`43` rés. PRMT5 × `47` rés. WDR77, min `2.54 Å`) | **`43.51 Å`** (`MTA ↔ WDR77` = `58.33 Å`) |
| **`8VEY`** | **`2.44 Å`** | Chaîne A `PRMT5` (625 aa) + Chaîne B `WDR77` (303 aa) | **TNG908** (`A1AAV` A:702) + `MTA` (A:701) | **`3.50 Å`** | `PHE327`, `GLU435` (partagés) ; `GLU444`, `LYS333`, `SER578`, `TRP579`, `PHE580` | **`308` contacts atomiques** (`46` rés. PRMT5 × `48` rés. WDR77, min `2.41 Å`) | **`44.56 Å`** (`MTA ↔ WDR77` = `56.62 Å`) |

**Interprétation mécaniste directe** :
1. Les deux structures cristallographiques confirment à résolution atomique (`1.95–2.44 Å`) le mécanisme de **létalité synthétique MTA-coopérative** : l'accumulation intracellulaire de MTA dans les cellules `MTAP`-délétées crée une interaction directe à **`3.50–3.52 Å`** avec l'inhibiteur, verrouillant la sélectivité tumorale (absente dans les inhibiteurs de 1re génération toxiques).
2. La large séparation géométrique (**`43.5–44.6 Å`**) entre la poche catalytique MTA-coopérative et la vaste interface β-hélice PRMT5–WDR77 (`308` contacts atomiques) explique pourquoi **aucune petite molécule clinique directe contre WDR77 n'existe** (`ClinicalTrials.gov = 0` essai direct WDR77), et pourquoi le ciblage cliniquement réalisable du complexe PRMT5:WDR77 passe par la poche catalytique MTA-coopérative.

---

## 7. Reproductibilité intégrale, vérification cryptographique et feuille de route

### Reproduire l'intégralité de ce Livre Blanc (localement ou en CI)
```bash
python3 -m venv .venv
.venv/bin/python -m pip install -r requirements.txt
.venv/bin/python reproduce.py
sha256sum -c SHA256SUMS.txt
```

### Prochaines étapes expérimentales rigoureuses (hors portée numérique pure)
1. **Validation cardiologique externe ($N > 80$)** : répliquer le signal exploratoire `Arm 4 Monolithe` (`AUC = 0.738` CHF vs NSR ; `0.804` Pathologie vs NSR) sur PhysioNet `chf2db` + `nsr2db` avant toute revendication clinique.
2. **Validation préclinique humide de l'hypothèse tri-axe PDAC / MESO** : tester sur lignées/organoïdes PDAC et mésothéliome isogéniques `MTAP+/−` (co-cultivés avec fibroblastes CAF) l'association `PRMT5i` MTA-coopératif (`TNG462`/`BMS-986504`) ± `RAS(ON)i` (`RMC-6236`) + blocage Activine A (`INHBA` / ActRIIB) pour évaluer synergie antitumorale, reprogrammation stromale et préservation de la masse musculaire (cachexie).

---

## 8. Attributions et licences complètes
- **PhysioNet BIDMC v1.0.0** (DOI `10.13026/C2208R`, ODC-By 1.0)
- **PhysioNet `gaitndd` v1.0.0** (DOI `10.13026/C27G6C`, ODC-By 1.0)
- **PhysioNet `chaos-heart-rate` v1.0.0** (DOI `10.13026/C23S3T`, ODbL v1.0)
- **NCBI GEO** (`GSE71989`, `GSE75741`, `GSE161365`)
- **cBioPortal / TCGA PanCancer Atlas 2018** (https://www.cbioportal.org/)
- **Open Targets Platform & DepMap CRISPR** (https://platform-docs.opentargets.org/licence)
- **ChEMBL Database** (https://www.ebi.ac.uk/chembl/ — CC BY-SA 3.0)
- **ClinicalTrials.gov API v2** (https://clinicaltrials.gov/ — domaine public US)
- **RCSB Protein Data Bank (`9ZL4`, `8VEY`)** (https://www.rcsb.org/pages/usage-policy — CC0 1.0)
