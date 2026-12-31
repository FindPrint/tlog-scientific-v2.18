# Livre Blanc Scientifique $T_{\log}$ — v2.22.0 (« Rien Caché »)

**Audit méthodologique complet, Monolithe 2.17.0 exécuté nativement, banc non linéaire 4 bras avec correction FDR Benjamini-Hochberg + réplication cardiologique externe (`174` sujets humains réels), omique invariant par permutation, survie clinique TCGA + réplication externe CPTAC-3 (`N = 889` via `--survie`) et biologie structurale 3D (`PRMT5:WDR77 + MTA`, PDB `9ZL4` & `8VEY`)**

- **Version publiable** : `2.22.0-whitepaper-fdr-external-replication` (date : `2026-12-31`, graine : `20261231`)
- **Dépôt scientifique reproductible** : https://github.com/FindPrint/tlog-scientific-v2.18
- **Archive théorique historique intacte (19/19 fichiers)** : https://github.com/FindPrint/theoreme-tlog-archive
- **Référence canonique exécutée directement** : [`monolithe/Monolithe_2_17_0_Theoreme_Tlog.py`](monolithe/Monolithe_2_17_0_Theoreme_Tlog.py) (`853 599` octets, SHA-256 `dab8ea820beacd763d5d1efbf6a36b56b46466c311dc6764c131cb169f614667`)
- **Table de correspondance ligne par ligne** : [`TABLE_CORRESPONDANCE_THEOREME_MONOLITHE.md`](TABLE_CORRESPONDANCE_THEOREME_MONOLITHE.md)

> **Engagement de transparence absolue (« Rien Caché »)** : Ce Livre Blanc publie **intégralement** les succès, les résultats limites après FDR, les réplications externes partielles ou négatives, les artefacts découverts et les erreurs corrigées en cours de route. Aucun test pré-enregistré n'a été masqué. **Il ne revendique aucun diagnostic médical ni aucun « remède clinique prouvé ».**

---

## 1. Synthèse épistémique en 3 niveaux (avec FDR Benjamini-Hochberg et réplications externes)

| Niveau épistémique | Résultat exact, chiffré et vérifiable | Preuve dans le dépôt |
|---|---|---|
| **1. DÉMONTRÉ (Mathématique, Informatique, Structural & Clinique observationnel)** | Les 3 théorèmes formels de $T_{\log}(b, D; R, s) = s(D - R)\ln b$ passent l'exécution directe du Monolithe 2.17.0 (`THEOREME_VERIFIE` : axiomes `1.78e-15`, perte de projection $\rho_{\text{perte}} = 0.5772$, flot de Bernoulli RK4 `2.47e-9`). Les modules `src/` reproduisent les opérateurs partagés et les 7 ancres directes du Monolithe à **`< 1e-12`**. | `Volet 0` — `volet0_theoreme_tlog_monolithe.json`, `volet0_correspondance_monolithe_vs_modules.csv` |
| **1. DÉMONTRÉ** | **Contrôle positif iso-spectral (`A5a`, BIDMC 12 paires vs IAAFT)** : les baselines linéaires échouent par construction (`AUC = 0.5833`), tandis que les vraies ancres du Monolithe 2.17.0 atteignent **`0.8194`** seules et **`Lin + Monolithe = 0.8889`** (**`ΔAUC = +0.3056`**, $p = 0.0020$, **$q_{\text{BH}} = 0.0200$**, survit à FDR < 0,05 sur les 10 tâches découverte). | `Volet A5a` — `voletA5_banc_nonlineaire_4bras_complet.csv` |
| **1. DÉMONTRÉ** | **Survie clinique TCGA via `Monolithe 2.17.0 --survie` (`N = 755`, 4 cancers) + Méta-analyse PDAC (`N = 304`)** : après correction **FDR Benjamini-Hochberg**, **`inhba_z` (Activine A, #1 dans `GSE71989` à `+6.259`)** est pronostique péjoratif indépendant en Cox dans **3 cancers épithéliaux/mésothéliaux** : **MESO** (`HR = 1.650`, $p = 0.00024$, **$q_{\text{BH}} = 0.00096$**), **BLCA** (`HR = 1.267`, $p = 0.00491$, **$q_{\text{BH}} = 0.00982$**) et **TCGA PAAD/PDAC** (`HR = 1.353`, $p = 0.01374$, **$q_{\text{BH}} = 0.01832$**), avec **contrôle négatif propre en GBM** (`HR = 0.900`, $q_{\text{BH}} = 0.524$). La **méta-analyse PDAC à effets fixes (TCGA `N = 170` + CPTAC-3 `N = 134` = `304` patients, `166` décès)** confirme **`HR poolé = 1.233 [1.045; 1.455]`, $p = 0.0131$** sans hétérogénéité ($p_{\text{het}} = 0.297$). Dans **MESO**, `MTAP homdel` divise la médiane de survie par 2 (**`11.5 m` vs `23.3 m`**, log-rank $p = 0.00010$, **$q_{\text{BH},12} = 0.00120$** ; Cox `HR = 2.047`, **$q_{\text{BH},4} = 0.02784$**). | `Volet C2` — `voletC2_monolithe_survie_4cancers_tcga.csv`, `resultats_complets_v2_22_0.json` |
| **1. DÉMONTRÉ** | **Biologie structurale 3D (RCSB PDB `9ZL4` `1.95 Å` & `8VEY` `2.44 Å`)** : le métabolite **MTA** (accumulé dans les tumeurs `MTAP`-délétées : `22.5 %` TCGA PAAD dont `85.0 %` co-mutés `KRAS`) forme un **contact coopératif direct à `3.50–3.52 Å`** avec les inhibiteurs PRMT5 de 2e gén. (`TNG456`, `TNG908`) dans la poche catalytique (`PHE327`, `GLU435`, `GLU444`, `LYS333`, `TRP579`), à **`43.5–44.6 Å`** de l'interface protéine-protéine **PRMT5–WDR77/MEP50** (`308` contacts $\le 4.0\text{ Å}$). | `Volet C2-3D` — `data/biomed_evidence/pdb_prmt5_wdr77_structural_audit.json` |
| **2. EXPLORATOIRE / RÉPLICATION PARTIELLE** | **Réplication externe PDAC `CPTAC-3 Cell 2021` (`N = 134`, `76` décès, `43.3 %` censurés, `96.3 %` `KRAS`-mut)** : direction concordante pour `inhba_z` (`HR = 1.134 [0.90; 1.43]`), mais **non significative isolément** ($p = 0.2794$, log-rank $p = 0.5037$, CV-5 C-index `0.5073`). L'atténuation par rapport à TCGA PAAD (`HR = 1.353`) est cohérente avec l'enrichissement en cellularité tumorale de CPTAC-3 (moins de variabilité stromale brute). | `Volet C2` — `voletC2_monolithe_survie_cptac3_pdac_external_inhba.json` |
| **2. EXPLORATOIRE** | **Hypothèse translationnelle tri-axe PDAC / Mésothéliome** : associer blocage stromal/cachexie **`INHBA` (Activine A)** (`DepMap +0.03`, non essentiel, #1 dans `GSE71989`, pronostique dans PDAC/MESO/BLCA) + **`PRMT5i` MTA-coopératif (`MTAP`-del)** ± **`RAS(ON)i` (`KRAS`-mut)**. `ClinicalTrials.gov` confirme **0 essai actif** sur cette combinaison : hypothèse préclinique falsifiable à tester sur organoïdes/modèles in vivo. | `Volets C & C2` — `voletC_pdac_target_safety_druggability_triage.csv`, `voletC_clinical_trials_pdac_mtap.csv` |
| **3. RÉFUTÉ / NON DÉMONTRÉ (Rien caché)** | **(a) Réplication cardiologique externe `A5d` (`N = 83` : `29` CHF `chf2db` + `54` NSR `nsr2db`)** : le Monolithe seul généralise solidement (`AUC = 0.7433` vs `0.7378` en découverte) et **surclasse nettement `SampleEn+PermEn`** (`0.4138`, $p = 0.0020$), **MAIS il ne bat PAS les baselines linéaires HRV sur `N = 83`** (`0.7433` vs `0.7765`, `Δ = −0.0332`, $p = 0.256$). Le gain nominal sur `N = 10` (`chaos-hr`, $p = 0.016$, $q_{\text{BH}} = 0.0533$) était un effet de petit effectif.<br>**(b) Marche neurodégénérative `gaitndd` (`N = 64`)** : `CV` seul = `0.936` ; **0/4 gains** pour le Monolithe (`All48`: `Δ = −0.053`, $p = 0.032$, $q_{\text{BH}} = 0.080$).<br>**(c) Omique trié** : `GSE71989` (`lag-1 0.999982 → 0.000295`) et `GSE75741` (sein `MDA-MB-231`, tri `100 %` monotone sur `\|post-pre\|`) réfutent les anciens $\Delta \log \tau$.<br>**(d) Cibles pan-essentielles PDAC** : 6 cibles historiques (`PHF5A`, `PLK1`, `CDK1`, `ATP6V1A`, `CDC5L`, `NRF1`) ont `DepMap <= −1.09` (risque toxique ; `NCT06398587` retiré).<br>**(e) PDAC log-rank médian 50/50** : non significatif ($p = 0.151$, $q_{\text{BH},12} = 0.363$). | `Volets A2, A3, A5a–A5d, B, C, C2` |

---

## 2. Chronique forensique complète (`v2.15` → `v2.22.0`)

1. **`v2.17.0` (Audit initial de `ThéorèmeTlog.zip`)** : audit binaire du Monolithe (`853 599` octets, `0` CRLF / `18 739` LF, SHA-256 `dab8ea82...`, `--verify = NON_VERIFIE`, `--selftest = 27/28`), découverte des artefacts d'ordre sur `GSE71989` et `GSE75741`.
2. **`v2.18–v2.19` (Modules isolés & audit GitHub)** : repérage et élimination des stubs `PLACEHOLDER`, des bypasses CI `|| true`, du biais de pliage `max(auc, 1-auc)`, des champs non déterministes `elapsed_seconds` et des fausses étiquettes cliniques sur le banc synthétique A4.
3. **`v2.20.0` (Unification Monolithe & multi-maladies)** : restauration `19/19` fichiers dans `theoreme-tlog-archive`, pont direct Monolithe (`Volet 0`, `< 1e-12`), ajout `gaitndd` (`64` patients), découverte de la règle du **pré-blanchiment AR(1) conditionnel** (l'AR(1) aveugle dégradait Huntington de `−0.0594`, $p = 0.024$), et Volet C (`TCGA N = 3 993`, DepMap, ChEMBL, ClinicalTrials.gov).
4. **`v2.21.0` (Options 1 & 2)** : banc non linéaire 4 bras (`Volet A5`), `Monolithe --survie` sur 4 cohortes TCGA non biaisées (`N = 755`, après correction du bug cBioPortal `discrete-copy-number/fetch` omettant les cas non altérés) et audit 3D RCSB PDB (`9ZL4`/`8VEY`).
5. **`v2.22.0` (Présente version — FDR & Réplications externes)** :
   - Intégration exacte de la **correction Benjamini-Hochberg (FDR / $q_{\text{BH}}$)** sur `A5` (`m = 10`) et `C2` (`m = 12` log-rank + `m = 4` Cox indépendants).
   - **Réplication cardiologique externe `A5d` (`N = 83` patients : `29` `chf2db` + `54` `nsr2db`)**, qui tranche définitivement le signal `CHF vs NSR` de `A5b`.
   - **Réplication PDAC externe `CPTAC-3 Cell 2021` (`N = 134`)** après détection et rejet d'un piège de censure dans `pancreas_cptac_gdc` (où `OS_MONTHS` ne couvrait que les décès — `100 %` non censurés !), remplacé par `paad_cptac_2021` (`FOLLOW_UP_DAYS` + `VITAL_STATUS`, `43.3 %` de censure à droite propre) + **méta-analyse PDAC combinée (`N = 304`)**.

---

## 3. Volet 0 — Théorème $T_{\log}$ & preuve de non-régression du Monolithe 2.17.0

- `--theoreme-tlog --enable-theoreme-tlog --mode complet --seed 20261231` : **`THEOREME_VERIFIE`** (Théorème 1 axiomes `1.78e-15` + garde de support C2 ; Théorème 2 non-injectivité $\rho_{\text{perte}} = 0.5772$ ; Théorème 3 flot de Bernoulli RK4 `2.47e-9` ; `reference4_universelle_demontree = false`).
- **Preuve de non-régression (`< 1e-12`)** : écart max Monolithe vs modules `src/` = `0.0` (`T_log`, `tau_log`, `variance`), `2.22e-16` (`C1`), `3.89e-15` (`C4 lag-1`), `4.44e-16` (`flot_bernoulli`), et **`< 1e-12`** entre les 7 appels directs du Volet A5 (`c1_confinement`, `higuchi_fd`, `permutation_entropy`, `two_nn_series`, `c4_ralentissement`, `levina_bickel_series`, `sample_entropy`) et `mono.ancres_classes_base(x)`.

---

## 4. Option 1 (Volets A5 & A5d) — Banc non linéaire 4 bras, FDR BH & réplication cardiologique externe (`174` sujets humains réels)

Tableau complet de toutes les tâches (`10` tâches découverte corrigées par **FDR Benjamini-Hochberg** + `1` test de réplication externe indépendant `A5d` sur `N = 83` patients, `results/voletA5_banc_nonlineaire_4bras_complet.csv`) :

| Tâche (`N` patients) | Famille FDR | Arm 1 Linéaires | Arm 2c `SampEn+PermEn` | Arm 3 `C7/C8` AR(1) cond. | **Arm 4 Monolithe** | **Lin + Monolithe** | **Δ (Lin+Mono − Lin)** | $p$ | **$q_{\text{BH}}$** | **Δ (Mono − NL2)** ($q_{\text{BH}}$) |
|---|---|---:|---:|---:|---:|---:|---:|---:|---:|---:|
| **A5a — BIDMC 12 paires vs IAAFT** (`12`) | Découv. `m=10` | `0.5833` | `0.8542` | `0.7083` | **`0.8194`** | **`0.8889`** | **`+0.3056`** | `0.0020` | **`0.0200`** | `−0.0347` (`0.772`) |
| **A5a — CardiacRR 15 paires vs IAAFT** (`15`) | Découv. `m=10` | `0.6267` | `0.5778` | `0.5644` | `0.4578` | `0.5022` | `−0.1244` | `0.3960` | `0.4950` | `−0.1200` (`0.571`) |
| **A5a — All 27 paires vs IAAFT** (`27`) | Découv. `m=10` | `0.5309` | `0.6749` | `0.6653` | `0.6639` | `0.6447` | `+0.1139` | `0.0640` | `0.1280` | `−0.0110` (`0.772`) |
| **A5b — Cardiac CHF vs NSR** (`10`) | Découv. `m=10` | `0.5378` | `0.2444`\* | `0.3378` | **`0.7378`** | `0.6400` | `+0.1022` | `0.0160` | `0.0533` | `+0.4933` (`0.040`)\* |
| **A5b — Cardiac AF vs NSR** (`10`) | Découv. `m=10` | **`1.0000`** | `0.8622` | `0.6933` | `0.9067` | `0.9956` | `−0.0044` | `1.0000` | `1.0000` | `+0.0444` (`0.772`) |
| **A5b — Cardiac CHF+AF vs NSR** (`15`) | Découv. `m=10` | `0.7311` | `0.6022` | `0.1222`\* | **`0.8044`** | `0.6933` | `−0.0378` | `0.3333` | `0.4761` | `+0.2022` (`0.080`) |
| **A5c — Neuro Parkinson vs Ctrl** (`31`) | Découv. `m=10` | **`0.8333`** | `0.1750`\* | `0.2667`\* | `0.5833` | `0.7625` | `−0.0708` | `0.1440` | `0.2400` | `+0.4083` (`0.040`)\* |
| **A5c — Neuro Huntington vs Ctrl** (`36`) | Découv. `m=10` | **`0.8719`** | `0.6406` | `0.7156` | `0.7594` | `0.7969` | `−0.0750` | `0.0160` | `0.0533` | `+0.1188` (`0.408`) |
| **A5c — Neuro ALS vs Ctrl** (`29`) | Découv. `m=10` | **`0.8846`** | `0.3269` | `0.6731` | `0.4615` | `0.8558` | `−0.0288` | `0.5600` | `0.6222` | `+0.1346` (`0.571`) |
| **A5c — Neuro All48 vs Ctrl16** (`64`) | Découv. `m=10` | **`0.8763`** | `0.4701` | `0.6419` | `0.5938` | `0.8229` | `−0.0534` | `0.0320` | `0.0800` | `+0.1237` (`0.408`) |
| **A5d — RÉPLICATION EXTERNE CHF29 vs NSR54** (**`83`**) | **Ext. `m=1`** | **`0.7765`** | `0.4138` | `0.6935` | **`0.7433`** | `0.7433` | `−0.0332` | `0.2560` | `0.2560` | **`+0.3295` (`0.0020`)** |

> \* **Mise en garde statistique (AUC < 0,5 en LOPO)** : les valeurs d'AUC LOPO très inférieures à `0,50` sur un descripteur faible à petit effectif (`SampleEn` `0.0083` sur Parkinson, `PermEn` `0.0267` sur CHF `N=10`, `C7/C8` `0.1222` sur CHF+AF) résultent d'un biais classique d'anti-corrélation Leave-One-Out (un signal réel proche de `0,50` inverse la pente logistique lorsqu'on retire un individu extrême), et **non** d'une inversion biologique.

### Verdict définitif du banc longitudinal (`174` sujets humains réels)
1. **Unique gain statistiquement démontré au-dessus des baselines linéaires après FDR** : le **contrôle positif iso-spectral BIDMC (`A5a`)** (`0.583 → 0.889`, $p = 0.0020$, $q_{\text{BH}} = 0.0200$), porté par `SampleEn` (`0.889`), `Levina-Bickel` (`0.833`), `C8` (`0.785`) et `TwoNN` (`0.750`).
2. **Enseignement majeur de la réplication externe `A5d` (`N = 83` patients `chf2db` + `nsr2db`)** :
   - Les **vraies ancres du Monolithe 2.17.0** conservent exactement leur pouvoir discriminant sur une cohorte indépendante 8,3× plus grande (**`AUC = 0.7378 → 0.7433`**) et **battent massivement `SampleEn + PermEn`** (`0.4138`, `Δ = +0.3295`, $p = 0.0020$), tout comme `C7/C8` conditionnel (`0.6935`, `Δ = +0.2797`, $p = 0.0040$).
   - **En revanche**, une fois le biais petit-$N$ éliminé, les baselines linéaires HRV remontent à **`0.7765`** (`Lin + C7/C8 = 0.7829`, $p = 0.820$ NS ; `Lin + Monolithe = 0.7433`, $p = 0.256$ NS). Le Monolithe 2.17.0 est donc un **excellent descripteur non linéaire composite**, supérieur aux entropies simples seules, **sans surpasser les baselines HRV linéaires standards sur le diagnostic CHF vs NSR**.

---

## 5. Volet B — Audit omique invariant par permutation & biologie PDAC

- **`GSE71989` (PDAC, `54 675` sondes)** : tri décroissant détecté et bloqué (`lag-1 : 0.999982 → 0.000295`). Top gène sur-exprimé : **`INHBA` (`+6.259`)** suivi du programme stromal desmoplastique (`COL1A1 +5.875`, `POSTN +5.696`, `COL1A2 +5.661`, `SULF1 +5.616`, `CTHRC1 +5.412`).
- **`GSE75741` (cancer du sein `MDA-MB-231`, et NON PDAC)** : garde `detect_paired_diff_sort` révélant un **tri décroissant 100 % monotone sur `|post - pre|`** dans `wdr77` et `prmt5` (réfutant définitivement les anciens $\Delta \log \tau$).

---

## 6. Option 2 (Volets C & C2) — Survie `Monolithe --survie` (`N = 889`), FDR BH, réplication CPTAC-3 & Structure 3D PDB (`9ZL4`/`8VEY`)

### 6.1 Survie clinique réelle directe via `Monolithe 2.17.0 --survie` (`13` exécutions qualifiées, `N = 889` patients)

| Cohorte (`N` / décès) | Rôle | Stratification | Médianes KM (mois) | Log-rank $p$ (**$q_{\text{BH},12}$**) | **Cox `inhba_z` HR [IC95 %]** | Cox `inhba_z` $p$ (**$q_{\text{BH},4}$**) | **Cox `mtap_homdel` HR ($q_{\text{BH},4}$)** | CV-5 C-index |
|---|---|---|---|---:|---|---:|---:|---:|
| **TCGA PAAD / PDAC** (`170` / `90`) | Découv. TCGA | `INHBA_high` vs `low` | `19.6` vs `21.7` | `0.1515` (`0.3635`) | **`1.353 [1.06; 1.72]`** | `0.01374` (**`0.01832`**) | `1.192` (`0.6675`) | **`0.6121`** |
| **TCGA PAAD / PDAC** (`170` / `90`) | Découv. TCGA | `MTAP_homdel` vs `WT` | `16.8` vs `21.7` | `0.3059` (`0.4625`) | **`1.353 [1.06; 1.72]`** | `0.01374` (**`0.01832`**) | `1.192` (`0.6675`) | `0.6098` |
| **TCGA MESO** (`84` / `72`) | Découv. TCGA | **`MTAP_homdel` vs `WT`** | **`11.5` vs `23.3`** | `0.00010` (**`0.00120`**) | **`1.650 [1.26; 2.15]`** | `0.00024` (**`0.00096`**) | **`2.047` (`0.02784`)** | **`0.6500`** |
| **TCGA MESO** (`84` / `72`) | Découv. TCGA | **`INHBA_high` vs `low`** | **`13.6` vs `23.6`** | `0.00083` (**`0.00498`**) | **`1.650 [1.26; 2.15]`** | `0.00024` (**`0.00096`**) | **`2.047` (`0.02784`)** | **`0.6503`** |
| **TCGA MESO** (`84` / `72`) | Découv. TCGA | **`MTAP_del+INHBA_high`** | **`10.9` vs `20.7`** | `0.00128` (**`0.00512`**) | **`1.650 [1.26; 2.15]`** | `0.00024` (**`0.00096`**) | **`2.047` (`0.02784`)** | `0.6413` |
| **TCGA BLCA** (`401` / `176`) | Découv. TCGA | `INHBA_high` vs `low` | `28.2` vs `56.5` | `0.0658` (`0.1974`) | **`1.267 [1.07; 1.49]`** | `0.00491` (**`0.00982`**) | `1.077` (`0.6675`) | **`0.6104`** |
| **TCGA GBM** (`100` / `71`) | Contrôle nég. | `MTAP_homdel` vs `WT` | `15.8` vs `12.8` | `0.3032` (`0.4625`) | `0.900 [0.65; 1.24]` | `0.52403` (`0.52403`) | `0.842` (`0.6675`) | `0.6205` (âge) |
| **CPTAC-3 PDAC Cell 2021** (`134` / `76`) | **Répl. ext.** | `INHBA_high` vs `low` | `19.8` vs `15.1` | `0.5037` *(ext.)* | `1.134 [0.90; 1.43]` | `0.27939` *(ext.)* | *(CNA n.a.)* | `0.5073` |
| **Méta-analyse PDAC (TCGA + CPTAC-3)** | **Poolé `N=304`** | **`inhba_z` Cox variance inv.** | `166` décès | — | **`1.233 [1.045; 1.455]`** | **`0.01310`** ($p_{\text{het}} = 0.297$) | — | — |

### 6.2 Convergence génomique (`N = 3 993`, 9 cancers), triage sécurité DepMap & biologie structurale 3D (`PDB 9ZL4` / `8VEY`)
- **Spécificité PDAC (`TCGA PAAD`, `N = 178`)** : `22.5 %` `MTAP homdel` dont **`85.0 %` co-mutés `KRAS`** (`19.1 %` des PDAC, **5,8×** LUAD `3.3 %`).
- **Triage sécurité DepMap (`15` cibles)** : 6 gènes historiques (`PHF5A`, `CDC5L`, `PLK1`, `ATP6V1A`, `CDK1`, `NRF1`) sont pan-essentiels toxiques (`DepMap <= −1.09` ; `NCT06398587` retiré). Seuls `KRAS` (`−2.08` vs `−0.52`), l'axe synthétique létal **`MTAP`-null → `PRMT5`/`WDR77`/`MAT2A`** (inhibiteurs MTA-coopératifs 2e gén. en Phase 2/3 : `NCT07076121`, `NCT07492680`, `NCT06922591`) et l'axe stromal **`INHBA`** (`DepMap +0.03`, **0 essai combiné actif**) offrent une fenêtre rationnelle.
- **Preuve structurale 3D RCSB PDB (`9ZL4` `1.95 Å` TNG456 + `8VEY` `2.44 Å` TNG908)** : contact atomique coopératif direct **`MTA ↔ inhibiteur` = `3.52 Å` (`9ZL4`) et `3.50 Å` (`8VEY`)** dans la poche catalytique (`PHE327`, `GLU435`, `GLU444`, `LYS333`, `SER578`, `TRP579`, `PHE580`), alors que l'interface protéine-protéine **PRMT5 ↔ WDR77/MEP50** (`308` contacts $\le 4.0\text{ Å}$) se situe à **`43.51–44.56 Å`** (`MTA ↔ WDR77` = `56.6–58.3 Å`).

---

## 7. Attributions et licences complètes
PhysioNet BIDMC (`10.13026/C2208R`, ODC-By 1.0), `gaitndd` (`10.13026/C27G6C`, ODC-By 1.0), `chaos-heart-rate` (`10.13026/C23S3T`, ODbL v1.0), `chf2db` (`10.13026/C29G60`, ODC-By 1.0), `nsr2db` (`10.13026/C2S881`, ODC-By 1.0) · NCBI GEO (`GSE71989`, `GSE75741`, `GSE161365`) · cBioPortal TCGA PanCancer Atlas 2018 & CPTAC-3 Cell 2021 (https://www.cbioportal.org/) · Open Targets & DepMap (https://platform-docs.opentargets.org/licence) · ChEMBL (https://www.ebi.ac.uk/chembl/, CC BY-SA 3.0) · ClinicalTrials.gov (https://clinicaltrials.gov/) · RCSB PDB `9ZL4` & `8VEY` (https://www.rcsb.org/pages/usage-policy, CC0 1.0).
