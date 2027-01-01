# Étude de faisabilité H1 & dimensionnement indépendant (v2.24.0-protocol-draft-r2)

> **Verdict de faisabilité (Phase 0 — zéro nouvelle donnée de survie ouverte) : `NO_GO_OPEN_ACCESS_KEEP_VALIDATION_CLOSED`**  
> L'inventaire des catalogues publics et de la littérature primaire (métadonnées uniquement, zéro issue individuelle ouverte) montre qu'**aucune cohorte publique en libre accès, sans recouvrement historique et suffisamment dimensionnée** ne réunit actuellement les conditions du protocole H1.  
> **Clarification cruciale de la contre-revue `TLog_224_Revue`** : les seuils `N_val = 350` / `750` correspondent exclusivement à des **planchers exploratoires de précision sous hypothèses**, et **NON à un dimensionnement suffisant en puissance** pour la règle principale `IC95 % sup(ΔBrier_12m) < −δ`. De plus, **`PRODIGE-24 / CCTG PA6`** est ajoutée comme **candidate contrôlée déjà publiée (`n = 309` RNA+H&E)** — utilisable uniquement comme **validation externe secondaire** si l'accès, la non-duplication et l'estimand temps zéro / traitement sont validés.

---

## 1. Développement : formule analytique de Riley et al. (*Stat Med* 2019, PMID [`30357870`](https://pubmed.ncbi.nlm.nih.gov/30357870/))

La formule du critère 1 ($n = p / ((S - 1)\ln(1 - R^2_{\text{CS}}/S))$) donne directement le **nombre total de participants $n$** (et non un nombre d'événements). Les événements projetés sont dérivés ensuite via une hypothèse conditionnelle de taux cumulé d'événements de **`56 %` sur 36 mois** ($S(12\text{ m}) = 0.72$, censure précoce `10 %` avant 12 mois, censure administrative à 36 mois, $R^2_{\text{CS}} = 0.12$ / $C \approx 0.65$, rétrécissement cible $S \ge 0.90$, marge risque global $\pm 0.05$).

| Paramètres $p$ | Spécification du Modèle C | Critère 1 ($S \ge 0.90$) | Critère 2 (opt. $\le 0.05$) | Critère 3 (risque $\pm 0.05$) | **`N_dev` min (participants)** | Événements projetés (36 m, 56 %) |
|---:|---|---:|---:|---:|---:|---:|
| **`8`** | Modèle C de base (`6` cliniques + $S_{\text{hist}}$ + `INHBA`) | **`560`** | `203` | `310` | **`560`** | **`314`** |
| `9` | + âge continu | `629` | `228` | `310` | `629` | `352` |
| `10` | + âge continu + bras adjuvant | `699` | `254` | `310` | `699` | `391` |
| `11` | + âge continu + bras adjuvant + interaction `INHBA × traitement` | `769` | `279` | `310` | `769` | `431` |

*(Il n'y a donc aucune confusion entre événements et participants dans `N_dev = 560` ; ajouter l'âge, le bras de traitement ou un terme d'interaction impose de recalculer $N_{\text{dev}}$ selon le tableau ci-dessus.)*

---

## 2. Validation externe : simulation dédiée du projet (précision ≠ puissance)

> **Attribution méthodologique exacte** : les résultats ci-dessous proviennent d'une **simulation Monte Carlo propre au projet, informée par les principes de précision de validation externe de Riley et al. (*Stat Med* 2022, PMID [`34915593`](https://pubmed.ncbi.nlm.nih.gov/34915593/))** — et **non** d'une reproduction directe d'une formule publiée de Riley 2022.

Exécutée par [`v2_24_h1_design_and_invariance.py`](v2_24_h1_design_and_invariance.py) → [`h1_riley_sample_size_grid.csv`](design_artifacts/h1_riley_sample_size_grid.csv) & [`h1_riley_sample_size_summary.json`](design_artifacts/h1_riley_sample_size_summary.json) :
- **Design enrichi** : `1 000` réplications par cellule × `10` tailles `N_val ∈ {150, 250, 309, 350, 500, 750, 1000, 1500, 2000, 2500}` × **`5` scénarios calibrés par bissection déterministe** (`N_ref = 100 000`), `K = 6` centres équilibrés avec hétérogénéité du risque de base ($\sigma_{\text{centre}} = 0.12$), Modèle B marginalement calibré (absorbant la variance omise $\sigma_{\text{add}}^2$).
- **Méthode d'inférence simulée** : l'IC utilisé pour la puissance est l'intervalle normal/Wald construit à partir de l'erreur-type appariée des contributions Brier IPCW. Le SAP prévoit un bootstrap apparié stratifié par centre (`5 000` tirages) avec réestimation de $\hat G(t)$ à chaque tirage. **Ces deux procédures ne sont pas identiques** : les résultats de puissance restent exploratoires et ne constituent pas le dimensionnement final tant qu'une simulation compatible avec le bootstrap n'a pas été faite, ou que le SAP n'a pas été modifié avant verrouillage.
- **Scénarios calibrés** :
  - `null_0_000` : $\sigma_{\text{add}} = 0.000$, $\Delta_{\text{true}} = 0.000$ ($C_B = C_C = 0.6515$) ;
  - `margin_boundary_minus_0_0100` : frontière du nul composite $H_0: \Delta_{\text{Brier}} \ge -\delta$, $\sigma_{\text{add}} = 0.40286$, $\Delta_{\text{true}} = -0.0100$ (`C_B = 0.6469`, `C_C = 0.6747`) ;
  - `submargin_minus_0_0075` : $\sigma_{\text{add}} = 0.34177$, $\Delta_{\text{true}} = -0.0075$ (`-0.75δ`, $C: 0.6439 \to 0.6696$) ;
  - `target_1p5x_minus_0_0150` : $\sigma_{\text{add}} = 0.49214$, $\Delta_{\text{true}} = -0.0150$ (`-1.5δ`, $C: 0.6350 \to 0.6844$) ;
  - `strong_2p0x_minus_0_0200` : $\sigma_{\text{add}} = 0.57663$, $\Delta_{\text{true}} = -0.0200$ (`-2.0δ`, $C: 0.6429 \to 0.7055$).
- **Validation de la SE appariée** : le ratio `mean_paired_se / emp_se` est compris entre `0.945` et `1.070` sur les `50` cellules (autour de `1.00`), confirmant que la SE appariée intra-échantillon reflète fidèlement la variabilité IPCW simulée dans les scénarios considérés.

### 2.1. Tableau A — Planchers exploratoires de précision sous hypothèses (`target_1p5x_minus_0_0150`)

> **Avertissement** : ces effectifs atteignent **uniquement des seuils de précision sélectionnés**. Ils **NE garantissent PAS** une puissance de `80 %` pour la règle principale `IC95 % sup(ΔBrier_12m) < −δ`.

| Critère de précision (scénario `Δ_true = -0.0150`) | Plancher exploratoire observé |
|---|---:|
| $\text{SE}(\text{pente de calibration}) \le 0.15$ | **`N_val = 250`** (`SE = 0.1351`) |
| Demi-largeur IC95 % `O/E` à 12 mois $\le 0.10$ | **`N_val = 750`** (`±0.0978`) |
| Demi-largeur IC95 % $\Delta\text{Brier}_{12\text{m}} \le 0.010$ | **`N_val = 750`** (`±0.00840`) *(à `N=350` : `±0.01184`)* |

*(Pourquoi la demi-largeur de `ΔBrier` est-elle plus grande ici que dans la simulation `v2.24` initiale ? Parce qu'un effet réel plus fort $\Delta_{\text{true}} = -0.0150$ exige un ajout $\sigma_{\text{add}} = 0.492$ contre `0.35` précédemment, ce qui augmente aussi la variance des différences appariées de Brier.)*

### 2.2. Tableau B — Puissance empirique directe de la règle principale (`δ = 0.010`, `1 000` réplications / cellule)

Règle Brier seule : `ΔBrier_12m + 1.96 × SE_paired < −0.010`. Règle conjointe : idem **ET** `O/E ∈ [0.85, 1.15]` **ET** `pente ∈ [0.80, 1.25]`.

| `N_val` | Décès moy. $\le 12\text{ m}$ (`-0.015`) | Demi-larg. IC95 % `ΔBrier` (`-0.015`) | Puissance `Δ_true = -0.015` (Brier / conj.) | Puissance `Δ_true = -0.020` (Brier / conj.) | Faux succès frontière `Δ_true = -0.010` (Brier / conj.) | Faux positifs `Δ_true = 0.000` (Brier / conj.) |
|---:|---:|---:|---:|---:|---:|---:|
| `150` | `45.4` | `±0.01729` | `7.5 %` / `5.3 %` | `16.7 %` / `10.7 %` | `2.2 %` / `0.9 %` | `0.0 %` / `0.0 %` |
| `250` | `75.8` | `±0.01427` | `9.5 %` / `7.9 %` | `22.2 %` / `18.5 %` | `3.0 %` / `2.2 %` | `0.0 %` / `0.0 %` |
| **`309`** *(PRODIGE-24)* | **`94.0`** | **`±0.01248`** | **`10.2 %` / `8.6 %`** | `27.8 %` / `24.9 %` | `2.5 %` / `1.7 %` | `0.0 %` / `0.0 %` |
| `350` | `106.0` | `±0.01184` | `12.7 %` / `11.6 %` | `30.7 %` / `29.3 %` | `2.6 %` / `2.2 %` | `0.0 %` / `0.0 %` |
| `500` | `151.6` | `±0.01013` | `15.5 %` / `15.2 %` | `40.2 %` / `39.6 %` | `2.6 %` / `2.4 %` | `0.0 %` / `0.0 %` |
| `750` | `227.9` | `±0.00840` | `20.0 %` / `20.0 %` | `55.4 %` / `55.1 %` | `2.0 %` / `2.0 %` | `0.0 %` / `0.0 %` |
| `1000` | `303.7` | `±0.00674` | `25.0 %` / `25.0 %` | `68.4 %` / `68.4 %` | `2.5 %` / `2.5 %` | `0.0 %` / `0.0 %` |
| **`1500`** | `455.8` | `±0.00567` | `36.5 %` / `36.5 %` | **`83.7 %` / `83.7 %`** | `2.0 %` / `2.0 %` | `0.0 %` / `0.0 %` |
| `2000` | `607.2` | `±0.00488` | `46.4 %` / `46.4 %` | `92.4 %` / `92.4 %` | `2.4 %` / `2.4 %` | `0.0 %` / `0.0 %` |
| **`2500`** | `757.7` | `±0.00437` | **`52.4 %` / `52.4 %`** | `96.7 %` / `96.7 %` | `2.0 %` / `2.0 %` | `0.0 %` / `0.0 %` |

**Enseignement majeur pour H1** :
- À la frontière du nul composite (`Δ_true = −0.010`), le taux empirique de faux succès varie de `2.0–3.0 %` pour Brier seul (`2.5 %` à `N=1 000`) et de `0.9–2.5 %` pour la règle conjointe. À `1 000` répétitions, l'erreur Monte Carlo d'une proportion proche de `2.5 %` est d'environ `0.5` point de pourcentage; ces chiffres vérifient le scénario simulé, mais ne remplacent pas un contrôle sous le bootstrap final.
- Le taux observé est `0.0 %` quand le vrai gain vaut `0.000`, et reste bas (`0–1.4 %`) pour le scénario intérieur du nul `−0.0075`. Le contrôle à la frontière `−0.010` est le scénario le plus directement pertinent pour la règle de succès.
- En revanche, pour la règle stricte `IC95 % sup(ΔBrier_12m) < −0.010` :
  - Sous `Δ_true = -0.0150` (`-1.5δ`), **`N = 2 500` ne dépasse encore que `52.4 %` de puissance** (aucune taille de la grille ≤ `2 500` n'atteint `80 %` !).
  - Sous un effet plus marqué `Δ_true = -0.0200` (`-2.0δ`, `C: 0.643 → 0.706`), la puissance atteint **`83.7 %` à `N_val = 1 500`**.
  - Conséquence directe : tant que `δ = 0.010` n'est pas validé cliniquement (ou si l'objectif reste un effet modeste de `-0.015`), **toute cohorte unique de `300–750` patients est sous-dimensionnée pour une démonstration confirmatoire** et devra être présentée comme une validation externe d'**estimation précise** (sans prétendre à une puissance de `80 %` sur la marge `δ`). Les puissances restent exploratoires car l'intervalle simulé est Wald, alors que le protocole prévoit un bootstrap stratifié par centre.

---

## 3. Audit complet des `15` cohortes PDAC identifiées (métadonnées & littérature uniquement)

| Cohorte / Accession | $N$ estimé (RNA) | Indépendante (zéro recouvrement) ? | Mesure histologique indépendante du stroma ? | Covariables B1 (`pT, pN, R0/1, grade, sexe`) + OS | Accès & statut | Décision faisabilité H1 |
|---|---:|:---:|:---:|:---:|:---|:---|
| `TCGA-PAAD` (`paad_tcga_pan_can_atlas_2018`) | `170` (`141` can.) | ❌ **Historique (`v2.21–2.23`)** | Partielle (WSI H&E / `tumor_nuclei`) | Complètes | Ouvert | **Exclue** (historique) |
| `CPTAC-3` (`paad_cptac_2021`, Cao *Cell* 2021) | `140` (`129` can.) | ❌ **Historique (`v2.22–2.23`)** | ✅ **Oui (`STROMAL_FRACTION`, `NEOPLASTIC_CELLULARITY` H&E)** | `pT, pN, RESIDUAL_TUMOR, sexe`, grade partiel | Ouvert | **Exclue en validation** (historique) |
| `E-MTAB-6134` (Puleo *Gastroenterology* 2018) | `309` (`284` comp.) | ❌ **Historique (Stage B1)** | ❌ Non (`average_vaf` + proxy ARN) | Complètes (sans âge continu) | Ouvert | **Exclue** (historique B1) |
| `GSE85916` (Brussels Dataset, Puleo) | `118` | ❌ **Recouvre `E-MTAB-6134`** | ❌ Non publiée en table ouverte | Partielles | Ouvert | **Exclue** (recouvrement B1) |
| `GSE21501`, `GSE57495`, `GSE62452`, `GSE71729`, `GSE71989` | `353` survie + `71989` | ❌ **Historiques (`audit_independent/`)** | ❌ Non | Incomplètes | Ouvert | **Exclues** (historiques) |
| `GSE183795` (`139`) & `GSE28735` (`45`) | `139` | ❌ **Recouvrent `GSE62452`** | ❌ Non | Incomplètes | Ouvert | **Exclues** (recouvrement) |
| **`PRODIGE-24 / CCTG PA6`** (`GemPred` PMID [`37963313`](https://pubmed.ncbi.nlm.nih.gov/37963313/) ; `PANCpAInt` *JCO* 2026 PMID [`42507965`](https://pubmed.ncbi.nlm.nih.gov/42507965/)) | **`350` RNA-seq** (`167` gem / `183` mFOLFIRINOX) ; **`309` RNA+H&E** (`313` H&E éval. / `493` rand.) | ⚠️ **À vérifier contre dev TLog** *(mais **déjà publiée**, non vierge !)* | ✅ **Lames H&E / WSI existantes (`313` éval.)** — protocole stromal à geler | Essai randomisé : bras, DFS/CSS publiés ; **OS 12 m & dates exactes à confirmer** | **Contrôlé** ([brouillon non envoyé](PRODIGE24_FEASIBILITY_INVENTORY_REQUEST_DRAFT_FR_EN.md)) | **Candidate contrôlée déjà publiée — validation externe secondaire uniquement** (`n=309` < planchers `350`/`750` et puissance `10.2 %` à `-0.015`) |
| `paad_iatlas_prince_2022` (PRINCE *Nat Med* 2022) | `93` | ✅ Non examinée | ❌ Non | ❌ PDAC métastatique | Ouvert | **Exclue** (hors cible) |
| `paad_qcmg_uq_2016` / `PACA-AU` (Bailey *Nature* 2016) | `96` RNA-seq (`~269` array) | ✅ Non examinée | ❌ Absente cBioPortal + filtre `>40 %` cell. | Sans marge `R0/R1` en cBioPortal | `dcc.icgc.org` retiré ; contrôlé via DACO/EGA | **Insuffisante en accès ouvert** |
| `E-MTAB-6830` (Dijk *Sci Rep* 2020) | `90` RNA-seq | ✅ Non examinée | Non standardisée en table ouverte | FASTQ ouverts | Ouvert | **Sous-dimensionnée isolément** (`n=90`) |
| `E-MTAB-1791` (Jandaghi *Gastroenterology* 2016) | `~195` array | ✅ Non examinée | ❌ Absente en table ouverte | Partielles | Ouvert | **Insuffisante** (microarray, pas de stroma histo) |
| `GSE79668` (Kirby *Genome Med* 2016) | `51` RNA-seq | ✅ Non examinée | ❌ Non | TNM + OS | Ouvert | **Sous-dimensionnée** (`n=51`) |
| `GSE102238` (Yang, PNI) | `50` paires array | ✅ Non examinée | PNI uniquement | Partielles | Ouvert | **Sous-dimensionnée** (`n=50`) |
| `GSE93326` (Maurer *Gut* 2019) | `60` paires LCM | ✅ Non examinée | LCM épith./stroma pur | Non conçue pour OS 12 m | Ouvert | **Hors cible prédictive** (`n=60`) |
| `PACA-CA` / `PanCuRx` (`EGAS00001002543`), `ESPAC-4`, `APACT`, DPCG | `>300–800` | ✅ À vérifier | Pathologie / WSI selon protocole | Complètes + traitements | **Accès contrôlé (EGA DAC / consortium)** | **Voie réaliste multi-cohortes pour atteindre `N_val >= 1 500`** |

---

## 4. Conclusion opérationnelle

1. **Conserver le statut `PROSPECTIVE_DRAFT_FEASIBILITY_GATE_OPEN`** et garder les données d'évaluation fermées.
2. **Ne pas envoyer** la demande d'inventaire `PRODIGE-24` avant approbation du responsable scientifique, vérification des recouvrements et arbitrage sur l'estimand (temps zéro chirurgie vs randomisation, gestion du bras adjuvant `gemcitabine` / `mFOLFIRINOX`).
3. **Pour une véritable puissance `≥ 80 %` sur `δ = 0.010`**, viser un **consortium multi-essais** (`N_val ≥ 1 500` pour `Δ_true = -0.020`, voire davantage pour `Δ_true = -0.015`), ou bien requalifier explicitement toute validation sur cohorte unique (`n ≈ 309–750`) en **étude d'estimation précise et de calibration** (sans règle binaire sous-dimensionnée sur `δ`).
