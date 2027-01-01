# Étude de faisabilité H1 & dimensionnement indépendant (Riley et al., 2019 / 2022) — `v2.24.0`

> **Verdict de faisabilité (Phase 0 — zéro nouvelle donnée de survie ouverte) : `NO_GO_OPEN_ACCESS_KEEP_VALIDATION_CLOSED`**  
> L'inventaire systématique des catalogues publics (`cBioPortal` 20 études pancréatiques, `EMBL-EBI BioStudies/ArrayExpress`, `NCBI GEO`, `ICGC/ICGC-ARGO`, littérature primaire) établi **sans ouvrir ni corréler aucune nouvelle variable de survie** montre qu'**aucune cohorte publique en libre accès, sans recouvrement historique et suffisamment dimensionnée** ne réunit actuellement simultanément : (i) PDAC réséqué confirmé ($N_{\text{dev}} \ge 560$, $N_{\text{val}} \ge 350\text{–}750$), (ii) une **mesure histologique indépendante du stroma**, (iii) une mesure RNA-seq fiable d'`INHBA`, (iv) les covariables chirurgicales complètes (`pT`, `pN`, `R0/R1`, `grade`, sexe) et (v) une survie globale à 12 mois reproductible internationalement.  
> Conformément au protocole H1, **les données d'évaluation restent fermées** et ce bilan de faisabilité est publié intégralement avec les voies concrètes pour débloquer H1.

---

## 1. Dimensionnement indépendant (sans recours aux estimations de B1)

Calculé par [`v2_24_h1_design_and_invariance.py`](v2_24_h1_design_and_invariance.py) → [`h1_riley_sample_size_grid.csv`](design_artifacts/h1_riley_sample_size_grid.csv) et [`h1_riley_sample_size_summary.json`](design_artifacts/h1_riley_sample_size_summary.json) sous hypothèses cliniques indépendantes du PDAC réséqué ($S(12\text{ m}) = 0.72$, censure précoce $10\,\%$ avant 12 mois, censure administrative à 36 mois, $p = 8$ paramètres pour le Modèle C, $R^2_{\text{CS}} = 0.12$ / $C \approx 0.65$, $\sigma_{\text{LP}} = 0.56$, `350` réplications Monte Carlo par taille $N_{\text{val}}$ selon Riley et al., *Stat Med* 2022, PMID `34915593`).

### 1.1. Taille minimale de développement (Riley et al., *Stat Med* 2019)
- Critère 1 (facteur de rétrécissement cible $S \ge 0.90$, $p = 8$, $R^2_{\text{CS}} = 0.12$) : **$N_{\text{dev}} \ge 560$** ($\approx 314$ événements attendus sur 36 mois).
- Critère 2 (optimisme $R^2_{\text{CS}} \le 0.05$) : $N_{\text{dev}} \ge 203$.
- Critère 3 (précision du risque global à 12 mois $\pm 0.05$) : $N_{\text{dev}} \ge 310$.
- **Seuil combiné de développement** : **$N_{\text{dev}} \ge 560$** (rejetant tout développement sous-dimensionné sur $N < 200$).

### 1.2. Taille minimale de validation externe (simulation Monte Carlo Riley et al., 2022)

| $N_{\text{val}}$ | Décès moy. $\le 12\text{ m}$ | Décès moy. $\le 36\text{ m}$ | $\text{SE}(\text{pente})$ | Demi-larg. IC95 % pente | Demi-larg. IC95 % `O/E` 12 m | Demi-larg. IC95 % $\Delta\text{Brier}_{12\text{m}}$ | Précision $\le 0.010$ | Précision $\le 0.005$ |
|---:|---:|---:|---:|---:|---:|---:|:---:|:---:|
| `150` | `44.7` | `83.5` | `0.1827` | `±0.358` | `±0.249` | `±0.01322` | ❌ | ❌ |
| `250` | `74.0` | `138.4` | `0.1432` | `±0.281` | `±0.184` | `±0.01086` | ❌ | ❌ |
| **`350`** | **`102.9`** | **`193.4`** | **`0.1181`** | **`±0.231`** | `±0.143` | **`±0.00827`** | **✅** | ❌ |
| `500` | `148.5` | `276.8` | `0.1034` | `±0.203` | `±0.133` | `±0.00717` | ✅ | ❌ |
| **`750`** | **`221.2`** | **`415.3`** | **`0.0811`** | **`±0.159`** | **`±0.100`** | **`±0.00591`** | **✅** | ❌ |
| `1000` | `296.7` | `552.8` | `0.0688` | `±0.135` | `±0.082` | `±0.00495` | ✅ | ✅ |

- Pour satisfaire simultanément $\text{SE}(\text{pente}) \le 0.15$ et une demi-largeur IC95 % sur $\Delta\text{Brier}_{12\text{m}} \le \delta = 0.010$, le plancher de validation externe est **$N_{\text{val}} \ge 350$** ($\approx 103$ décès $\le 12\text{ m}$).
- Pour satisfaire en outre une demi-largeur IC95 % stricte `O/E` $\le 0.10$, le plancher atteint **$N_{\text{val}} \ge 750$** ($\approx 221$ décès $\le 12\text{ m}$).

---

## 2. Audit complet des 14 cohortes PDAC identifiées (métadonnées & catalogues uniquement)

| Cohorte / Accession | $N$ estimé (RNA) | Indépendante (zéro recouvrement) ? | Mesure histologique indépendante du stroma ? | Covariables B1 (`pT, pN, R0/1, grade, sexe`) + OS | Accès & reproductibilité | Décision faisabilité H1 |
|---|---:|:---:|:---:|:---:|:---|:---|
| `TCGA-PAAD` (`paad_tcga_pan_can_atlas_2018`) | `170` (`141` can.) | ❌ **Déjà examinée (`v2.21–2.23`)** | Partielle (WSI H&E / `tumor_nuclei`) | Complètes | Ouvert | **Exclue** (historique) |
| `CPTAC-3` (`paad_cptac_2021`, Cao *Cell* 2021) | `140` (`129` can.) | ❌ **Déjà examinée (`v2.22–2.23`)** | ✅ **Oui (`STROMAL_FRACTION`, `NEOPLASTIC_CELLULARITY` sur H&E)** | `pT, pN, RESIDUAL_TUMOR, sexe`, grade partiel | Ouvert (cBioPortal) | **Exclue en validation** (historique ; modèle de schéma histologique uniquement) |
| `E-MTAB-6134` (Puleo *Gastroenterology* 2018) | `309` (`284` comp.) | ❌ **Déjà examinée (Stage B1)** | ❌ Non (`average_vaf` ADN + proxy ARN uniquement) | Complètes (sans âge continu) | Ouvert (BioStudies) | **Exclue** (historique B1) |
| `GSE85916` (Brussels Dataset, Puleo) | `118` | ❌ **Recouvre `E-MTAB-6134` (Bruxelles/Erasme)** | ❌ Non publiée en table ouverte | Partielles | Ouvert (GEO) | **Exclue** (recouvrement B1) |
| `GSE21501`, `GSE57495`, `GSE62452`, `GSE71729`, `GSE71989` | `353` survie + `71989` | ❌ **Déjà examinées (`audit_independent/`)** | ❌ Non | Incomplètes | Ouvert (GEO) | **Exclues** (historiques) |
| `GSE183795` (`139`) & `GSE28735` (`45`) | `139` | ❌ **Recouvre directement `GSE62452` (NCI Hussain)** | ❌ Non | Incomplètes | Ouvert (GEO) | **Exclues** (recouvrement `GSE62452`) |
| `paad_iatlas_prince_2022` (PRINCE *Nat Med* 2022) | `93` | ✅ Vierge | ❌ Non | ❌ **PDAC métastatique** (non réséqué) | Ouvert (cBioPortal) | **Exclue** (hors population cible) |
| `paad_qcmg_uq_2016` / `ICGC PACA-AU` (Bailey *Nature* 2016) | `96` RNA-seq (`~269` array) | ✅ Vierge | ❌ **Absente en table cBioPortal** + biais de sélection (`>40 %` cellularité) | Pas de marge `R0/R1` en cBioPortal | `dcc.icgc.org` retiré juin 2024 ; données contrôlées via DACO/EGA ; cBioPortal `n=96` | **Insuffisante en accès ouvert** (`n=96` $\ll 350$, pas de stroma histo, sélection cellularité) |
| `E-MTAB-6830` (Dijk *Sci Rep* 2020, AMC) | `90` RNA-seq | ✅ Vierge | Évaluation histopathologique dans l'article ; non standardisée en table ouverte BioStudies (`2` fichiers métadonnées) | Dans article / FASTQ bruts | Ouvert FASTQ (sans table stroma standardisée) | **Sous-dimensionnée isolément** (`n = 90` $\ll 350$) |
| `E-MTAB-1791` (Jandaghi *Gastroenterology* 2016, DKFZ) | `~195` array | ✅ Vierge | ❌ Non publiée en table ouverte | Métadonnées cliniques partielles dans ArrayExpress | Ouvert array | **Insuffisante** (microarray, pas de stroma histo ouvert, $n < 350$) |
| `GSE79668` (Kirby *Genome Med* 2016) | `51` RNA-seq | ✅ Vierge | ❌ Non | TNM + OS | Ouvert (GEO) | **Sous-dimensionnée** (`n = 51` $\ll 350$, pas de stroma histo) |
| `GSE102238` (Yang, PNI) | `50` paires array | ✅ Vierge | PNI uniquement (pas de fraction stromale) | Partielles | Ouvert (GEO) | **Sous-dimensionnée** (`n = 50`, microarray) |
| `GSE93326` (Maurer *Gut* 2019) | `60` paires LCM | ✅ Vierge | Microdissection laser (épithélium vs stroma pur) | Non conçue pour validation OS 12 m | Ouvert (GEO) | **Hors cible prédictive** (outil mécanistique compartimental uniquement, $n = 60$) |
| **`PACA-CA` / `PanCuRx` / `COMPASS` (`EGAS00001002543`), `ESPAC-4`, `APACT`, `PRODIGE-24`, DPCG** | **`>300–800`** | ✅ **Vierges** | **Pathologie / WSI H&E ou cellularité disponible sur protocole** | **Complètes + traitements documentés** | **Accès contrôlé (EGA DAC / DACO / consortium institutionnel)** | **Voie réaliste pour débloquer H1 (requiert demande d'accès DAA)** |

---

## 3. Conclusion opérationnelle & pistes concrètes pour débloquer H1

1. **Pourquoi ne PAS forcer une analyse sur `paad_qcmg_uq_2016` (`n = 96`) ou `E-MTAB-6830` (`n = 90`)** : lancer une « validation H1 » sans mesure histologique ouverte du stroma et sur `3×` à `8×` moins de patients que le minimum Riley (`N_val >= 350`) produirait un résultat ininterprétable (demi-largeur IC95 % $\Delta\text{Brier}_{12\text{m}} > 0.015$, pente de calibration $\pm 0.45$) et violerait l'exigence scientifique du protocole.
2. **Deux voies réalistes pour passer au statut `v2.24.0-protocol-locked`** :
   - **Voie A (Accès contrôlé institutionnel)** : soumettre une demande d'accès **EGA DAC / ICGC DACO** pour **`PanCuRx` / `PACA-CA` (`EGAS00001002543`)** et les dossiers cliniques/histopathologiques contrôlés de **`PACA-AU`**, ou nouer une collaboration avec un consortium d'essais randomisés/registres (**Dutch Pancreatic Cancer Group**, **ESPAC-4**, **PRODIGE-24**) combinant RNA-seq, histologie H&E et traitements documentés.
   - **Voie B (Pathologie numérique prospective sur consortium ouvert)** : constituer une cohorte multicentrique ouverte de lames H&E numérisées (WSI) couplées au RNA-seq (ex. extensions multicentriques sur le modèle de `E-MTAB-6830`) avec quantification stromale par algorithme WSI figé et validé en aveugle contre deux anatomopathologistes.
