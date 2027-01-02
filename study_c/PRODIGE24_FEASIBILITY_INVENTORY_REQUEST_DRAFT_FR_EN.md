# Brouillon de demande d'inventaire non individuel — PRODIGE-24 / CCTG PA6 (`v2.24.0`)

> **STATUT : BROUILLON NON ENVOYÉ / UNSENT DRAFT**  
> **Ne contacter aucun dépositaire avant approbation formelle du responsable scientifique, vérification des critères de recouvrement historique et validation du plan d'analyse statistique (SAP).**  
> **Aucune donnée individuelle de survie ni aucun échantillon patient n'est sollicité à cette étape.**  
> **Aucune affirmation causale ou thérapeutique** : cette demande vise uniquement à évaluer la faisabilité d'une **validation externe secondaire** d'un modèle pronostique `INHBA` figé (et non une preuve de causalité d'`INHBA`, d'efficacité clinique `TLog` ou de nouveau remède).

---

## Contexte scientifique vérifié (publications primaires uniquement)

- **Essai randomisé parent** : PRODIGE-24 / CCTG PA6 (`493` patients randomisés, adjuvant `gemcitabine` vs `mFOLFIRINOX`).
- **GemPred (`PMID 37963313`, *JCO* 2024)** : rapporte `350` spécimens FFPE analysés par RNA-seq (`167` gemcitabine, `183` mFOLFIRINOX).
- **PANCpAInt / PANCprAId (`PMID 42507965`, *JCO* 2026, DOI `10.1200/JCO-26-00327`)** : rapporte `366` spécimens chirurgicaux disponibles, `313` cas évaluables avec lames **HES** (hématoxyline, éosine, safran), et **`309` tumeurs avec RNA-seq et HES disponibles**.
- **Statut exact dans le programme H1** : **`CANDIDAT CONTRÔLÉ DÉJÀ PUBLIÉ — VALIDATION EXTERNE SECONDAIRE UNIQUEMENT`** (ne **jamais** qualifier cette cohorte de « vierge »). Les analyses publiées portent principalement sur la DFS et la survie spécifique au cancer ; l'effectif rapporté `n = 309` reste inférieur aux planchers exploratoires de précision (`350` / `750`) et, dans le scénario synthétique `r4` (`ΔBrier = −0,015`), la probabilité simulée de succès est de `11,8 %` pour le critère de Brier seul et de `9,8 %` pour la règle conjointe avec calibration (non confirmatoire).

---

## Liste de contrôle préalable (à valider en interne avant tout envoi)

- [ ] **Validation du responsable scientifique** (nom, affiliation, contact institutionnel renseignés).
- [ ] **Contrôle des recouvrements historiques** : confirmation qu'aucun identifiant patient ne recouvre les cohortes déjà examinées (`TCGA-PAAD`, `CPTAC-3`, `E-MTAB-6134`, `GSE85916`, `GSE21501`, `GSE57495`, `GSE62452`, `GSE71729`, `GSE71989`, `GSE183795`, `GSE28735`).
- [ ] **Estimand & temps zéro ($t_0$) arrêtés** : survie globale depuis la **randomisation** vs depuis la **chirurgie** (attention au temps immortel / sélection postopératoire entre chirurgie et randomisation) vs **landmark postopératoire fixe**, et rôle exact du **bras adjuvant** (`gemcitabine` vs `mFOLFIRINOX` — ajustement/stratification pronostique ≠ interaction biomarqueur × traitement).
- [ ] **Disponibilité de la survie globale à 12 mois** (distincte de DFS / CSS déjà publiées).
- [ ] **Protocole de lecture histologique en aveugle** de la fraction stromale ($S_{\text{hist}}$) indépendant de l'ARN et de la survie.
- [ ] **Règle d'assay `INHBA` figée** sur annotation moléculaire (`ENSG00000122641`, $\log_2(\text{TPM}+1)$), sans sélection guidée par les issues.

---

## Version française (brouillon non envoyé)

**Objet :** Demande d'information de faisabilité — validation externe pronostique secondaire PDAC sur PRODIGE-24/CCTG PA6

> Bonjour,
>
> Nous préparons une étude académique de validation externe secondaire d'un modèle pronostique postopératoire de l'adénocarcinome canalaire du pancréas (PDAC). Le modèle sera figé avant évaluation. Avant toute demande formelle d'accès à des données individuelles, pourriez-vous nous indiquer si votre équipe peut fournir un **inventaire strictement agrégé et non individuel** de la cohorte PRODIGE-24/CCTG PA6 et de ses matériels associés ?
>
> Merci de masquer les petits effectifs et les totaux permettant de les déduire. Si la ventilation est impossible, un total global suffit.
>
> Nous souhaiterions connaître, **par bras de traitement (`gemcitabine` / `mFOLFIRINOX`) et par centre** (sans aucune date individuelle ni identifiant), en séparant les deux populations ci-dessous afin d'éviter d'exclure inutilement des participants de l'analyse principale :
> 1. **Population principale H1 (`C` vs `B` principal, `C` vs `A` secondaire sur les mêmes personnes)** : le nombre de sujets uniques (PDAC canalaire réséqué d'emblée R0/R1 sans traitement néoadjuvant) disposant simultanément d'une expression quantifiable d'**`INHBA`** (`ENSG00000122641`, en distinguant **RNA-seq** et éventuelles **puces/microarrays** avec déduplication des personnes), de lames **HES** / images WSI exploitables pour une quantification stromale indépendante (et de la **compatibilité HES vs H&E**), et des variables cliniques complètes ;
> 2. **Sous-ensemble secondaire H1 (`D0` / `D+`)** : parmi la population principale ci-dessus, combien disposent également de mesures compatibles pour **`COL1A1`** et **`POSTN`** ;
> 3. la **définition exacte et la disponibilité des champs** (sans dates individuelles) pour la **survie globale (OS)**, les décès, les censures et le suivi depuis la **chirurgie** et depuis la **randomisation** (distinctes entre elles, ainsi que de la DFS et de la survie spécifique) ;
> 4. la disponibilité des variables de stade (`pT`, `pN` et édition TNM), grade, marge chirurgicale (`R0/R1`), sexe, âge, traitement néoadjuvant/adjuvant et randomisation ;
> 5. les exclusions, doublons, échantillons répétés et règles d'appariement patient–aliquote–lame ;
> 6. tout chevauchement potentiel avec les cohortes transcriptomiques ou histologiques déjà publiées (`TCGA-PAAD`, `CPTAC-3`, `E-MTAB-6134`, `GSE85916`, `GEO`), y compris après recodage des identifiants ;
> 7. les restrictions de consentement, d'éthique, de transfert et de publication ;
> 8. la procédure d'accès contrôlé, les délais, les frais éventuels et les exigences de collaboration.
>
> Le modèle pronostique sera **entièrement figé avant son évaluation**. À cette étape, nous ne sollicitons **aucun fichier individuel, aucune date individuelle ni aucune donnée de survie**. Nous cherchons uniquement à déterminer si une validation externe secondaire d'un modèle figé est faisable et conforme aux autorisations existantes. Nous tenons à votre disposition le synopsis de protocole et le plan d'analyse statistique pour examen.
>
> Cordialement,  
> [Nom, affiliation, responsable scientifique et coordonnées]

---

## English version (unsent draft)

**Subject:** Feasibility inventory request — secondary external prognostic validation in PRODIGE-24/CCTG PA6

> Dear Data Custodian,
>
> We are preparing an academic secondary external validation study of a postoperative prognostic model for pancreatic ductal adenocarcinoma (PDAC). We will freeze the model before evaluation. Before submitting any formal request for individual-level data, could you indicate whether your team can provide a **strictly aggregated, non-identifying feasibility inventory** of the PRODIGE-24/CCTG PA6 cohort and associated specimens?
>
> Please suppress small counts and any totals that would allow them to be inferred. An overall count is sufficient if a breakdown cannot be shared.
>
> **By treatment arm (`gemcitabine` / `mFOLFIRINOX`) and participating centre** (no individual dates or identifiers), separating the two populations below so participants are not unnecessarily excluded from the primary analysis, we would like to learn:
> 1. **Primary H1 population (`C` vs `B` primary, `C` vs `A` secondary in the same participants)**: the number of unique participants (upfront-resected R0/R1 ductal PDAC without neoadjuvant therapy) with simultaneously quantifiable **`INHBA`** expression (`ENSG00000122641`, distinguishing **RNA-seq** from any historical **microarrays** with deduplicated participant counts), usable **HES** slides/whole-slide images for independent stromal quantification (plus **HES vs H&E compatibility**), and complete clinical predictors;
> 2. **Secondary H1 subset (`D0` / `D+`)**: among the primary population above, how many also have compatible **`COL1A1`** and **`POSTN`** measurements;
> 3. exact **field definitions and availability** (no individual dates) for **overall survival (OS)**, death, censoring, and follow-up measured from **surgery** versus from **randomisation** (distinct from each other and from DFS and cancer-specific survival);
> 4. availability of stage (`pT`, `pN` and TNM edition), grade, resection margin (`R0/R1`), sex, age, neoadjuvant/adjuvant treatment, and randomisation variables;
> 5. exclusions, duplicate or repeated specimens, and patient–aliquot–slide linkage rules;
> 6. any potential overlap with previously published transcriptomic or histology cohorts (`TCGA-PAAD`, `CPTAC-3`, `E-MTAB-6134`, `GSE85916`, `GEO`), including under recoded identifiers;
> 7. consent, ethics, data-transfer, and publication restrictions;
> 8. the controlled-access process, timelines, fees (if any), and collaboration requirements.
>
> The prognostic model will be **fully frozen before evaluation**. We are **not requesting any individual-level files, individual dates, or survival data at this stage**. We seek only to determine whether secondary external validation of a fully frozen model is feasible and consistent with existing approvals. A protocol synopsis and statistical analysis plan are available for review.
>
> Sincerely,  
> [Name, affiliation, principal investigator, and contact details]
