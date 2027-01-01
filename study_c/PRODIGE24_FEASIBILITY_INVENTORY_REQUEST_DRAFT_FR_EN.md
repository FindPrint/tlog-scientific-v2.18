# Brouillon de demande d'inventaire non individuel — PRODIGE-24 / CCTG PA6 (`v2.24.0`)

> **STATUT : BROUILLON NON ENVOYÉ / UNSENT DRAFT**  
> **Ne contacter aucun dépositaire avant approbation formelle du responsable scientifique, vérification des critères de recouvrement historique et validation du plan d'analyse statistique (SAP).**  
> **Aucune donnée individuelle de survie ni aucun échantillon patient n'est sollicité à cette étape.**  
> **Aucune affirmation causale ou thérapeutique** : cette demande vise uniquement à évaluer la faisabilité d'une **validation externe secondaire** d'un modèle pronostique `INHBA` figé (et non une preuve de causalité d'`INHBA`, d'efficacité clinique `TLog` ou de nouveau remède).

---

## Contexte scientifique vérifié (publications primaires uniquement)

- **Essai randomisé parent** : PRODIGE-24 / CCTG PA6 (`493` patients randomisés, adjuvant `gemcitabine` vs `mFOLFIRINOX`).
- **GemPred (`PMID 37963313`, *JCO* 2024)** : rapporte `350` spécimens FFPE analysés par RNA-seq (`167` gemcitabine, `183` mFOLFIRINOX).
- **PANCpAInt / PANCprAId (`PMID 42507965`, *JCO* 2026, DOI `10.1200/JCO-26-00327`)** : rapporte `366` spécimens chirurgicaux disponibles, `313` cas évaluables avec lames H&E, et **`309` tumeurs avec RNA-seq et H&E disponibles**.
- **Statut exact dans le programme H1** : **`CANDIDAT CONTRÔLÉ DÉJÀ PUBLIÉ — VALIDATION EXTERNE SECONDAIRE UNIQUEMENT`** (ne **jamais** qualifier cette cohorte de « vierge »). Les analyses publiées portent principalement sur la DFS et la survie spécifique au cancer ; l'effectif rapporté `n = 309` reste inférieur aux planchers exploratoires de précision (`350` / `750`) et très inférieur au seuil de puissance de `80 %` pour `δ = 0.010`.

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
> Nous préparons une étude académique de validation externe secondaire d'un modèle pronostique postopératoire de l'adénocarcinome canalaire du pancréas (PDAC), entièrement figé avant application. Avant toute demande formelle d'accès à des données individuelles, pourriez-vous nous indiquer si votre équipe peut fournir un **inventaire strictement agrégé et non individuel** de la cohorte PRODIGE-24/CCTG PA6 et de ses matériels associés ?
>
> Nous souhaiterions connaître, **par bras de traitement (`gemcitabine` / `mFOLFIRINOX`) et par centre** :
> 1. le nombre de sujets disposant simultanément d'un RNA-seq quantifiable (`INHBA` / `COL1A1` / `POSTN`), de lames H&E / images WSI exploitables pour une quantification stromale indépendante, et des variables cliniques complètes ;
> 2. la définition exacte et les dates disponibles pour la **survie globale (OS)**, les décès, les censures et le suivi (ainsi que la distinction avec la DFS et la survie spécifique) ;
> 3. la disponibilité des variables de stade (`pT`, `pN`), grade, marge chirurgicale (`R0/R1`), sexe, âge, traitement néoadjuvant/adjuvant et randomisation ;
> 4. les exclusions, doublons, échantillons répétés et règles d'appariement patient–aliquote ;
> 5. tout chevauchement potentiel avec les cohortes transcriptomiques ou histologiques déjà publiées (`TCGA-PAAD`, `CPTAC-3`, `E-MTAB-6134`, `GSE85916`, `GEO`) ;
> 6. les restrictions de consentement, d'éthique, de transfert et de publication ;
> 7. la procédure d'accès contrôlé, les délais, les frais éventuels et les exigences de collaboration.
>
> À cette étape, nous ne sollicitons **aucun fichier individuel ni aucune donnée de survie**. Nous cherchons uniquement à déterminer si une validation externe secondaire d'un modèle figé est faisable et conforme aux autorisations existantes. Nous tenons à votre disposition le synopsis de protocole et le plan d'analyse statistique pour examen.
>
> Cordialement,  
> [Nom, affiliation, responsable scientifique et coordonnées]

---

## English version (unsent draft)

**Subject:** Feasibility inventory request — secondary external prognostic validation in PRODIGE-24/CCTG PA6

> Dear Data Custodian,
>
> We are preparing an academic secondary external validation study of a fully frozen postoperative prognostic model for pancreatic ductal adenocarcinoma (PDAC). Before submitting any formal request for individual-level data, could you indicate whether your team can provide a **strictly aggregated, non-identifying feasibility inventory** of the PRODIGE-24/CCTG PA6 cohort and associated specimens?
>
> **By treatment arm (`gemcitabine` / `mFOLFIRINOX`) and participating centre**, we would like to learn:
> 1. the number of participants with simultaneously quantifiable RNA sequencing (`INHBA` / `COL1A1` / `POSTN`), usable H&E slides/whole-slide images for independent stromal quantification, and complete clinical predictors;
> 2. exact definitions and available dates for **overall survival (OS)**, death, censoring, and follow-up (distinct from DFS and cancer-specific survival);
> 3. availability of stage (`pT`, `pN`), grade, resection margin (`R0/R1`), sex, age, neoadjuvant/adjuvant treatment, and randomisation variables;
> 4. exclusions, duplicate or repeated specimens, and patient–aliquot linkage rules;
> 5. any potential overlap with previously published transcriptomic or histology cohorts (`TCGA-PAAD`, `CPTAC-3`, `E-MTAB-6134`, `GSE85916`, `GEO`);
> 6. consent, ethics, data-transfer, and publication restrictions;
> 7. the controlled-access process, timelines, fees (if any), and collaboration requirements.
>
> We are **not requesting any individual-level files or survival data at this stage**. We seek only to determine whether secondary external validation of a fully frozen model is feasible and consistent with existing approvals. A protocol synopsis and statistical analysis plan are available for review.
>
> Sincerely,  
> [Name, affiliation, principal investigator, and contact details]
