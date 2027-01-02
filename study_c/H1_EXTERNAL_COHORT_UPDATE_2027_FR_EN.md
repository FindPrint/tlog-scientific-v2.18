# H1 · Voies d’accès à une validation externe / External validation access routes

**Mise à jour documentaire / Desk update: 2027-01-01.** Recherche sur catalogues, pages de dépositaire et publications seulement. Aucun contact, aucune demande d’accès, aucun dossier individuel et aucune issue de survie nouvelle n’ont été consultés.

**Statut.** La porte de faisabilité H1 reste ouverte, mais l’évaluation reste fermée. Aucun ensemble ouvert n’est établi comme simultanément indépendant des cohortes déjà étudiées, suffisamment dimensionné et lié au niveau individuel entre RNA, histologie exploitable et survie définie. Les sources ci-dessous identifient des voies à vérifier, pas des validations disponibles.

## Français

### PRODIGE-24 / CCTG PA.6

La cohorte publiée demeure la piste ciblée la plus directe. L’article PANCprAId décrit 493 participants inclus, 366 avec spécimen chirurgical disponible, puis 11 exclusions sans cellules tumorales, 14 pour qualité de scan insuffisante et 28 pour tissu non analysable, soit 313 cas évaluables. Le dossier H1 distingue le sous-ensemble publié de 309 tumeurs RNA-seq + **HES** (hématoxyline, éosine, safran — compatibilité avec le protocole **H&E** à vérifier) du nombre réellement admissible pour une nouvelle analyse. Aucun de ces effectifs ne prouve l’accès futur, l’absence de recouvrement avec le développement TLog, la disponibilité des champs exacts de survie globale à 12 mois, ni la compatibilité de l’estimand.

La cohorte a déjà servi à une validation externe d’un biomarqueur histologique de réponse aux chimiothérapies adjuvantes. Toute nouvelle analyse serait une validation externe secondaire d’un modèle différent, pas une réplication vierge. Il faut confirmer le recouvrement, le temps zéro, le traitement assigné, les variables cliniques, le lien RNA-lame et les autorisations du dépositaire.

### APGI BioResource / PACA-AU

La page officielle de l’[APGI BioResource](https://www.pancreaticcancer.net.au/bioresource-intro/) décrit une ressource de plus de 4 000 personnes atteintes de cancers du pancréas, des tissus FFPE, des analytes ADN/ARN et des données clinico-pathologiques avec résultats cliniques. Elle indique aussi que des images H&E numérisées existent pour certains biospécimens frais séquencés ICGC, sous forme d’aperçus TIFF d’environ 1024 × 768, avec fichiers SVS pleine résolution éventuellement disponibles sur demande. Ces informations rendent l’APGI prioritaire pour un inventaire agrégé, mais ne donnent pas l’effectif apparié requis pour H1. La population agrégée n’est pas synonyme de PDAC réséqué admissible.

L’[accès APGI](https://www.pancreaticcancer.net.au/bioresource-access/) passe par une discussion préliminaire, une demande évaluée, une justification scientifique, les formalités éthiques et, hors Garvan, un accord de transfert de matériel. Coûts, délais, disponibilité des images, mesures RNA compatibles, événements et recouvrement restent inconnus. Le dépôt public [ICGC ARGO](https://docs.icgc-argo.org/docs/release-notes/data-releases) publie certains fichiers omiques et des mises à jour cliniques pour APGI-AU/PACA-CA, mais les nombres de donneurs d’une release ne démontrent pas l’existence d’un ensemble patient par patient avec lames, expression, variables H1 et survie complète.

### PanCuRx / PACA-CA

L’[EGA](https://ega-archive.org/datasets/EGAD00001004548) répertorie un dépôt PanCuRx de RNA-seq pour 75 échantillons, avec accès contrôlé par l’OICR Data Access Agreement. Le titre officiel de ce dépôt EGA porte sur la progression du cycle cellulaire dans les **métastases**, ce qui renforce la réserve sur l’admissibilité pour une cohorte H1 de PDAC réséqué d’emblée R0/R1. Ce dépôt documente une voie d’accès à des données moléculaires, pas à lui seul une cohorte de validation H1 : statut de résection/adjuvant, fichiers histologiques appariés, covariables, temps zéro de survie et recouvrement avec les données antérieures doivent être vérifiés. Il est trop petit comme analyse externe autonome au regard du dimensionnement conditionnel documenté dans [H1 r4](H1_FEASIBILITY_AND_SAMPLE_SIZE_v2.24.0.md).

### Filtre commun à tout dépositaire (populations principale et secondaire séparées)

Avant toute ouverture d’issues individuelles, demander uniquement des décomptes cumulés non identifiants et un dictionnaire de variables (sans dates individuelles ni identifiants), en précisant que le modèle pronostique sera **figé avant évaluation**. Afin d’éviter d’exclure inutilement des personnes de l’analyse principale, distinguer deux décomptes :

- **Population principale H1 (`C` contre `B` principal, `C` contre `A` secondaire sur les mêmes personnes)** :
  1. personnes uniques ayant un PDAC canalaire réséqué d’emblée R0/R1 sans traitement néoadjuvant, satisfaisant les critères H1 ;
  2. expression quantifiable d’**`INHBA`** (`ENSG00000122641`), en rapportant **séparément RNA-seq et puces (microarrays) historiques** (personnes uniques dédupliquées), histologie **H&E / HES** exploitable (compatibilité **HES vs H&E** vérifiée pour PRODIGE-24) et appariement exact tumeur–aliquote–lame permettant une lecture stromale en aveugle ;
  3. covariables cliniques (`sexe`, `pT`, `pN` + édition TNM, grade, marges, âge et traitement adjuvant), **définition et disponibilité des champs** de suivi, décès, censure et critère OS à 12 mois depuis le temps zéro retenu (**chirurgie vs randomisation** distinguées ; aucune date individuelle demandée).
- **Sous-ensemble secondaire H1 (`D0` / `D+`)** :
  4. parmi la population principale ci-dessus, combien disposent **en plus** de mesures compatibles de **`COL1A1`** et **`POSTN`** ;
- **Indépendance et faisabilité opérationnelle** :
  5. recouvrement avec chaque cohorte de développement ou déjà examinée (y compris `ICGC PACA-AU` / `ARGO APGI-AU` et identifiants recodés), selon une procédure de rapprochement approuvée ;
  6. autorisations, éthique, coût, délai, format, calcul sur site éventuel et possibilité d’une publication reproductible.

À défaut d’un ensemble apparié indépendant et suffisant, la décision reste `NO_GO_OPEN_ACCESS_KEEP_VALIDATION_CLOSED`. Pour PRODIGE-24 et toute cohorte d’effectif proche de 309, la simulation synthétique H1 r4 (`ΔBrier` = −0,015) rapporte **11,8 %** de succès sur le seul critère de Brier et **9,8 %** pour la règle conjointe incluant la calibration — ce ne sont pas des estimations de puissance réelle observée. La précision et la puissance doivent rester distinctes.

### Sources primaires consultées

- [PANCprAId, Journal of Clinical Oncology, DOI 10.1200/JCO-26-00327](https://ascopubs.org/doi/full/10.1200/JCO-26-00327)
- [APGI BioResource](https://www.pancreaticcancer.net.au/bioresource-intro/) · [procédure d’accès](https://www.pancreaticcancer.net.au/bioresource-access/)
- [ICGC ARGO, notes des releases](https://docs.icgc-argo.org/docs/release-notes/data-releases)
- [EGA, PanCuRx RNA-Seq EGAD00001004548](https://ega-archive.org/datasets/EGAD00001004548)

## English

### PRODIGE-24 / CCTG PA.6

The published cohort remains the most direct disease-specific candidate. The PANCprAId paper reports 493 included participants, 366 with surgical specimens available, then exclusions of 11 without tumour cells, 14 for low scan quality and 28 for non-analysable tissue, leaving 313 assessable cases. The H1 feasibility note distinguishes the published subset of 309 tumours with RNA sequencing and **HES** slides (haematoxylin, eosin and saffron — compatibility with the **H&E** protocol to be verified) from the number eligible for another analysis. None of these counts establishes future access, zero overlap with TLog development cohorts, availability of the required 12-month overall-survival fields or estimand compatibility.

This cohort has already been used for external validation of a histology biomarker for adjuvant chemotherapy benefit. Any new analysis would be secondary external validation of a different model, not a pristine replication. Overlap, time zero, assigned treatment, clinical predictors, RNA-slide linkage and custodian approvals must be confirmed.

### APGI BioResource / PACA-AU

The official [APGI BioResource page](https://www.pancreaticcancer.net.au/bioresource-intro/) describes a resource with more than 4,000 pancreatic-cancer patients, FFPE tissue, DNA/RNA analytes and clinicopathological data including clinical outcomes. It also states that scanned H&E images are available for some ICGC-sequenced fresh-tissue biospecimens as TIFF previews of about 1024 × 768, with full-resolution SVS files potentially available on request. This makes APGI a priority for an aggregate inventory, but the page does not establish the matched H1-eligible sample size. The overall repository count is not the count of resected PDAC patients meeting H1 criteria.

The [APGI access process](https://www.pancreaticcancer.net.au/bioresource-access/) involves preliminary discussion, application review, scientific justification, ethics requirements and a material-transfer agreement for applicants outside Garvan. Costs, timelines, image availability, compatible RNA measurements, events and overlap remain unknown. The public [ICGC ARGO releases](https://docs.icgc-argo.org/docs/release-notes/data-releases) include some omics files and clinical updates for APGI-AU/PACA-CA, but release-level donor counts do not establish a patient-linked set with slides, expression, H1 covariates and complete survival.

### PanCuRx / PACA-CA

The [EGA](https://ega-archive.org/datasets/EGAD00001004548) lists a PanCuRx RNA-seq deposit for 75 samples, controlled by an OICR Data Access Agreement. The official EGA dataset title focuses on cell-cycle progression in **metastases**, reinforcing the caveat regarding eligibility for an upfront-resected R0/R1 H1 cohort. It documents a possible molecular-data access route, not an H1 validation cohort by itself. Resection/adjuvant status, linked histology files, covariates, survival time origin and overlap with earlier datasets need confirmation. It is too small as a stand-alone external analysis against the conditional sizing assumptions in [H1 r4](H1_FEASIBILITY_AND_SAMPLE_SIZE_v2.24.0.md).

### Common custodian gate (separate primary and secondary populations)

Before access to individual outcomes, request only non-identifying aggregate counts and a data dictionary (no individual dates or identifiers), stating that the prognostic model will be **frozen before evaluation**. To avoid unnecessarily excluding participants from the primary analysis, report two distinct counts:

- **Primary H1 population (`C` vs `B` primary, `C` vs `A` secondary in the same participants)**:
  1. unique patients with upfront-resected R0/R1 ductal PDAC without neoadjuvant therapy meeting H1 eligibility;
  2. quantifiable **`INHBA`** expression (`ENSG00000122641`), reporting **RNA-seq and historical microarrays separately** (deduplicated unique patients), usable **H&E / HES** material (**HES vs H&E** compatibility verified for PRODIGE-24) and exact tumour–aliquot–slide linkage supporting blinded stromal scoring;
  3. clinical predictors (`sex`, `pT`, `pN` + TNM edition, grade, margins, age and adjuvant treatment), **field definitions and availability** for follow-up, death, censoring and 12-month OS from the selected time origin (**surgery vs randomisation** distinguished; no individual dates requested).
- **Secondary H1 subset (`D0` / `D+`)**:
  4. among the primary population above, how many also have compatible **`COL1A1`** and **`POSTN`** measurements;
- **Independence and operational feasibility**:
  5. overlap with every development or previously examined cohort (including `ICGC PACA-AU` / `ARGO APGI-AU` and recoded identifiers) through an approved matching procedure;
  6. approvals, ethics, cost, timelines, format, any on-site analysis requirements and scope for reproducible publication.

Without a sufficiently sized, independent, linked cohort, the decision remains `NO_GO_OPEN_ACCESS_KEEP_VALIDATION_CLOSED`. For PRODIGE-24 and a cohort near 309, the r4 synthetic H1 simulation (`ΔBrier = −0.015`) reports **11.8%** success for the Brier-only rule and **9.8%** for the joint Brier-plus-calibration rule — not observed or real-world power. Precision and power remain distinct.

### Primary sources reviewed

- [PANCprAId, Journal of Clinical Oncology, DOI 10.1200/JCO-26-00327](https://ascopubs.org/doi/full/10.1200/JCO-26-00327)
- [APGI BioResource](https://www.pancreaticcancer.net.au/bioresource-intro/) · [access process](https://www.pancreaticcancer.net.au/bioresource-access/)
- [ICGC ARGO data-release notes](https://docs.icgc-argo.org/docs/release-notes/data-releases)
- [EGA, PanCuRx RNA-Seq EGAD00001004548](https://ega-archive.org/datasets/EGAD00001004548)
