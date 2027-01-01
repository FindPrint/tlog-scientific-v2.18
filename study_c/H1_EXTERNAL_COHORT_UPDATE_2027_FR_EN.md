# H1 · Voies d’accès à une validation externe / External validation access routes

**Mise à jour documentaire / Desk update: 2027-01-01.** Recherche sur catalogues, pages de dépositaire et publications seulement. Aucun contact, aucune demande d’accès, aucun dossier individuel et aucune issue de survie nouvelle n’ont été consultés.

**Statut.** La porte de faisabilité H1 reste ouverte, mais l’évaluation reste fermée. Aucun ensemble ouvert n’est établi comme simultanément indépendant des cohortes déjà étudiées, suffisamment dimensionné et lié au niveau individuel entre RNA, histologie exploitable et survie définie. Les sources ci-dessous identifient des voies à vérifier, pas des validations disponibles.

## Français

### PRODIGE-24 / CCTG PA.6

La cohorte publiée demeure la piste ciblée la plus directe. L’article PANCprAId décrit 493 participants inclus, 366 avec spécimen chirurgical disponible, puis 11 exclusions sans cellules tumorales, 14 pour qualité de scan insuffisante et 28 pour tissu non analysable, soit 313 cas évaluables. Le dossier H1 distingue le sous-ensemble publié de 309 tumeurs RNA-seq + HES du nombre réellement admissible pour une nouvelle analyse. Aucun de ces effectifs ne prouve l’accès futur, l’absence de recouvrement avec le développement TLog, la disponibilité des champs exacts de survie globale à 12 mois, ni la compatibilité de l’estimand.

La cohorte a déjà servi à une validation externe d’un biomarqueur histologique de réponse aux chimiothérapies adjuvantes. Toute nouvelle analyse serait une validation externe secondaire d’un modèle différent, pas une réplication vierge. Il faut confirmer le recouvrement, le temps zéro, le traitement assigné, les variables cliniques, le lien RNA-lame et les autorisations du dépositaire.

### APGI BioResource / PACA-AU

La page officielle de l’[APGI BioResource](https://www.pancreaticcancer.net.au/bioresource-intro/) décrit une ressource de plus de 4 000 personnes atteintes de cancers du pancréas, des tissus FFPE, des analytes ADN/ARN et des données clinico-pathologiques avec résultats cliniques. Elle indique aussi que des images H&E numérisées existent pour certains biospécimens frais séquencés ICGC, sous forme d’aperçus TIFF d’environ 1024 × 768, avec fichiers SVS pleine résolution éventuellement disponibles sur demande. Ces informations rendent l’APGI prioritaire pour un inventaire agrégé, mais ne donnent pas l’effectif apparié requis pour H1. La population agrégée n’est pas synonyme de PDAC réséqué admissible.

L’[accès APGI](https://www.pancreaticcancer.net.au/bioresource-access/) passe par une discussion préliminaire, une demande évaluée, une justification scientifique, les formalités éthiques et, hors Garvan, un accord de transfert de matériel. Coûts, délais, disponibilité des images, mesures RNA compatibles, événements et recouvrement restent inconnus. Le dépôt public [ICGC ARGO](https://docs.icgc-argo.org/docs/release-notes/data-releases) publie certains fichiers omiques et des mises à jour cliniques pour APGI-AU/PACA-CA, mais les nombres de donneurs d’une release ne démontrent pas l’existence d’un ensemble patient par patient avec lames, expression, variables H1 et survie complète.

### PanCuRx / PACA-CA

L’[EGA](https://ega-archive.org/datasets/EGAD00001004548) répertorie un dépôt PanCuRx de RNA-seq pour 75 échantillons, avec accès contrôlé par l’OICR Data Access Agreement. Ce dépôt documente une voie d’accès à des données moléculaires, pas à lui seul une cohorte de validation H1 : statut de résection/adjuvant, fichiers histologiques appariés, covariables, temps zéro de survie et recouvrement avec les données antérieures doivent être vérifiés. Il est trop petit comme analyse externe autonome au regard du dimensionnement conditionnel documenté dans [H1 r4](H1_FEASIBILITY_AND_SAMPLE_SIZE_v2.24.0.md).

### Filtre commun à tout dépositaire

Avant toute ouverture d’issues individuelles, demander uniquement des décomptes cumulés non identifiants et un dictionnaire de variables. Le dépositaire devrait confirmer, dans l’ordre :

1. personnes uniques ayant un PDAC canalaire réséqué d’emblée R0/R1 et satisfaisant les critères H1 ;
2. mesures RNA compatibles pour INHBA, COL1A1 et POSTN, histologie H&E/HES exploitable et appariement exact tumeur–aliquote–lame ;
3. covariables cliniques, traitement, dates ou durées de suivi, décès, censure et disponibilité du critère OS à 12 mois depuis le temps zéro retenu ;
4. recouvrement avec chaque cohorte de développement ou déjà examinée, selon une procédure de rapprochement approuvée ;
5. autorisations, éthique, coût, délai, format, calcul sur site éventuel et possibilité d’une publication reproductible.

À défaut d’un ensemble apparié indépendant et suffisant, la décision reste `NO_GO_OPEN_ACCESS_KEEP_VALIDATION_CLOSED`. Pour PRODIGE-24 et toute cohorte d’effectif proche de 309, la simulation H1 de projet rapporte seulement **9,8 %** de succès de la règle conjointe dans un scénario précis (`ΔBrier` synthétique = −0,015), pas une puissance réelle observée. La précision et la puissance doivent rester distinctes.

### Sources primaires consultées

- [PANCprAId, Journal of Clinical Oncology, DOI 10.1200/JCO-26-00327](https://ascopubs.org/doi/full/10.1200/JCO-26-00327)
- [APGI BioResource](https://www.pancreaticcancer.net.au/bioresource-intro/) · [procédure d’accès](https://www.pancreaticcancer.net.au/bioresource-access/)
- [ICGC ARGO, notes des releases](https://docs.icgc-argo.org/docs/release-notes/data-releases)
- [EGA, PanCuRx RNA-Seq EGAD00001004548](https://ega-archive.org/datasets/EGAD00001004548)

## English

### PRODIGE-24 / CCTG PA.6

The published cohort remains the most direct disease-specific candidate. The PANCprAId paper reports 493 included participants, 366 with surgical specimens available, then exclusions of 11 without tumour cells, 14 for low scan quality and 28 for non-analysable tissue, leaving 313 assessable cases. The H1 feasibility note distinguishes the published subset of 309 tumours with RNA sequencing and HES slides from the number eligible for another analysis. None of these counts establishes future access, zero overlap with TLog development cohorts, availability of the required 12-month overall-survival fields or estimand compatibility.

This cohort has already been used for external validation of a histology biomarker for adjuvant chemotherapy benefit. Any new analysis would be secondary external validation of a different model, not a pristine replication. Overlap, time zero, assigned treatment, clinical predictors, RNA-slide linkage and custodian approvals must be confirmed.

### APGI BioResource / PACA-AU

The official [APGI BioResource page](https://www.pancreaticcancer.net.au/bioresource-intro/) describes a resource with more than 4,000 pancreatic-cancer patients, FFPE tissue, DNA/RNA analytes and clinicopathological data including clinical outcomes. It also states that scanned H&E images are available for some ICGC-sequenced fresh-tissue biospecimens as TIFF previews of about 1024 × 768, with full-resolution SVS files potentially available on request. This makes APGI a priority for an aggregate inventory, but the page does not establish the matched H1-eligible sample size. The overall repository count is not the count of resected PDAC patients meeting H1 criteria.

The [APGI access process](https://www.pancreaticcancer.net.au/bioresource-access/) involves preliminary discussion, application review, scientific justification, ethics requirements and a material-transfer agreement for applicants outside Garvan. Costs, timelines, image availability, compatible RNA measurements, events and overlap remain unknown. The public [ICGC ARGO releases](https://docs.icgc-argo.org/docs/release-notes/data-releases) include some omics files and clinical updates for APGI-AU/PACA-CA, but release-level donor counts do not establish a patient-linked set with slides, expression, H1 covariates and complete survival.

### PanCuRx / PACA-CA

The [EGA](https://ega-archive.org/datasets/EGAD00001004548) lists a PanCuRx RNA-seq deposit for 75 samples, controlled by an OICR Data Access Agreement. It documents a possible molecular-data access route, not an H1 validation cohort by itself. Resection/adjuvant status, linked histology files, covariates, survival time origin and overlap with earlier datasets need confirmation. It is too small as a stand-alone external analysis against the conditional sizing assumptions in [H1 r4](H1_FEASIBILITY_AND_SAMPLE_SIZE_v2.24.0.md).

### Common custodian gate

Before access to individual outcomes, request only non-identifying aggregate counts and a data dictionary. The custodian should confirm, in order:

1. unique patients with upfront-resected R0/R1 ductal PDAC meeting H1 eligibility;
2. compatible RNA measurements for INHBA, COL1A1 and POSTN, usable H&E/HES material and exact tumour–aliquot–slide linkage;
3. clinical predictors, treatment, follow-up times, death, censoring and 12-month OS availability from the selected time origin;
4. overlap with every development or previously examined cohort through an approved matching procedure;
5. approvals, ethics, cost, timelines, format, any on-site analysis requirements and scope for reproducible publication.

Without a sufficiently sized, independent, linked cohort, the decision remains `NO_GO_OPEN_ACCESS_KEEP_VALIDATION_CLOSED`. For PRODIGE-24 and a cohort near 309, the project H1 simulation reports only **9.8%** success for the joint rule under one specific scenario (`synthetic ΔBrier = −0.015`), not observed or real-world power. Precision and power remain distinct.

### Primary sources reviewed

- [PANCprAId, Journal of Clinical Oncology, DOI 10.1200/JCO-26-00327](https://ascopubs.org/doi/full/10.1200/JCO-26-00327)
- [APGI BioResource](https://www.pancreaticcancer.net.au/bioresource-intro/) · [access process](https://www.pancreaticcancer.net.au/bioresource-access/)
- [ICGC ARGO data-release notes](https://docs.icgc-argo.org/docs/release-notes/data-releases)
- [EGA, PanCuRx RNA-Seq EGAD00001004548](https://ega-archive.org/datasets/EGAD00001004548)
