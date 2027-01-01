# H1 · PRODIGE 24 / CCTG PA.6 · Faisabilité / Feasibility · r11

**01-01-2027 · Revue documentaire / Desk review.** Aucun contact, aucune demande envoyée, aucune donnée individuelle consultée. No contact, submission or individual data access.

## Français

**Décision proposée — poursuivre l’inventaire uniquement.** Cette cohorte déjà étudiée pourrait servir à une évaluation pronostique externe secondaire. L’accès, l’indépendance, la compatibilité des mesures et l’effectif utile restent à établir. Aucune validation confirmatoire de H1 ni conclusion thérapeutique.

### Ce qui est établi

- **Essai parent.** [UNICANCER, NCT01526135][trial] a randomisé 493 personnes dans 77 hôpitaux entre gemcitabine et mFOLFIRINOX. Les participants avaient 18 à 79 ans, un état général OMS 0–1 et une résection macroscopiquement complète R0/R1 d’un cancer pancréatique non métastatique 3 à 12 semaines avant randomisation. Le critère principal était la survie sans maladie. La survie globale (SG) était secondaire, depuis la randomisation jusqu’au décès toutes causes, avec censure au dernier suivi. [Conroy et al., 2018][nejm] et [2022][jama].
- **Sous-études qui se recoupent.** [GemPred][gem] rapporte 350 spécimens séquencés. Le texte intégral de [PANCprAId][panc] précise que 366 spécimens chirurgicaux étaient disponibles, puis exclut 11 sans cellules tumorales, 14 pour qualité de numérisation faible et 28 pour tissu non analysable, laissant 313 personnes évaluables pour l’étude histologique. Un sous-ensemble de **309 tumeurs avait RNA-seq et lames HES** (hématoxyline, éosine, safran). Ces nombres décrivent des sous-ensembles publiés distincts. Le nombre de personnes utilisables pour H1 reste inconnu.
- **Dimensionnement.** À N = 309, dans le [scénario synthétique r4][sim] à six centres équilibrés et ΔBrier réel simulé de −0,015, la règle combinant gain au-delà de la marge candidate de 0,010 et calibration réussit dans **9,8 %** des 1 000 simulations. Cette fréquence dépend des hypothèses simulées. La puissance réelle dans PA.6 demeure inconnue.

### Ce que le dépositaire devrait confirmer

Après approbation du responsable scientifique, revue interne des recouvrements et validation du plan statistique, préciser le [brouillon non envoyé][draft] comme suit.

1. **Demander un décompte cumulatif de personnes uniques**, global puis par bras assigné et par centre si la confidentialité le permet, avec suppression des petits effectifs. Partir des PDAC canalaires confirmés, réséqués d’emblée R0/R1, un seul épisode par personne. Ajouter successivement consentement à la réutilisation et à l’appariement, ARN exploitable, histologie exploitable, prédicteurs cliniques et disponibilité des champs de suivi. Documenter les exclusions, les données manquantes et le lien entre tumeur, aliquote et lame. Vérifier auprès du dépositaire les recouvrements avec le développement et les cohortes du [protocole §4][fr], y compris après recodage.
2. **Vérifier les mesures pour C contre B.** Demander l’annotation et les comptages disponibles pour INHBA (ENSG00000122641). GemPred utilise du RNA-seq 3′ et une normalisation au quartile supérieur suivie d’un logarithme [selon ses méthodes][gem]. L’équivalence avec log₂(TPM + 1) ou une transformation stabilisant la variance figée en développement reste à établir. COL1A1 et POSTN servent au modèle secondaire D. Vérifier la compatibilité HES avec le protocole H&E, la possibilité de mesurer la fraction d’aire stromale dans la région tumorale en aveugle de l’ARN et de la SG, et la concordance interlecteurs. Le score [PANCprAId][panc] ne fournit pas à lui seul cette mesure.
3. **Demander le dictionnaire des variables uniquement** pour sexe, âge, pT/pN et édition TNM, grade, marges, bras assigné, temps depuis la randomisation jusqu’au décès ou à la dernière nouvelle et censure à 12 mois. Aucune date individuelle, aucun identifiant ni résultat de survie demandé. Pour cette population sélectionnée après chirurgie, proposer la SG à 12 mois depuis la randomisation. Les décès antérieurs en sont exclus. Exiger le même temps zéro et le même traitement statistique du bras assigné dans les modèles B et C figés en développement. Si ceux-ci prédisent depuis la chirurgie, suspendre cette validation. Aucune interaction thérapeutique testée.

**Voie proposée.** Demander à [R&D Unicancer][uni] si le formulaire M1-FOR-576 s’applique à cet inventaire. Confirmer le dépositaire de PA.6, l’examen scientifique et éthique, les conventions, les coûts, les délais et la possibilité d’une analyse sur site. Si Unicancer renvoie vers le Canada, la [politique CCTG, §7][cctg] prévoit une discussion préalable possible avec le responsable de l’étude, puis une demande formelle. Vérifier son applicabilité à PA.6 et la procédure génomique spécifique. Les procédures générales ne garantissent aucun accès aux données appariées.

## English

**Proposed decision — inventory only.** This previously studied cohort could support a secondary external prognostic assessment. Access, independence, measurement compatibility and usable sample size remain unresolved. H1 cannot proceed to confirmatory validation. No treatment claim follows.

### What is established

- **Parent trial.** [UNICANCER, NCT01526135][trial] randomly assigned 493 participants across 77 hospitals to gemcitabine or modified FOLFIRINOX. Participants were 18–79 years old, had WHO performance status 0–1 and underwent macroscopically complete R0/R1 resection of nonmetastatic pancreatic cancer 3–12 weeks before randomisation. Disease-free survival was primary. Overall survival (OS) was secondary, measured from randomisation to death from any cause, with censoring at last follow-up. [Conroy et al., 2018][nejm] and [2022][jama].
- **Overlapping substudies.** [GemPred][gem] reports 350 sequenced specimens. The full text of [PANCprAId][panc] states that surgical specimens were available for 366 patients. It excludes 11 without tumour cells, 14 for low scan quality and 28 for nonanalysable tissue, leaving 313 patients assessable for the histology study. A subset of **309 tumours had RNA sequencing and HES slides** (haematoxylin, eosin and saffron). These are distinct published subsets. The number of H1-eligible individuals is unknown.
- **Sample size.** At N = 309, the [r4 synthetic scenario][sim] with six balanced centres and a true simulated ΔBrier of −0.015 met the joint rule for gain beyond the candidate margin of 0.010 and calibration in **9.8%** of 1,000 simulations. This frequency depends on the simulation assumptions. Actual power in PA.6 remains unknown.

### What the custodian should confirm

After principal investigator approval, internal overlap review and statistical analysis plan approval, refine the [unsent draft][draft] as follows.

1. **Request cumulative counts of unique participants**, overall, then by assigned arm and by centre where disclosure rules permit, suppressing small cells. Start with histologically confirmed ductal pancreatic adenocarcinoma after upfront R0/R1 resection, one index episode per person. Successively require consent for reuse and linkage, usable RNA, evaluable histology, clinical predictors and available follow-up fields. Document exclusions, missingness and tumour–aliquot–slide linkage. Ask the custodian to check overlap with development data and the cohorts in [protocol §4][en], including recoded identifiers.
2. **Verify measurements for C versus B.** Ask which annotation and counts exist for INHBA (ENSG00000122641). [GemPred methods][gem] describe 3′ RNA sequencing and upper-quartile normalisation followed by log transformation. Compatibility with log₂(TPM + 1) or a variance-stabilising transformation frozen in development remains unproven. COL1A1 and POSTN serve secondary model D. Check HES compatibility with the H&E protocol, feasibility of measuring stromal area as a fraction of the tumour region blinded to RNA and OS, and inter-reader agreement. The [PANCprAId][panc] score alone does not provide that measurement.
3. **Request a data dictionary only** for sex, age, pT/pN and TNM edition, grade, margins, assigned arm, time from randomisation to death or last follow-up and censoring at 12 months. No individual dates, identifiers or survival results requested. For this selected postoperative population, propose 12-month OS from randomisation. This excludes earlier deaths. Require the same time origin and treatment-arm handling in models B and C frozen in development. If they predict from surgery, suspend this validation. No treatment interaction tested.

**Proposed route.** Ask [Unicancer R&D][uni] whether form M1-FOR-576 applies to this inventory. Confirm the PA.6 custodian, scientific and ethics review, agreements, fees, timelines and scope for on-site analysis. If referred to Canada, [CCTG policy §7][cctg] allows discussion with the study senior investigator before a formal request. Check applicability to PA.6 and confirm the separate genomic procedure. General procedures do not guarantee access to linked data.

[trial]: https://clinicaltrials.gov/study/NCT01526135
[nejm]: https://www.nejm.org/doi/10.1056/NEJMoa1809775
[jama]: https://pmc.ncbi.nlm.nih.gov/articles/PMC9437831/
[gem]: https://ascopubs.org/doi/10.1200/JCO.22.02668
[panc]: https://ascopubs.org/doi/10.1200/JCO-26-00327
[uni]: https://www.unicancer.fr/fr/espace-recherche/la-recherche-translationnelle/biobanque/
[cctg]: https://www.ctg.queensu.ca/docs/public/policies/Data_Management_and_Sharing_Plan.pdf
[sim]: design_artifacts/h1_bootstrap_vs_wald_alignment_grid.csv
[fr]: H1_PROTOCOL_v2.24.0_FR.md
[en]: H1_PROTOCOL_v2.24.0_EN.md
[draft]: PRODIGE24_FEASIBILITY_INVENTORY_REQUEST_DRAFT_FR_EN.md
