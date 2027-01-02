# T_log Scientific Pipeline · Référence de recherche v2.24.0

> **Note de mise à jour `v2.24.1` (`2027-01-02`) / `v2.24.1` update note** : cette synthèse `v2.24.0` (`e8ff45d`, CI `53210668067` `6/6`, distincte de la CI `r12` `53207506950` `6/6`) est conservée intacte comme référence historique. La révision corrective `v2.24.1` (voir [`CHANGELOG.md`](CHANGELOG.md)) corrige la validation des identifiants **H4** (`h4_data_contract.py`), précise la formulation des enrichissements alternatifs **H3b**, sépare les populations principale (`C` vs `B`, `INHBA`) et secondaire (`D0`/`D+`, `COL1A1`/`POSTN`) de faisabilité **H1** (avec brouillon APGI Markdown non envoyé), ajoute la **Porte 0 H5** ([FR](study_c/H5_PORTE_0_FR.md) / [EN](study_c/H5_GATE_0_EN.md)) et harmonise les métadonnées de diffusion/citation en `2.24.1`.

**Synthèse bilingue / Bilingual research synthesis**

**État / Status:** release documentaire de recherche. Le protocole H1 reste en brouillon de faisabilité.

**Périmètre / Scope:** revue indépendante, études Stage B et C, audits H2, preuve et simulations H3/H3b, contrôles transversaux H4.

## Résumé exécutif

Cette version rassemble les résultats reproductibles et leurs limites. Elle ne modifie pas le Monolithe canonique 2.17.0 et ne verrouille pas le protocole clinique H1. Elle ne démontre aucun remède, aucune utilité diagnostique ni aucune supériorité prédictive générale de TLog.

Le signal pronostique exploratoire `INHBA` observé en PDAC ne montre pas de valeur ajoutée convaincante dans les comparaisons évaluées. Sur LTSTDB, l’analyse H2 reste négative et exploratoire. La preuve H3 établit que l’identification d’une loi d’échelle à un instant ne détermine pas, à elle seule, l’évolution temporelle. H3b montre que la plupart du petit gain d’une régression historique enrichie peut être reproduit par un comparateur polynomial générique, à budget égal. H4 fournit des gardes de données et de reproductibilité ; ce contrat ne constitue pas une validation clinique.

La prochaine porte utile est une vérification d’inventaire agrégé pour H1 auprès de dépositaires potentiels. L’accès aux données, leur appariement et leur indépendance n’ont pas été confirmés.

## Tableau des conclusions

| Volet | Données / méthode | Résultat établi | Limite de portée |
|---|---|---|---|
| H1 · PDAC | Cohortes publiques déjà étudiées et simulation de faisabilité | Dans E-MTAB-6134, l’association `INHBA`–proxy stromal est forte, mais la valeur pronostique additionnelle au-delà des covariables et du stroma n’est pas démontrée dans les conditions étudiées. | Aucun jeu externe H1 admissible n’est confirmé. PRODIGE-24/PA.6 est une cohorte publiée à accès contrôlé et ne peut servir qu’à une validation secondaire si l’accès, l’estimand et l’absence de recouvrement sont établis. |
| H2 · épisodes ST | Analyse rétrospective de 80 dossiers LTSTDB, 79 scorés | TLog détecte 3/665 épisodes évaluables avec 13 fausses alertes, contre 1/665 et 7 fausses alertes pour le comparateur linéaire. Différence de sensibilité +0,30 point, IC 95 % [0; +0,76]. | Résultat exploratoire négatif à faible rappel. Les labels sont des annotations ECG d’épisodes ST, pas des diagnostics d’infarctus. |
| H3 · échelle et temps | Preuve mathématique et simulations synthétiques r11 | Une loi d’échelle peut déterminer plusieurs sorties à un instant sans déterminer l’ancre future. Pour la paire de trajectoires de la preuve, l’erreur minimax absolue vaut 1/12. | La borne porte sur le contre-exemple construit. Elle n’est pas une borne de performance clinique ou de prévision générale. |
| H3b · comparateurs équitables | Neuf scénarios synthétiques, 4 096 chemins d’apprentissage et 4 096 de test par scénario | L’extrapolation d’ancre aide sous dérive linéaire. Le comparateur polynomial générique récupère presque tout le petit gain d’historique attribué aux sorties TLog sous bruit. | Résultat conditionnel aux générateurs, aux modèles fixés et aux intervalles descriptifs. Aucune donnée patient n’est utilisée. |
| H4 · contrat de données | Garde-fous de provenance, intégrité, structure, recouvrement et accord de deux implémentations | Les références r12 passent 386/386 empreintes amont, 3/3 sorties Stage C et la CI 6/6 sur Windows/Ubuntu. Le manifeste documentaire v2.24.0 vérifie 388/388 fichiers. | Une empreinte valide un fichier, pas sa représentativité, sa qualité clinique, son indépendance ou l’interprétation d’un modèle. |

## H1 · Décision de faisabilité externe

Le dossier de dimensionnement H1 couvre 15 cohortes dans une revue de catalogues et de littérature, sans ouvrir de nouvelles issues individuelles. Le verdict sur l’accès ouvert reste `NO_GO_OPEN_ACCESS_KEEP_VALIDATION_CLOSED`. Les planchers de précision ne garantissent pas la puissance de la règle principale. À N = 309, le scénario synthétique r4 cité dans la note PRODIGE-24 atteint 9,8 % de succès de la règle conjointe sous ses hypothèses ; ce n’est pas une estimation de puissance observée.

PRODIGE-24/PA.6 compte 493 participants dans l’essai parent, 366 avec spécimen chirurgical disponible, 313 cas histologiquement évaluables après exclusions et un sous-ensemble publié de 309 tumeurs avec RNA-seq et HES. Cette cohorte a déjà été publiée et utilisée dans une validation externe histologique. Un nouvel usage H1 exigerait un contrôle des recouvrements et du temps zéro, ainsi que la confirmation des champs individuels par le dépositaire.

L’APGI BioResource annonce plus de 4 000 personnes atteintes de cancers du pancréas, des tissus FFPE, des analytes ARN et des données cliniques. Sa page décrit des images H&E pour certains échantillons ICGC, mais ne donne pas l’effectif qui réunit tous les critères H1. L’accès passe par examen de demande et obligations institutionnelles. PanCuRx/PACA-CA a également des dépôts RNA-seq contrôlés, sans preuve publique que les fichiers disponibles forment à eux seuls un ensemble H1 avec histologie, suivi et effectif suffisant.

La [mise à jour documentaire des voies d’accès H1](study_c/H1_EXTERNAL_COHORT_UPDATE_2027_FR_EN.md) liste les sources officielles, les inconnues et un filtre commun d’inventaire. Aucun dépositaire n’a été contacté. La prochaine étape autorisée ici est de préparer une demande agrégée à faire examiner par un responsable scientifique ; toute demande formelle, tout accès individuel et toute validation confirmatoire exigent les autorisations prévues.

## Reproduction et provenance

Les plans H3 et H3b ont été publiés dans Git avant leurs calculs. Les sorties H3b se reproduisent hors ligne à partir du code, des dépendances documentées et de la graine fixée. La CI r12 a réussi ses six jobs, incluant les replays H2/H3/H3b et les contrôles Stage B/C sous Windows et Ubuntu.

Depuis la racine du dépôt, les contrôles hors ligne principaux sont :

```bash
sha256sum -c SHA256SUMS.txt
python -B study_c/audit_h2_ltstdb.py --check
python -B study_c/run_h3_synthetic.py --check
python -B study_c/run_h3b_matched_benchmark.py --check
python -B -m pytest -q
```

Les sources brutes sous accès public ou contrôlé ne sont pas copiées dans Git lorsqu’une licence ou la confidentialité l’interdit. Les scripts de récupération et les manifestes permettent de vérifier l’identité des fichiers obtenus. Les données individuelles et les prédictions patients restent exclues des sorties publiées.

### Historique de référence

- [H2 r10 — audit de clôture](study_c/H2_AUDIT_R10_FR_EN.md)
- [H3 r11 — plan, preuve, simulations et limites](study_c/H3_RESULTS_R11_FR_EN.md)
- [H3b r12 — plan préalable et benchmark à budget égal](study_c/H3B_RESULTS_R12_FR_EN.md)
- [H1 — protocole français](study_c/H1_PROTOCOL_v2.24.0_FR.md) · [protocole anglais](study_c/H1_PROTOCOL_v2.24.0_EN.md) · [faisabilité et dimensionnement](study_c/H1_FEASIBILITY_AND_SAMPLE_SIZE_v2.24.0.md)
- [Monolithe 2.17.0](monolithe/Monolithe_2_17_0_Theoreme_Tlog.py) et [table de correspondance théorie–code–tests](TABLE_CORRESPONDANCE_THEOREME_MONOLITHE.md)

## English

### Executive summary

This release gathers reproducible results and their limits. It does not modify the canonical Monolithe 2.17.0 and does not lock the clinical H1 protocol. It establishes no cure, diagnostic utility or general predictive superiority for TLog.

The exploratory `INHBA` signal in pancreatic ductal adenocarcinoma does not show convincing added prognostic value in the comparisons studied. H2 on LTSTDB remains negative and exploratory. The H3 proof shows that identifying a scale law at one time does not by itself identify temporal evolution. In H3b, a generic polynomial comparator recovers almost all of the small history-regression gain attributed to TLog outputs under matched budgets. H4 supplies data and reproducibility guards; that contract is not clinical validation.

The next useful gate is an aggregate feasibility inventory from potential H1 custodians. Data access, linkage and independence remain unconfirmed.

### Findings by study

| Study | Data / method | Established result | Scope limit |
|---|---|---|---|
| H1 · PDAC | Previously studied public cohorts and feasibility simulation | In E-MTAB-6134, `INHBA` is strongly associated with the stromal proxy, but added prognostic value beyond clinical covariates and stroma is not demonstrated under the tested conditions. | No eligible external H1 dataset is confirmed. PRODIGE-24/PA.6 is published and controlled-access; it could only serve as secondary external validation if access, estimand and no-overlap conditions are met. |
| H2 · ST episodes | Retrospective analysis of 80 LTSTDB records, 79 scored | TLog detects 3/665 evaluable episodes with 13 false alerts, versus 1/665 and 7 false alerts for the linear comparator. Sensitivity difference is +0.30 percentage points, 95% CI [0, +0.76]. | Exploratory negative result with low recall. Labels are ECG ST-episode annotations, not myocardial-infarction diagnoses. |
| H3 · scale and time | Mathematical proof and r11 synthetic simulations | A scale law can determine multiple outputs at one time without determining the future anchor. For the constructed trajectory pair, the absolute minimax error is 1/12. | This bound concerns the counterexample. It is not a bound on clinical or general forecasting performance. |
| H3b · matched comparators | Nine synthetic scenarios, 4,096 training and 4,096 test paths per scenario | Anchor extrapolation helps under linear drift. A generic polynomial comparator recovers nearly all the small history gain attributed to TLog outputs under output noise. | Conditional on the specified generators and fitted models, with descriptive intervals. No patient data are used. |
| H4 · data contract | Provenance, integrity, structure, overlap and dual-implementation checks | The r12 references pass 386/386 upstream hashes, 3/3 Stage C outputs and 6/6 CI jobs on Windows and Ubuntu. The v2.24.0 documentation manifest verifies 388/388 files. | A matching hash verifies a file, not its representativeness, clinical quality, independence or model interpretation. |

### H1 external feasibility decision

The H1 sizing report reviews 15 cohorts through catalogue and literature sources, without opening new individual outcomes. The open-access verdict remains `NO_GO_OPEN_ACCESS_KEEP_VALIDATION_CLOSED`. Precision floors do not guarantee power for the primary decision rule. At N = 309, the r4 project simulation cited in the PRODIGE-24 note achieves 9.8% joint-rule success under its assumptions; this is not observed power.

PRODIGE-24/PA.6 has 493 participants in the parent trial, surgical specimens available for 366, 313 assessable histology cases after exclusions and a published subset of 309 tumours with RNA sequencing and HES. This cohort has already been published and used in an external histology validation. Any new H1 use requires overlap and time-origin checks and confirmation of individual fields by the custodian.

The APGI BioResource reports more than 4,000 pancreatic-cancer patients, FFPE tissue, RNA analytes and clinical data. Its page describes H&E images for some ICGC samples but does not state the number meeting every H1 requirement. Access involves application review and institutional requirements. PanCuRx/PACA-CA also has controlled RNA-seq deposits, without public evidence that the accessible files alone form a sufficiently sized H1 set with matched histology and follow-up.

The [H1 access-route desk update](study_c/H1_EXTERNAL_COHORT_UPDATE_2027_FR_EN.md) lists official sources, unknowns and a common inventory gate. No custodian has been contacted. The next step prepared here is an aggregate request for review by a scientific lead; formal requests, individual-level access and confirmatory validation require the applicable approvals.

### Reproduction and provenance

The H3 and H3b plans were committed before their computations. H3b reference outputs replay offline from documented code, dependencies and a fixed seed. The r12 CI completed all six jobs, including H2/H3/H3b replays and Stage B/C checks on Windows and Ubuntu.

From the repository root, the main offline checks are:

```bash
sha256sum -c SHA256SUMS.txt
python -B study_c/audit_h2_ltstdb.py --check
python -B study_c/run_h3_synthetic.py --check
python -B study_c/run_h3b_matched_benchmark.py --check
python -B -m pytest -q
```

Raw sources under open or controlled access are not copied into Git when licensing or privacy prohibits redistribution. Fetch scripts and manifests support verification of obtained files. Individual data and patient-level predictions are excluded from published outputs.

### Reference documents

- [H2 r10 closeout audit](study_c/H2_AUDIT_R10_FR_EN.md)
- [H3 r11 plan, proof, simulations and limitations](study_c/H3_RESULTS_R11_FR_EN.md)
- [H3b r12 plan and matched-budget benchmark](study_c/H3B_RESULTS_R12_FR_EN.md)
- [H1 French protocol](study_c/H1_PROTOCOL_v2.24.0_FR.md) · [English protocol](study_c/H1_PROTOCOL_v2.24.0_EN.md) · [feasibility and sizing](study_c/H1_FEASIBILITY_AND_SAMPLE_SIZE_v2.24.0.md)
- [Canonical Monolithe 2.17.0](monolithe/Monolithe_2_17_0_Theoreme_Tlog.py) and [theory–code–tests mapping](TABLE_CORRESPONDANCE_THEOREME_MONOLITHE.md)
