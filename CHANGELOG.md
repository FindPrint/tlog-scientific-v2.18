# Changelog — T_log Scientific Pipeline

## [2.24.1] — 2027-01-02 (correctif logiciel H4, harmonisation documentaire & Porte 0 H5)

- **Préservation historique** : `v2.24.0` (`e8ff45d`, CI `53210668067` `6/6` jobs — distincte de la CI `r12` `53207506950` `6/6` jobs), `v2.23.1`, `v2.23.0`, `v2.22.0`, le Monolithe `2.17.0` et tous les artefacts/manifestes de résultats (`MainResults`, `Stage B`, `Stage C`, `H3`, `H3b`) demeurent inchangés.
- **Correctif logiciel H4** (`study_c/h4_data_contract.py`, `tests/test_h4_identifiers.py`, commit dédié) : vérification des valeurs manquantes/non scalaires **avant** conversion texte, rejet des identifiants vides ou avec espaces périphériques, rejet des ensembles vides dans les splits et le contrat clinique, préservation de la casse/zéros initiaux et suppression des exemples d'identifiants dans les messages d'erreur (`38` nouveaux tests). Item 7 de [`study_c/H1_TRIPOD_AI_CHECKLIST_v2.24.0.md`](study_c/H1_TRIPOD_AI_CHECKLIST_v2.24.0.md) nuancé : l'égalité littérale des identifiants ne prouve pas à elle seule l'indépendance entre cohortes recodées. Aucun chevauchement historique réel n'a été démontré.
- **Précision H3b** ([`study_c/H3B_RESULTS_R12_FR_EN.md`](study_c/H3B_RESULTS_R12_FR_EN.md)) : explicitation FR/EN que `history_poly3` (`21` colonnes) et `history_flow` (`16` colonnes) sont deux enrichissements alternatifs du même historique linéaire (`14` colonnes) ; `Δ = −0,000011 [−0,000026; +0,000004]` ne mesure pas l'ajout de TLog par-dessus `history_poly3`. Aucun résultat numérique modifié.
- **Faisabilité H1** ([`study_c/H1_EXTERNAL_COHORT_UPDATE_2027_FR_EN.md`](study_c/H1_EXTERNAL_COHORT_UPDATE_2027_FR_EN.md), [`study_c/PRODIGE24_FEASIBILITY_INVENTORY_REQUEST_DRAFT_FR_EN.md`](study_c/PRODIGE24_FEASIBILITY_INVENTORY_REQUEST_DRAFT_FR_EN.md), [`study_c/APGI_FEASIBILITY_INVENTORY_REQUEST_DRAFT_FR_EN.md`](study_c/APGI_FEASIBILITY_INVENTORY_REQUEST_DRAFT_FR_EN.md)) : séparation stricte entre la population principale (`C` vs `B` principal, `C` vs `A` secondaire sur les mêmes personnes, `INHBA`) et le sous-ensemble secondaire (`D0`/`D+`, `COL1A1`/`POSTN`), distinction RNA-seq vs microarrays dédupliqués, mention `HES` et compatibilité `HES vs H&E` pour PRODIGE-24, distinction `11,8 %` (Brier seul) vs `9,8 %` (règle conjointe) à `N = 309` (`ΔBrier = −0,015`), précision sur le titre EGA métastatique de PanCuRx, et ajout du compagnon Markdown bilingue non envoyé pour l'APGI. Aucun dépositaire contacté, aucune donnée individuelle consultée.
- **Porte 0 mathématique H5** ([`study_c/H5_PORTE_0_FR.md`](study_c/H5_PORTE_0_FR.md), [`study_c/H5_GATE_0_EN.md`](study_c/H5_GATE_0_EN.md), [`study_c/h5_gate0_counterexample.py`](study_c/h5_gate0_counterexample.py), `tests/test_h5_gate0_counterexample.py`) : note de faisabilité sur la variance spatiale multi-échelle du stroma, contrainte nécessaire à 4 échelles, six tests supplémentaires d’admissibilité du flot réduit et contre-exemple rationnel exact `16×16` (`136/15` prédit vs `16` réel). Aucune donnée humaine ni revendication de nouveauté.
- **Harmonisation des métadonnées `2.24.1`** : `pyproject.toml`, `src/__init__.py` (portée précisée), `CITATION.cff`, `.zenodo.json`, `.github/workflows/ci.yml`, `README.md` (`9 corrections P0–P8`, tests `H1–H5`, badge `128/128`), `ENGLISH.md` (doublon H3 supprimé), note de renvoi en tête de `LIVRE_BLANC_TLOG_v2.24.0.md`, test automatisé de cohérence dans `tests/test_invariance_and_pipeline.py`, et régénération de `SHA256SUMS.txt`. Aucun DOI fictif. Aucun remède, diagnostic ou bénéfice clinique établi.

## [2.24.0] — 2027-01-01 (référence documentaire bilingue H1–H4)

- Ajout de [`LIVRE_BLANC_TLOG_v2.24.0.md`](LIVRE_BLANC_TLOG_v2.24.0.md), synthèse FR/EN des résultats, preuves, limites, provenance et procédures de reproduction. La version conserve l'erratum `v2.23.1` et le Monolithe 2.17.0 sans réécrire les références antérieures.
- Ajout de [`study_c/H1_EXTERNAL_COHORT_UPDATE_2027_FR_EN.md`](study_c/H1_EXTERNAL_COHORT_UPDATE_2027_FR_EN.md), revue documentaire de voies d'accès APGI/PACA-AU, PanCuRx/PACA-CA et PRODIGE-24/PA.6. Les effectifs appariés, l'indépendance, les variables de survie et les autorisations restent à confirmer. Aucun dépositaire n'a été contacté.
- La porte H1 reste ouverte et les évaluations individuelles restent fermées. H2 reste une analyse exploratoire négative. H3/H3b restent des preuves et benchmarks méthodologiques synthétiques. H4 demeure un contrat d'intégrité et de reproductibilité, sans interprétation clinique.
- Le parent r12 (`0b62202`) avait `80/80` tests locaux, `386/386` empreintes amont, `3/3` sorties Stage C et `6/6` jobs CI Windows/Ubuntu réussis. Le manifeste de cette version ajoute les deux documents et vérifie `388/388` fichiers localement. Cette synthèse n'ajoute ni données patient, ni calcul de biomarqueur, ni conclusion thérapeutique.

## [2.24.0-protocol-draft-r12] — 2027-01-01 (plan H3b publié avant calcul)

- Publication du [plan de benchmark H3b à budget égal](study_c/H3B_PLAN_R12_FR_EN.md) avant tout nouveau calcul. Il fixe neuf scénarios, 4 096 chemins d’apprentissage et test, une base OLS polynomiale, des erreurs de mesure sur x et D, une extrapolation explicite de l’ancre, un recentrage de D et des caractéristiques TLog hors pli à quatre plis.
- La prévision linéaire de l’ancre réduit la RMSE de 0,013977 face au flot figé sous dérive régulière, avec IC bootstrap à 95 % [−0,014206; −0,013740]. Elle ne prévoit pas la rupture aléatoire. Sous erreur de mesure sur x ou D, le flot figé perd contre la persistance, dont la RMSE est nulle dans ces scénarios stationnaires à sorties exactes.
- Sous bruit de sortie, l’historique + TLog gagne 0,000792 contre l’historique linéaire. Une base polynomiale générique gagne déjà 0,000781. L’écart restant entre historique + TLog et polynôme est −0,000011, avec IC à 95 % [−0,000026; +0,000004].
- Les coordonnées centrées conservent le domaine et les sorties aux tolérances de l’optimiseur. Vérifications locales : 80/80 tests passent, les 3/3 sorties H3b sont identiques à l’octet au rejeu, les 386/386 empreintes passent et Stage C reste à 3/3 sorties identiques. La CI finale Linux/Windows est lancée avec la publication de cette version. Ces simulations synthétiques ne démontrent aucune utilité clinique, aucun remède et aucune supériorité générale.

## [2.24.0-protocol-draft-r11] — 2027-01-01 (H3 scale identification and synthetic forecast benchmark)

- Plan H3 publié dans Git (commit `6466c64`) avant le premier calcul. La preuve C² construit deux trajectoires avec même passé et mêmes coefficients, mais futurs différents. La borne minimax absolue `1/12` concerne cette paire.
- Ajout de l’identification H3, de 155 profils de coût, de diagnostics de rang et de conditionnement, de trois lots par scénario, d’un bootstrap apparié de 2 000 tirages et de comparateurs avec persistance et OLS. Sept scénarios, quatre artefacts numériques et une figure facultative.
- Résultat central : reconstruction correcte sous le générateur nominal. En prévision temporelle, le flot égale la persistance sans bruit, réduit son erreur avec du bruit de sortie et la perd dans le cas hors modèle. Dans le scénario `no_D`, le flot améliore la persistance, mais perd face au contrôle sans D et à l’OLS. Aucun gain universel ni usage médical n’est établi.
- Neuf tests H3 couvrent la solution du Monolithe 2.17.0, les jacobiennes, les coordonnées couplées, la dimension constante, les masques, la séparation des cibles et la reproduction des artefacts. Les 63 tests locaux passent. Le rejeu de référence correspond à l’octet; un rejeu avec une autre configuration de calcul respecte les tolérances explicites.
- Ajout du rapport et de la navigation bilingues, de l’étape H3 hors ligne en CI et d’une note de faisabilité H1 distinguant les 309 tumeurs publiées avec RNA/HES du nombre de personnes réellement admissibles. Le brouillon de demande d’inventaire reste non envoyé.

## [2.24.0-protocol-draft-r10] — 2027-01-01 (clôture de H2)

- [Audit bilingue et preuve](study_c/H2_AUDIT_R10_FR_EN.md) des cinq comptages restés ouverts en r9. Le [script hors ligne](study_c/audit_h2_ltstdb.py) retrouve les 5 634 fenêtres et contrôle les 240 fichiers source. La [référence agrégée](study_c/design_artifacts/h2_r9_audit.json) est vérifiée dans les deux jobs Stage C après recalcul.
- Selon les bornes retenues, l’audit trouve 191 fins d’épisode strictes ou 193 chevauchements ischémiques de durée positive, 499 contacts ou 498 chevauchements de durée positive pour les épisodes liés à la fréquence cardiaque. Il distingue 3 504 transitions RR valide vers rejeté de 3 503 fenêtres avec une paire non contiguë. La RMSSD varie de plus de 10 % dans 71 fenêtres.
- Sur 665 débuts évaluables, 391 peuvent être premiers dans au moins un horizon. Le maximum de 329 détections avec connaissance du futur est vérifié par programmation dynamique, sélection gloutonne et rejeu des alertes. Le rapport documente aussi les 77 fenêtres positives où le prochain début chronologique tombe pendant la garde.
- H2 reste exploratoire et négative, avec 3 détections et 13 fausses alertes pour TLog, contre 1 et 7 pour le linéaire. Le moteur et les trois sorties Stage C de r9 sont conservés. La note précise que le correctif `a1ab37f` a retiré `optimizer_cost` et `optimizer_optimality`.

## [2.24.0-protocol-draft-r9] — 2027-01-01 (contre-revue H2 r8, correction CSV et diagnostics)
### Préservation historique
- Le tag `v2.24.0-protocol-draft-r8` et le commit `db4a21975116f5b08e78487c1ee41753f7f29c13` restent la référence historique r8; aucune réécriture de l’historique.

### Corrections et transparence H2
- **CSV corrigé** (`study_c/results/h2_ltstdb_timed_st_by_configuration.csv`) : `median_lead_minutes` est calculé dans les plis externes; la cellule est vide quand aucun événement n’est détecté. Recalcul : TLog pli 2 `27,37` min; chaque modèle pli 4 `37,97` min.
- **Diagnostic d’ajustement ajouté** au JSON : `25/25` ajustements TLog placent `R` à `2,5` (tolérance absolue `10⁻⁸`; 5 ajustements externes et 20 ajustements de cross-fit). La RMSE d’apprentissage TLog est moins bonne que la linéaire dans `5/5` plis sur `u(32)` et `4/5` sur `u(64)`. Aucun paramètre ni seuil n’a été changé.
- **Diagnostics par pli ajoutés** : prévalence fenêtre et pondérée par patient, moyenne et maximum des scores, ROC-AUC et PR-AUC descriptives. Ils montrent une forte hétérogénéité inter-plis; la note ne revendique pas un paradoxe de Simpson formel.
- **Parité interplateforme** : les métriques brutes d’arrêt de `least_squares` ne sont pas publiées. Le premier contrôle CI a observé un écart absolu de `3,18×10⁻⁸` sur `optimizer_optimality` entre Linux et Windows, sans différence d’estimation; les paramètres, bornes et RMSE restent consignés.
- **Reproductibilité CI** : `study_c/results/` est vidé avant le recalcul Stage C afin d’éviter des sorties résiduelles.
- **Note de contre-revue bilingue** : `study_c/H2_R8_COUNTERREVIEW_FR_EN_v2.24.0.md` décrit la correction, les diagnostics vérifiés, les limites et la reproduction.
- **Interprétation inchangée** : TLog détecte `3/665` contre `1/665`; IC primaire `[0,00; +0,76]` point, avec `13` fausses alertes contre `7`. Aucune utilité clinique, diagnostic ou efficacité thérapeutique n’est démontré.

## [2.24.0-protocol-draft-r8] — 2027-01-01 (H2 LTSTDB résultats horodatés, bootstrap patient & CI Stage C)
### Préservation historique stricte
- Les tags r5, r6 et r7 restent inchangés; r5 précède le décodage des `.sta` et r7 précède l'ajustement du modèle.

### H2 — analyse prédictive rétrospective achevée
- **Résultats hors-pli** (`study_c/results/`) : sur `665` débuts d'épisodes ST évaluables, le modèle TLog détecte `3` événements (`0,45 %`) contre `1` (`0,15 %`) pour le résidu linéaire; différence appariée `+0,30` point (`IC95 % [0,00; +0,76]`). TLog génère `13` fausses alertes (`0,222/24 h`) contre `7` (`0,119/24 h`) pour le linéaire. La PR-AUC descriptive est `0,15959` vs `0,15933`, avec différence bootstrap `[−0,001722; +0,002487]`. **Aucune utilité clinique n'est démontrée** : rappel très faible, IC primaire incluant zéro et cible limitée aux annotations ST.
- **Bootstrap patient complet** : `5 000` tirages appariés à la graine `20261231`, IC percentile à 95 % pour sensibilité, fausses alertes/24 h, PPV, délai médian et PR-AUC; contrastes appariés TLog−linéaire et TLog−base. Les estimations restent conditionnelles aux prédictions hors-pli, aux modèles et seuils déjà obtenus; ces éléments ne sont pas réajustés à chaque tirage.
- **Rapport bilingue** (`study_c/H2_LTSTDB_TIMED_ST_RESULTS_FR_EN_v2.24.0.md`) : source, dénominateurs, seuils, résultats, IC, validité, limites, commandes de reproduction et portée rétrospective documentés en français et en anglais.
- **Contrat de sorties Stage C** (`STAGE_C_SHA256SUMS_v2.24.0.txt`) : `3` fichiers agrégés; aucun tracé ECG, série RR par fenêtre ou prédiction patient-fenêtre n'est committé. Les sources LTSTDB restent en cache Git-ignoré et leurs empreintes officielles sont contrôlées.
- **Reproduction CI ajoutée** (`.github/workflows/ci.yml`) : recalcul H2 sur `ubuntu-latest` et `windows-latest`, vérification des trois artefacts et comparaison stricte des entiers/catégories avec tolérance explicite pour les flottants.
- **Parité de provenance inter-OS** : les sorties agrégées consignent Python au niveau `major.minor` (`3.11`); les versions de patch exactes restent consignées dans chaque journal CI. Un contrôle initial a confirmé des prédictions concordantes entre Python `3.11.9` et `3.11.18` à `max_abs=2,45×10⁻¹⁰`, puis a rejeté correctement l'écart textuel de patch avant cette normalisation documentée.
- **Tests locaux** : `45/45` passent avec les dépendances conformes au projet (`Python 3.11.9`, `NumPy 2.4.6`, `pandas 2.3.3`, `SciPy 1.17.1`, `WFDB 7.2.0`). Le plan H2 r5 et l'amendement r6 sont préalables au modèle; l'étude reste rétrospective, car LTSTDB avait déjà été utilisé en B2.

## [2.24.0-protocol-draft-r7] — 2027-01-01 (H2 quality gate passed; implementation and cross-fitting frozen)
### Préservation historique stricte
- Les tags r5 et r6 restent inchangés; le premier précède les `.sta`, le second publie la porte d'annotations.

### H2 — implémentation pré-modèle
- **Caractéristiques horodatées spécifiées et implémentées** (`study_c/run_h2_ltstdb_timed_st.py`) : fenêtres passées de 30 minutes, vérification des 80 `.atr/.hea/.sta`, échelles `u(2..64)`, HFD, trois modèles et validation imbriquée par patient.
- **Résidus sans auto-ajustement de ligne** : résidualiseurs TLog et OLS pondérés à égalité par patient; résidus d'apprentissage obtenus par cross-fitting groupé, seuils choisis uniquement dans les plis internes, alertes avec période réfractaire définie.
- **Porte qualité ECG passée avant modèle** : `5 634/5 718` fenêtres utilisables; `84` exclues pour moins de `1 000` RR valides; `665` événements évaluables; `986` fenêtres positives; `4 648` négatives; `1 408,5` heures valides; `62` patients avec événement évaluable, `17` sans événement mais avec fenêtres valides; cas positifs présents dans les cinq plis.
- **Reproductibilité** : `wfdb==7.2.0` est une dépendance optionnelle H2 (Python `>=3.11`); tests unitaires ajoutés pour bords censurés, fusion des dérivations, appariement d'alertes et réfractarité.
- Aucun résidualiseur, classifieur, score, seuil ou résultat prédictif n'a été calculé dans cette version.

## [2.24.0-protocol-draft-r6] — 2027-01-01 (Porte de faisabilité H2 LTSTDB passée; amendement pré-modèle)
### Préservation historique stricte
- `v2.24.0-protocol-draft-r5` (`9c3a8f8`) demeure inchangé et précède le téléchargement des `.sta`.

### H2 — vérification d'annotations uniquement
- **Source temporelle vérifiée** : `80/80` fichiers `.sta` protocole A de LTSTDB 1.0.0 concordent avec les SHA-256 officiels; fichiers individuels conservés uniquement dans le cache local ignoré par Git.
- **Porte pré-modèle** : `62` patients avec et `18` sans événement ischémique, `954` débuts combinés connus, `989` fenêtres potentielles positives, `4 729` négatives, `1 259` exclues, `1 429,5` heures potentielles; les cinq plis contiennent des cas positifs. Tous les seuils de faisabilité de r5 passent.
- **Amendement de mise en œuvre** (`study_c/H2_LTSTDB_PREMODEL_AMENDMENT_FR_EN_v2.24.0.md`) : décodeur `wfdb==7.2.0`, traitement explicite des épisodes censurés aux bords, règles RR/échelles, données démographiques manquantes et résidualiseurs cross-fittés, fixés avant tout ajustement prédictif.
- **Portée** : cette étape est une faisabilité sur annotations rétrospectives. Aucune caractéristique ECG de fenêtre, aucun modèle ni aucune performance prédictive n'a été calculé dans r6.

## [2.24.0-protocol-draft-r5] — 2027-01-01 (Plan H2 horodaté LTSTDB verrouillé avant lecture des annotations)
### Préservation historique stricte
- `v2.24.0-protocol-draft-r4` (`0fd4848`) et les tags précédents restent inchangés.

### Révision scientifique et protocole H2
- **Plan bilingue versionné** (`study_c/H2_LTSTDB_TIMED_ST_EPISODE_ANALYSIS_PLAN_FR_EN_v2.24.0.md`) : prédiction exploratoire des débuts d'épisodes ST ischémiques horodatés `.sta` (protocole A), fenêtres strictement causales, comparateurs HRV/linéaire/TLog, validation groupée par patient, seuil d'alerte fixé dans les plis internes et porte de faisabilité préspécifiée.
- **Limite de statut explicite** : plan daté avant téléchargement/décodage des `.sta`, mais pas un préenregistrement prospectif indépendant, car LTSTDB et certains résumés `.cnt` ont déjà été utilisés en B2. Aucune interprétation clinique ou d'infarctus n'est visée.
- **Correction H3** (`study_c/H3_SCALE_VS_TIME_THEORY_v2.24.0.md`) : les écarts B2 sont compatibles avec la non-stationnarité, mais le retour à la moyenne, le rythme circadien et les changements d'état n'ont pas été mesurés comme causes.
- Aucun fichier `.sta` n'a été téléchargé ou décodé dans cette révision; le plan doit être publié avant la phase de faisabilité sur les annotations temporelles.

## [2.24.0-protocol-draft-r4] — 2027-01-01 (H1 bootstrap stratifié aligné et intervalle précisé)
### Préservation historique stricte
- `v2.24.0-protocol-draft-r3` (`66796bc`) et les tags antérieurs restent inchangés.

### Révision scientifique et reproductibilité
- **Audit bootstrap additif H1** (`study_c/v2_24_h1_bootstrap_alignment.py`) : comparaison appariée Wald vs bootstrap non paramétrique par centre avec réestimation de `G(t)` à chaque tirage; `21` cellules synthétiques × `1 000` jeux × `1 000` tirages, plus deux sensibilités `B=5 000` avec `250` jeux chacune.
- **Clarification du protocole** (`H1_PROTOCOL_v2.24.0_FR.md` / `_EN.md`) : r3 ne spécifiait pas le type d'intervalle; r4 fixe explicitement l'IC percentile bilatéral à `95 %` (quantiles interpolés linéairement), avec modèles de développement figés et signalement des tirages échoués.
- **Résultats** : à la frontière `Δ_true = −0.010`, le faux succès Brier vaut `1.5–3.5 %` sous bootstrap; écart Wald/bootstrap jusqu'à `1.1` point pour `N≥309` et `1.6` point globalement. Pour `Δ_true = −0.015`, puissance bootstrap `52.6 %` à `N=2 500`; pour `−0.020`, `82.7 %` à `N=1 500`. Résultats conditionnels au modèle synthétique, sans validation clinique.
- **Vérification exacte** : écart maximal `6.9823e-17` contre le Brier IPCW de référence sur échantillons dupliqués; zéro tirage avec plancher numérique de `G(t)` parmi les `23,5` millions de tirages enregistrés.
- Tests étendus pour les contrats, les artefacts et le micro-contrôle exact; aucune donnée de survie individuelle ouverte, aucun contact avec un dépositaire.

## [2.24.0-protocol-draft-r3] — 2027-01-01 (Frontière du nul composite H1 & transparence Wald/Bootstrap)
### Préservation historique stricte
- `v2.24.0-protocol-draft-r2` (`b390df6`) et les tags antérieurs restent inchangés.

### Révision scientifique (aucune donnée individuelle ouverte, aucune demande envoyée)
- **Scénario à la frontière du nul composite ajouté** : `Δ_true = −δ = −0.010` pour évaluer le taux empirique de faux succès de la règle `IC95% sup(ΔBrier) < −δ`, en plus des scénarios nul exact, sous-marge et bénéfices `−0.015` / `−0.020`. Sur `1 000` répétitions par cellule, faux succès Wald Brier seul `2.0–3.0 %` et règle conjointe `0.9–2.5 %` selon N.
- **Limite d'inférence explicitée dans les artefacts et protocoles FR/EN** : la simulation utilise un intervalle normal/Wald sur contributions IPCW appariées; le SAP prévoit un bootstrap stratifié par centre avec réestimation de `G(t)`. Les valeurs de puissance sont exploratoires et ne constituent pas le dimensionnement final tant qu'une simulation bootstrap compatible n'est pas faite ou que le SAP n'est pas modifié avant verrouillage.
- Tests de contrat étendus aux `50` lignes de simulation (5 scénarios × 10 tailles), avec contrôle du scénario frontière.

## [2.24.0-protocol-draft-r2] — 2027-01-01 (Contre-revue H1 `TLog_224_Revue` : puissance vs précision, PRODIGE-24 & estimand)
### Préservation historique stricte
- `v2.24.0-protocol-draft` (`29fe581`), `v2.23.1` (`9cf7286`), `v2.23.0` (`ed74c31`), `v2.22.0` (`10e9d60`), `theoreme-tlog-archive` (`081cea8`), `Monolithe_2_17_0_Theoreme_Tlog.py`, `src/`, `results/` (`26`) et `study_b/results/` (`12`) demeurent strictement intacts.

### Révisé & ajouté (zéro nouvelle donnée individuelle ouverte, zéro demande envoyée)
- **Simulation dédiée puissance vs précision (`study_c/v2_24_h1_design_and_invariance.py`)** : confirmation de `N_dev = 560` **participants** (Riley 2019 PMID `30357870` + sensibilité `p = 8..11` jusqu'à `769`) ; nouvelle simulation Monte Carlo propre au projet (`1 000` réplications × `10` tailles `150..2500` dont `309` × `4` scénarios calibrés par bissection, `K=6` centres hétérogènes, Modèle B marginalement calibré), attribuée honnêtement comme informée par les principes de précision de Riley et al. 2022 (`PMID 34915593`). Séparation stricte planchers exploratoires de précision (`250`/`750`) vs puissance empirique directe de la règle principale (`Δ_true=-0.015` : `10.2 %` à `309`, `20.0 %` à `750`, `52.4 %` à `2 500` ; `Δ_true=-0.020` : `83.7 %` à `1 500` ; nul : `0.0 %` de faux positifs).
- **Candidate contrôlée `PRODIGE-24 / CCTG PA6` (`study_c/H1_FEASIBILITY_AND_SAMPLE_SIZE_v2.24.0.md` & `study_c/PRODIGE24_FEASIBILITY_INVENTORY_REQUEST_DRAFT_FR_EN.md`)** : documentée comme **déjà publiée** (`GemPred` PMID `37963313` : `350` RNA-seq ; `PANCpAInt` PMID `42507965` : `313` H&E éval., `309` RNA+H&E) — validation externe secondaire uniquement, brouillon bilingue de demande d'inventaire **non envoyé**.
- **Clarification estimand temps zéro & traitement (`study_c/H1_PROTOCOL_v2.24.0_FR.md` / `_EN.md`)** : distinction explicite survie depuis chirurgie vs randomisation vs landmark et ajustement bras adjuvant vs interaction `INHBA × traitement`.

## [2.24.0-protocol-draft] — 2027-01-01 (Préparation prospective H1/H3/H4 — zéro nouvelle donnée de survie ouverte)
### Préservation historique stricte
- `v2.23.1` (`9cf7286`), `v2.23.0` (`ed74c31`), `v2.22.0` (`10e9d60`), `theoreme-tlog-archive` (`081cea8`), `Monolithe_2_17_0_Theoreme_Tlog.py`, `src/`, `results/` (`26` sorties) et `study_b/results/` (`12` sorties) demeurent strictement intacts.

### Ajouté & corrigé (suite au contre-audit indépendant `TLog_ContreAudit_2231`)
- **Durcissement H4 du vérificateur CI (`reference.patch`)** : `scripts/verify_ci_contract.py` contrôle désormais l'empreinte SHA-256 exacte de toute copie de référence avant comparaison numérique ; bibliothèque réutilisable `study_c/h4_data_contract.py` (intégrité, dimensions matrices, 100 % des sondes, unicité 1:1, rejet catégories inconnues, non-recouvrement strict, accord double implémentation).
- **Correction exacte du périmètre Git (`data/biomed_evidence/DATA_SCOPE_AND_LICENSES.md`)** : précision explicite que les sources individuelles de l'Étape B et de la future `v2.24.0` sont exclues de Git, tandis que les 5 extractions publiques historiques TCGA/CPTAC (`889` lignes dé-identifiées) restent documentées avec leurs sources et licences.
- **Protocole prospectif H1 bilingue (`study_c/H1_PROTOCOL_v2.24.0_FR.md` & `_EN.md`) + TRIPOD+AI (`study_c/H1_TRIPOD_AI_CHECKLIST_v2.24.0.md`)** : preuve automatisée de l'invariance par résidualisation linéaire dans Cox non pénalisé (`max_abs_diff = 3.33e-16` sur `S(12m)`, `2.78e-17` sur `Brier_12m`), audit analytique des 12 sondes `GPL13667` (`gpl13667_12probes_annotation_qc.json`), distinction `C vs B` et `C vs A`.
- **Étude de faisabilité & dimensionnement Riley 2019/2022 (`study_c/H1_FEASIBILITY_AND_SAMPLE_SIZE_v2.24.0.md`)** : audit de 14 cohortes PDAC (métadonnées/catalogues uniquement, zéro survie ouverte) + simulation Monte Carlo (`N_dev >= 560`, `N_val >= 350–750`) → verdict honnête `NO_GO_OPEN_ACCESS_KEEP_VALIDATION_CLOSED` tant qu'aucune cohorte d'accès contrôlé ou consortium histo+RNA-seq n'est disponible.
- **Théorie mathématique H3 avant H2 (`study_c/H3_SCALE_VS_TIME_THEORY_v2.24.0.md`)** : distinction formelle $\partial u / \partial \ln b$ vs $\partial u / \partial t$, condition de compatibilité de Schwarz et cahier des charges strictement causal pour toute future étude H2.
- **Suite étendue à `40` tests automatisés** (`+4` tests H1/H4/reference-SHA).

## [2.23.1] — 2027-01-01 (Erratum scientifique correctif suite à la contre-expertise de `v2.23.0`)
### Préservation historique
- `v2.23.0` (`ed74c31`), `v2.22.0` (`10e9d60`), `theoreme-tlog-archive` (`081cea8`), `Monolithe_2_17_0_Theoreme_Tlog.py` (`dab8ea82...`), `src/` et les 26 sorties principales `results/` restent strictement inchangés.

### Corrigé & ajouté (Découverte CI `P0` + Priorités 1 à 8 de `TLog_ContreAudit_223`)
- **P0 — Troncature EBI `ProcessedExpression.tsv` (découverte par CI vierge `53143926634`)** : le fichier local `v2.23.0` (`204 391 721` octets, `4/5` sondes `COL1A1`) était coupé par EBI avant `11760635_at` ; reprise HTTP `Range` + contrôle `Content-Length` + SHA-256 canonique (`258 465 074` octets, `5f241ced...`) rétablissant `5/5` sondes `COL1A1` (`r = 0.7490`, `M1 HR = 0.8923, p = 0.3499`, `Belgium M1 ΔBrier_12m = −0.00255 [−0.01012; +0.00377]`, `I² = 0.0 %`, `4/4` rotations incluant `0`).
- **P1 — Manifestes & CI double OS (`ubuntu-latest` + `windows-latest`)** : ajout de `STAGE_B_SHA256SUMS_v2.23.1.txt` (`12` sorties `study_b/results/`), `study_b/fetch_stage_b_sources.py` (EBI/NCBI/PhysioNet SHA-256), exécution CI propre depuis dossier vide pour B1 + B2, égalité stricte des entiers/catégories et rapport séparé de `max_rel_raw` vs `max_rel_above_abs_tol` dans `scripts/verify_ci_contract.py`.
- **P2 — Correctif numérique B1 (`equal_profiles`)** : calcul d'un unique score `math.fsum` par profil clinique distinct dans `_pred_linear` (`0` égalité brisée sur `146` paires exactes ; `M0 C_ref = 0.661830`, inchangé sur la matrice complète).
- **P3 — Erreur de codage `Sex` (`autonomic-aging-cardiovascular`)** : PhysioNet code `0 = hommes`, `1 = femmes` ; le groupe `v2.23.0` (`Sex == 1`) est conservé et réétiqueté `women` (`0.3556–0.5289`), le groupe `Sex == 0` `men` est ajouté (`0.3911–0.6267`). Verdict remplacé par `BELOW_0_70_CUTOFF_NOT_EXCLUDED` (non-appariement individuel strict).
- **P4 — Pancréas (`B1`)** : formulation corrigée (« utilité prédictive additionnelle non démontrée dans les conditions étudiées »), `19` décès belges (`4` censurés) à 12 mois explicités, portée regroupée de la DFS clarifiée, rotation exploratoire des 4 centres ajoutée (`4/4` IC95 % incluant `0`).
- **P5 — Comparateurs `B2` (`ltstdb`)** : ajout de `dev_mean`, `OLS_u16`, `OLS_D_u16` (`0.11035` vs `tlog_flow 0.12281` à `4–6 h`, `Δ = +0.01245 [+0.00085; +0.02544]`), `persistence_same_scale`, et `flow_frozen_T0` (`0.12397`). `s2`/`s3` qualifiés de configurations à `2` et `3` signaux ECG.
- **P6 — Critère d'ischémie `.cnt` (`ltstdb`)** : `80` fichiers `.cnt` vérifiés SHA-256 ; `s3` contient `14/14` positifs (`0` négatif) pour A/B/C → `not_estimable_single_class`, AUC vide (jamais `0.5`). CV interne exploratoire `10 × 5-fold` sur `s2` ajoutée.
- **P7 & P8 — Réconciliation historique & statut du protocole** : `study_b/historical/versions_reconciliation_v2_22_v2_23.json` documente les `2` cellules `dM_C8_cond` modifiées entre `v2.22.0` et `v2.23.0` (`A5b`, `A5c`) ; `study_b/PROTOCOL_STATUS_v2.23.1.md` précise le statut de « protocole daté » (commit `3d9bbe5`).
- **Bilingue FR/EN** : ajout de `ENGLISH.md`, `LIVRE_BLANC_TLOG_v2.23.1.md`, `ERRATUM_ET_VERSIONS_v2.23.1.md`, et `36` tests automatisés.

## [2.23.0] — 2026-12-31 (Révision scientifique auditée « Rien Caché » + Étape B préenregistrée sur cohortes vierges)
### Étape A — Intégration intégrale de l'audit indépendant (`audit_independent/`)
- **Préservation historique stricte** : la Release [`v2.22.0`](https://github.com/FindPrint/tlog-scientific-v2.18/releases/tag/v2.22.0) (`10e9d60`) et `monolithe/Monolithe_2_17_0_Theoreme_Tlog.py` (`SHA-256 dab8ea82...`) restent strictement immuables.
- **Pancréas (sensibilité histologique, transfert & GEO)** : publication côte à côte de la sensibilité `HR 1.233 [1.045–1.455], p=0.0131` (`304`) → `1.176 [0.979–1.412], p=0.0832` (`147` Table S1 + `129` CPTAC canalaires) → `1.131 [0.944–1.355], p=0.1812` (`141+129` canalaires) → `1.149 [0.954–1.383], p=0.1422` (`263` harmonisés) ; `0/4` cohortes GEO (`N=353`, `240` décès) à $q_{\text{BH}} < 0.05$ ; transfert `TCGA 140 → CPTAC 123` (`ΔC = +0.018 [−0.023, +0.058]`, surestimation `+7.1` pts à 12 m) ; sensibilité de rang `GSE71989` (`#1 / #8 / #24`) et paires `GSE62452` (`49/60`, `+1.407`).
- **Témoins, confusions & registre** : documentation proéminente de `MESO MTAP+CDKN2A` (`28/28` co-délétions ; `HR 2.047 → 0.834` ajusté `CDKN2A`), `BLCA INHBA` (`1.267 → 1.174 [0.919–1.499]` ajusté `COL1A1/POSTN`), grille `1/128 s` en `A5b` (`AUC = 1.000`), confusion base=diagnostic en `A5d`, transfert `0.781` vs `0.754`, `Parkinson âge+sexe = 0.913` (`gaitndd`), `SLA n=13`, erreur spectrale IAAFT (`5 %`/`3.3 %`), et bornage exact de `ClinicalTrials.gov` (`31 déc. 2026`, `1 260` essais actifs, `30/62` en snapshot local, Phase I `PMID 39293516`).
- **Fondements mathématiques & reproductibilité CI** : hypothèse de continuité en $D$ du Théorème 1, vérification d'additivité sur $D$ sur 96 cas (`max_abs_err = 3.55e-15`), stabilisation `expm1` au point critique (`0.0` vs `2.53e-7`), stabilisation `iaaft_surrogate` (`unit_phase` sur modes nuls + `kind="stable"`) et `_rank_normal_z` (`rtol=atol=1e-11` sur égalités ULP des séries entières `1 Hz`), bornes discrètes `higuchi_fd > 2`, séparation `--survie` vs flot $T_{\log}$, `KeyError` strict ChEMBL, suppression du chemin absolu local dans les ancres JSON, mono-thread forcé `OPENBLAS/MKL/OMP=1`, et vérification CI complète depuis `results/` vide (`scripts/verify_ci_contract.py` + `34` tests `pytest`).

### Étape B — Deux études préenregistrées sur cohortes externes jamais touchées (`study_b/`)
- **B1 (`E-MTAB-6134`, `309` PDAC réséqués multicentriques)** : sur `284` patients complets (`177` décès), **`INHBA` corrèle à `r = 0.7416` avec le stroma `COL1A1/POSTN`**. Après ajustement clinique + stroma (`M1`), **`HR(inhba_z) = 0.8629 [0.681–1.093], p = 0.2209`** (`M2 +VAF+classe`: `0.842, p=0.197` ; `DFS`: `0.960, p=0.721`). Sur le centre externe réservé `Belgium` (`N = 79`), **`ΔBrier_12m = −0.00335 [−0.01209; +0.00420]`**, `ΔC = −0.0157` — utilité pronostique incrémentale **infirmée**.
- **B2 (`PhysioNet ltstdb` `80` Holters 24h + contrôle matériel `autonomic-aging` `30` appariés)** : sur `74` patients éligibles, le flot $T_{\log}$ bat la tendance empirique log-linéaire libre (`ΔRMSE = −0.0288`), mais reste **non supérieur ou inférieur** au comparateur linéaire `(âge, sexe, u(16))` sur même époque (`0.0710 vs 0.0674`) comme en prédiction future `4–6 h` sur le site externe `s3*` (`0.1228 vs 0.0973`, pente `−0.137`). Le contrôle matériel pur confirme l'absence de biais d'instrument en `leave-pair-out` (`AUC 0.356–0.529`).

## [2.22.0] — 2026-12-31 (Release publiable : FDR Benjamini-Hochberg, réplications externes N=83 + CPTAC-3 N=134, refonte README & Zenodo)
### Ajouté
- **Correction de tests multiples Benjamini-Hochberg (FDR / $q_{\text{BH}}$)** :
  - `Volet A5` (`m = 10` tâches découverte) : `A5a BIDMC vs IAAFT` survit à FDR < 0,05 ($q_{\text{BH}} = 0.0200$) ; `A5b CHF vs NSR` ($N = 10$) se place à la frontière ($p = 0.0160$, $q_{\text{BH}} = 0.0533$).
  - `Volet C2` (`m = 12` log-ranks TCGA + `m = 4` modèles Cox indépendants) : `inhba_z` survit à FDR < 0,02 dans **MESO** ($q = 0.00096$), **BLCA** ($q = 0.00982$) et **PAAD/PDAC** ($q = 0.01832$), contrôle négatif **GBM** ($q = 0.524$) ; dans **MESO**, les 3 log-ranks tiennent à $q \le 0.0051$ et Cox `mtap_homdel` à $q = 0.0278$.
- **Réplication cardiologique externe `Volet A5d` (`PhysioNet chf2db` 29 CHF + `nsr2db` 54 NSR = `83` patients réels)** : le Monolithe seul généralise (`0.7378 → 0.7433`) et bat nettement `SampleEn+PermEn` (`0.4138`, $p = 0.0020$), mais ne bat pas les baselines HRV linéaires sur `N = 83` (`0.7765`, $p = 0.256$). Total des sujets humains en séries temporelles : **`174`**.
- **Réplication PDAC externe `CPTAC-3 Cell 2021` (`paad_cptac_2021`, `N = 134`, `76` décès, `43.3 %` censurés)** via `Monolithe 2.17.0 --survie` + **méta-analyse PDAC combinée (`N = 304`)** : direction concordante (`HR = 1.134`, non significatif isolément $p = 0.2794$), et méta-analyse à effets fixes significative (**`HR = 1.233 [1.045; 1.455]`, $p = 0.0131$**, $p_{\text{het}} = 0.297$). Total survie clinique : **`889` patients**.
- **Refonte complète du `README.md`** pour lisibilité humaine en 10 secondes (accroche courte, Livre Blanc mis en avant, guide « Pour commencer », tableau synthétique visuel avec $p$ et $q_{\text{BH}}$, diagramme Mermaid, mise en garde LOO AUC < 0,5) + **`.zenodo.json`** pour archivage DOI.
- **Suite étendue à 29 tests automatisés** vérifiant FDR BH, réplications externes `A5d` (`N = 83`) et `CPTAC-3` (`N = 134`) et méta-analyse PDAC.

## [2.21.0] — 2026-12-31 (Livre Blanc « Rien Caché » : Option 1 Banc non linéaire 4 bras + Option 2 Survie Monolithe `--survie` & Structure 3D PDB)
### Ajouté
- **Livre Blanc transparent complet (`LIVRE_BLANC_TLOG_v2.21.0.md`)** : synthèse intégrale sans omission de toute la trajectoire v2.15 → v2.21.0, résultats positifs, négatifs, limites statistiques (biais d'anti-corrélation LOO sur petit N) et séparation épistémique en 3 niveaux.
- **Option 1 — Volet A5 (`src/tlog_nonlinear_benchmark.py`)** : banc non linéaire pré-enregistré à **4 bras** utilisant **directement les 7 fonctions canoniques du Monolithe 2.17.0** (`c1_confinement`, `higuchi_fd`, `permutation_entropy`, `two_nn_series`, `c4_ralentissement`, `levina_bickel_series`, `sample_entropy`) + pré-blanchiment AR(1) **conditionnel** à la garde de stationnarité, sur :
  - `A5a` : contrôle positif iso-spectral (`27` paires réelles vs IAAFT : `BIDMC` linéaires `0.583` → `Lin + Monolithe = 0.889`, `Δ = +0.306`, $p = 0.002$) ;
  - `A5b` : nouvelle cohorte cardiologique réelle **PhysioNet `chaos-heart-rate` v1.0.0** (`15` patients : NSR, CHF, AF ; `45` segments, SHA-256 vérifié) où les vraies ancres du Monolithe atteignent `0.738` sur `CHF vs NSR` (`Lin + Monolithe +0.102`, $p = 0.016$) et `0.804` sur `CHF+AF vs NSR` (surclassant les 6 proxies `C7/C8`) ;
  - `A5c` : réévaluation des `64` patients `gaitndd` avec les vraies ancres du Monolithe (confirmant honnêtement l'absence de gain au-dessus de `CV = 0.936` et la guérison de la dégradation Huntington par AR(1) conditionnel).
- **Option 2 — Volet C2 (`src/tlog_survival_monolithe.py`)** : exécution **directe de `Monolithe 2.17.0 --survie`** (L. 13666) sur **4 cohortes TCGA PanCancer Atlas 2018 complètes sans biais de sélection (`N = 755` patients : PAAD 170, GBM 100, MESO 84, BLCA 401)** × 3 stratifications (12 runs qualifiés). Établit `inhba_z` comme facteur pronostique péjoratif indépendant en Cox multivarié dans **PDAC** (`HR = 1.353`, $p = 0.0137$), **MESO** (`HR = 1.650`, $p = 0.00024$) et **BLCA** (`HR = 1.267`, $p = 0.00491$), un double signal massif `MTAP + INHBA` dans **MESO** (`10.9 m` vs `20.7 m`, $p = 0.00128$), et un contrôle négatif propre dans **GBM** ($p = 0.524$).
- **Audit structural expérimental 3D RCSB PDB (`data/biomed_evidence/pdb_prmt5_wdr77_structural_audit.json`)** : analyse atomique des complexes humains `PRMT5:WDR77 + MTA + TNG456` (**`9ZL4`**, `1.95 Å`) et `+ TNG908` (**`8VEY`**, `2.44 Å`), mesurant le contact coopératif direct `MTA ↔ inhibiteur` à `3.50–3.52 Å` et la séparation de `43.5–44.6 Å` avec l'interface `PRMT5–WDR77` (`308` contacts atomiques).
- **Suite de 26 tests automatisés** (dont équivalence `< 1e-12` entre les appels directs du Volet A5 et `mono.ancres_classes_base`, assertions Volet A5, Volet C2 `--survie` et PDB 3D).

## [2.20.0] — 2026-12-31 (Unification Monolithe 2.17.0, multi-maladies réel & Volet C thérapeutique)
### Ajouté
- **Volet 0 — Intégration directe du Monolithe 2.17.0 & Théorème $T_{\log}$ (`monolithe/Monolithe_2_17_0_Theoreme_Tlog.py`, `src/tlog_monolithe_bridge.py`, `TABLE_CORRESPONDANCE_THEOREME_MONOLITHE.md`)** :
  - Exécution directe en CI de `--theoreme-tlog --enable-theoreme-tlog --mode complet` (Théorèmes 1, 2, 3 et flot de Bernoulli) et de `--ancres` sur vraie série clinique BIDMC.
  - Preuve numérique de non-régression côte à côte (`< 1e-12`) sur les opérateurs partagés (`T_log`, `tau_log`, flot de Bernoulli, `C1`, `C4 lag-1`, `variance`) sur 10 séries réelles, et export transparent des ancres canoniques du Monolithe (`C2 Higuchi`, `C3 TwoNN`, `C5 Levina-Bickel`, `C6 SampleEn`) face aux proxies rapides du module LOPO.
- **Volet A3 — Cohorte clinique réelle multi-maladies neurodégénératives (`PhysioNet gaitndd v1.0.0`, DOI `10.13026/C27G6C`, ODC-By 1.0)** : 64 sujets humains réels (16 contrôles sains, 15 Parkinson, 20 Huntington, 13 SLA/ALS) vérifiés contre le `SHA256SUMS.txt` officiel de PhysioNet, évalués en ablation LOPO stricte (brut vs pré-blanchi AR(1), baselines dynamiques et complètes).
- **Volet B — Garde de tri apparié (`detect_paired_diff_sort`) + biologie génique réelle `GSE71989`** : détection automatique du tri décroissant 100 % monotone sur `|post - pre|` dans les paires `GSE75741` (`wdr77` et `prmt5`), et extraction des top gènes PDAC (`INHBA` #1 à `+6.259`, signature stromale `COL1A1`/`POSTN`/`COL1A2`/`SULF1`).
- **Volet C — Audit thérapeutique & sécurité PDAC / Pan-Cancer (`src/tlog_therapeutic_audit.py`)** fondé sur des snapshots JSON vérifiés par SHA-256 :
  - **cBioPortal TCGA PanCancer Atlas 2018** : 3 993 patients réels sur 9 cancers (`MTAP`/`CDKN2A`/`KRAS`/`TP53`/`SMAD4`), établissant la convergence unique `MTAP + KRAS` du PDAC (`19.1 %`, soit `85.0 %` des PDAC `MTAP`-délétés).
  - **Open Targets Platform + DepMap CRISPR** : triage de sécurité, essentialité et druggability des 15 cibles PDAC (identification de 6 pièges pan-essentiels à haut risque de toxicité).
  - **ChEMBL Database** : profilage physicochimique de 10 candidats (PRMT5 1re vs 2e gén. MTA-coopérative, MAT2A, RAS(ON)/KRAS, PLK1).
  - **ClinicalTrials.gov API v2** : cartographie des essais actifs Phase 1–3 et analyse rigoureuse des lacunes cliniques.
- **Reproductibilité bit-à-bit & packaging international** : `.gitattributes`, `pyproject.toml`, `CITATION.cff`, `LICENSE`, environnement isolé `.venv`, suite de **18 tests automatisés**, et rapport forensique `reports/AUDIT_TECHNIQUE_ET_CORRECTIONS.md`.

### Corrigé
- **Suppression complète des stubs `PLACEHOLDER` sur GitHub** : tous les modules `src/`, `tests/`, `data/`, `results/`, `reports/` et `SHA256SUMS.txt` sont désormais complets et versionnés.
- **Correction de la CI factice (`.github/workflows/ci.yml`)** : retrait des contournements `|| true` et des tests ignorés ; exécution stricte de `python reproduce.py`, `pytest -v` et `sha256sum -c SHA256SUMS.txt`.
- **Déterminisme SHA-256 en CI** : retrait de `elapsed_seconds` du JSON maître haché afin que `sha256sum -c SHA256SUMS.txt` réussisse systématiquement *après* ré-exécution complète du pipeline.
- **Correction du biais de pliage AUC** : remplacement du pliage `max(auc, 1-auc)` par `auc_mann_whitney_signed` dans `src/tlog_longitudinal.py` et documentation transparente des 6 proxies rapides vs les estimateurs du monolithe v2.17.
- **Renommage honnête du Volet A4 synthétique** : retrait des fausses étiquettes cliniques (`PDAC`, `Cancer_sein`, `Diabete`) sur les équations jouets AR(1)/GARCH/logistique/marche aléatoire.

## [2.19.0] — 2026-12-31
- Élargissement PhysioNet BIDMC (12 patients 1 Hz, 6 patients 12,5 Hz), ajout du module LOPO + pré-blanchiment AR(1), correction `NaN` sur séries constantes. (Dépôt GitHub initialement poussé de manière partielle avec stubs — corrigé intégralement en v2.20.0.)

## [2.18.0] — 2026-12-31
- Création du pipeline initial Volet A (BIDMC 6 patients + synthétique) et Volet B (`tlog_omics_invariant.py`).

## [2.17.0] — Archive originale (`Tlog_PDAC_Package_2026-12-31.zip`)
- Version initiale du package PDAC avec monolithe v2.17.0.
