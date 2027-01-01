# Plan d'analyse H2 — prédiction d'épisodes ST annotés dans LTSTDB

**Version :** 2.24.0, plan d'analyse daté et versionné  
**Statut :** règles ci-dessous fixées avant le premier téléchargement ou décodage des fichiers `.sta` de la cohorte. Ce document n'est pas un préenregistrement prospectif indépendant : la même base et certains résumés `.cnt` ont déjà servi à l'étude B2. Toute conclusion restera rétrospective et exploratoire.

## Français

### 1. Question et portée

Chez les enregistrements LTSTDB sélectionnés, un résidu d'échelle TLog calculé uniquement sur l'ECG passé améliore-t-il la détection anticipée de **débuts d'épisodes ST annotés comme ischémiques** par rapport à un résidu linéaire d'échelle et à un modèle HRV/démographique, sous une limite de fausses alertes fixée avant l'évaluation ?

La cible est une annotation experte d'épisode ST, pas un infarctus, un syndrome coronarien aigu, un diagnostic patient ni une décision de traitement. LTSTDB contient des dossiers choisis pour inclure des événements ST; les résultats ne mesurent pas la performance dans une population clinique non sélectionnée et ne démontrent pas une utilité médicale.

### 2. Cohorte et données

- Utiliser les 80 premiers enregistrements distincts par patient, selon l'ordre du fichier `RECORDS` de LTSTDB 1.0.0. La sélection de la première ligne par identifiant de patient suit le code déjà utilisé en B2. `s2` et `s3` désignent le nombre de dérivations ECG, pas des centres géographiques.
- Prédicteurs : horodatages et catégories de battements `.atr`, métadonnées `.hea` déjà présentes dans le cache Stage B. Nouvelle variable cible : annotations horodatées `.sta` uniquement (protocole A). Aucun signal `.dat`, `.stb`, `.stc`, `.cnt`, diagnostic final ou médicament n'entre dans le modèle.
- Vérifier chaque fichier cible contre `SHA256SUMS.txt`; archiver les noms, tailles, empreintes, exclusions et versions logicielles. Le manifeste utilisé est épinglé par son SHA-256 dans l'amendement pré-modèle H2. Ne pas copier les enregistrements individuels dans Git.
- Les enregistrements ont des durées différentes. N'utiliser que les instants où la fenêtre passée, les annotations antérieures et l'horizon futur complet sont observables.

### 3. Cible et unité temporelle

- Le protocole A utilise `Vmin = 75 µV` et `Tmin = 30 s`. Un épisode ischémique est reconnu dans `.sta` par une annotation d'épisode sans marqueur `rt` (qui désigne les épisodes liés à la fréquence cardiaque). Les débuts/fins sont interprétés selon le codebook officiel LTSTDB.
- Construire, par patient, l'union des intervalles ischémiques de toutes les dérivations : fusionner uniquement les intervalles qui se chevauchent ou se touchent. Un début combiné est le début de chaque intervalle de cette union. Ne pas compter plusieurs dérivations simultanées comme plusieurs événements.
- Instants de décision toutes les 15 minutes. À l'instant `t`, calculer les caractéristiques dans la fenêtre passée `[t−30 min, t]`. Une cible positive existe si le début combiné suivant est dans `(t+5 min, t+60 min]`. Exclure les instants où un épisode ischémique est en cours ou a débuté dans `[t−30 min, t]`, ainsi que les instants sans 60 minutes de suivi futur complet.
- Une alerte est émise au premier instant de décision dont le score atteint le seuil appris. Après une alerte, appliquer une période réfractaire de 60 minutes. L'alerte détecte un événement si elle précède son début de 5 à 60 minutes. Apparier chronologiquement une alerte au premier événement futur admissible non déjà détecté. Une alerte sans événement apparié est fausse; un événement sans alerte appariée est manqué.

### 4. Caractéristiques et comparateurs

Toutes les caractéristiques doivent être calculées avec des battements horodatés au plus tard à `t`; aucun lissage centré ou interpolation utilisant des valeurs futures n'est permis. Garder les intervalles RR entre battements normaux de `[0,30; 2,00] s`. Documenter les règles de qualité et compter les fenêtres exclues.

Comparer trois modèles logistiques L2 ayant la même procédure d'apprentissage :

1. **HRV de base** : âge, sexe, fréquence cardiaque moyenne, SDNN, RMSSD et pNN50 dans les 30 minutes précédentes.
2. **HRV + résidu linéaire d'échelle** : modèle 1, plus les résidus de prédiction de `u(32)` et `u(64)` par régression linéaire apprise sur `D(t)` et `u(16,t)` dans les seuls patients d'apprentissage.
3. **HRV + résidu TLog** : modèle 1, plus les résidus de prédiction de `u(32)` et `u(64)` par le flot de Bernoulli du projet, avec `(s,R,a)` ajustés exclusivement sur les fenêtres des patients d'apprentissage. Le code, la fonction de coût, les contraintes et la règle d'échec numérique seront publiés avant tout ajustement de modèle.

Utiliser les mêmes patients, fenêtres, entrées HRV, folds et procédures de seuil pour les trois modèles. Standardiser les prédicteurs à partir du seul ensemble d'apprentissage de chaque pli; régularisation L2 `C=1` fixe, sans recherche d'hyperparamètre. En cas d'ajustement non identifiable ou d'échec numérique, déclarer le modèle non estimable pour le pli et ne pas remplacer le résultat par une valeur favorable.

### 5. Validation et seuil opérationnel

- Validation externe interne au jeu : 5 plis patients déterminés sans utiliser les annotations cibles, par `fold = int(SHA256("TLOG-H2-v1|" + patient_id)[:8], 16) mod 5`. Toutes les fenêtres d'un patient restent dans le même pli.
- Dans chaque ensemble d'apprentissage externe, obtenir les scores hors-pli par 4 plis patients déterminés par la même règle avec préfixe `TLOG-H2-INNER-v1|`. Choisir, pour chaque modèle, le seuil qui maximise la sensibilité événementielle sous `≤ 1` fausse alerte par 24 heures patient dans ces prédictions internes. En cas d'égalité, retenir le seuil le plus élevé. Si aucun seuil fini ne respecte la contrainte, émettre zéro alerte.
- Appliquer seuil et modèle gelés au pli externe. Calculer la sensibilité des événements, fausses alertes / 24 h d'observation éligible, valeur prédictive positive, délai d'anticipation médian, PR-AUC et leurs dénominateurs. L'estimand principal est la différence appariée de sensibilité événementielle entre modèle TLog et résidu linéaire, chaque modèle évalué à son seuil interne correspondant à la même contrainte. Rapporter aussi la comparaison au modèle HRV de base.
- IC 95 % par bootstrap apparié de patients (5 000 tirages, graine `20261231`); les fenêtres ne sont jamais rééchantillonnées individuellement. Publier les résultats par configuration `s2/s3` comme descriptifs, sans les nommer validations géographiques.

### 6. Porte de faisabilité et interprétation

Avant de construire les fenêtres ou ajuster un modèle, publier uniquement un tableau de faisabilité : nombre de patients avec/sans cible ischémique, nombre d'épisodes combinés, heures éligibles, nombre de fenêtres positives/négatives et couverture par pli. Arrêter l'analyse comparative si l'un des critères est vrai : moins de 30 patients avec au moins un épisode ischémique, moins de 15 patients sans épisode ischémique, moins de 100 débuts d'épisode combinés, moins de 500 heures d'observation éligible, ou un pli externe sans patients positifs à évaluer. Dans ce cas, publier un rapport de non-faisabilité sans ajuster de modèle ni déplacer les seuils.

Tout résultat nul, négatif, non estimable ou numériquement instable sera conservé et rapporté. Même si TLog améliore les métriques internes, la conclusion maximale sera une association prédictive exploratoire dans LTSTDB; une cohorte contemporaine indépendante, un protocole prospectif, une évaluation clinique et une validation réglementaire restent nécessaires avant toute application médicale.

### 7. Sources primaires

- [LTSTDB 1.0.0 — description, fichiers et critères d'annotation](https://www.physionet.org/content/ltstdb/1.0.0/tables/)
- [Définition des codes d'annotation LTSTDB](https://www.physionet.org/content/ltstdb/1.0.0/ANNOTATORS)
- [Jager et al., description et annotations de la Long-Term ST Database](https://physionet.org/files/ltstdb/1.0.0/lt03/lt03.html)

## English

### Scope and status

This is a versioned, retrospective analysis plan, fixed before downloading or decoding the cohort's `.sta` files. It is **not** an independent prospective preregistration: the same database and some whole-record `.cnt` summaries were already used in Stage B2. The target is an expert-annotated ischemic ST episode onset, not myocardial infarction, acute coronary syndrome, a patient diagnosis, or a treatment decision. LTSTDB was selected to contain ST events, so results cannot establish performance in an unselected clinical population or medical utility.

### Cohort and target

Use the first record per patient in LTSTDB 1.0.0 `RECORDS` order (80 unique patients), matching the Stage B2 selection rule. `s2` and `s3` denote two- and three-lead acquisition configurations, not geographic sites. Predictors are past `.atr` beat times/types and existing `.hea` metadata; the only newly accessed target files are protocol-A `.sta` annotations. Do not use `.dat`, `.stb`, `.stc`, `.cnt`, final diagnoses, or medications in the model. Verify source hashes and keep patient-level raw files out of Git.

Protocol A is `Vmin=75 µV`, `Tmin=30 s`. Treat episodes without the `rt` marker as ischemic; `rt` denotes heart-rate-related episodes. Decode starts and ends using the official LTSTDB codebook. Union ischemic intervals across leads, merging only overlapping or touching intervals. Decision times are every 15 minutes. At time `t`, compute features from `[t−30 min,t]`; the target is an onset in `(t+5 min,t+60 min]`. Exclude times during an episode or within 30 minutes after its onset, and times without complete 60-minute follow-up.

### Models and validation

Compare (1) demographics plus mean heart rate, SDNN, RMSSD and pNN50; (2) the same model plus linear residuals for `u(32)` and `u(64)` predicted from `D(t)` and `u(16,t)`; and (3) the same model plus TLog Bernoulli-flow residuals for `u(32)` and `u(64)`. All residual parameters are fitted using training patients only. Use identical windows, fixed L2 logistic regression (`C=1`), patient-grouped outer 5-fold evaluation, and inner patient-grouped 4-fold threshold selection. Folds are assigned by the SHA256 patient-ID rule specified in the French protocol, without target labels.

For each model, select the inner threshold maximizing event sensitivity subject to no more than one false alert per 24 eligible patient-hours; ties use the higher threshold. At the external fold, emit an alert at the first threshold crossing and impose a 60-minute refractory period. Match it to the first undetected onset 5–60 minutes later; unmatched alerts are false and unmatched events are missed. Report event sensitivity, false alerts per 24 eligible hours, PPV, median lead time, PR-AUC, denominators and paired patient-bootstrap 95% CIs (5,000 draws; seed `20261231`). The primary contrast is TLog versus the linear-scale residual under the same false-alert constraint.

Before feature construction or model fitting, publish feasibility counts only. Stop without model fitting if fewer than 30 patients have an ischemic onset, fewer than 15 have none, fewer than 100 combined onsets, fewer than 500 eligible observation hours, or any outer fold has no positive patient. Report null, negative and non-estimable outcomes. Any favorable result remains exploratory and retrospective; independent contemporary data and prospective clinical evaluation would still be required.
