# Amendement H2 pré-modèle — LTSTDB `.sta`

**Statut :** amendement de mise en œuvre publié après la porte de faisabilité annotée et avant tout ajustement de prédicteur/modèle. Le plan r5 demeure dans l'historique Git; cet amendement précise le décodage observé, les limites de bord et le calcul des caractéristiques. Il ne transforme pas l'analyse en préenregistrement prospectif indépendant.

## Français

### 1. Provenance verrouillée

- PhysioNet LTSTDB version `1.0.0`, sélection identique à B2 : première ligne `RECORDS` par identifiant patient, `80` enregistrements.
- SHA-256 du manifeste PhysioNet `SHA256SUMS.txt` : `88b8c6d17451d758defb3355526430d607f0eeccf7fc9bb7dc992cde212c220e`.
- SHA-256 de `RECORDS` : `9b959ea7d31f4b14a28e8271ee4758ace6bcd436a8f044c912cbf232b5ba6ec7`.
- Les 80 fichiers `.sta` ont été téléchargés après le tag r5 et ont tous correspondu au SHA-256 donné dans ce manifeste. Ils restent dans le cache local exclu de Git. Décodeur d'annotations : `wfdb==7.2.0`, API locale `wfdb.read_annotations(path)`; version Python `3.11.9`.

### 2. Codebook, bords incomplets et porte de faisabilité

Dans les fichiers observés, la lettre WFDB est `s`; le texte d'annotation est porté par `aux_note`. Les marqueurs de début ont la forme `(stN±valeur` pour l'ischémie et `(rtstN±valeur` pour les épisodes liés à la fréquence cardiaque; les extrema commencent par `a`; les fins sont `stN±valeur)` ou `rtstN±valeur)`. Le parseur utilise le codebook LTSTDB officiel et vérifie le couple type/derivation. Les épisodes inconnus ou non appariables hors des limites de l'enregistrement font échouer le décodage au lieu d'être silencieusement corrigés.

Parmi les 80 enregistrements, `12` débuts ischémiques et `6` débuts liés à la fréquence cardiaque sont censurés à droite (début présent, fin absente avant la fin d'enregistrement). Le début observé compte comme événement; l'intervalle est prolongé jusqu'à la fin du record pour les exclusions d'activité. `4` fins ischémiques et `3` fins liées à la fréquence cardiaque sont censurées à gauche (fin présente, début absent dans le record). Ces intervalles sont actifs depuis le début du record jusqu'à la fin observée, mais leur début n'est pas compté comme une cible. Cette règle évite de transformer une annotation de fin en début fictif.

Porte de faisabilité avant caractéristiques ECG : `62/80` patients ont au moins un début ischémique combiné observable; `18/80` n'en ont aucun; `954` débuts ischémiques combinés connus après union des dérivations; `989` fenêtres potentielles positives, `4 729` négatives et `1 259` exclues selon le calendrier H2; `1 429,5` heures potentielles de fenêtres éligibles avant contrôle qualité RR. Les cinq plis externes contiennent respectivement `11/17`, `15/18`, `13/14`, `13/17` et `10/14` patients positifs. Les cinq critères d'arrêt du plan r5 passent sur ces annotations. Ce résultat autorise la poursuite, mais ne prouve pas que suffisamment de fenêtres passeront le contrôle qualité ECG.

### 3. Règles pré-modèle ajoutées

- Un créneau de 30 minutes est utilisable seulement s'il contient au moins `1 000` intervalles RR valides entre battements normaux, chaque RR étant dans `[0,30; 2,00] s`. Un créneau invalide est retiré des trois modèles; ses motifs sont comptés. Le seuil RR assure au moins 15 blocs complets à l'échelle `b=64`.
- Garder les 80 patients pour éviter de retirer les patients sans événement. Pour les cinq dossiers dont l'âge ou le sexe est absent : imputer l'âge par la médiane apprise dans le seul pli d'apprentissage, ajouter un indicateur d'âge manquant, et encoder le sexe en catégories homme/femme/inconnu (inconnu comme indicateur distinct). Aucune information diagnostique des commentaires `.hea` n'est lue pour les modèles.
- Pour une fenêtre RR `(r_1, …, r_n)`, poser `m=floor(n/b)`, former les moyennes des `m` blocs non chevauchants de taille `b`, puis calculer `u(b)=SD(diff(moyennes))/[SD(RR)+10⁻⁶]` avec écart-type population (`ddof=0`); jeter les RR restants après le dernier bloc complet. `D(t)` est `higuchi_fd(RR)` du Monolithe 2.17.0.
- Ajuster les résidualiseurs linéaire et TLog avec poids par patient (chaque patient d'apprentissage a un poids total égal, réparti sur ses créneaux valides). Résidus d'apprentissage par fenêtres croisés avec 4 plis de patients (`TLOG-H2-RESID-v1|`); résidus d'évaluation calculés avec le résidualiseur ajusté sur tous les patients d'apprentissage du pli externe. La même logique s'applique à l'intérieur des plis de seuil.
- Résidualiseur linéaire : moindres carrés pondérés, intercept inclus, prédiction de `u(32)` et `u(64)` à partir de `(D,u(16))`.
- Résidualiseur TLog : solution de Bernoulli du monolithe; ajustement pondéré par moindres carrés non linéaires (`scipy.optimize.least_squares`, `x0=(0,8;1,5;0,5)`, bornes `s∈[0,001;5]`, `R∈[1;2,5]`, `a∈[0,0001;20]`, `max_nfev=400`). Résidu = observé moins prédit. Tout échec/paramètre non identifiable rend le pli non estimable; aucune substitution.
- Régression logistique L2 : poids de créneau `1 / nombre_de_créneaux_valides_du_patient`; normalisation pondérée sur l'apprentissage seulement; `C=1`, intercept non pénalisé. Même modèles, poids, lignes et folds pour les trois comparateurs.
- Après contrôle qualité ECG, recalculer les dénominateurs. Si un critère r5 ne passe plus, arrêter avant ajustement du modèle et publier la raison.

## English

This implementation amendment was published after the annotation-only feasibility gate and before fitting any predictor or classifier. It does not change the retrospective status of the study.

The source is PhysioNet LTSTDB 1.0.0, first record per patient (`n=80`). The official `SHA256SUMS.txt` digest is `88b8c6d17451d758defb3355526430d607f0eeccf7fc9bb7dc992cde212c220e`; the `RECORDS` digest is `9b959ea7d31f4b14a28e8271ee4758ace6bcd436a8f044c912cbf232b5ba6ec7`. All 80 `.sta` files matched the official hashes. They are stored only in the Git-ignored local cache. Annotation decoding uses Python 3.11.9 and `wfdb==7.2.0` (`wfdb.read_annotations(path)`).

WFDB symbol `s` carries the LTSTDB text in `aux_note`. Ischemic episode starts use `(stN±value`; heart-rate-related starts use `(rtstN±value`; extrema begin with `a`; ends use `stN±value)` or `rtstN±value)`. Twelve ischemic and six rate-related starts are right-censored at record end; their observed starts count, and their intervals extend to record end for activity exclusions. Four ischemic and three rate-related ends are left-censored; those intervals are active from record start to their observed end but do not create target onsets. Unexpected unmatched annotations away from record boundaries stop decoding.

Annotation-only feasibility: 62/80 patients have an observable combined ischemic onset and 18/80 have none; 954 combined ischemic onsets remain after lead union; the schedule yields 989 potential positive windows, 4,729 negative windows, 1,259 excluded windows and 1,429.5 potential eligible patient-hours before RR quality checks. Outer folds contain 11/17, 15/18, 13/14, 13/17 and 10/14 positive patients. All five r5 feasibility gates pass. This does not establish that enough ECG windows will pass RR quality checks.

Before modeling, require at least 1,000 valid normal-to-normal RR intervals per 30-minute feature window (`0.30–2.00 s`); invalid windows are removed from all models and counted. Retain all 80 patients. For five records missing age or sex, impute age using the training-fold median with an age-missing indicator, and represent sex as male/female/unknown. Use no diagnosis text from `.hea`. For each scale `b`, use `m=floor(n/b)` non-overlapping RR block means and `u(b)=SD(diff(block means))/(SD(RR)+1e-6)` (`ddof=0`); discard the trailing incomplete block. `D(t)` is the Monolith 2.17.0 Higuchi FD.

Fit weighted linear and TLog residualizers with equal total weight per training patient. Generate training residuals by patient-grouped four-fold cross-fitting (`TLOG-H2-RESID-v1|`); generate evaluation residuals from a residualizer fitted to all outer-training patients. Apply the same logic inside threshold folds. The linear model is weighted least squares with intercept, predicting `u(32),u(64)` from `(D,u(16))`. TLog uses weighted nonlinear least squares with the Monolith Bernoulli solution, `x0=(0.8,1.5,0.5)`, bounds `s=[0.001,5]`, `R=[1,2.5]`, `a=[0.0001,20]`, and `max_nfev=400`. Residual is observed minus predicted; failed or non-identifiable fits are non-estimable. The classifier uses weighted L2 logistic regression, patient-total window weight 1, training-only weighted standardization and fixed `C=1`; intercept is not penalized. Recheck all feasibility gates after ECG quality filtering and stop before fitting if any fail.
