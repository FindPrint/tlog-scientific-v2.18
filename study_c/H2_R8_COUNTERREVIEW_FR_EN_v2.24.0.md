# H2 — contre-revue r8 et corrections de transparence r9

> **Suivi r10 / r10 follow-up** — Les comptages indiqués ci-dessous comme restant à reproduire en r9 sont vérifiés dans [l’audit de clôture](H2_AUDIT_R10_FR_EN.md). The [closeout audit](H2_AUDIT_R10_FR_EN.md#english) resolves the counts that were pending at r9.

**Référence historique conservée :** `v2.24.0-protocol-draft-r8`, commit `db4a21975116f5b08e78487c1ee41753f7f29c13`.

**Portée de cette note :** corrections de rapport et diagnostics post hoc. Le protocole r5, l’amendement r6, l’implémentation r7 et les résultats r8 restent des références historiques. Cette révision ne change ni les données, ni les plis, ni les caractéristiques, ni les seuils, ni les règles d’alerte, ni le contraste principal. Elle corrige la colonne de délai du CSV et rend visibles des diagnostics d’ajustement et de pli.

## Français

### 1. Correction du CSV

Les lignes `outer_fold_*` inscrivaient `0.0` dans `median_lead_minutes`, même lorsqu’un épisode avait été détecté. La valeur est maintenant calculée comme la médiane des délais observés dans le pli. Lorsqu’aucun événement n’est détecté, la valeur est manquante (champ vide en CSV), car le délai médian n’est pas défini.

Le recalcul r9 confirme notamment `27,37` minutes pour TLog au pli externe 2 (deux détections) et `37,97` minutes pour les trois modèles au pli 4 (une détection chacun). Les résultats agrégés de r8 restent les mêmes : TLog `3/665`, résidu linéaire `1/665`, différence de sensibilité `+0,30` point avec IC patient-bootstrap `[0,00; +0,76]` point.

### 2. Diagnostics des résidualiseurs et des plis

Le résumé JSON expose les ajustements du résidualiseur linéaire et TLog qui alimentent les prédictions externes : quatre ajustements cross-fittés et un ajustement d’évaluation par pli externe. Il conserve le pli, le sous-pli, le nombre de patients et de fenêtres, les paramètres TLog, l’état actif des bornes et la RMSE pondérée d’apprentissage sur `u(32)` et `u(64)`. La RMSE est mesurée sur les fenêtres utilisées pour ajuster le résidualiseur; ce n’est pas une erreur hors-échantillon. Les métriques d’arrêt de l’optimiseur ne sont pas publiées, car elles varient légèrement entre plateformes sans changer les estimations.

Dans les 25 ajustements TLog r9, `R` est à la borne supérieure `2,5` à une tolérance absolue de `10⁻⁸` dans **25/25** cas : les cinq ajustements finaux des plis externes et les vingt ajustements cross-fittés. Cette tolérance explicite rend le drapeau de saturation reproductible entre plateformes. Les valeurs d’apprentissage et les limites de `R` sont des diagnostics, pas une preuve que le paramètre est bien identifié. Le résidualiseur n’a pas été reparamétré dans cette révision; toute nouvelle paramétrisation doit être évaluée dans un protocole distinct, avec validation externe.

Pour les cinq ajustements finaux externes seulement, `s` va de `0,931665` à `0,998527` et `a` de `1,318216` à `1,400876`. La RMSE pondérée d’apprentissage TLog est supérieure à celle du résidualiseur linéaire dans `5/5` plis pour `u(32)` et `4/5` pour `u(64)`. Cela décrit l’ajustement aux données d’entraînement; ce n’est pas une comparaison prédictive hors-échantillon entre modèles.

Le JSON expose aussi, pour chaque modèle et pli, les prévalences des fenêtres et pondérées par patient en entraînement et test, la moyenne et le maximum des scores de test, ainsi que ROC-AUC et PR-AUC descriptives par pli. Les modèles des plis sont entraînés séparément; leurs scores agrégés ne constituent pas un seul score calibré. Les résultats par pli permettent d’examiner l’hétérogénéité sans attribuer automatiquement l’écart agrégé à un paradoxe de Simpson.

Exemple observé pour TLog : au pli 2, la prévalence test par fenêtre est `31,26 %`, la prévalence pondérée par patient `39,63 %`, la moyenne des scores `0,1754` et la ROC-AUC descriptive `0,5811`; au pli 4, ces valeurs sont `10,49 %`, `14,11 %`, `0,2453` et `0,4136`. Cette hétérogénéité déconseille une lecture naïve de scores regroupés, mais ne suffit pas à établir à elle seule un paradoxe formel.

### 3. Limites qui gouvernent l’interprétation

- Il s’agit d’une analyse rétrospective interne à LTSTDB, pas d’une validation externe. Les étiquettes sont des annotations ECG d’épisodes ST et ne sont pas des diagnostics d’infarctus ou de syndrome coronarien aigu.
- Le nombre d’événements détectés est très faible (3 pour TLog et 1 pour le comparateur linéaire). L’IC primaire inclut zéro et TLog a produit davantage de fausses alertes (`13` contre `7`). Le gain observé ne démontre pas d’utilité clinique.
- Les IC bootstrap rééchantillonnent les patients, mais ne réajustent pas les modèles, les résidualiseurs ou les seuils. Ils sont conditionnels aux prédictions hors-pli obtenues.
- Les IC de délai médian sont particulièrement fragiles : les sorties r9 ont `3 185/5 000` tirages valides pour la base et le linéaire, et `4 775/5 000` pour TLog. La base et le linéaire ont une seule détection chacun; leur IC de délai est donc un point (`37,97` min), et ne représente pas une distribution précise du délai.
- Les fenêtres répétées d’un même patient sont dépendantes. Les métriques au niveau des fenêtres sont descriptives; les plis internes à cette base ne remplacent pas une cohorte indépendante.
- Le calcul de caractéristiques doit être interprété en tenant compte du chevauchement temporel entre fenêtres et annotations, des épisodes liés à la fréquence cardiaque, et des battements RR manquants ou écartés. Ces points motivent des analyses de sensibilité et un protocole externe; ils ne justifient pas de modifier rétroactivement r8.

La contre-revue soumise mentionne aussi des comptages précis de chevauchement d’épisodes (`191/5 634` créneaux), d’épisodes `rtst` (`499/5 634`), de fenêtres avec discontinuité RR (`3 504/5 634`, dont `71` avec un écart RMSSD supérieur à `10 %`) et un plafond oracle réfractaire de `329/665`. Le script d’audit correspondant n’est pas présent dans ce dépôt; ces nombres sont donc conservés comme observations du réviseur, mais ne sont pas présentés ici comme des résultats r9 reproduits. Il faut publier le script et ses contrôles de provenance avant de les utiliser pour modifier le protocole.

### 4. Reproduction et vérification

Le script principal recalcule le résumé, le CSV et l’inventaire de faisabilité depuis les sources PhysioNet vérifiées : [`run_h2_ltstdb_timed_st.py`](run_h2_ltstdb_timed_st.py). Les résultats agrégés sont dans [`results/`](results/) et leur manifeste est [`STAGE_C_SHA256SUMS_v2.24.0.txt`](../STAGE_C_SHA256SUMS_v2.24.0.txt). Stage C vide maintenant `study_c/results/` avant le recalcul CI afin que des fichiers résiduels ne puissent pas être pris pour des sorties de la nouvelle exécution.

Commandes Windows :

```powershell
.venv\Scripts\python.exe -m pip install -e ".[h2]"
.venv\Scripts\python.exe -m pytest -q
.venv\Scripts\python.exe study_c\run_h2_ltstdb_timed_st.py
.venv\Scripts\python.exe scripts\verify_ci_contract.py --manifest STAGE_C_SHA256SUMS_v2.24.0.txt --target-dir study_c/results --label StageC
```

Le manifeste d’entrée `SHA256SUMS.txt` couvre les sources versionnées hors résultats générés. Le manifeste Stage C couvre exactement les trois sorties agrégées. Aucune série ECG, série RR par fenêtre ou prédiction patient-fenêtre n’est ajoutée aux résultats versionnés.

Vérification locale r9 : `46/46` tests passent; les trois résultats Stage C sont recalculés et contrôlés par leurs empreintes.

### Conclusion

La contre-revue corrige une erreur de présentation et révèle que l’ajustement TLog est à sa borne supérieure dans les ajustements externes documentés. Elle ne transforme pas l’analyse en preuve d’efficacité, de diagnostic, de remède ou de prévision clinique. La prochaine étape scientifique raisonnable serait une étude préspécifiée sur une cohorte externe indépendante, avec comparaisons appariées au même budget de fausses alertes et diagnostics de calibration appris uniquement dans les données d’entraînement.

## English

### 1. CSV correction

`outer_fold_*` rows previously wrote `0.0` to `median_lead_minutes`, including folds with detected events. The field now reports the median observed lead time within each fold. When no event is detected, the value is missing (an empty CSV field) because the median lead time is undefined.

The r9 recomputation confirms `27.37` minutes for TLog in outer fold 2 (two detections) and `37.97` minutes for all three models in fold 4 (one detection each). The r8 aggregate findings are unchanged: TLog detected `3/665`, the linear residual detected `1/665`, and the sensitivity difference is `+0.30` percentage points with a paired patient-bootstrap CI of `[0.00, +0.76]` points.

### 2. Residualizer and fold diagnostics

The JSON summary exposes the linear and TLog residualizer fits that feed outer predictions: four cross-fitted fits and one evaluation fit per outer fold. It records the outer and residual fold, patient and window counts, TLog parameters, active bounds, and training weighted RMSE for `u(32)` and `u(64)`. The RMSE is computed on the windows used to fit each residualizer; it is not an out-of-sample error. Optimizer stopping metrics are omitted because they vary slightly across platforms without changing the estimates.

In the 25 r9 TLog fits, `R` is at its upper bound of `2.5` within an absolute tolerance of `10⁻⁸` in **25/25** cases: the five final outer-fold fits and twenty cross-fitted fits. This explicit tolerance makes the saturation flag reproducible across platforms. Training values and the active bound are diagnostics, not evidence that the parameter is identified. This revision does not reparameterize the residualizer; any new parameterization should be assessed under a separate protocol with external validation.

For the five final outer fits only, `s` ranges from `0.931665` to `0.998527` and `a` from `1.318216` to `1.400876`. TLog training weighted RMSE is higher than the linear residualizer in `5/5` folds for `u(32)` and `4/5` for `u(64)`. These describe fit to training data; they are not an out-of-sample predictive comparison between models.

The JSON also reports, for every model and fold, window and patient-weighted prevalence in training and test data, mean and maximum test score, and descriptive fold-level ROC-AUC and PR-AUC. Fold models are trained separately, so pooled scores do not form one calibrated score. Per-fold results support an assessment of heterogeneity without automatically attributing the pooled difference to Simpson’s paradox.

For example, TLog fold 2 has test window prevalence `31.26%`, patient-weighted prevalence `39.63%`, mean score `0.1754`, and descriptive ROC-AUC `0.5811`; fold 4 has `10.49%`, `14.11%`, `0.2453`, and `0.4136`. This heterogeneity cautions against a naïve reading of pooled scores, but does not by itself establish a formal Simpson’s paradox.

### 3. Limits governing interpretation

- This is a retrospective analysis internal to LTSTDB, not external validation. Labels are ECG ST-episode annotations, not myocardial infarction or acute coronary syndrome diagnoses.
- Event counts are very small (3 detections for TLog and 1 for the linear comparator). The primary CI includes zero, and TLog produced more false alerts (`13` versus `7`). The observed gain does not establish clinical utility.
- Patient bootstrap intervals resample patients but do not refit models, residualizers, or thresholds. They are conditional on the obtained outer-fold predictions.
- Median-lead intervals are especially fragile: r9 outputs have `3,185/5,000` valid draws for the base and linear models and `4,775/5,000` for TLog. Base and linear each have one detection; their lead-time CI is therefore a point (`37.97` minutes), not a precise lead-time distribution.
- Repeated windows within a patient are dependent. Window-level metrics are descriptive, and within-database folds do not replace an independent cohort.
- Feature calculations should be interpreted in light of temporal overlap between windows and annotations, heart-rate-related episodes, and missing or discarded RR beats. These issues motivate sensitivity analyses and an external protocol; they do not justify retrospective changes to r8.

The submitted counter-review also reports exact counts for episode overlap (`191/5,634` slots), `rtst` episodes (`499/5,634`), RR discontinuities (`3,504/5,634`, including `71` windows with RMSSD change above `10%`), and a refractory oracle ceiling of `329/665`. The corresponding audit script is not present in this repository. These values are retained as reviewer-reported observations, not as r9-reproduced results. The script and its provenance checks should be published before these counts are used to amend the protocol.

### 4. Reproduction and verification

The main script recomputes the summary, CSV, and feasibility inventory from verified PhysioNet sources: [`run_h2_ltstdb_timed_st.py`](run_h2_ltstdb_timed_st.py). Aggregate outputs are in [`results/`](results/) and are fixed by [`STAGE_C_SHA256SUMS_v2.24.0.txt`](../STAGE_C_SHA256SUMS_v2.24.0.txt). Stage C now clears `study_c/results/` before the CI recomputation, preventing residual files from being mistaken for outputs of the current run.

Windows commands:

```powershell
.venv\Scripts\python.exe -m pip install -e ".[h2]"
.venv\Scripts\python.exe -m pytest -q
.venv\Scripts\python.exe study_c\run_h2_ltstdb_timed_st.py
.venv\Scripts\python.exe scripts\verify_ci_contract.py --manifest STAGE_C_SHA256SUMS_v2.24.0.txt --target-dir study_c/results --label StageC
```

The upstream `SHA256SUMS.txt` covers versioned source files excluding generated results. The Stage C manifest covers exactly the three aggregate outputs. No ECG trace, per-window RR series, or patient-window prediction is added to versioned results.

Local r9 verification: `46/46` tests pass; all three Stage C outputs are recomputed and checked against their hashes.

### Conclusion

The counter-review fixes a reporting error and shows that the TLog fit is at its upper bound in the documented outer fits. It does not turn this analysis into evidence of treatment efficacy, diagnosis, a remedy, or clinical forecasting. A reasonable next scientific step is a prespecified study on an independent external cohort, with paired comparisons at the same false-alert budget and calibration diagnostics learned only from training data.
