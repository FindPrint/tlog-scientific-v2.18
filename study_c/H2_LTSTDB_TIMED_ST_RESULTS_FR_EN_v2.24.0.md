# H2 — Résultats sur les épisodes ST horodatés de LTSTDB

> [Correction des délais r9 / Lead-time correction](H2_R8_COUNTERREVIEW_FR_EN_v2.24.0.md) · [Audit de clôture r10 / Closeout audit](H2_AUDIT_R10_FR_EN.md)

**Version d'analyse :** `v2.24.0-protocol-draft-r8`

**Statut :** analyse rétrospective exploratoire, estimable, sans portée diagnostique ni thérapeutique.

**Cible :** début d'un épisode ST annoté comme ischémique par les experts LTSTDB. La cible ne mesure ni un infarctus, ni un syndrome coronarien aigu, ni la réponse à un traitement.

## Français

### Conclusion

Sous la limite opérationnelle de fausses alertes fixée avant l'évaluation (au plus `1` par `24` heures patient éligibles), TLog a détecté `3/665` événements évaluables; le résidu d'échelle linéaire en a détecté `1/665`. L'écart de sensibilité est de **`+0,30` point de pourcentage**, avec IC percentile bootstrap apparié par patient à 95 % **`[0,00; +0,76]` point**. L'intervalle inclut zéro; le rappel reste très faible. La PR-AUC descriptive TLog ne dépasse le comparateur linéaire que de `0,000259`, avec IC apparié `[−0,001722; +0,002487]`.

Ces données ne démontrent pas une utilité prédictive clinique. Elles ne proposent pas de remède et n'apportent aucune preuve d'efficacité d'un traitement.

### 1. Population, données et dénominateurs

- Source : PhysioNet [LTSTDB 1.0.0](https://www.physionet.org/content/ltstdb/1.0.0/), première ligne `RECORDS` par patient, soit `80` personnes distinctes. Les fichiers d'annotations suivent le codebook officiel [`tables`](https://www.physionet.org/content/ltstdb/1.0.0/tables/) et [`ANNOTATORS`](https://www.physionet.org/content/ltstdb/1.0.0/ANNOTATORS).
- Le manifeste source a le SHA-256 `88b8c6d17451d758defb3355526430d607f0eeccf7fc9bb7dc992cde212c220e`; `RECORDS` a le SHA-256 `9b959ea7d31f4b14a28e8271ee4758ace6bcd436a8f044c912cbf232b5ba6ec7`. Les `240/240` fichiers cibles `.hea/.atr/.sta` vérifiés correspondent au manifeste officiel.
- L'union des annotations par dérivation donne `954` débuts ischémiques observables. Après calendrier de prédiction et contrôle des RR, `665` événements ont au moins un instant de décision de qualité dans la fenêtre d'anticipation. Les `289` autres débuts ne sont pas évaluables pour la sensibilité dans cette analyse.
- Le contrôle qualité conserve `5 634/5 718` créneaux : `84` sont retirés faute de `1 000` intervalles RR valides. Les données d'analyse contiennent `986` créneaux positifs, `4 648` négatifs et `1 408,5` heures patient éligibles. `62` patients ont un événement évaluable, `17` n'en ont aucun et ont des fenêtres valides; un patient n'a aucun créneau valide. Les trois modèles évaluent donc `79` patients.
- `s2` et `s3` désignent respectivement des acquisitions à deux et trois dérivations ECG. Ce ne sont pas des centres géographiques ni des cohortes externes.

### 2. Modèles et procédure figés

- À chaque fenêtre, les caractéristiques sont calculées seulement à partir de l'ECG passé. Les résidus comparés sont le modèle de flux TLog et un résidualiseur linéaire; `base` est le modèle HRV/démographique sans ces résidus.
- Les seuils sont choisis sur les prédictions internes patient-hors-pli pour maximiser le rappel événementiel tout en respectant au plus une fausse alerte par 24 heures éligibles. Les cinq plis externes sont séparés par patient. Une alerte a une période réfractaire de 60 minutes; elle doit précéder un début d'épisode de 5 à 60 minutes.
- Les IC sont des quantiles percentile à 95 % de `5 000` rééchantillonnages appariés de patients avec remise, graine `20261231`. Toutes les fenêtres d'un patient restent ensemble. Les modèles, seuils et prédictions hors-pli ne sont pas réajustés dans chaque tirage; les IC décrivent donc l'incertitude patient conditionnelle aux prédictions obtenues. Les IC de médiane du délai ne sont calculés que dans les tirages contenant au moins un événement détecté. Les décomptes de tirages valides figurent dans le JSON.
- La PR-AUC est calculée au niveau des fenêtres et reste descriptive; les fenêtres répétées d'une même personne ne sont pas indépendantes. Son IC rééchantillonne des patients entiers.

### 3. Résultats hors-pli

| Modèle | Événements détectés / évaluables | Sensibilité événementielle (IC95 %) | Fausses alertes / 24 h patient (IC95 %) | PPV (IC95 %) |
|---|---:|---:|---:|---:|
| Base HRV/démographie | `1 / 665` | `0,15 %` (`0,00–0,53 %`) | `0,153` (`0,000–0,384`) | `10,0 %` (`0–25,0 %`) |
| Résidu linéaire | `1 / 665` | `0,15 %` (`0,00–0,53 %`) | `0,119` (`0,032–0,243`) | `12,5 %` (`0–27,8 %`) |
| Résidu TLog | `3 / 665` | `0,45 %` (`0,00–1,02 %`) | `0,222` (`0,051–0,447`) | `18,8 %` (`0–40,0 %`) |

| Modèle | Délai médian avant début (minutes; IC95 %) | PR-AUC fenêtres (IC95 %) |
|---|---:|---:|
| Base HRV/démographie | `37,97` (`37,97–37,97`) | `0,15934` (`0,12504–0,20208`) |
| Résidu linéaire | `37,97` (`37,97–37,97`) | `0,15933` (`0,12501–0,20264`) |
| Résidu TLog | `28,40` (`26,33–37,97`) | `0,15959` (`0,12478–0,20341`) |

| Contraste apparié TLog − linéaire | Différence observée | IC95 % patient-bootstrap |
|---|---:|---:|
| Sensibilité événementielle | `+0,30` point de pourcentage | `0,00 à +0,76` point |
| Fausses alertes / 24 h patient | `+0,102` | `0,000 à +0,229` |
| PPV | `+6,25` points | `−6,25 à +36,36` points |
| Délai médian avant événement | `−9,57` min | `−11,63 à 0,00` min |
| PR-AUC descriptive | `+0,000259` | `−0,001722 à +0,002487` |

Le seuil TLog produit plus de fausses alertes que le seuil linéaire (`13` contre `7`) et conserve seulement `3` détections. L'avantage ponctuel en sensibilité et en PPV repose sur deux événements supplémentaires. La PR-AUC `0,15959` est proche de la prévalence fenêtre (`986/5 634 = 17,5 %`); le contraste PR-AUC apparié inclut zéro. Les différences de précision entre modèles restent donc compatibles avec l'absence d'amélioration.

### 4. Reproductibilité

- Code : [`run_h2_ltstdb_timed_st.py`](run_h2_ltstdb_timed_st.py).
- Sorties agrégées : [`h2_ltstdb_timed_st_summary.json`](results/h2_ltstdb_timed_st_summary.json), [`h2_ltstdb_timed_st_feasibility.json`](results/h2_ltstdb_timed_st_feasibility.json) et [`h2_ltstdb_timed_st_by_configuration.csv`](results/h2_ltstdb_timed_st_by_configuration.csv). Le manifeste [`STAGE_C_SHA256SUMS_v2.24.0.txt`](../STAGE_C_SHA256SUMS_v2.24.0.txt) fixe les empreintes finales.
- Versions utilisées localement : Python `3.11.9`, pandas `2.3.3`, NumPy `2.4.6`, SciPy `1.17.1` et WFDB-Python `7.2.0`. Le JSON agrégé écrit Python en `major.minor` (`3.11`) pour assurer sa parité inter-OS; le journal de chaque job conserve la version de patch exacte.
- Les fichiers source sont téléchargés à la demande et revérifiés par SHA-256. Ils restent dans `inputs_stage_b/`, ignoré par Git. Aucune série RR par fenêtre, prédiction individuelle ou signal ECG n'est écrite dans les trois sorties publiées.
- Les tests locaux passent `45/45`. Le job CI Stage C recalcule ces trois sorties sur Linux et Windows; les colonnes catégorielles et entières sont exactes, les flottants sont contrôlés par le vérificateur du dépôt (`rel ≤ 10⁻⁷` ou `abs ≤ 10⁻⁸`).

Pour reproduire sous Linux/macOS :

```bash
python3 -m venv .venv
.venv/bin/python -m pip install -r requirements.txt
.venv/bin/python -m pip install -e ".[h2]"
.venv/bin/python study_c/run_h2_ltstdb_timed_st.py
.venv/bin/python scripts/verify_ci_contract.py --manifest STAGE_C_SHA256SUMS_v2.24.0.txt --target-dir study_c/results --label StageC
```

Sous Windows PowerShell, remplacer `.venv/bin/python` par `.venv\Scripts\python.exe` et employer les séparateurs `\` dans les chemins.

### 5. Portée et limites

Le plan r5 a été fixé avant le téléchargement et le décodage des annotations `.sta`. L'amendement r6 a été écrit après la porte de faisabilité sur annotations et avant l'ajustement des modèles; la porte qualité ECG a aussi été évaluée avant l'ajustement. LTSTDB et des résumés `.cnt` du même jeu avaient toutefois déjà été analysés dans B2; cette étude n'est donc pas un préenregistrement prospectif indépendant. Les plis externes sont internes à la même base, choisie pour contenir des épisodes ST; aucune cohorte hospitalière non sélectionnée, validation temporelle ou validation externe indépendante n'a été évaluée. Les annotations ne démontrent pas un diagnostic clinique. Une étude prospective indépendante serait nécessaire avant d'évaluer un usage médical.

## English

### Conclusion

Under the prespecified operational limit of at most one false alert per 24 eligible patient-hours, TLog detected `3/665` evaluable events; the linear-scale residual detected `1/665`. The sensitivity difference is **`+0.30` percentage points**, with a paired patient-bootstrap 95% percentile CI of **`[0.00, +0.76]` points**. The interval includes zero and event recall remains very low. Descriptive window-level PR-AUC is only `0.000259` higher for TLog than for the linear comparator, with paired CI `[−0.001722, +0.002487]`.

These data do not demonstrate clinical predictive utility. This analysis proposes no remedy and provides no evidence of treatment efficacy.

### 1. Population, data and denominators

- Source: PhysioNet [LTSTDB 1.0.0](https://www.physionet.org/content/ltstdb/1.0.0/), first `RECORDS` entry per patient (`n=80`). Annotation files follow the official [`tables`](https://www.physionet.org/content/ltstdb/1.0.0/tables/) and [`ANNOTATORS`](https://www.physionet.org/content/ltstdb/1.0.0/ANNOTATORS) codebook.
- The source manifest SHA-256 is `88b8c6d17451d758defb3355526430d607f0eeccf7fc9bb7dc992cde212c220e`; the `RECORDS` SHA-256 is `9b959ea7d31f4b14a28e8271ee4758ace6bcd436a8f044c912cbf232b5ba6ec7`. All `240/240` target `.hea/.atr/.sta` files matched the official manifest.
- Unioning annotations across leads gives `954` observable ischemic onsets. After the prediction schedule and RR quality gate, `665` events have at least one valid decision time in the prediction window. The other `289` onsets are not evaluable for sensitivity here.
- The quality gate retains `5,634/5,718` slots; `84` are removed for having fewer than `1,000` valid RR intervals. The analysis has `986` positive slots, `4,648` negative slots and `1,408.5` eligible patient-hours. `62` patients have an evaluable event, `17` have none and have valid windows, and one patient has no valid slot. All three models score `79` patients.
- `s2` and `s3` refer to two-lead and three-lead ECG acquisition configurations. They are not geographic centers or external cohorts.

### 2. Locked models and procedure

- Each window's features use past ECG only. The compared residuals are the TLog flow model and a linear-scale residual; `base` is the HRV/demographic model without those residuals.
- Thresholds are selected from inner patient-held-out predictions to maximize event sensitivity while allowing at most one false alert per 24 eligible hours. The five outer folds are patient-grouped. Alerts have a 60-minute refractory period and must precede an onset by 5 to 60 minutes.
- CIs are 95% percentile intervals from `5,000` paired patient resamples with replacement, seed `20261231`. All windows for each patient remain together. Models, thresholds and outer-fold predictions are not refit in each bootstrap draw, so these intervals describe patient-sampling uncertainty conditional on the obtained predictions. Median-lead CIs use only draws with at least one detected event. Valid-draw counts are recorded in the JSON.
- PR-AUC is calculated over windows and remains descriptive because repeated windows within a patient are dependent. Its interval resamples whole patients.

### 3. Outer-fold results

| Model | Detected / evaluable events | Event sensitivity (95% CI) | False alerts / 24 patient-hours (95% CI) | PPV (95% CI) |
|---|---:|---:|---:|---:|
| HRV/demographic base | `1 / 665` | `0.15%` (`0.00–0.53%`) | `0.153` (`0.000–0.384`) | `10.0%` (`0–25.0%`) |
| Linear residual | `1 / 665` | `0.15%` (`0.00–0.53%`) | `0.119` (`0.032–0.243`) | `12.5%` (`0–27.8%`) |
| TLog residual | `3 / 665` | `0.45%` (`0.00–1.02%`) | `0.222` (`0.051–0.447`) | `18.8%` (`0–40.0%`) |

| Model | Median lead time (minutes; 95% CI) | Window PR-AUC (95% CI) |
|---|---:|---:|
| HRV/demographic base | `37.97` (`37.97–37.97`) | `0.15934` (`0.12504–0.20208`) |
| Linear residual | `37.97` (`37.97–37.97`) | `0.15933` (`0.12501–0.20264`) |
| TLog residual | `28.40` (`26.33–37.97`) | `0.15959` (`0.12478–0.20341`) |

| Paired TLog − linear contrast | Observed difference | Patient-bootstrap 95% CI |
|---|---:|---:|
| Event sensitivity | `+0.30` percentage points | `0.00 to +0.76` points |
| False alerts / 24 patient-hours | `+0.102` | `0.000 to +0.229` |
| PPV | `+6.25` points | `−6.25 to +36.36` points |
| Median lead time | `−9.57` min | `−11.63 to 0.00` min |
| Descriptive PR-AUC | `+0.000259` | `−0.001722 to +0.002487` |

The TLog threshold produces more false alerts than the linear threshold (`13` versus `7`) and still detects only `3` events. Its point improvements in sensitivity and PPV rely on two extra events. TLog PR-AUC (`0.15959`) is close to the window prevalence (`986/5,634 = 17.5%`), and the paired PR-AUC contrast includes zero. The observed model differences remain compatible with no improvement.

### 4. Reproducibility

- Code: [`run_h2_ltstdb_timed_st.py`](run_h2_ltstdb_timed_st.py).
- Aggregate outputs: [`h2_ltstdb_timed_st_summary.json`](results/h2_ltstdb_timed_st_summary.json), [`h2_ltstdb_timed_st_feasibility.json`](results/h2_ltstdb_timed_st_feasibility.json) and [`h2_ltstdb_timed_st_by_configuration.csv`](results/h2_ltstdb_timed_st_by_configuration.csv). [`STAGE_C_SHA256SUMS_v2.24.0.txt`](../STAGE_C_SHA256SUMS_v2.24.0.txt) fixes the final file hashes.
- Local versions: Python `3.11.9`, pandas `2.3.3`, NumPy `2.4.6`, SciPy `1.17.1` and WFDB-Python `7.2.0`. The aggregate JSON records Python as `major.minor` (`3.11`) for cross-platform parity; each job log keeps the exact patch version.
- Source files are fetched on demand and rechecked by SHA-256. They remain in Git-ignored `inputs_stage_b/`. The three published outputs contain no ECG traces, per-window RR series or patient-window predictions.
- Local tests pass `45/45`. Stage C CI recomputes the three outputs on Linux and Windows; categorical and integer fields are exact, and floats use the repository verifier (`rel ≤ 10⁻⁷` or `abs ≤ 10⁻⁸`).

To reproduce on Linux/macOS:

```bash
python3 -m venv .venv
.venv/bin/python -m pip install -r requirements.txt
.venv/bin/python -m pip install -e ".[h2]"
.venv/bin/python study_c/run_h2_ltstdb_timed_st.py
.venv/bin/python scripts/verify_ci_contract.py --manifest STAGE_C_SHA256SUMS_v2.24.0.txt --target-dir study_c/results --label StageC
```

On Windows PowerShell, use `.venv\Scripts\python.exe` in place of `.venv/bin/python` and Windows path separators.

### 5. Scope and limitations

Plan r5 was fixed before `.sta` files were downloaded and decoded. Amendment r6 was written after the annotation feasibility gate and before model fitting; the ECG quality gate was also evaluated before fitting. However, LTSTDB and some `.cnt` summaries from the same database had already been analyzed in B2, so this is not an independent prospective preregistration. Outer folds are internal to this same database, which was selected to contain ST episodes; no unselected hospital cohort, temporal validation or independent external validation was tested. The annotations do not establish a clinical diagnosis. Independent prospective data would be needed before assessing medical use.
