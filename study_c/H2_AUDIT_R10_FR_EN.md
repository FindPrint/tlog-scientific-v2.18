# H2 · Audit de clôture / Closeout audit

**v2.24.0-protocol-draft-r10** · [Français](#français) · [English](#english) · [Code](audit_h2_ltstdb.py) · [JSON](design_artifacts/h2_r9_audit.json) · [Tests](../tests/test_h2_audit.py) · [Reproduction / Replay](#reproduction--replay)

## Français

**H2 se clôt sur un résultat exploratoire négatif.** Parmi 665 débuts d’épisodes ST évaluables, TLog en a détecté 3 (0,45 %) avec 13 fausses alertes. Le comparateur linéaire en a détecté 1 (0,15 %) avec 7 fausses alertes. L’écart de +0,30 point de sensibilité a un IC à 95 % de 0,00 à +0,76 point. Le bootstrap par patient reste conditionnel aux prédictions et seuils déjà obtenus. La contrainte de sélection des seuils était commune, les nombres de fausses alertes réalisés diffèrent. Ces observations ne démontrent ni avantage prédictif clinique ni efficacité thérapeutique. La cible est une annotation ECG. [Résultats r8](H2_LTSTDB_TIMED_ST_RESULTS_FR_EN_v2.24.0.md) · [Correctif r9](H2_R8_COUNTERREVIEW_FR_EN_v2.24.0.md) · [Résumé analysé](results/h2_ltstdb_timed_st_summary.json)

### Ce que le calendrier permet de détecter

Sur les 954 débuts observés après fusion des dérivations, 665 appartiennent à au moins un horizon admissible. C’est le dénominateur du rappel. Parmi les 986 créneaux positifs, 425 couvrent plusieurs débuts. Une alerte ne peut retenir que le premier début admissible. Avec les horizons disjoints imposés par H2, **391 débuts distincts** seulement arrivent au premier rang d’au moins un créneau. Les 274 autres ne peuvent donc jamais être appariés. L’espacement des alertes empêche ensuite d’atteindre simultanément 62 de ces 391 possibilités.

**Le maximum exact est 329/665 (49,47 %).** Il suppose de connaître les débuts futurs. Le dénominateur primaire reste 665. Cette limite structurelle laisse un écart considérable avec les trois détections de TLog. Le nombre 391 n’est pas extrapolable à une autre période réfractaire.

**Preuve.** Pour une personne, une alerte à `t` vise un début dans `(t + 5, t + 60]` minutes. Une nouvelle alerte à `t + 60` est permise. Les horizons de deux alertes compatibles sont disjoints. Chaque créneau positif choisi apporte donc une détection distincte et une alerte sur un créneau négatif ne peut améliorer le maximum. Pour les créneaux positifs triés `t₁,…,tₙ`, soit `j(i)` le nombre de créneaux antérieurs à une distance d’au moins 60 minutes de `tᵢ`. L’optimum sur les i premiers créneaux satisfait

```text
F(0) = 0
F(i) = max(F(i−1), 1 + F(j(i)))
```

Le premier terme ignore le créneau i. Le second le retient et considère seulement le préfixe compatible. La somme des optima individuels donne le plafond. Le calcul dynamique, la sélection gloutonne du premier créneau positif disponible et le moteur r9 recevant artificiellement les vraies étiquettes comme scores concordent pour chaque personne. Un test compare aussi le calcul à l’énumération exhaustive de petits calendriers.

### Pourquoi certains comptages diffèrent

Sur 80 dossiers, 79 fournissent des créneaux valides. Le filtre conserve 5 634 des 5 718 créneaux potentiels. Les lignes ci-dessous peuvent se recouper. La dernière colonne compte les fenêtres avec au moins un début admissible.

| Définition sur les 30 minutes précédant la décision | Fenêtres | Dont positives |
|---|---:|---:|
| Épisode ischémique commencé strictement avant la fenêtre et terminé dans celle-ci | 191 | 75 |
| Dont début censuré à gauche, règle stricte | 3 | 1 |
| Tout chevauchement ischémique de durée positive | 193 | 77 |
| Dont début censuré à gauche, durée positive | 5 | 3 |
| Épisode lié à la fréquence cardiaque (`rtst`), contact aux bornes inclus | 499 | 29 |
| Même épisode, durée de chevauchement strictement positive | 498 | 29 |
| Transition d’un intervalle RR valide à un intervalle rejeté | 3 504 | 646 |
| Paire de RR non contigus créée par le filtrage | 3 503 | 646 |
| Écart relatif absolu de RMSSD supérieur à 10 % | 71 | 14 |

Pour un épisode de bornes `a,b` et une fenêtre commençant à `L = t − 30`, la première règle est `a < L < b ≤ t`. La durée de chevauchement est positive si `max(a,L) < min(b,t)`. Deux fenêtres supplémentaires ont un début censuré représenté par `a = L = 0`. Le nombre 5 se rapporte donc aux 193 fenêtres. Un seul contact à une borne explique l’écart pour `rtst`.

Les battements sont sélectionnés dans `[L,t)`. Un rejet terminal peut produire une transition sans que deux RR éloignés soient rapprochés. Pour la RMSSD, on compare les différences successives après filtrage aux différences sur les seules paires initialement adjacentes et valides. L’écart signé vaut `(RMSSD_filtrée − RMSSD_contiguë) / RMSSD_contiguë`. Il est défini pour les 5 634 fenêtres. Au-delà de 10 % en valeur absolue, on observe 69 hausses et 2 baisses. L’effet sur les prédictions demanderait une nouvelle analyse.

### Écarts de formulation et limites

Le [plan r5](H2_LTSTDB_TIMED_ST_EPISODE_ANALYSIS_PLAN_FR_EN_v2.24.0.md) mentionne le « début combiné suivant » en français et un début admissible en anglais. Le code r9 vérifie la présence d’au moins un début dans `(t + 5, t + 60]`. Sur les 129 fenêtres avec un début pendant la garde `(t, t + 5]`, 77 contiennent aussi un début admissible ultérieur. Une lecture limitée au tout prochain début donnerait 909 fenêtres positives au lieu de 986. Cette différence de définition n’a servi à modifier aucun résultat.

Le [cahier des charges général H3, §3](H3_SCALE_VS_TIME_THEORY_v2.24.0.md) proposait d’exclure tout épisode chevauchant le passé et d’inclure un comparateur de persistance. Le plan H2 spécifique exclut les épisodes actifs à `t` ou commencés récemment et spécifie trois modèles sans persistance. Les 193 chevauchements illustrent la portée de cette différence. Une information post-épisode dans le passé peut influencer les variables, sans démontrer de fuite depuis le futur.

### Diagnostics des cinq plis

Corrélations de Pearson calculées à partir du résumé r9. Chaque pli a le même poids. La première prévalence donne le même poids à chaque patient d’entraînement. La seconde donne le même poids à chaque fenêtre de test.

| Modèle | Prévalence d’entraînement et score moyen de test | Prévalence de test et score moyen de test |
|---|---:|---:|
| Base | +0,9023 | −0,8829 |
| Linéaire | +0,8994 | −0,8817 |
| TLog | +0,8976 | −0,8796 |

Il s’agit d’une validation à cinq plis groupés par patient. Les ensembles d’entraînement se recouvrent et les scores proviennent de modèles différents. Cinq points décrivent une association. Ils ne suffisent à établir ni biais causal, ni paradoxe de Simpson, ni gain clinique.

La borne `R = 2,5` est active à `10⁻⁸` près dans les 5 ajustements finaux et les 20 ajustements croisés associés aux prédictions externes. Les ajustements internes réservés au choix des seuils ne sont pas inclus dans ces 25 diagnostics. La RMSE pondérée d’entraînement de TLog dépasse la linéaire dans 25/25 ajustements sur `u(32)` et 18/25 sur `u(64)`, dont 5/5 et 4/5 ajustements finaux. L’atteinte de la borne justifie d’étudier l’identifiabilité. La convergence numérique seule ne la garantit pas. Le [correctif a1ab37f](https://github.com/FindPrint/tlog-scientific-v2.18/commit/a1ab37f4b5e8b613b05522d92278d07c6f15d8ef) a supprimé les deux champs `optimizer_cost` et `optimizer_optimality`. Le défaut de parité concernait le second.

## English

**H2 closes with a negative exploratory result.** Among 665 evaluable ST episode onsets, TLog detected 3 (0.45%) with 13 false alerts. The linear comparator detected 1 (0.15%) with 7 false alerts. The sensitivity difference was +0.30 percentage points, with a 95% interval from 0.00 to +0.76 points. The patient bootstrap conditions on the predictions and thresholds already obtained. The same ceiling applied during threshold selection, but realized false alert counts differed. These findings establish neither clinical predictive benefit nor treatment efficacy. The outcome is an ECG annotation. [r8 results](H2_LTSTDB_TIMED_ST_RESULTS_FR_EN_v2.24.0.md#english) · [r9 correction](H2_R8_COUNTERREVIEW_FR_EN_v2.24.0.md#english) · [Summary](results/h2_ltstdb_timed_st_summary.json)

### What the schedule can detect

After merging across leads, 665 of 954 observed onsets fall in at least one eligible prediction horizon. These 665 define the sensitivity denominator. Among 986 positive slots, 425 cover several onsets. An alert can match only the first eligible onset. Under the disjoint horizons imposed by H2, only **391 distinct onsets** come first in at least one slot. The other 274 cannot be matched. The minimum separation between alerts further reduces the maximum by 62.

**The exact maximum is 329/665 (49.47%).** This assumes perfect foresight. The primary denominator remains 665. The ceiling leaves a substantial gap to the three detections made by TLog. The count of 391 does not generalize to a different refractory period.

**Proof.** For one patient, an alert at `t` targets an onset in `(t + 5, t + 60]` minutes. An alert at exactly `t + 60` is allowed. Compatible alerts have disjoint horizons. Each selected positive slot therefore contributes a distinct detection. Choosing a negative slot cannot improve the maximum. For sorted positive slots `t₁,…,tₙ`, let `j(i)` count earlier slots at least 60 minutes before `tᵢ`. The optimum on the first i slots satisfies

```text
F(0) = 0
F(i) = max(F(i−1), 1 + F(j(i)))
```

The first term skips slot i. The second takes it and considers only the compatible prefix. Sum the patient optima. Dynamic programming, the greedy earliest available positive slot, and the r9 alarm engine fed the true labels as artificial scores agree for every patient. A synthetic test also checks exhaustive enumeration of small schedules.

### Why some counts differ

Of 80 records, 79 contribute valid slots. The quality gate retains 5,634 of 5,718 potential slots. Rows can overlap. The last column counts windows with at least one eligible future onset.

| Definition over the preceding 30 minutes | Windows | Positive windows |
|---|---:|---:|
| Ischemic episode starting strictly before the window and ending within it | 191 | 75 |
| Of which left censored, strict rule | 3 | 1 |
| Any positive duration of ischemic overlap | 193 | 77 |
| Of which left censored, positive duration | 5 | 3 |
| Rate-related episode (`rtst`), including endpoint contact | 499 | 29 |
| Same type of episode, positive overlap duration | 498 | 29 |
| Transition from a valid RR interval to a rejected one | 3,504 | 646 |
| Nonadjacent RR intervals paired by filtering | 3,503 | 646 |
| Absolute relative change in RMSSD above 10% | 71 | 14 |

For episode endpoints `a,b` and window start `L = t − 30`, the strict rule is `a < L < b ≤ t`. Positive overlap requires `max(a,L) < min(b,t)`. Two additional windows have a censored start represented by `a = L = 0`. The five left-censored windows thus belong to the set of 193. A single endpoint contact explains the difference for `rtst`.

Beat times come from `[L,t)`. A final rejection can produce a transition without joining distant RR intervals. For RMSSD, compare successive differences after filtering with differences between originally adjacent valid pairs only. The signed change is `(filtered RMSSD − contiguous RMSSD) / contiguous RMSSD`. All 5,634 windows had defined changes. Of the 71 above 10% in absolute value, 69 increased and 2 decreased. Effects on predictions would require a separate analysis.

### Wording and scope

The French [r5 plan](H2_LTSTDB_TIMED_ST_EPISODE_ANALYSIS_PLAN_FR_EN_v2.24.0.md) refers to the next combined onset. The English text allows an onset in the eligible horizon. The r9 code accepts any onset in `(t + 5, t + 60]`. Of 129 windows with an onset during the guard `(t, t + 5]`, 77 also contain a later eligible onset. Restricting the label to the very next chronological onset would yield 909 positive windows instead of 986. All reported model results retain the original definition.

The [general H3 specification, §3](H3_SCALE_VS_TIME_THEORY_v2.24.0.md) proposed excluding any episode overlapping the past window and including a persistence comparator. The specific H2 plan excludes active episodes at `t` or recent starts and specifies three models without persistence. The 193 overlapping windows illustrate the difference. Post-episode information could influence features without implying leakage from the future.

### Five-fold diagnostics

Pearson correlations from the r9 summary give equal weight to each fold. Training prevalence weights each patient equally. Test prevalence weights each window equally.

| Model | Training prevalence vs mean test score | Test prevalence vs mean test score |
|---|---:|---:|
| Base | +0.9023 | −0.8829 |
| Linear | +0.8994 | −0.8817 |
| TLog | +0.8976 | −0.8796 |

Five folds group windows by patient. Training sets overlap and different models generate the fold scores. Five points describe an association. They cannot establish causal bias, Simpson’s paradox or a clinical gain.

The upper bound on `R = 2.5` is active within `10⁻⁸` in the 5 final fits and 20 cross-fits associated with outer predictions. The 25 diagnostics exclude inner fits for threshold selection. TLog’s weighted training RMSE exceeds the linear comparator in 25/25 fits for `u(32)` and 18/25 for `u(64)`, including 5/5 and 4/5 final fits. The boundary warrants an identifiability study. Numerical convergence alone does not establish identifiability. [Commit a1ab37f](https://github.com/FindPrint/tlog-scientific-v2.18/commit/a1ab37f4b5e8b613b05522d92278d07c6f15d8ef) removed both `optimizer_cost` and `optimizer_optimality`. The parity failure concerned the latter.

## Reproduction / Replay

[PhysioNet LTSTDB 1.0.0](https://physionet.org/content/ltstdb/1.0.0/) · [Codebook](https://physionet.org/content/ltstdb/1.0.0/tables/) · [r6](H2_LTSTDB_PREMODEL_AMENDMENT_FR_EN_v2.24.0.md) · [r9 a1ab37f](https://github.com/FindPrint/tlog-scientific-v2.18/tree/v2.24.0-protocol-draft-r9) · [Stage C](../STAGE_C_SHA256SUMS_v2.24.0.txt)

**FR.** À la racine du dépôt r10, avec Python 3.11 et les dépendances H2, utiliser les trois commandes ci-dessous. Le script d’audit relit les 240 fichiers vérifiés du cache et le résumé Stage C. Il réutilise le décodeur, les critères de qualité et le moteur d’alerte r9. Les corrélations et les comparaisons d’ajustements proviennent du résumé. Il n’effectue aucun téléchargement, réajustement ou changement des fichiers d’étude. La première commande affiche le JSON agrégé. La deuxième exige sa concordance avec la référence, corrélations arrondies à six décimales. Toute donnée manquante ou altérée dans le cache entraîne un arrêt. Le contrôle Stage C vérifie séparément le résumé avant l’audit en CI.

**EN.** From the r10 repository root, use Python 3.11 with the H2 dependencies. The audit reads the 240 verified cached files and the Stage C summary. It reuses the r9 decoder, quality gates and alarm engine. Correlations and fit comparisons come from the summary. It performs no downloads, refits or writes to study files. The first command prints aggregate JSON. The second requires agreement with the reference, rounding correlations to six decimal places. Missing or corrupt cache inputs stop the audit. CI separately checks the Stage C summary before running the audit.

```text
python -B study_c/audit_h2_ltstdb.py
python -B study_c/audit_h2_ltstdb.py --check
python -m pytest -q
```

**Installation initiale / First run.** Dans un environnement virtuel vierge, les commandes suivantes installent les dépendances et exécutent l’analyse r9 avant l’audit. Cette étape utilise le réseau pour remplir le cache et recalcule les trois sorties de Stage C. / In a fresh virtual environment the following commands install dependencies, populate the cache over the network, recompute the three Stage C files and check them before the offline audit.

```text
python -m pip install -r requirements.txt
python -m pip install -e ".[h2]"
python study_c/run_h2_ltstdb_timed_st.py
python scripts/verify_ci_contract.py --manifest STAGE_C_SHA256SUMS_v2.24.0.txt --target-dir study_c/results --label StageC
python -B study_c/audit_h2_ltstdb.py --check
```

**Provenance.** Les définitions historiques sont issues du script de contre-revue fourni localement, `audit_h2_r8.py` (SHA-256 `982db8a575daafa6290303faf37dd866856f39d95b8d190ba529f27eebf6d3c8`). Le nouveau script autonome dans le dépôt ajoute les définitions alternatives, la programmation dynamique et la comparaison au moteur d’origine. / Historical definitions come from the reviewer’s local script identified above. The new repository script adds alternative definitions, dynamic programming and the comparison against the original matcher. Only repository code, the verified inputs and the aggregate summary are required.
