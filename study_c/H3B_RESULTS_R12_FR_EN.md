# H3b · r12 | Benchmark à budget égal / Matched-budget benchmark

[Plan publié avant le calcul / Plan published before computation](https://github.com/FindPrint/tlog-scientific-v2.18/blob/cf15672/study_c/H3B_PLAN_R12_FR_EN.md) · [English](#english) · [Reproduction](#reproduction)

**Conclusion synthétique.** L’extrapolation linéaire de l’ancre temporelle améliore la prévision sous dérive régulière. La même extrapolation échoue face à une rupture imprévisible. Avec budgets égaux, les petites améliorations de la régression enrichie par les sorties TLog sont presque entièrement retrouvées par une base polynomiale générique. Les erreurs de mesure sur les entrées x et D dégradent fortement le flot figé dans ces scénarios.

**Short result.** Linear temporal anchor extrapolation improves forecasts under regular drift. The same extrapolation cannot anticipate an unpredictable break. With matched training paths, a fixed generic polynomial basis recovers nearly all small gains from TLog features in history regression. Measurement error in x and D degrades the frozen flow in these scenarios.

![Comparaisons H3b / H3b comparisons](design_artifacts/h3b_r12.png)

## Résultats / Results

RMSE conjointe des sorties aux échelles 32 et 64, calculée sur les mêmes 4 096 trajectoires test par scénario. Plus bas est meilleur. La notation ≈0 regroupe les erreurs numériques sous 10⁻¹².

Joint RMSE of outputs at scales 32 and 64 on the same 4,096 test paths per scenario. Lower is better. ≈0 denotes numerical error below 10⁻¹².

| Scénario / Scenario | Persistance / Persistence | Flot figé / Frozen flow | Flot + ancre linéaire / Flow + linear anchor | Flot sans D / D-free flow | OLS(D,x) | Historique linéaire / Linear history | Historique polynôme / Polynomial history | Historique + TLog hors pli / History + out-of-fold TLog |
|---|---:|---:|---:|---:|---:|---:|---:|---:|
| stable | ≈0 | ≈0 | ≈0 | 0.061573 | 0.009885 | ≈0 | ≈0 | ≈0 |
| dérive / drift | 0.013977 | 0.013977 | ≈0 | 0.063034 | 0.017195 | 0.000004 | 0.000004 | 0.000004 |
| rupture / break | 0.086516 | 0.086516 | 0.086516 | 0.104292 | 0.086344 | 0.085621 | 0.085713 | 0.085621 |
| bruit de sortie / output noise | 0.028188 | 0.019948 | 0.019948 | 0.064560 | 0.022301 | 0.020756 | 0.019976 | 0.019964 |
| erreur sur x / x error | ≈0 | 0.011732 | 0.014265 | 0.062644 | 0.015034 | ≈0 | ≈0 | ≈0 |
| erreur sur D / D error | ≈0 | 0.021991 | 0.021991 | 0.061573 | 0.023852 | ≈0 | ≈0 | ≈0 |
| erreurs x et D / x and D errors | ≈0 | 0.024923 | 0.026211 | 0.062644 | 0.026364 | ≈0 | ≈0 | ≈0 |
| sans effet de D / no D effect | ≈0 | 0.015079 | 0.015079 | ≈0 | 0.004844 | ≈0 | ≈0 | ≈0 |
| hors flot / off-flow | ≈0 | 0.042422 | 0.042422 | 0.036192 | ≈0 | ≈0 | ≈0 | ≈0 |

### Contrastes appariés / Paired contrasts

Les nombres négatifs favorisent le premier modèle du contraste. Les intervalles sont des IC percentile descriptifs à 95 %, obtenus par 2 000 rééchantillonnages appariés des trajectoires test.

Negative values favor the first model in each contrast. Intervals are descriptive 95% paired percentile bootstrap intervals over 2,000 resamples of test trajectories.

| Scénario / Scenario | Contraste / Contrast | Δ RMSE [IC 95 % / 95% CI] |
|---|---|---:|
| Dérive / Drift | Flot + ancre linéaire − flot figé / Flow + anchor − frozen | −0.013977 [−0.014206; −0.013740] |
| Rupture / Break | Flot + ancre linéaire − flot figé / Flow + anchor − frozen | ≈0 [arrondi numérique / rounding] |
| Bruit de sortie / Output noise | Flot figé − persistance / Frozen flow − persistence | −0.008240 [−0.008632; −0.007865] |
| Erreur sur x / x error | Flot figé − persistance / Frozen flow − persistence | +0.011732 [+0.011435; +0.012027] |
| Erreur sur D / D error | Flot figé − persistance / Frozen flow − persistence | +0.021991 [+0.021483; +0.022522] |
| Erreurs x et D / x and D errors | Flot figé − persistance / Frozen flow − persistence | +0.024923 [+0.024333; +0.025458] |
| Sans effet de D / No D effect | Flot figé − flot sans D / Frozen flow − D-free flow | +0.015079 [+0.014836; +0.015309] |
| Bruit de sortie / Output noise | Historique + TLog − historique polynômial / History + TLog − polynomial history | −0.000011 [−0.000026; +0.000004] |
| Bruit de sortie / Output noise | Historique polynômial − historique linéaire / Polynomial history − linear history | −0.000781 [−0.000907; −0.000660] |

Sous bruit sur les sorties, le flot seul réduit la RMSE face à la persistance. Les trois régressions historiques partagent les mêmes `14` colonnes (constante incluse) : `history_linear` (`14`), `history_poly3` (`21` = `14 + 7` termes polynomiaux) et `history_flow` (`16` = `14 + 2` termes TLog hors pli). Il s’agit de **deux enrichissements alternatifs** du même historique linéaire ; aucun modèle n’ajoute TLog par-dessus la base polynomiale. À historique identique, la différence de RMSE entre l’enrichissement par TLog et l’enrichissement polynomial est de `−0,000011` (IC à 95 % de `−0,000026` à `+0,000004`, incluant zéro). Cette comparaison ne mesure **pas** le gain d’ajouter TLog au modèle polynomial (une comparaison à `23` colonnes `history_poly3_flow` relèverait d’une analyse distincte préspécifiée).

With output noise, the flow alone reduces RMSE relative to persistence. The three history regressions share the same `14` columns (intercept included): `history_linear` (`14`), `history_poly3` (`21` = `14 + 7` polynomial terms), and `history_flow` (`16` = `14 + 2` out-of-fold TLog terms). These are **two alternative augmentations** of the same linear history; neither model adds TLog on top of the polynomial basis. Given the same history, the RMSE difference between TLog and polynomial augmentation was `−0.000011` (95% CI `−0.000026` to `+0.000004`, containing zero). This comparison does **not** estimate the gain from adding TLog to the polynomial model (a `23`-column `history_poly3_flow` comparator would require a separate prespecified analysis).

### Entrées bruitées et limites de l’ancre / Noisy inputs and anchor limits

Les conditions d’erreur sur x et D conservent un état latent stationnaire et des sorties observées exactes. Par construction, les sorties à t=0 sont donc les mêmes qu’à t=+1. La persistance a une RMSE nulle. Le flot reçoit des entrées perturbées et produit une erreur de 0,0117 à 0,0249. Ces contrôles isolent l’effet d’erreurs d’entrée. Ils favorisent une référence facile parce que la cible demeure stationnaire et parfaitement observée.

Input-error conditions retain a stationary latent state and exact output measurements. By construction, outputs at time zero equal those at time +1. Persistence has zero RMSE. The flow receives perturbed inputs and incurs RMSE from 0.0117 to 0.0249. These controls isolate input error, while providing an easy comparator because the target is stationary and measured without output noise.

Dans la dérive régulière, les quatre ancres passées déterminent exactement la tendance linéaire. L’ancre extrapolée puis passée au flot retrouve les deux sorties futures à l’arrondi près. Lors d’une rupture, le changement de l’ancre à +1 est tiré indépendamment du passé. L’extrapolation ne peut le prévoir.

Under regular drift, the four historical anchors determine the linear trend exactly. Extrapolating the anchor and applying the flow recovers both future outputs up to rounding. In the break scenario, the +1 anchor shock is drawn independently of the observed history and cannot be forecast from it.

### Coordonnées et diagnostics / Coordinates and diagnostics

| Cas / Case | κ₂(s,R,a) | κ₂(α,β,a) | κ₂ centrée / Centered κ₂ | max | prédiction originale − centrée | max absolute original − centered predictions |
|---|---:|---:|---:|---:|---:|
| stationnaire / stationary | 15.20 | 29.51 | 15.89 | 2.57×10⁻⁹ |
| bruit de sortie / output noise | 15.20 | 29.50 | 15.88 | 2.54×10⁻⁹ |
| erreur sur x / x error | 15.59 | 29.63 | 15.94 | 3.58×10⁻⁹ |
| erreur sur D / D error | 14.99 | 29.04 | 15.90 | 1.56×10⁻⁸ |
| erreurs x et D / x and D errors | 15.41 | 29.15 | 15.95 | 2.11×10⁻⁸ |
| sans effet de D / no D effect | 62.13 | 26.34 | 14.92 | 1.32×10⁻¹¹ |
| hors flot / off-flow | 50.83 | 25.19 | 14.22 | 2.22×10⁻⁹ |

Le centrage de D ramène κ₂ vers l’échelle de la paramétrisation s,R,a dans les cas nominaux. Les nombres du tableau portent sur la jacobienne des résidus au minimum ajusté, évaluée sur les 4 096 lignes d’apprentissage mesurées. Pour les générateurs no_D et off_flow, s diminue et R touche sa borne haute 2,5. Cette adaptation de la contrainte décrit l’ajustement numérique, elle ne prouve aucune loi en R. Les solutions originales et centrées concordent en sorties à moins de 2,12×10⁻⁸. Leur équivalence mathématique est exacte. Cet écart résiduel provient des optimiseurs numériques.

Centering D brings κ₂ close to the s,R,a coordinate scale in nominal cases. For the no_D and off_flow generators, s shrinks and R reaches its upper bound of 2.5. This describes optimizer behavior under the constraint and does not establish a law for R. The original and centered solutions agree in predictions within 2.12×10⁻⁸. Their mathematical equivalence is exact. Residual differences arise from numerical optimization.


## English

### Matched training budget

All fitted methods use the same 4,096 training trajectories and the same 4,096 held-out trajectories in each scenario. Each regression trains on the same +1 targets. Scale-law parameters are fitted from the time-zero observations on the training set. The additional flow features for history_flow are generated by four-fold out-of-fold calibration. A training path never helps fit the scale model that predicts its own added feature. No test target enters fitting, feature construction or model selection.

history_poly3 adds seven fixed nonlinear monomials in standardized measured D and the latest anchor. This gives a simple generic nonlinear comparator to the TLog features. It is not a universal function approximator and does not cover every possible model.

### Main result

The explicit anchor forecast helps under a linear drift because the anchor changes predictably. Its contrast against the frozen flow is −0.013977 [−0.014206, −0.013740]. It cannot anticipate the independent +1 shock in the break case.

Under output noise, `flow_frozen` improves on persistence by `0.008240`. As two alternative augmentations of the same `14`-column linear history (intercept included), `history_flow` (`16` columns) improves on `history_linear` (`14` columns) by `0.000792`, while `history_poly3` (`21` columns) improves on `history_linear` by `0.000781`. The direct `history_flow`-versus-`history_poly3` contrast is `−0.000011` `[−0.000026, +0.000004]`, which includes zero. This comparison does **not** test adding TLog features on top of `history_poly3` (a separate `23`-column `history_poly3_flow` model would need to be prespecified). Nearly all of the small gain over linear history is achieved by the fixed polynomial alternative alone.

In the x and D measurement-error scenarios, persistence is exact because the latent trajectory is stationary and output measurements have no noise. Frozen-flow errors increase from 0.0117 with error on x to 0.0220 with error on D and 0.0249 with errors on both. This isolates sensitivity to input measurement error. The stationary exact-output design creates an easy comparator and does not model noisy assays or drifting clinical measurements.

### Centering and optimization

For a nominal stationary generator, the spectral condition number is 29.51 in (α,β,a), 15.89 in centered (γ,β,a), and 15.20 in (s,R,a). The table reports residual Jacobians at the fitted minima over all 4,096 measured training rows. Under no_D and off_flow misspecification, s falls to about 0.11 and 0.14 and R reaches 2.5. These estimates describe boundary adaptation, not a discovery about an upper critical value. All 189 optimizer starts in the reference computation returned valid fits. The greatest test-output difference between fits in equivalent original and centered coordinates is 2.11×10⁻⁸.

### Scope

This is a synthetic method benchmark with nine predefined scenarios, 4,096 train and 4,096 test paths in each scenario, four folds and 2,000 paired bootstrap draws per contrast. Across scenarios the latent base draws are shared, so comparisons are matched and the scenarios are not independent replications. Intervals are conditional on the fitted models. There is no multiplicity correction or outer refitting.

This benchmark does not validate biomedical variables, diagnose disease, establish clinical use, support a treatment decision or identify a remedy. H1 feasibility and the external cohort are documented separately in [the pancreatic feasibility report](H1_PRODIGE24_FEASIBILITY_R11_FR_EN.md).

## Reproduction

From the repository root, with Python 3.11 and the scientific requirements installed:

```bash
python -B study_c/run_h3b_matched_benchmark.py --check
python -B -m pytest -q tests/test_h3b_matched.py
```

The figure is optional. To regenerate it, install the plotting dependency and run the plot script.

```bash
python -m pip install matplotlib==3.11.2
python -B study_c/plot_h3b.py
```

**FR.** Calcul local de référence : Python 3.11.9, NumPy 2.4.6, SciPy 1.17.1 et pandas 2.3.3. Le calcul est hors ligne. Aucune bibliothèque de simulation externe ni modèle de génération n’est nécessaire. Les ajustements utilisent les moindres carrés bornés et SLSQP, avec 189 départs au total, sans échec dans la référence. Les sorties sont agrégées par scénario et modèle. Le bootstrap rééchantillonne les trajectoires test entières.

**EN.** Local reference computation used Python 3.11.9, NumPy 2.4.6, SciPy 1.17.1 and pandas 2.3.3. The analysis runs offline and requires no external simulation library or generative model. Bounded least squares and SLSQP used 189 starts in total, all valid in the reference run. Outputs are aggregated by scenario and model. Bootstrap resamples whole test paths.

| Fichier / File | Contenu / Contents |
|---|---|
| [Plan H3b](H3B_PLAN_R12_FR_EN.md) | Design daté / dated design |
| [Code](run_h3b_matched_benchmark.py) · [Tests](../tests/test_h3b_matched.py) | Ajustements, OOF, modèles, bootstrap / fits, OOF, models, bootstrap |
| [Summary JSON](design_artifacts/h3b_summary.json) | Paramètres, rangs, conditionnements, échecs / parameters, ranks, conditions, failures |
| [RMSE CSV](design_artifacts/h3b_metrics.csv) | 72 lignes, 8 méthodes × 9 scénarios / 72 rows, 8 models × 9 scenarios |
| [Contrastes CSV](design_artifacts/h3b_contrasts.csv) | 72 différences appariées / paired differences |
| [Figure](design_artifacts/h3b_r12.png) · [Script graphique](plot_h3b.py) | Résumé visuel / visual summary |

La commande --check recalcule les trois fichiers dans un dossier temporaire et compare le schéma ainsi que les nombres avec la tolérance du vérificateur du dépôt. La figure facultative demande Matplotlib 3.11.2 et est construite à partir des CSV de référence.

The --check command recomputes the three files in a temporary directory and compares schemas and numeric values with the repository verifier’s tolerance. The optional figure needs Matplotlib 3.11.2 and is generated from the reference CSVs.
