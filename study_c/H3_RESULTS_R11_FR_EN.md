# H3 · r11 | De l’échelle au temps / From scale to time

[Plan publié avant calcul / Plan before computation](https://github.com/FindPrint/tlog-scientific-v2.18/blob/6466c642404904d643e229e81dd7e801644b5700/study_c/H3_PLAN_R11_FR_EN.md) · [Preuve / Proof](H3_PROOF_R11_FR_EN.md) · [English](#english) · [Reproduction / Reproduction](#reproduction)

**Simulation uniquement.** Le flot retrouve les sorties à d’autres échelles lorsque le générateur suit sa loi. Il lui manque une équation pour prévoir l’évolution de l’ancre dans le temps. Dans les trois scénarios sans bruit de mesure, l’utiliser tel quel pour prévoir le futur revient à répéter la dernière observation.

**Synthetic data only.** The flow recovers other scales when the generator follows its law. Forecasting requires additional information about how the anchor evolves over time. Across the three scenarios without measurement noise, carrying the flow forward reproduces the last observation.

![Écarts de RMSE future et profils de coût / Future RMSE differences and cost profiles](design_artifacts/h3_r11.png)

## Tableaux communs / Shared tables

**1 · Prévision à +1 / One-step forecast.** RMSE conjointe des échelles 32 et 64. Plus bas est meilleur. / Joint RMSE over scales 32 and 64. Lower is better. Δ = flow − persistence. Bootstrap 95 %, 2 000 tirages appariés / 2,000 paired draws. ≈0 = |value| < 10⁻¹².

| Scénario / Scenario | Test n | Flot / Flow | Persistance | Δ [95%] | OLS (D,x) | OLS historique / History | Historique + flot / History + flow |
|---|---:|---:|---:|---:|---:|---:|---:|
| Stable / stationary | 2048 | ≈0 | 0 | ≈0 [≈0, ≈0] | 0.009933 | ≈0 | ≈0 |
| Dérive / drift | 2048 | 0.014259 | 0.014259 | ≈0 [≈0, ≈0] | 0.017476 | 0.000004 | 0.000004 |
| Rupture / break | 2048 | 0.086044 | 0.086044 | ≈0 [≈0, ≈0] | 0.086685 | 0.085832 | 0.085832 |
| Bruit / noise | 2048 | 0.020140 | 0.028187 | −0.008047 [−0.008597, −0.007533] | 0.022515 | 0.021043 | 0.020225 |
| Dérive, bruit, manquants / missing | 1109 | 0.024947 | 0.031663 | −0.006716 [−0.007414, −0.006025] | 0.027155 | 0.021965 | 0.020495 |
| Sans effet de D / no_D | 2048 | 0.025214 | 0.028187 | −0.002973 [−0.003645, −0.002299] | 0.020830 | 0.020657 | 0.020310 |
| Hors modèle / off_flow | 2048 | 0.047417 | 0.028187 | +0.019230 [+0.018312, +0.020189] | 0.020155 | 0.020212 | 0.020217 |

**2 · Reconstruction à t = 0 / Same-time reconstruction.** Les trois scénarios exacts ont les mêmes valeurs à t = 0. / All three noiseless scenarios share the same t = 0 values.

| Scénario / Scenario | Flot / Flow | Sans D / D-free | OLS (D,x) |
|---|---:|---:|---:|
| stationary, drift, break | ≈0 | 0.061327 | 0.009924 |
| noise | 0.019898 | 0.064690 | 0.022284 |
| missing | 0.019652 | 0.063972 | 0.021878 |
| no_D | 0.024970 | 0.019895 | 0.020502 |
| off_flow | 0.046760 | 0.041202 | 0.019917 |

**3 · Identification.** Rang et conditionnement spectral κ₂ de la jacobienne au point générateur avec les unités du plan. Pour « boundary », le générateur est hors domaine. / Rank and spectral condition κ₂ of the Jacobian at the generating point in the original units. The boundary generator lies outside the fitted domain.

| Cas / Case | Rang / Rank | κ₂ (s,R,a) | κ₂ (α,β,a) | R ajusté / fitted R (s,R,a) | MSE (s,R,a) |
|---|---:|---:|---:|---:|---:|
| wide | 3 | 11.83 | 22.83 | 1.90000 | <10⁻²⁸ |
| narrow | 3 | 1810.49 | 5496.95 | 1.90000 | <10⁻²⁸ |
| constant | 2 | ∞ | ∞ | indéterminé / unidentified | <10⁻²⁸ |
| boundary | 3 | 15.17 | 20.74 | 2.50000 | 0.001148 |
| noisy | 3 | 11.83 | 22.83 | 1.91156 | 0.00008821 |

## Français

### Ce qui est démontré

Pour une ancre positive à l’échelle 16, la loi fixe les sorties aux échelles 32 et 64 au même instant. La [preuve](H3_PROOF_R11_FR_EN.md) construit deux solutions de classe C² partageant les mêmes coefficients et tout le passé à toutes les échelles. Au point futur choisi, elles donnent 1/2 et 1/3. Le meilleur compromis déterministe est 5/12, avec une erreur absolue de pire cas de 1/12 sur cette paire. Cette borne porte sur le contre-exemple, indépendamment des simulations.

Le changement de coordonnées conserve le modèle si β = s et β ≤ α ≤ 2,5β. Il conserve aussi la frontière supérieure. Quand R vrai vaut 2,9, les deux ajustements s’arrêtent à 2,5. Les prédictions des deux solveurs diffèrent d’au plus 9,24 × 10⁻⁹ dans les cinq cas de référence. Sous faible dispersion de D, les deux estimations de s diffèrent pourtant d’environ 1,6 × 10⁻⁵. La précision des sorties peut donc masquer l’instabilité des paramètres. Avec D = 1,5, toute paire admissible telle que s(R − 1,5) = 0,32 et a = 1,2 donne exactement les mêmes sorties. Le profil est plat à l’arrondi près de R = 1,60 à 2,50 sur la grille. La colonne κ₂ vaut alors l’infini, codé `null` dans le JSON. Le contrôle sans D autorise β = 0 et k libre. Dans ce contrôle, R est indéfini.

### Ce qui dépend des simulations

- **Dérive et rupture.** La reconstruction à t = 0 est exacte aux arrondis près. L’OLS historique bénéficie de la pente observable en dérive. En rupture, le signe du choc est indépendant de tout le passé. Une erreur future élevée reste compatible avec une loi d’échelle exacte.
- **Bruit de mesure.** Les entrées D et x sont exactes. Le flot peut éviter de recopier le bruit de la dernière sortie. Le gain contre la persistance est compatible avec ce débruitage. Une perturbation des entrées ou des données manquantes liées à l’état modifierait la question.
- **Contrôles défavorables.** Sans effet de D, le flot contraint bat la persistance mais perd contre l’OLS direct et le contrôle sans D (RMSE future 0,020137). Hors modèle, l’OLS direct fait mieux que le flot de 0,027262. Ces expériences écartent une lecture universelle du gain.
- **Piste à évaluer.** Ajouter les deux sorties calculées à l’historique réduit l’erreur de 0,000818 sous bruit et de 0,001470 avec dérive, bruit et valeurs manquantes. Le gain existe aussi sans effet de D (0,000347). Ces variables sont des transformations non linéaires des entrées, ajustées sur un lot supplémentaire. Une prochaine étude devrait comparer, à données de calibration identiques, une régression flexible sans flot et une prévision explicite de l’ancre suivie du flot. Réserver de nouvelles familles de trajectoires et perturber aussi x et D.

### Portée

Le plan a été publié dans Git avant le premier calcul, sans préenregistrement externe. Chaque scénario emploie trois lots indépendants de 2 048 trajectoires. Les tirages de base sont partagés entre scénarios pour apparier les conditions. Les 43 008 trajectoires générées sur l’ensemble des scénarios ne constituent donc pas 43 008 observations indépendantes. Les cas complets du scénario manquant sont 1 084, 1 116 et 1 109. La cible future du test ne participe à aucun ajustement. Les intervalles descriptifs rééchantillonnent les trajectoires de test entières, conditionnellement aux modèles ajustés, sans correction de multiplicité ni répétition de l’apprentissage. Les 14 écarts au contrôle sans D sont des diagnostics supplémentaires. Les différences d’arrondi, même si leur intervalle exclut zéro, n’ont aucune portée pratique.

**H1 et H2.** [H1](H1_PRODIGE24_FEASIBILITY_R11_FR_EN.md) reste au stade de l’inventaire de faisabilité. Pour [H2](H2_AUDIT_R10_FR_EN.md), les 391 premiers débuts distincts dépendent du calendrier de 15 minutes, de l’horizon (t+5, t+60] minutes et de la règle du premier début admissible. L’espacement imposé de 60 minutes assure des horizons disjoints et retire 62 possibilités supplémentaires, d’où le plafond de 329/665 avec connaissance du futur. L’audit r10 hérite du chemin `src/` par l’import du moteur. Le code, les sorties et les règles H2 restent inchangés. Aucune conclusion clinique ou thérapeutique ne découle de H3.

## English

### What is proved

Given a positive anchor at scale 16, the scale law determines outputs at 32 and 64 at the same time. The [proof](H3_PROOF_R11_FR_EN.md) constructs two C² solutions sharing their coefficients and their entire past at every scale. At a particular future point they give 1/2 and 1/3. The best deterministic compromise is 5/12, with worst-case absolute error 1/12 over this pair. This bound concerns the counterexample independently of the simulation results.

The change of variables preserves the model when β = s and β ≤ α ≤ 2.5β. It also preserves the upper boundary. With true R = 2.9, both fits stop at 2.5. The largest absolute output gap between the solvers across the five reference cases is below 9.24 × 10⁻⁹. With narrow D, the two estimates of s nevertheless differ by about 1.6 × 10⁻⁵. Accurate outputs can mask unstable parameters. For constant D = 1.5, all feasible pairs satisfying s(R − 1.5) = 0.32 with a = 1.2 give identical outputs. The grid profile is flat to numerical precision from R = 1.60 through 2.50. Its infinite condition number is encoded as `null` in JSON. The D-free control allows β = 0 and free k, with R undefined.

### What depends on the simulations

- **Drift and break.** Reconstruction at time zero is exact up to rounding. History OLS benefits from the observable slope under drift. In the break scenario the sign of the shock is independent of the entire history. High forecast error can coexist with an exact scale law.
- **Measurement noise.** Inputs D and x are exact. The flow can avoid copying noise from the most recent observation. This denoising mechanism can explain gains over persistence. Noisy inputs or state-dependent missingness would change the question.
- **Adverse controls.** With no D effect, the constrained flow beats persistence but loses to direct OLS and the D-free control (future RMSE 0.020137). Off-flow, direct OLS outperforms the flow by 0.027262. These gains do not generalise across generators.
- **Research direction.** Adding two computed outputs to the history reduces error by 0.000818 under noise and 0.001470 with drift, noise and missingness. A gain also occurs without any D effect (0.000347). These features are nonlinear transformations of existing inputs fitted on an extra calibration set. A future study should give all methods the same calibration data, include a flexible regression without flow, forecast the anchor explicitly before applying the flow, reserve new trajectory families and perturb both x and D.

### Scope

The plan was published in Git before the first calculation, without external preregistration. Each scenario uses three independent lots of 2,048 paths. Matched scenarios share base draws. This induces dependence across the 43,008 generated paths. The missing scenario retains 1,084, 1,116 and 1,109 complete paths. No test-set future target enters fitting. Descriptive intervals resample whole test paths conditional on the fitted models, without multiplicity adjustment or refitting. The 14 contrasts against the D-free control are additional diagnostics. Roundoff differences have no practical meaning even when their intervals exclude zero.

**H1 and H2.** [H1](H1_PRODIGE24_FEASIBILITY_R11_FR_EN.md) remains a feasibility assessment. For [H2](H2_AUDIT_R10_FR_EN.md#english), the 391 distinct earliest onsets reflect the 15-minute grid, the (t+5, t+60] minute horizon and the first-eligible-onset rule. The 60-minute spacing keeps horizons disjoint and costs 62 additional opportunities, yielding an oracle ceiling of 329/665. The r10 audit obtains the `src/` path through the engine import. H2 code, results and rules are unchanged. H3 provides no clinical or therapeutic evidence.

## Reproduction

Depuis la racine, Python 3.11 dans un environnement isolé / From the repository root with Python 3.11 in an isolated environment.

```bash
python -m pip install -r requirements.txt
python -B study_c/run_h3_synthetic.py --check
python -B -m pytest -q tests/test_h3_synthetic.py
```

**FR.** Versions locales des calculs de référence — Python 3.11.9, NumPy 2.4.6, SciPy 1.17.1 et pandas 2.3.3. Le calcul H3 fonctionne hors ligne après installation. Le script utilise les moindres carrés bornés en (s,R,a), SLSQP sous contraintes en (α,β,a) et une régression avec constante par SVD (seuil relatif 10⁻¹⁰). Chacun des 184 ajustements non linéaires utilise trois départs. Aucun des 552 départs n’a échoué dans la référence. La convergence numérique ne garantit pas un minimum global. L’évaluation utilise la moyenne des erreurs au carré sur les deux échelles et toutes les trajectoires, puis la racine carrée.

**EN.** Local reference runs used Python 3.11.9, NumPy 2.4.6, SciPy 1.17.1 and pandas 2.3.3. H3 runs offline after installation. The script uses bounded least squares in (s,R,a), constrained SLSQP in (α,β,a) and OLS with intercept via SVD (relative cutoff 10⁻¹⁰). Each of the 184 nonlinear fits uses three starting points. None of the 552 starts failed in the reference. Numerical convergence cannot guarantee a global optimum. Joint RMSE takes the square root after averaging squared error over both scales and all paths.

| Fichier / File | Contenu / Contents |
|---|---|
| [h3_scale.py](h3_scale.py) · [run_h3_synthetic.py](run_h3_synthetic.py) · [tests](../tests/test_h3_synthetic.py) | Identification, simulation, bootstrap, contrôles / checks |
| [h3_summary.json](design_artifacts/h3_summary.json) | Paramètres, rangs, effectifs, échecs / parameters, ranks, counts, failures |
| [h3_profiles.csv](design_artifacts/h3_profiles.csv) | 5 × 31 coûts réoptimisés / refitted costs |
| [h3_metrics.csv](design_artifacts/h3_metrics.csv) | 63 lignes de RMSE par échelle et conjointes / per-scale and joint RMSE rows |
| [h3_contrasts.csv](design_artifacts/h3_contrasts.csv) | 42 différences appariées / paired differences |
| [plot_h3.py](plot_h3.py) | Figure facultative / optional figure · Matplotlib 3.11.2 · `python study_c/plot_h3.py` |

**FR.** `--check` recalcule dans un répertoire temporaire et compare les quatre sorties numériques. Les schémas et les valeurs discrètes doivent concorder. Pour les flottants, tolérance relative 10⁻⁷ ou absolue 10⁻⁸, portée à 10⁻¹³ en absolu pour les profils. `--write` remplace les références locales. La figure est illustrative. Seul son affichage applique un plancher à 10⁻¹².

**EN.** `--check` recomputes in a temporary directory and compares all four numerical outputs. Schemas and discrete values must agree. Floating-point tolerance is 10⁻⁷ relative or 10⁻⁸ absolute, with the absolute tolerance tightened to 10⁻¹³ for profiles. `--write` replaces local references. The figure applies a display-only floor of 10⁻¹² to profile costs.
