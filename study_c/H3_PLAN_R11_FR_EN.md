# H3 · Plan de calcul r11 / Computational plan

**FR.** Plan daté dans Git avant le premier calcul H3 de r11, sans préenregistrement externe. Données simulées uniquement. Deux questions distinctes sont posées. Peut-on retrouver les paramètres de la loi d’échelle dans des conditions contrôlées ? Quel est le coût de supposer que cette loi à l’instant 0 prédit aussi l’instant 1 ? Le moteur, les résultats et le protocole H2 restent figés.

**EN.** Git records this design before the first r11 H3 computation. There is no external preregistration. Synthetic data only. Can the scale parameters be recovered under controlled conditions? How much error does using the time-zero scale law to predict time one incur? The H2 engine, results and protocol stay fixed.

## 1. Identification / Identification

- FR. Ancre positive x à 16, sorties à 32 et 64, loi de Bernoulli du [cadre H3](H3_SCALE_VS_TIME_THEORY_v2.24.0.md). Ajuster par moindres carrés les deux coordonnées sur les mêmes lignes avec trois points initiaux. Conserver le domaine exact `0.001 ≤ s = β ≤ 5`, `1 ≤ R ≤ 2.5`, `β ≤ α = sR ≤ 2.5β`, `0.0001 ≤ a ≤ 20`. Contrôle séparé sans D avec `β = 0`, `k = α ∈ [−5,7.5]`. Ce dernier intervalle couvre les k possibles sur D dans [1,2].
- EN. Positive anchor x at 16, outputs at 32 and 64, [H3 Bernoulli flow](H3_SCALE_VS_TIME_THEORY_v2.24.0.md). Fit both coordinate systems by least squares on identical rows from three starting points. Preserve the exact coupled bounds above. The separate D-free control fixes β at zero and fits k over the full range possible for D in [1,2].
- FR. Sur 256 ancres uniformes dans [0,15 à 0,65], comparer cinq cas avec `s=0.8, R=1.9, a=1.2` sauf indication contraire. Même tirage d’ancres et du facteur uniforme z dans [−1,1]. D large = 1,5 + 0,45z. Réoptimiser s et a à chacune des 31 valeurs de R de 1 à 2,5 par pas de 0,05. Publier le coût quadratique moyen, le rang numérique et le conditionnement spectral de la jacobienne des résidus dans les deux coordonnées au même point. Ne pas interpréter un rapport α/β quand β est nul ou une estimation isolée en cas de rang déficient.
- EN. Use 256 common anchors uniform on [0.15,0.65] and shared uniform z on [−1,1]. Wide D is 1.5 + 0.45z. Use the parameters above unless specified. Refit s and a at each of 31 grid values of R from 1 to 2.5 in steps of 0.05. Report MSE, numerical rank and spectral condition of the residual Jacobian in both coordinates at the same point. Do not interpret individual parameter estimates under rank deficiency or α/β at β zero.

| Case | D | Generator | Observation |
|---|---|---|---|
| wide | wide | nominal | exact |
| narrow | 1.5 + 0.001z | nominal | exact |
| constant | 1.5 | nominal | exact |
| boundary | wide | R = 2.9 | exact |
| noisy | wide | nominal | add iid N(0,0.01²) to both outputs |

## 2. Reconstruction et prévision / Reconstruction and forecasting

**FR.** Graine racine 20270101, générateur PCG64. Pour chaque scénario, trois lots indépendants de 2 048 trajectoires chacun. Le premier ajuste les modèles d’échelle à t=0. Le second ajuste les régressions temporelles. Le troisième est réservé à l’évaluation. Une trajectoire fournit une origine de prévision, un historique de quatre instants (−3 à 0) et une cible à +1. Aucune sélection sur le test. Les volets partagent les mêmes cas évaluables, sans imputation. Cible à chaque instant égale aux deux sorties observées. Tous les comparateurs d’une tâche ont accès au même calendrier.

**EN.** Root seed 20270101, PCG64. Three independent sets of 2,048 paths per scenario. Use the first for scale fitting at t=0, the second for time regression, the third exclusively for evaluation. Each path contributes one forecast origin, four history points (−3 through 0) and one target at +1. No test selection. Use common complete cases without imputation. Each target is the pair of observed outputs. All comparisons use the same decision times.

**Générateurs / Generators.** `x₀ ~ U[0.22,0.58]`, `D ~ U[1.05,1.95]` fixed within path. Nominal parameters as above. Independent draws across paths. Measurements of x and D are exact. Noise where specified is independent N(0,0.02²) on each observed output at each time. Shocks and slopes are unobserved.

| Scenario | Changes from stationary nominal flow |
|---|---|
| stationary | Constant x, exact outputs |
| drift | x(t) = x₀ + vt with v uniform on [−0.04,0.04] |
| break | Same history as stationary, x(1) = x₀ ± 0.14 with an independent fair sign |
| noise | Constant x, noisy outputs |
| missing | Drift and noisy outputs, independently mask each historical time with probability 0.15 |
| no_D | Constant x, k = 0.32 independent of D, noisy outputs |
| off_flow | Constant x, noisy affine outputs (0.08 + 0.8x − 0.04D, 0.15 + 0.5x + 0.03D) |

**FR.** Comparer la reconstruction instantanée par flot contraint, flot sans D et régression linéaire (OLS) sur D et x. En prévision, comparer les deux flots figés, la persistance des sorties, l’OLS direct sur D et x actuels, l’OLS sur historique (D, quatre ancres et huit sorties passées ou présentes) et le même OLS enrichi des deux sorties du flot à t=0. Publier les deux échelles séparément et ensemble, les effectifs et tous échecs. Une absence de solution valide arrête la production. Critère principal par scénario, RMSE future du flot figé moins celle de la persistance. Contrastes secondaires, flot moins OLS à entrées identiques et OLS enrichi moins OLS historique. Les erreurs négatives de contraste favorisent le premier modèle cité.

**EN.** At t=0 compare the bounded flow, D-free flow and linear regression (OLS) on D and x. For +1 compare both frozen flows, persistence of the outputs, direct OLS on current D and x, history OLS (D, four anchors and eight past or current outputs), and the same history OLS augmented by the two t=0 flow estimates. Report individual and joint scale RMSE, counts and failures. Stop if no valid solution is available. Primary contrast within each scenario is future frozen flow RMSE minus persistence RMSE. Secondary contrasts compare flow with same-input OLS and augmented with plain history OLS. Negative differences favor the first model.

**FR / EN.** RMSE conjointe / joint RMSE = `sqrt(mean(error²))` over paths and both scales. IC descriptifs / descriptive intervals = paired percentile bootstrap, 2,000 test-path resamples, 2.5% and 97.5% quantiles. Conditional on fitted models. No adjustment for multiplicity. No clinical inference. A result on the generating family does not establish transfer.
