# H3b · Plan de benchmark équitable r12 / Matched-budget benchmark plan

**FR.** Ce plan a pour but d’être committé avant le premier calcul H3b. Il étend l’expérience synthétique H3 r11. Il n’est pas un préenregistrement externe. Aucune donnée clinique, aucun patient, aucun diagnostic et aucun traitement ne sont inclus. H2 et ses références restent figées.

**EN.** This plan is intended for Git publication before the first H3b computation. It extends the H3 r11 synthetic experiment. It is not externally preregistered. It includes no clinical data, patients, diagnoses or treatment. H2 and its references remain frozen.

## Question / Question

**FR.** Après égalisation des trajectoires disponibles à l’apprentissage et de la taille de calibration, quel gain subsiste lorsqu’un modèle temporel enrichit l’historique de sorties TLog ? Une base polynomiale générique obtient-elle les mêmes gains ? Que deviennent les résultats avec erreur de mesure sur l’ancre x ou D ? L’extrapolation explicite d’une ancre temporelle prédit-elle mieux que répéter son dernier état ?

**EN.** After matching training paths and calibration size, how much gain remains when time-history regression includes TLog outputs? Does a generic polynomial basis recover the same gains? What changes when the anchor x or D is measured with error? Can explicit anchor forecasting improve on carrying its last state forward?

## 1 · Trajectoires / Trajectories

- FR. Graine racine 20270102, PCG64. Dans chacun des neuf scénarios, N=4096 trajectoires d’apprentissage et N=4096 trajectoires test indépendantes. Les trajectoires test ne servent à aucune étape d’ajustement, de transformation ou de choix. Le partage des tirages latents entre scénarios apparie les conditions, il ne crée pas neuf ensembles indépendants.
- EN. Root seed 20270102, PCG64. Each of nine scenarios has N=4096 training paths and N=4096 independent test paths. Test trajectories are excluded from fitting, feature construction and model selection. Shared latent draws across scenarios create matched conditions, not nine independent datasets.
- x₀ is uniform on [0.22,0.58], D is uniform on [1.05,1.95], and both are held fixed over each path. Reference parameters are s=0.8, R=1.9 and a=1.2. Outputs at scales 32 and 64 are generated from the anchor at scale 16.
- Times are −3, −2, −1, 0 and +1. The training target is the pair of outputs at +1. Every forecasting method uses the same held-out test paths and targets.

| Scénario / Scenario | Generator |
|---|---|
| stationary | Fixed x and D; exact nominal flow |
| drift | x(t)=x₀+vt, v uniform on [−0.04,0.04]; D fixed |
| break | Same measured history as stationary; independent x(+1)=x₀±0.14 |
| output_noise | Fixed x and D; independent noise N(0,0.02²) on both outputs at every time |
| x_noise | Nominal latent trajectory; independent additive measurement noise N(0,0.02²) on x at each observed time |
| D_noise | Nominal latent trajectory; additive measurement error N(0,0.10²) on the path-level measurement of D |
| xD_noise | Both input measurement errors above, independently drawn |
| no_D | Fixed x and D; true k=0.32 independent of D |
| off_flow | Fixed x and D; outputs 0.08+0.8x−0.04D and 0.15+0.5x+0.03D |

Noisy x and D observations are passed to all models. Latent truth is used only to generate targets and audit implementation. There is no imputation or hidden-state adjustment.

## 2 · Calibration et budget / Calibration and budget

All trained methods use the same 4,096 training paths. The scale model sees measured D, measured x(0) and the two observed outputs at time 0. Temporal OLS models use the 4,096 future targets and the same four-point histories.

- The scale law with coupled s,R,a constraints is fitted once on all training paths. Its two predicted outputs at time 0 become nonlinear features.
- For the history_flow regression, those training features are four-fold out-of-fold predictions. Each fold has 1,024 paths and is predicted by a scale model fit on the other 3,072 paths. Test features use one fit on all 4,096 training paths. This prevents a held-out fold target from participating in that fold’s scale-feature fit.
- history_linear uses intercept, measured D, four measured anchors and eight past output values.
- history_poly3 adds the nine nonconstant monomials of total degree one through three in standardized measured D and the latest measured anchor. Center and scale are estimated on the training paths. No degree, penalty or subset is chosen on test data.
- history_flow uses the same 4,096 temporal training targets as both history models and adds the two out-of-fold scale predictions. Its contrast against history_poly3 evaluates TLog features against this fixed generic nonlinear basis. No general nonlinear superiority is inferred from a finite polynomial comparison.

A fixed linear temporal model regresses each path’s anchor on the four measured historical anchors at times −3 through 0 and extrapolates to +1. flow_anchor_linear inserts this extrapolated anchor into the fitted scale law. It is compared with the frozen-anchor flow and with persistence. No outcome-tuned temporal parameters are used.

## 3 · Reparamétrisation centrée / Centered reparameterization

Alongside k=s(R−D), fit k=γ−β(D−D̄), where D̄ is the mean measured training D. Set β=s and γ=s(R−D̄). Preserve the exact feasible region:

$$
0.001 ≤ β ≤ 5,quad
(1−D̄)β ≤ γ ≤ (2.5−D̄)β,quad
0.0001 ≤ a ≤ 20.
$$

Report parameter agreement, maximum prediction difference, rank and spectral condition number at each fitted solution. This is a change of coordinates and must not silently enlarge the model. Compare conditioning within each coordinate system. No claim is based on condition numbers alone.

## 4 · Résultats / Results

Report joint and separate RMSE at scales 32 and 64. Joint RMSE is the square root of mean squared error pooled over paths and both scales. Publish effective sample sizes, fit failures, fitted parameters, condition numbers and maximum original-versus-centered prediction differences.

Forecast models are persistence, flow_frozen, flow_anchor_linear, flow_D_free, OLS_D_x, history_linear, history_poly3 and history_flow.

Predeclared paired contrasts per scenario:

1. flow_frozen − persistence.
2. flow_anchor_linear − flow_frozen.
3. flow_anchor_linear − persistence.
4. history_flow − history_linear.
5. history_flow − history_poly3.
6. history_poly3 − history_linear.
7. flow_frozen − flow_D_free.
8. history_linear − flow_anchor_linear.

Use 2,000 paired percentile-bootstrap test-path samples and 2.5%, 97.5% quantiles. Intervals are descriptive, conditional on fitted models. No multiplicity correction, model refitting, parameter selection or test-guided change is performed. Negative RMSE differences favor the first model.

**FR / EN.** H3b remains a synthetic method experiment. It can assess these fixed comparators under these generators. It cannot validate a biomedical measurement, diagnose disease, establish clinical utility, support a treatment choice or identify a remedy.

