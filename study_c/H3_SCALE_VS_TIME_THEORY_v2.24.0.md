# Formalisation mathématique H3 (Échelle vs Temps) & Cahier des charges causal H2 (`v2.24.0`)

> **Règle d'ordre méthodologique (Section I du contre-audit `v2.23.1`)** : la clarification mathématique **H3** doit être posée **avant** toute nouvelle expérience physiologique **H2**. Aucune nouvelle analyse empirique sur données cardiaques n'est exécutée dans ce document.

---

## 1. Distinction formelle : évolution d'échelle vs évolution temporelle (H3)

Dans le cadre $T_{\log}$ (Théorème 3 du Monolithe 2.17.0), un observable multi-échelle positif $u(b, t) > 0$ dépend de **deux coordonnées conceptuellement distinctes** :
- $\ell = \ln b \in \mathbb{R}$ : le **logarithme de l'échelle d'observation** (ex. longueur de bloc de coarse-graining $b \in \{2, 4, 8, 16, 32, 64\}$ calculée à l'intérieur d'une même fenêtre temporelle centrée autour de $t$) ;
- $t \in \mathbb{R}_+$ : le **temps physique** (horodatage clinique, ex. $T_0 = [0, 2\text{ h}]$ vs $T_1 = [4, 6\text{ h}]$).

Le flot de Bernoulli du Théorème 3 décrit **exclusivement la dérivée partielle selon l'échelle à époque physique $t$ fixée** :

$$\frac{\partial u(\ell, t)}{\partial \ell} = k(t)\,u(\ell, t) - a(t)\,u(\ell, t)^2, \qquad k(t) := s\bigl(R - D(t)\bigr),$$

dont la solution exacte (stabilisée près $k \to 0$ par `expm1`) extrapole d'une échelle $\ell_0 = \ln b_0$ vers une échelle $\ell = \ln b$ **au même instant $t$** :

$$u(\ell, t) = \Phi_{\Delta\ell}\!\left(u(\ell_0, t);\, k(t), a(t)\right) = \frac{k(t)\,u(\ell_0, t)}{k(t)\,e^{-k(t)\Delta\ell} + a(t)\,u(\ell_0, t)\bigl(1 - e^{-k(t)\Delta\ell}\bigr)}, \qquad \Delta\ell = \ell - \ell_0.$$

En revanche, **prédire l'état physiologique futur** $u(\ell, t + \Delta t)$ à partir d'observations jusqu'à $t$ régit une équation portant sur la **dérivée temporelle** :

$$\frac{\partial u(\ell, t)}{\partial t} = F\!\left(u(\cdot, t),\, \mathcal{H}_t,\, \xi_t\right),$$

où $\mathcal{H}_t$ résume l'état physiologique latent jusqu'à $t$ (activité autonome, posture, cycle circadien, charge ischémique, médication) et $\xi_t$ les perturbations exogènes sur $(t, t + \Delta t]$.

---

## 2. Condition mathématique de compatibilité (Schwarz) et explication du résultat B2

Si $u \in C^2(\mathbb{R} \times \mathbb{R}_+)$ obéit simultanément au flot d'échelle $\partial_\ell u = g(u; k(t), a(t))$ et à une dynamique temporelle $\partial_t u = h(\ell, t)$, l'égalité des dérivées croisées $\partial_t (\partial_\ell u) = \partial_\ell (\partial_t u)$ impose :

$$\frac{\partial h}{\partial \ell} - \bigl(k(t) - 2 a(t)\,u\bigr)\,h = \dot{k}(t)\,u - \dot{a}(t)\,u^2.$$

### Conséquence théorique (3 régimes distincts)
1. **Régime stationnaire strict ($\dot{k}(t) = 0, \dot{a}(t) = 0$ et $h(\ell_0, t) = 0$)** : alors $h \equiv 0$, donc $u(\ell, t + \Delta t) = u(\ell, t) = \Phi_{\Delta\ell}(u(\ell_0, t))$ — le flot d'échelle prédit le futur **uniquement** parce que le processus n'évolue pas dans le temps (cas où la persistance directe à échelle identique $u(\ell, t)$ est déjà exacte !).
2. **Régime quasi-statique adiabatique ($\dot{k}(t), \dot{a}(t)$ lents et prévisibles)** : le flot d'échelle fournit une **contrainte géométrique instantanée** reliant les échelles à chaque instant $t$, mais prévoir $u(\ell, t + \Delta t)$ exige **en plus** un modèle temporel distinct pour $(\dot{k}(t), \dot{a}(t))$ et $u(\ell_0, t + \Delta t)$.
3. **Régime non stationnaire / changement de régime physiologique** : la trajectoire future peut s'écarter du flot figé à $t$. Cette possibilité est **compatible avec** les résultats empiriques observés dans l'Étape B2 (`PhysioNet ltstdb`, `v2.23.1`), mais les causes proposées ci-dessous n'ont pas été mesurées dans cette analyse et ne sont donc pas établies :
   - Sur `s3` en prévision future `4–6 h`, `flow_frozen_T0` (`RMSE = 0.12397`) et `tlog_flow` (`0.12281`) font moins bien que `OLS_D_u16` (`0.11035`, `Δ = +0.01245 [+0.00085; +0.02544]`), `OLS_u16` (`0.09905`), `dev_mean` (`0.09757`) et `(âge, sexe, u(16))` (`0.09730`). Ce résultat montre que le flot testé n'a pas fourni la meilleure prévision dans cette comparaison. La régression vers la moyenne, le rythme circadien et les changements d'état sont des hypothèses explicatives à tester; B2 ne permet pas de les attribuer comme causes.

**Règle H3 verrouillée** : une bonne adéquation multi-échelle à $t$ fixé ($\partial u / \partial \ln b$) ne doit **jamais** être interprétée comme une preuve de capacité prédictive temporelle ($\partial u / \partial t$). Les deux tâches doivent être spécifiées, évaluées et rapportées séparément.

---

## 3. Cahier des charges strict pour une éventuelle étude exploratoire H2 (résidus du flot)

À la lumière de H3, le résidu instantané d'échelle du flot $T_{\log}$ à l'instant $t$ est défini **exclusivement à partir des observations disponibles jusqu'à $t$** (zéro fuite future) :

$$E_i^{\text{TLog}}(b, t) = u_i^{\text{obs}}(b, t) - \Phi_{\ln(b/b_0)}\!\left(u_i^{\text{obs}}(b_0, t);\, \hat{k}_i(t), \hat{a}_{\text{dev}}\right),$$

où $\hat{k}_i(t) = s\bigl(\hat{R}_{\text{dev}} - \hat{D}_i(t)\bigr)$ et $u_i^{\text{obs}}(b_0, t)$ sont calculés sur la fenêtre passée $[t - W, t]$, avec paramètres globaux $(\hat{R}_{\text{dev}}, \hat{a}_{\text{dev}})$ figés sur le jeu de développement.

### Exigences bloquantes avant toute exécution de H2
1. **Causalité stricte** : toute caractéristique calculée à $t$ utilise uniquement les échantillons d'horodatage $\le t$.
2. **Fenêtre cible future disjointe** : l'événement physiologique cible (ex. début d'un épisode ischémique documenté ou transition d'état hémodynamique) doit survenir dans une fenêtre strictement future $(t + \Delta_{\text{garde}},\, t + \Delta_{\text{horizon}}]$, avec exclusion de tout sujet déjà en épisode durant $[t - W, t]$ — éliminant ainsi le défaut d'étiquette sur enregistrement entier observé en B2 (`.cnt`).
3. **Équilibre de classes vérifié avant calcul** : présence documentée de cas positifs **et** négatifs dans le jeu d'évaluation réservé (jamais de substitution d'AUC par `0.5` en cas de classe unique).
4. **Comparateurs obligatoires sur les mêmes patients et les mêmes fenêtres** :
   - Résidu d'une régression linéaire multi-échelle (apprise en développement sur exactement les mêmes entrées `(D(t), u(b0, t))`) ;
   - Résidu de persistance ($u_i^{\text{obs}}(b, t) - u_i^{\text{obs}}(b, t - \Delta_{\text{lag}})$) ;
   - Comparateur démographique et HRV linéaire classique.
5. **Métrique opérationnelle à taux de fausses alertes fixé** : sensibilité (ou rappel d'événements) à un taux de fausses alertes par heure patient fixé a priori dans le développement (ex. `FPR <= 0.10` ou `<= 1` fausse alerte / 24 h), accompagnée d'intervalles de confiance bootstrap par patient, de contrôles instrumentaux négatifs et de l'engagement de publier intégralement tout résultat nul ou défavorable.
