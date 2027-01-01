# H3 · r11 | Ce que détermine le flot d’échelle / What the scale flow determines

[Cadre H3 / H3 framework](H3_SCALE_VS_TIME_THEORY_v2.24.0.md) · [Bornes r6 / r6 bounds](H2_LTSTDB_PREMODEL_AMENDMENT_FR_EN_v2.24.0.md) · [Expériences synthétiques / Synthetic experiments](H3_RESULTS_R11_FR_EN.md)

## Français

**Résultat.** Même si le flot d’échelle est exact, ses coefficients connus et le passé observé à toutes les échelles, deux futurs différents restent possibles. L’identification des coefficients d’échelle et la prévision temporelle sont deux problèmes distincts.

### 1. Solution et degré de liberté temporel

Soit $u(\ell,t)>0$ de classe $C^2$, avec $\ell=\ln b$ et $t$ le temps physique. On suppose $k,a$ de classe $C^1$ en $t$, indépendants de $\ell$, et $a>0$. À $t$ fixé, posons $x=\ell-\ell_0$, $U(t)=u(\ell_0,t)$ et $v=1/u$. Alors

$$
\partial_\ell u=ku-au^2
\quad\Longleftrightarrow\quad
\partial_\ell v=-kv+a,
\qquad
v(\ell_0+x,t)=\frac{e^{-kx}}{U(t)}+a B(k,x),
$$

$$
B(k,x)=\int_0^x e^{-kz}\,dz
=\begin{cases}
(1-e^{-kx})/k & k\ne 0,\\
x & k=0.
\end{cases}
$$

L’intégration de l’équation linéaire donne cette solution unique pour chaque ancre $U(t)$. Elle reste positive pour $x\ge 0$. Pour $x<0$, sa validité s’arrête si $v$ atteint zéro. En $k=0$, la singularité est amovible et $u=U/(1+aUx)$. Près de zéro, on peut calculer $B$ par $-\operatorname{expm1}(-kx)/k$ pour $k\ne0$.

Si $h=\partial_t u$, l’égalité des dérivées mixtes de Schwarz impose

$$
\partial_\ell h-(k-2au)h=\dot{k}u-\dot{a}u^2,
\qquad h(\ell_0,t)=U'(t).
$$

Cette équation linéaire en $\ell$ exige encore la donnée $U'(t)$. Pour $k,a$ constants, elle donne $h(\ell,t)=U'(t)\exp\!\left(\int_{\ell_0}^{\ell}(k-2au(z,t))\,dz\right)$. Le cas stationnaire exige donc aussi une ancre constante.

### 2. Contre-exemple et erreur minimax

Prenons $k=a=1$, $t_+=\max(0,t)$, $c_1(t)=1$ et $c_2(t)=1+t_+^3$. Sur $\mathbb R^2$, posons

$$
u_i(\ell,t)=\frac{e^\ell}{e^\ell+c_i(t)},\qquad
\partial_\ell u_i=\frac{e^\ell c_i(t)}{(e^\ell+c_i(t))^2}=u_i-u_i^2.
$$

Les dénominateurs sont positifs et $0<u_i<1$. La fonction $u_1$ est lisse. Comme $c_2'=3t_+^2$ et $c_2''=6t_+$ sont continues, $u_2$ est $C^2$ même en $t=0$, où sa dérivée troisième en temps n’existe pas. Les deux fonctions satisfont donc la condition de Schwarz. Elles coïncident pour **tout** $\ell$ et tout $t\le0$. Pour $t>0$, on a $u_2<u_1$. À $(\ell,t)=(0,1)$, les valeurs sont $1/2$ et $1/3$.

Tout prédicteur ponctuel déterministe fondé sur ce passé et les coefficients connus donne la même valeur $p$ dans les deux cas. Par l’inégalité triangulaire,

$$
\max\{|p-1/2|,\ |p-1/3|\}\ \ge\ \frac{|1/2-1/3|}{2}=\frac1{12}.
$$

Le milieu $p=5/12$ atteint la borne. Sur **ces deux trajectoires** et pour cette cible, les erreurs minimax absolue et quadratique valent donc $1/12$ et $1/144$. Il s’agit d’une borne de pire cas. Une loi supplémentaire sur l’évolution de l’ancre peut restreindre les futurs admissibles.

### 3. Paramètres et domaine admissible

Pour $k(D)=s(R-D)=\alpha-\beta D$, le changement de variables $(\alpha,\beta,a)=(sR,s,a)$ a pour inverse $s=\beta$, $R=\alpha/\beta$. Les bornes r6 donnent exactement

$$
0.001\le\beta\le5,\qquad \beta\le\alpha\le2.5\beta,\qquad 0.0001\le a\le20.
$$

Le domaine est le produit d’un trapèze par un intervalle. À données, poids et objectif identiques, la bijection conserve les prédictions admissibles et le minimum global. La frontière $R=2.5$ devient $\alpha=2.5\beta$. Le déterminant du changement de variables a pour valeur absolue $s$. Le rang de la jacobienne des résidus est donc préservé à point correspondant, mais son conditionnement dépend des coordonnées et des unités. Un profil de coût à $R=r$ doit imposer $\alpha=r\beta$ et réoptimiser les autres paramètres. Une borne active seule ne prouve pas un défaut d’identifiabilité.

**Contrôle sans effet de $D$.** Le modèle $\beta=0$, $k=\alpha$ libre, est une extension distincte. Même si on abaissait la borne inférieure de $\beta$ vers zéro, conserver $1\le R\le2.5$ forcerait $\alpha\to0$. Maintenir $\alpha>0$ fixe en faisant tendre $\beta$ vers zéro conduirait à $R\to+\infty$, hors du domaine r6. À $\beta=0$, le rapport $\alpha/\beta$ est indéfini. Cette singularité de coordonnées diffère de la limite régulière du flot en $k=0$.

### 4. Quelles observations identifient les paramètres ?

On suppose des coefficients communs $(\alpha,\beta,a)$ et des observations exactes compatibles avec le modèle.

- **Si $D$ et $k$ sont connus**, deux valeurs distinctes de $D$ suffisent. On obtient $\beta=(k_1-k_2)/(D_2-D_1)$ et $\alpha=k_1+\beta D_1$. Pour $D=D_0$ constant, les données déterminent seulement $\alpha-\beta D_0$. Les bornes peuvent réduire la droite admissible à un point extrême. Les seules valeurs de $k$ ne renseignent pas $a$.
- **Si $D$ est connu et $k$ latent**, trois mesures positives à un même instant, aux échelles logarithmiques $\ell_0,\ell_0+d,\ell_0+2d$ avec $d>0$, suffisent pour un profil non constant. En posant $v_j=1/u(\ell_0+jd,t)$, on a $v_{j+1}=qv_j+aB(k,d)$ avec $q=e^{-kd}$. Par soustraction,

$$
q=\frac{v_2-v_1}{v_1-v_0}>0,\qquad
k=-\frac{\ln q}{d},\qquad
a=\frac{v_1-qv_0}{B(k,d)}.
$$

Pour $q=1$, on utilise $B(0,d)=d$. Deux profils informatifs à des $D$ distincts suffisent donc pour retrouver les trois paramètres, sous réserve d’un même $a$ et du respect des bornes. Si $v_1=v_0$, le modèle impose $v_2=v_1$ et $k=a u_0$ avec $u_0=1/v_0$. Ce profil d’équilibre seul ne sépare pas $k$ et $a$. Un rapport non positif ou des paramètres hors domaine excluent un ajustement exact. Des différences proches de zéro rendent l’inversion sensible au bruit.
- **Si seuls les $u$ sont disponibles**, l’inversion peut encore donner $k$ et $a$ pour chaque profil informatif. La décomposition de $k$ en $\alpha-\beta D$ exige des informations sur $D$. Par exemple, décaler tous les $D$ de $\delta$ et $\alpha$ de $\beta\delta$ préserve tous les $k$ si les bornes le permettent.

Ces résultats structurels concernent des observations idéales. La précision des estimations sur des données bruitées demande une étude numérique distincte.

## English

**Result.** Even an exact scale flow, known coefficients and a complete history at every scale allow different futures. Identifying scale coefficients and predicting future values are distinct problems.

### 1. Solution and temporal degree of freedom

Let $u(\ell,t)>0$ be $C^2$, with $\ell=\ln b$ and physical time $t$. Assume $k,a$ are $C^1$ in $t$, independent of $\ell$, and $a>0$. At fixed $t$, write $x=\ell-\ell_0$, $U(t)=u(\ell_0,t)$ and $v=1/u$. Then

$$
\partial_\ell u=ku-au^2
\quad\Longleftrightarrow\quad
\partial_\ell v=-kv+a,
\qquad
v(\ell_0+x,t)=\frac{e^{-kx}}{U(t)}+a B(k,x),
$$

$$
B(k,x)=\int_0^x e^{-kz}\,dz
=\begin{cases}
(1-e^{-kx})/k & k\ne 0,\\
x & k=0.
\end{cases}
$$

Integrating the linear equation gives this unique solution for each anchor $U(t)$. It stays positive for $x\ge 0$. For $x<0$, validity ends if $v$ reaches zero. The singularity at $k=0$ is removable and $u=U/(1+aUx)$. For small nonzero $k$, one can evaluate $B$ using $-\operatorname{expm1}(-kx)/k$.

With $h=\partial_t u$, Schwarz’s equality of mixed derivatives requires

$$
\partial_\ell h-(k-2au)h=\dot{k}u-\dot{a}u^2,
\qquad h(\ell_0,t)=U'(t).
$$

This linear equation in $\ell$ still needs $U'(t)$. For constant $k,a$ it gives $h(\ell,t)=U'(t)\exp\!\left(\int_{\ell_0}^{\ell}(k-2au(z,t))\,dz\right)$. Stationarity therefore also requires a constant anchor.

### 2. Counterexample and minimax error

Take $k=a=1$, $t_+=\max(0,t)$, $c_1(t)=1$ and $c_2(t)=1+t_+^3$. On $\mathbb R^2$ define

$$
u_i(\ell,t)=\frac{e^\ell}{e^\ell+c_i(t)},\qquad
\partial_\ell u_i=\frac{e^\ell c_i(t)}{(e^\ell+c_i(t))^2}=u_i-u_i^2.
$$

Both denominators are positive and $0<u_i<1$. The function $u_1$ is smooth. Since $c_2'=3t_+^2$ and $c_2''=6t_+$ are continuous, $u_2$ is $C^2$ even at $t=0$, where its third time derivative does not exist. Both satisfy Schwarz’s condition. They coincide for **every** $\ell$ and all $t\le0$. For $t>0$ we have $u_2<u_1$. At $(\ell,t)=(0,1)$ their values are $1/2$ and $1/3$.

Any deterministic point forecast based on this history and the known coefficients returns the same $p$ in both cases. By the triangle inequality,

$$
\max\{|p-1/2|,\ |p-1/3|\}\ \ge\ \frac{|1/2-1/3|}{2}=\frac1{12}.
$$

The midpoint $p=5/12$ attains the bound. For **this pair of trajectories** and this target, minimax absolute and squared errors are therefore $1/12$ and $1/144$. This is a worst-case bound. An additional law for anchor evolution can restrict the admissible futures.

### 3. Parameters and feasible domain

For $k(D)=s(R-D)=\alpha-\beta D$, the map $(\alpha,\beta,a)=(sR,s,a)$ has inverse $s=\beta$, $R=\alpha/\beta$. The r6 bounds give exactly

$$
0.001\le\beta\le5,\qquad \beta\le\alpha\le2.5\beta,\qquad 0.0001\le a\le20.
$$

The domain is a trapezoid times an interval. Given identical data, weights and objective, the bijection preserves the feasible predictions and the global minimum. The boundary $R=2.5$ becomes $\alpha=2.5\beta$. The absolute determinant of the transformation is $s$. Hence the residual Jacobian has the same rank at corresponding points, although its condition number depends on coordinates and units. A cost profile at $R=r$ must impose $\alpha=r\beta$ and reoptimize the other parameters. An active bound alone cannot establish non-identifiability.

**Control without a $D$ effect.** The model $\beta=0$ with free $k=\alpha$ is a separate extension. Even if the lower bound on $\beta$ approached zero, retaining $1\le R\le2.5$ would force $\alpha\to0$. Holding $\alpha>0$ fixed while $\beta$ approaches zero would imply $R\to+\infty$, outside the r6 domain. At $\beta=0$, the ratio $\alpha/\beta$ is undefined. This coordinate singularity differs from the regular flow limit at $k=0$.

### 4. Which observations identify the parameters?

Assume shared coefficients $(\alpha,\beta,a)$ and exact observations consistent with the model.

- **Given $D$ and $k$**, two distinct $D$ values suffice. We obtain $\beta=(k_1-k_2)/(D_2-D_1)$ and $\alpha=k_1+\beta D_1$. For constant $D=D_0$, the data determine only $\alpha-\beta D_0$. The bounds may reduce the feasible line to a single extreme point. Values of $k$ alone carry no information about $a$.
- **Given $D$ with latent $k$**, three positive measurements at the same time, at log scales $\ell_0,\ell_0+d,\ell_0+2d$ with $d>0$, suffice for a nonconstant profile. Writing $v_j=1/u(\ell_0+jd,t)$ gives $v_{j+1}=qv_j+aB(k,d)$ with $q=e^{-kd}$. Subtraction yields

$$
q=\frac{v_2-v_1}{v_1-v_0}>0,\qquad
k=-\frac{\ln q}{d},\qquad
a=\frac{v_1-qv_0}{B(k,d)}.
$$

For $q=1$, use $B(0,d)=d$. Two informative profiles at distinct $D$ values thus suffice to recover all three parameters, subject to a common $a$ and the stated bounds. If $v_1=v_0$, the model requires $v_2=v_1$ and $k=a u_0$ with $u_0=1/v_0$. This equilibrium profile alone cannot separate $k$ and $a$. A nonpositive ratio or parameters outside the feasible domain rule out an exact fit. Near-zero differences make the inversion sensitive to noise.
- **Given only the $u$ values**, inversion can still give $k$ and $a$ for each informative profile. Decomposing $k$ into $\alpha-\beta D$ requires information about $D$. For instance, shifting all $D$ values by $\delta$ and $\alpha$ by $\beta\delta$ preserves every $k$ whenever the bounds allow it.

These structural results concern ideal observations. Estimation precision under noise requires a separate numerical assessment.
