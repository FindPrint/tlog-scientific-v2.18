# H5 · Peut-on prédire une échelle spatiale laissée de côté ?

**Note de faisabilité pour discussion (Porte 0).** [English version](H5_GATE_0_EN.md). Aucune donnée humaine, aucune image médicale, aucune analyse de survie, aucune décision clinique. Cette proposition ne modifie ni H1 ni les résultats historiques.

## Mesure à mettre à l’épreuve

Sur une même région d’une lame numérisée de tumeur pancréatique, fixer un masque stromal unique. Découper la région en carrés emboîtés de côtés $b_j = b_0 2^j$ en micromètres. Vérifier la résolution horizontale et verticale avant inclusion. Les champs correspondants peuvent manquer ou être inexacts selon la [documentation OpenSlide](https://openslide.org/docs/properties/). Préserver chaque coordonnée quand on réordonne les enregistrements. Déplacer des tuiles sur la lame changerait la géométrie.

Pour une partition complète en cases de même aire, la moyenne des fractions locales $p$ de stroma vaut toujours l’aire stromale totale divisée par l’aire étudiée. Elle ne permet donc pas d’identifier le flot. Tester plutôt $u_j = \mathrm{Var}(p)$ avec la variance de population. À moyenne $m > 0$ fixée, le rapport $E[p^2]/m^2 = 1 + u_j/m^2$ contient exactement la même information. Toute valeur ajoutée doit venir de la contrainte entre échelles. Une variance nulle rend l’inversion impossible.

## Prédiction réfutable

Pour $v_j = 1/u_j$, le [flot de H3, §4](H3_PROOF_R11_FR_EN.md) impose, à coefficients constants sur les échelles, $v_{j+1} = q v_j + c$, avec $q = 2^{-k} > 0$ et $c > 0$. Les trois premières observations non dégénérées déterminent $q = (v_2 - v_1)/(v_1 - v_0)$ et $c = v_1 - q v_0$. Réserver la quatrième observation. La contrainte nécessaire est

$$(v_3 - v_2)(v_1 - v_0) = (v_2 - v_1)^2.$$

**Un résidu nul ne suffit pas.** Pour quatre inverses positifs avec $v_1 \ne v_0$, vérifier aussi $q > 0$ et $c > 0$. Deux masques binaires synthétiques de 16 × 16 donnent les profils $(4,8,8,8)$ et $(4,16,64,256)$. Les deux satisfont l’égalité, mais le premier impose $q = 0$ et le second $c = 0$. Si $v_0 = v_1$, seule une suite constante est compatible et ses coefficients restent indéterminés. Les [tests exacts](../tests/test_h5_gate0_counterexample.py) concernent la récurrence réduite avec $k$ réel fini et $a > 0$.

**Contre-exemple exact.** Sur un masque binaire synthétique de `16 × 16`, aux côtés `1`, `2`, `4` et `8` pixels, la moyenne reste `1/2`. Les variances valent `1/4`, `5/32`, `1/8`, `1/16`. Les inverses donnent `4`, `32/5`, `8`, `16`. Les trois premières valeurs donnent $q = 2/3$ et $c = 56/15$, et prédisent `136/15` ($\approx 9{,}0667$) pour la dernière, qui vaut `16` (écart relatif `13/30`, soit `43,33 %`). Ce calcul réfute une validité automatique pour toute géométrie. Il ne tranche rien sur les lames humaines. Voir [le calcul en fractions exactes](h5_gate0_counterexample.py).

## Limites et conditions de passage

- **Nouveauté non revendiquée.** L’originalité internationale de cette formulation vis-à-vis des descripteurs spatiaux existants (lacunarité, géométrie multifractale, statistiques spatiales de patchs) n’est **pas** établie et exige une revue bibliographique dédiée avant toute revendication.
- **Forme du flot $\neq$ modèle complet $k = s(R - D)$.** Vérifier la relation à quatre échelles ne valide pas $k = s(R - D)$ : cela exige en plus une définition et une mesure indépendantes de $D$ sans exploiter l’échelle réservée, sur plusieurs profils informatifs.

## Décision proposée

**Poursuivre uniquement la qualification de la mesure.** Fixer à l’avance l’origine de la grille, le traitement des bords et des profils non identifiables, la répétabilité entre lectures et la tolérance au bruit. À données identiques, comparer la prédiction de la variance à une valeur constante, à une extrapolation linéaire et à une quadratique en log-échelle. Réserver des personnes et des centres entiers. Rapporter erreurs appariées, incertitude et proportion de profils évaluables. Suspendre si la mesure est instable ou si le gain prédéfini manque. Aucune preuve de supériorité sur les splines ou les modèles spatiaux ne découle de l’identité.
