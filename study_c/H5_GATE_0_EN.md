# H5 · Can the model predict a spatial scale withheld from fitting?

**Feasibility proposal for discussion (Gate 0).** [Version française](H5_PORTE_0_FR.md). No human images, medical slides, survival analysis or clinical decision. This proposal leaves H1 and all historical results unchanged.

## Candidate measurement

Use one fixed stromal mask over a defined region on a digitised pancreatic tumour slide. Partition the region into nested squares with side lengths $b_j = b_0 2^j$ in micrometres. Verify the horizontal and vertical resolution before inclusion. The [OpenSlide documentation](https://openslide.org/docs/properties/) warns that these fields may be missing or inaccurate. Reordering records while keeping their coordinates must leave the measurement unchanged. Moving tiles within a slide would change the geometry.

For any complete partition into equal areas, the mean local stromal fraction equals total stromal area divided by region area at every scale. It cannot identify the flow. Consider instead the population variance $u_j = \mathrm{Var}(p)$ of local fractions. At fixed mean $m > 0$, the ratio $E[p^2]/m^2 = 1 + u_j/m^2$ carries the same information. Any advantage would have to come from the restriction across scales. A zero variance makes inversion impossible.

## Falsifiable prediction

At fixed coefficients across scales, the [H3 flow](H3_PROOF_R11_FR_EN.md) implies the recurrence $v_{j+1} = q v_j + c$ for $v_j = 1/u_j$, with $q = 2^{-k} > 0$ and $c > 0$. Three nondegenerate measurements determine $q = (v_2 - v_1)/(v_1 - v_0)$ and $c = v_1 - q v_0$. Reserve the fourth measurement. A necessary condition is

$$(v_3 - v_2)(v_1 - v_0) = (v_2 - v_1)^2.$$

**A zero residual is insufficient.** For positive reciprocals with $v_1 \ne v_0$, also check $q > 0$ and $c > 0$. Two synthetic 16 × 16 binary masks yield $(4,8,8,8)$ and $(4,16,64,256)$. Both satisfy the identity, yet the first requires $q = 0$ and the second $c = 0$. When $v_0 = v_1$, only a constant sequence is compatible and its coefficients remain unidentified. The [exact tests](../tests/test_h5_gate0_counterexample.py) concern the reduced recurrence with finite real $k$ and $a > 0$.

**Exact counterexample.** On a synthetic `16 × 16` binary mask, at side lengths `1`, `2`, `4` and `8` pixels, the mean remains `1/2`. The variances are `1/4`, `5/32`, `1/8` and `1/16`. Their reciprocals are `4`, `32/5`, `8` and `16`. The first three yield $q = 2/3$ and $c = 56/15$, predicting a fourth reciprocal of `136/15` ($\approx 9.0667$), whereas the actual value is `16` (relative error `13/30`, or `43.33%`). This rules out automatic validity for arbitrary geometry. Performance on human tissue remains unknown. See the [exact rational computation](h5_gate0_counterexample.py).

## Limits and gate conditions

- **No novelty claim.** International originality relative to existing spatial descriptors (lacunarity, multifractal geometry, patch-level spatial statistics) is **not** established and requires a dedicated literature review before any claim.
- **Flow form $\neq$ full model $k = s(R - D)$.** Checking the four-scale identity does not validate $k = s(R - D)$, which further requires an independent definition and measurement of $D$ obtained without the held-out scale across multiple informative profiles.

## Proposed decision

**Assess measurement feasibility only.** Prespecify grid origin, edge handling, non-identifiable profiles, reader repeatability and noise tolerance. Compare predicted variance against constant, linear and quadratic extrapolation over log scale with the same inputs. Keep entire participants and centres separate. Report paired errors, uncertainty and evaluable coverage. Stop if measurements are unstable or the prespecified improvement is absent. The identity cannot establish superiority over splines or spatial models.
