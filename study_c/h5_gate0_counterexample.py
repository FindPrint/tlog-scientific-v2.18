#!/usr/bin/env python3
"""H5 Gate 0 exact-rational spatial-scale counterexample.

Offline synthetic calculation only. No human images, survival data, or clinical claims.
"""
from __future__ import annotations

from fractions import Fraction
import json
from typing import Any, Sequence


def synthetic_binary_grid() -> list[list[int]]:
    """Build a 16x16 synthetic binary stromal mask.

    Each half-full 4x4 tile contains two 2x2 squares at 25% and two at 75%.
    """
    def bit(i: int, j: int) -> int:
        if i % 8 < 4:
            return int(i >= 8)
        if i % 4 < 2:
            return int(i % 2 == 0 and j % 2 == 0)
        return int(i % 2 == 0 or j % 2 == 0)

    return [[bit(i, j) for j in range(16)] for i in range(16)]


def multiscale_stromal_variance(
    grid: Sequence[Sequence[int]],
    sides: Sequence[int] = (1, 2, 4, 8),
) -> tuple[list[Fraction], list[Fraction], list[Fraction]]:
    """Return exact rational means, population variances, and inverse variances."""
    n = len(grid)
    if n == 0 or any(len(row) != n for row in grid):
        raise ValueError("Grid must be a non-empty square")
    means: list[Fraction] = []
    variances: list[Fraction] = []
    inverses: list[Fraction] = []
    for b in sides:
        if b <= 0 or n % b != 0:
            raise ValueError(f"Side length {b} does not evenly divide grid size {n}")
        fractions = [
            Fraction(
                sum(grid[i][j] for i in range(r, r + b) for j in range(c, c + b)),
                b * b,
            )
            for r in range(0, n, b)
            for c in range(0, n, b)
        ]
        mu = sum(fractions, Fraction(0)) / len(fractions)
        var = sum((x - mu) ** 2 for x in fractions) / len(fractions)
        if var == 0:
            raise ValueError(f"Zero variance at side length {b}; inverse is undefined")
        means.append(mu)
        variances.append(var)
        inverses.append(Fraction(1, 1) / var)
    return means, variances, inverses


def predict_fourth_inverse(
    v0: Fraction, v1: Fraction, v2: Fraction
) -> tuple[Fraction, Fraction, Fraction]:
    """Fit v_{j+1} = q * v_j + c on three doubled scales and predict v_3."""
    denom = v1 - v0
    if denom == 0:
        raise ValueError("Degenerate constant inverse variance (v1 == v0); q is undefined")
    q = (v2 - v1) / denom
    c = v1 - q * v0
    v3_hat = q * v2 + c
    return q, c, v3_hat


def verify_four_scale_identity(
    v0: Fraction, v1: Fraction, v2: Fraction, v3: Fraction
) -> Fraction:
    """Return exact residual (v3 - v2)*(v1 - v0) - (v2 - v1)^2 (zero is necessary only)."""
    return (v3 - v2) * (v1 - v0) - (v2 - v1) ** 2


def reduced_flow_status(
    v0: Fraction, v1: Fraction, v2: Fraction, v3: Fraction
) -> str:
    """Classify positive exact reciprocals at four doubled scales.

    This only tests a finite real k and a > 0 in the reduced recurrence.
    It does not test the shared k=s(R-D) model or its parameter bounds.
    A constant equilibrium permits infinitely many (q,c) pairs.
    """
    if min(v0, v1, v2, v3) <= 0:
        raise ValueError("Inverse variances must be positive")
    if v0 == v1:
        return "constant_unidentified" if v0 == v2 == v3 else "incompatible"
    q, c, predicted = predict_fourth_inverse(v0, v1, v2)
    if q <= 0 or c <= 0 or predicted != v3:
        return "incompatible"
    return "compatible"


def run_counterexample() -> dict[str, Any]:
    """Evaluate the 16x16 exact-rational counterexample and return a JSON-ready dict."""
    grid = synthetic_binary_grid()
    sides = (1, 2, 4, 8)
    means, variances, inverses = multiscale_stromal_variance(grid, sides=sides)
    q, c, v3_hat = predict_fourth_inverse(inverses[0], inverses[1], inverses[2])
    v3_actual = inverses[3]
    rel_error = abs(v3_hat - v3_actual) / v3_actual
    residual = verify_four_scale_identity(*inverses)
    status = reduced_flow_status(*inverses)
    return {
        "synthetic_binary_grid": "16x16",
        "side_in_pixels": list(sides),
        "mean": [str(m) for m in means],
        "variance": [str(u) for u in variances],
        "inverse_variance": [str(v) for v in inverses],
        "q": str(q),
        "c": str(c),
        "fourth_prediction_inverse": str(v3_hat),
        "fourth_actual_inverse": str(v3_actual),
        "fourth_prediction_variance": str(Fraction(1, 1) / v3_hat),
        "fourth_actual_variance": str(variances[3]),
        "relative_error_inverse": str(rel_error),
        "four_scale_identity_residual": str(residual),
        "four_scale_identity_holds": residual == 0,
        "reduced_flow_status": status,
        "flow_compatible": None if status == "constant_unidentified" else status == "compatible",
    }


def main() -> int:
    print(json.dumps(run_counterexample(), indent=2, ensure_ascii=True, allow_nan=False))
    return 0


if __name__ == "__main__":
    raise SystemExit(main())
