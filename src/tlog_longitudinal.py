#!/usr/bin/env python3
# -*- coding: utf-8 -*-
"""
Module longitudinal T_log (C1/C4/tau, métrique invariante C7/C8 v2.1)
et baselines classiques de séries temporelles (lag-1, variance, entropie spectrale, CUSUM).
"""

from __future__ import annotations

import math
from typing import Dict, Any, List, Tuple
import numpy as np
from scipy import stats


def wilson_ci(k: int, n: int, z: float = 1.959963984540054) -> List[float]:
    if n == 0:
        return [0.0, 0.0]
    p = k / n
    denom = 1.0 + z * z / n
    center = (p + z * z / (2.0 * n)) / denom
    half = (z * math.sqrt((p * (1.0 - p) + z * z / (4.0 * n)) / n)) / denom
    return [float(max(0.0, center - half)), float(min(1.0, center + half))]


def spectral_entropy(x: np.ndarray) -> float:
    """Entropie spectrale normalisée [0, 1] basée sur le périodogramme FFT."""
    x = np.asarray(x, dtype=float)
    x = x - np.mean(x)
    if len(x) < 8 or np.std(x) <= 1e-12:
        return 0.0
    psd = np.abs(np.fft.rfft(x))[1:] ** 2
    s = np.sum(psd)
    if s <= 0:
        return 0.0
    p = psd / s
    p = p[p > 0]
    return float(-np.sum(p * np.log(p)) / math.log(len(psd)))


def cusum_max_stat(x: np.ndarray) -> float:
    """Statistique de rupture CUSUM normalisée max_t |S_t| / (std * sqrt(n))."""
    x = np.asarray(x, dtype=float)
    s = np.std(x)
    if len(x) < 4 or s <= 1e-12:
        return 0.0
    z = (x - np.mean(x)) / s
    cs = np.cumsum(z) / math.sqrt(len(x))
    return float(np.max(np.abs(cs)))


def stationarity_guard(x: np.ndarray) -> Dict[str, Any]:
    """Garde de stationnarité simple (dérive linéaire R² et ratio de variance 2e/1re moitié)."""
    x = np.asarray(x, dtype=float)
    n = len(x)
    t = np.arange(n, dtype=float)
    slope, intercept, r_val, _, _ = stats.linregress(t, x)
    r2_trend = float(r_val ** 2)
    mid = n // 2
    v1 = float(np.var(x[:mid]) + 1e-12)
    v2 = float(np.var(x[mid:]) + 1e-12)
    var_ratio = float(v2 / v1)
    is_nonstat = bool(r2_trend > 0.25 or var_ratio > 2.5 or var_ratio < 0.4)
    return {
        "trend_r2": r2_trend,
        "half_var_ratio": var_ratio,
        "non_stationary_flag": is_nonstat,
    }

# Full module (IAAFT, tlog_features_6, evaluate_c7_c8_loo, auc_mann_whitney)
# is available in the local verified ZIP package.
print("tlog_longitudinal core + stationarity guard loaded")
