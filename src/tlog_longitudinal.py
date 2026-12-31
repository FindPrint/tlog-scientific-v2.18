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

# ... (rest of file truncated for this call; full content pushed in next step if needed)
print('Full file will be committed separately if required')
