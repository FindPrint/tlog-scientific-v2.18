#!/usr/bin/env python3
# -*- coding: utf-8 -*-
"""
Module longitudinal T_log (v2.20.0) :
- 6 descripteurs compacts C7/C8 + métrique de Mahalanobis leave-one-out (LOO) bloc-diagonale.
- Baselines scalaires classiques (lag-1, variance, entropie spectrale, CUSUM).
- Garde de stationnarité (dérive linéaire R² et ratio de variance inter-moitiés).

TRANSPA­RENCE MÉTHODOLOGIQUE (audit v2.20.0) :
Les 6 descripteurs rapides de `tlog_features_6` sont des proxies compacts calibrés pour
l'évaluation reproductible rapide et l'ablation LOPO :
  - Bloc C7 (contre bruit blanc gaussien) :
      [0] C1_confinement : -log(std(dernier quart) / std(premier quart))
      [1] C2_roughness   : std(diff(x)) / std(x)  [proxy rapide, ≠ Higuchi du monolithe v2.17]
      [2] C4_lag1        : autocorrélation lag-1  [C3 TwoNN non inclus dans ce proxy rapide]
  - Bloc C8 (contre substituts IAAFT préservant amplitude et spectre) :
      [3] C5_sq          : autocorrélation lag-1 de (x - mean)²  [proxy rapide, ≠ Levina-Bickel]
      [4] C6_asym        : asymétrie de retournement temporel E[(Δx/σ)³] [proxy rapide, ≠ SampleEn]
      [5] C6_vol         : autocorrélation lag-1 de |x - mean| (extension volatilité v2.1)
"""

from __future__ import annotations

import math
from typing import Dict, Any, List, Tuple
import numpy as np
from scipy import stats


def wilson_ci(k: int, n: int, z: float = 1.959963984540054) -> List[float]:
    """Intervalle de confiance à 95 % de Wilson pour une proportion k/n."""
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
    s = float(np.sum(psd))
    if s <= 0.0:
        return 0.0
    p = psd / s
    p = p[p > 0]
    denom = math.log(len(psd))
    if denom <= 0.0:
        return 0.0
    return float(-np.sum(p * np.log(p)) / denom)


def cusum_max_stat(x: np.ndarray) -> float:
    """Statistique de rupture CUSUM normalisée max_t |S_t| / (std * sqrt(n))."""
    x = np.asarray(x, dtype=float)
    s = float(np.std(x))
    if len(x) < 4 or s <= 1e-12:
        return 0.0
    z = (x - np.mean(x)) / s
    cs = np.cumsum(z) / math.sqrt(len(x))
    return float(np.max(np.abs(cs)))


def stationarity_guard(x: np.ndarray) -> Dict[str, Any]:
    """Garde de stationnarité simple (dérive linéaire R² et ratio de variance 2e/1re moitié)."""
    x = np.asarray(x, dtype=float)
    n = len(x)
    if n < 6 or float(np.std(x)) <= 1e-12:
        return {
            "trend_r2": 0.0,
            "half_var_ratio": 1.0,
            "non_stationary_flag": False,
        }
    t = np.arange(n, dtype=float)
    _, _, r_val, _, _ = stats.linregress(t, x)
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


def iaaft_surrogate(x: np.ndarray, rng: np.random.Generator, n_iter: int = 12) -> np.ndarray:
    """Substitut IAAFT (classe C8) préservant la distribution marginale et le spectre d'amplitude."""
    x = np.asarray(x, dtype=float)
    sorted_x = np.sort(x, kind="stable")
    amp = np.abs(np.fft.rfft(x))
    scale_amp = float(np.max(amp)) + 1e-12
    y = rng.permutation(x)
    for _ in range(n_iter):
        fy = np.fft.rfft(y)
        mag = np.abs(fy)
        # Évite la phase indéterminée atan2(±0, ±0) sur les modes nuls/quasi-nuls des séries discrètes
        valid = mag > (1e-11 * scale_amp)
        unit_phase = np.where(valid, fy / np.where(valid, mag, 1.0), 1.0 + 0.0j)
        y_spec = np.fft.irfft(amp * unit_phase, n=len(x))
        sd_spec = float(np.std(y_spec)) + 1e-12
        y_norm = np.round((y_spec - float(np.mean(y_spec))) / sd_spec, 11)
        order = np.argsort(y_norm, kind="stable")
        y = np.empty_like(x)
        y[order] = sorted_x
    return y


def _safe_lag1(v: np.ndarray) -> float:
    if len(v) < 3:
        return 0.0
    a, b = v[:-1], v[1:]
    if float(np.std(a)) <= 1e-12 or float(np.std(b)) <= 1e-12:
        return 0.0
    val = float(np.corrcoef(a, b)[0, 1])
    return 0.0 if not math.isfinite(val) else val


def tlog_features_6(x: np.ndarray) -> np.ndarray:
    """
    6 proxies compacts (zéro NaN même sur série constante) :
    - bloc C7 [0:3] : C1_confinement, C2_roughness (std(diff)/std), C4_lag1
    - bloc C8 [3:6] : C5_sq (lag1 de x²), C6_asym (E[(dx/std)³]), C6_vol (lag1 de |x-x̄|)
    """
    x = np.asarray(x, dtype=float)
    n = len(x)
    xm = x - np.mean(x)
    std = float(np.std(xm))
    if n < 6 or std <= 1e-12:
        return np.zeros(6, dtype=float)
    q = max(4, n // 4)
    std_first = float(np.std(xm[:q]))
    std_last = float(np.std(xm[-q:]))
    c1 = float(-math.log(max(std_last, 1e-300) / max(std_first, 1e-300))) if (std_first > 1e-12 and std_last > 1e-12) else 0.0
    c2 = float(np.std(np.diff(xm)) / std)
    c4 = _safe_lag1(xm)
    x2 = xm ** 2
    c5_sq = _safe_lag1(x2 - np.mean(x2))
    dx = np.diff(xm) / std
    c6_asym = float(np.mean(dx ** 3))
    ax = np.abs(xm)
    c6_vol = _safe_lag1(ax - np.mean(ax))
    return np.array([c1, c2, c4, c5_sq, c6_asym, c6_vol], dtype=float)


POLARITY_6 = np.array([+1.0, -1.0, +1.0, +1.0, +1.0, +1.0], dtype=float)


def _rank_normal_z(obs: np.ndarray, nulls: np.ndarray, pol: np.ndarray) -> np.ndarray:
    m, k = nulls.shape
    z = np.zeros(k, dtype=float)
    for j in range(k):
        col = nulls[:, j]
        val = float(obs[j])
        # Reconnaît les égalités mathématiques à 1e-11 près (bruit ULP FMA/libm sur séries discrètes)
        eq = np.isclose(col, val, rtol=1e-11, atol=1e-11)
        lt = (col < val) & (~eq)
        r = float(np.sum(lt) + 0.5 * np.sum(eq))
        u = float(np.clip((r + 0.5) / (m + 1.0), 1e-4, 1.0 - 1e-4))
        z[j] = pol[j] * stats.norm.ppf(u)
    return z


def evaluate_c7_c8_loo(
    x: np.ndarray,
    rng: np.random.Generator,
    n_null: int = 49,
    shrink: float = 0.20,
    n_iaaft_iter: int = 12,
) -> Dict[str, Any]:
    """Évalue une série temporelle contre ses nuls C7 (bruit blanc) et C8 (IAAFT) en Mahalanobis LOO."""
    x = np.asarray(x, dtype=float)
    n = len(x)
    obs_f = tlog_features_6(x)
    c7_null = np.array([tlog_features_6(rng.normal(0.0, 1.0, n)) for _ in range(n_null)])
    c8_null = np.array([tlog_features_6(iaaft_surrogate(x, rng, n_iter=n_iaaft_iter)) for _ in range(n_null)])

    def block_loo(obs_b: np.ndarray, null_b: np.ndarray, pol_b: np.ndarray) -> Tuple[float, float, float, np.ndarray]:
        m, d = null_b.shape
        z_obs = _rank_normal_z(obs_b, null_b, pol_b)
        z_null = np.zeros((m, d), dtype=float)
        for i in range(m):
            mask = np.ones(m, dtype=bool)
            mask[i] = False
            z_null[i] = _rank_normal_z(null_b[i], null_b[mask], pol_b)
        cov = np.cov(z_null, rowvar=False)
        inv_s = np.linalg.pinv((1.0 - shrink) * cov + shrink * np.eye(d))
        d2_obs = float(z_obs @ inv_s @ z_obs)
        d2_null = np.zeros(m, dtype=float)
        for i in range(m):
            mask = np.ones(m, dtype=bool)
            mask[i] = False
            c_i = np.cov(z_null[mask], rowvar=False)
            inv_i = np.linalg.pinv((1.0 - shrink) * c_i + shrink * np.eye(d))
            d2_null[i] = float(z_null[i] @ inv_i @ z_null[i])
        p = float((np.sum(d2_null >= d2_obs) + 1.0) / (m + 1.0))
        return math.sqrt(max(0.0, d2_obs)), p, d2_obs, d2_null

    dm7, p7, d2_7, dn7 = block_loo(obs_f[:3], c7_null[:, :3], POLARITY_6[:3])
    dm8, p8, d2_8, dn8 = block_loo(obs_f[3:], c8_null[:, 3:], POLARITY_6[3:])
    d2_tot = d2_7 + d2_8
    p_tot = float((np.sum((dn7 + dn8) >= d2_tot) + 1.0) / (n_null + 1.0))
    return {
        "dM_C7": dm7,
        "p_C7": p7,
        "dM_C8": dm8,
        "p_C8": p8,
        "dM_total": math.sqrt(max(0.0, d2_tot)),
        "p_total": p_tot,
        "C1_confinement": float(obs_f[0]),
        "C2_roughness": float(obs_f[1]),
        "C4_lag1": float(obs_f[2]),
        "C5_sq": float(obs_f[3]),
        "C6_asym": float(obs_f[4]),
        "C6_vol": float(obs_f[5]),
        "baseline_mean": float(np.mean(x)),
        "baseline_std": float(np.std(x)),
        "baseline_variance": float(np.var(x)),
        "baseline_spectral_entropy": spectral_entropy(x),
        "baseline_cusum_max": cusum_max_stat(x),
        "stationarity": stationarity_guard(x),
    }


def auc_mann_whitney_signed(pos: np.ndarray, neg: np.ndarray) -> float:
    """AUC ROC signée exacte P(pos > neg) + 0.5*P(pos == neg) dans [0, 1] sans pliage optimiste."""
    pos = np.asarray(pos, dtype=float)
    neg = np.asarray(neg, dtype=float)
    if len(pos) == 0 or len(neg) == 0:
        return 0.5
    u, _ = stats.mannwhitneyu(pos, neg, alternative="two-sided")
    return float(u / (len(pos) * len(neg)))


def auc_mann_whitney_unsigned(pos: np.ndarray, neg: np.ndarray) -> float:
    """Séparation bidirectionnelle max(AUC, 1-AUC) (uniquement pour comparaisons historiques explicites)."""
    auc = auc_mann_whitney_signed(pos, neg)
    return max(auc, 1.0 - auc)
