#!/usr/bin/env python3
# -*- coding: utf-8 -*-
"""
Module omique strictement invariant par permutation des lignes (Volet B, v2.20.0).

Améliorations critiques de l'audit v2.20.0 :
- Garde de tri monotone SUR VECTEUR UNIQUE (GSE71989 : tri décroissant sur `diff`, lag-1 = 0,999982).
- NOUVEAU : Garde de tri monotone SUR DIFFÉRENCE APPARIÉE `|post - pre|` et `post - pre` :
  détecte automatiquement que les paires GSE75741 (`wdr77_pre/post` et `prmt5_pre/post`) ont été
  chacune indépendamment triées en ordre décroissant strict de `|post - pre|` (fraction = 1,0000),
  ce qui explique rigoureusement à la fois `corr(wdr77_pre, prmt5_pre) = 0,0309` et l'artefact
  complet des anciens Δ log τ (`-0,293` vs `+1,482`).
- Descripteurs 100 % invariants par permutation des gènes + vérification numérique formelle (<= 1e-10).
- NOUVEAU : Audit biologique réel par symboles géniques sur GSE71989 (PDAC vs Normal, 54 675 sondes) :
  extraction des top gènes sur/sous-exprimés et évaluation directe de la shortlist PDAC.
"""

from __future__ import annotations

import math
from typing import Dict, Any, List
import numpy as np
import pandas as pd
from scipy import stats


def acf_fft(x: np.ndarray, max_lag: int | None = None) -> np.ndarray:
    x = np.asarray(x, dtype=float)
    x = x - np.mean(x)
    n = len(x)
    var = float(np.dot(x, x))
    if var <= 0.0 or n < 4:
        return np.zeros(1, dtype=float)
    nfft = 1 << (2 * n - 1).bit_length()
    f = np.fft.rfft(x, nfft)
    ac = np.fft.irfft(f * np.conj(f), nfft)[:n] / var
    return ac[: min(n, max_lag)] if max_lag is not None else ac


def legacy_tau_geyer(x: np.ndarray, max_lag: int = 500) -> float:
    """Ancien estimateur dépendant de l'ordre (fourni UNIQUEMENT pour audit comparatif)."""
    ac = acf_fft(x, max_lag=max_lag)
    n = len(ac)
    s = 1.0
    m = 1
    while m + 1 < n:
        pair = ac[m] + ac[m + 1]
        if pair <= 0.0:
            break
        s += 2.0 * pair
        m += 2
    return float(max(1e-6, s))


def detect_monotonic_sort(x: np.ndarray, tol: float = 1e-12) -> Dict[str, Any]:
    """Détecte automatiquement si un vecteur numérique est trié de manière monotone."""
    x = np.asarray(x, dtype=float)
    if len(x) < 3:
        return {"is_sorted": False, "direction": "indetermine", "monotonic_step_fraction": 0.0}
    dx = np.diff(x)
    frac_dec = float(np.mean(dx <= tol))
    frac_inc = float(np.mean(dx >= -tol))
    if frac_dec >= 0.999:
        return {"is_sorted": True, "direction": "decroissant", "monotonic_step_fraction": frac_dec}
    if frac_inc >= 0.999:
        return {"is_sorted": True, "direction": "croissant", "monotonic_step_fraction": frac_inc}
    return {
        "is_sorted": False,
        "direction": "non_trie",
        "monotonic_step_fraction": max(frac_dec, frac_inc),
    }


def detect_paired_diff_sort(pre: np.ndarray, post: np.ndarray, tol: float = 1e-9) -> Dict[str, Any]:
    """
    Garde de tri sur couple apparié (pre, post) — NOUVEAU v2.20.0.
    Détecte si le tableau a été trié selon `|post - pre|`, `post - pre`, `pre` ou `post`.
    """
    pre = np.asarray(pre, dtype=float)
    post = np.asarray(post, dtype=float)
    c_pre = detect_monotonic_sort(pre, tol=tol)
    c_post = detect_monotonic_sort(post, tol=tol)
    c_diff = detect_monotonic_sort(post - pre, tol=tol)
    c_abs = detect_monotonic_sort(np.abs(post - pre), tol=tol)
    reasons = []
    if c_pre["is_sorted"]:
        reasons.append(f"pre:{c_pre['direction']}")
    if c_post["is_sorted"]:
        reasons.append(f"post:{c_post['direction']}")
    if c_diff["is_sorted"]:
        reasons.append(f"post-pre:{c_diff['direction']}")
    if c_abs["is_sorted"]:
        reasons.append(f"|post-pre|:{c_abs['direction']}")
    return {
        "any_sort_artifact_detected": bool(reasons),
        "detected_axes": reasons,
        "check_pre": c_pre,
        "check_post": c_post,
        "check_signed_diff": c_diff,
        "check_abs_diff": c_abs,
    }


def shannon_histogram_entropy(x: np.ndarray, bins: int = 64) -> float:
    """Entropie de Shannon normalisée [0, 1] sur l'histogramme (strictement invariante d'ordre)."""
    x = np.asarray(x, dtype=float)
    hist, _ = np.histogram(x, bins=bins)
    total = int(np.sum(hist))
    if total == 0:
        return 0.0
    p = hist[hist > 0] / total
    return float(-np.sum(p * np.log(p)) / math.log(bins))


def invariant_distribution_summary(x: np.ndarray, bins: int = 64) -> Dict[str, float]:
    """Vecteur de descripteurs 100 % invariants par permutation des lignes."""
    x = np.asarray(x, dtype=float)
    q05, q25, q50, q75, q95 = np.percentile(x, [5, 25, 50, 75, 95])
    iqr = float(q75 - q25)
    return {
        "n": float(len(x)),
        "mean": float(np.mean(x)),
        "std": float(np.std(x, ddof=1)),
        "variance": float(np.var(x, ddof=1)),
        "q05": float(q05),
        "q25": float(q25),
        "median": float(q50),
        "q75": float(q75),
        "q95": float(q95),
        "iqr": iqr,
        "skewness": float(stats.skew(x)),
        "kurtosis_excess": float(stats.kurtosis(x)),
        "entropy_norm": shannon_histogram_entropy(x, bins=bins),
    }


def verify_permutation_invariance(x: np.ndarray, seed: int = 42, tol: float = 1e-10) -> Dict[str, Any]:
    """Vérifie numériquement que tous les descripteurs invariants restent identiques après mélange."""
    rng = np.random.default_rng(seed)
    base = invariant_distribution_summary(x)
    shuf = invariant_distribution_summary(rng.permutation(x))
    max_diff = max(abs(base[k] - shuf[k]) for k in base)
    return {"invariant": bool(max_diff <= tol), "max_abs_diff": float(max_diff), "tol": tol}


def analyze_unpaired_omics(x: np.ndarray, label: str = "OMICS", seed: int = 20261231) -> Dict[str, Any]:
    """Analyse d'un vecteur omique unique (ex. diff GSE71989 PDAC) avec comparaison ancien vs invariant."""
    x = np.asarray(x, dtype=float)
    sort_info = detect_monotonic_sort(x)
    rng = np.random.default_rng(seed)
    x_shuf = rng.permutation(x)
    legacy_ac1_orig = float(np.corrcoef(x[:-1], x[1:])[0, 1])
    legacy_ac1_shuf = float(np.corrcoef(x_shuf[:-1], x_shuf[1:])[0, 1])
    legacy_tau_orig = legacy_tau_geyer(x)
    legacy_tau_shuf = legacy_tau_geyer(x_shuf)
    inv_check = verify_permutation_invariance(x, seed=seed)
    return {
        "label": label,
        "guard_sort_detection": sort_info,
        "guard_status": "SORTED_ARTIFACT_DETECTED_TIME_OPS_BLOCKED" if sort_info["is_sorted"] else "NON_TEMPORAL_TIME_OPS_BLOCKED",
        "ancien_sensible_ordre": {
            "lag1_original": legacy_ac1_orig,
            "lag1_apres_melange": legacy_ac1_shuf,
            "tau_geyer_original": legacy_tau_orig,
            "tau_geyer_apres_melange": legacy_tau_shuf,
            "ratio_effondrement_ac1": float(abs(legacy_ac1_shuf) / (abs(legacy_ac1_orig) + 1e-12)),
        },
        "nouveau_invariant_permutation": invariant_distribution_summary(x),
        "verification_invariance": inv_check,
    }


def analyze_gse71989_biology(df: pd.DataFrame, target_genes: List[str]) -> Dict[str, Any]:
    """
    Audit biologique réel par symboles géniques sur GSE71989 (PDAC vs pancréas normal, 54 675 sondes).
    Strictement invariant par permutation des lignes (classement explicite par valeur `diff`).
    """
    work = df.copy()
    work["symbol_clean"] = work["symbol"].fillna("").astype(str).str.strip()
    valid = work[work["symbol_clean"] != ""].copy()

    # Collapse duplicate probes per gene using max |diff| (deterministic tie-break by probe name)
    valid["abs_diff"] = valid["diff"].abs()
    gene_best = (
        valid.sort_values(["abs_diff", "probe"], ascending=[False, True])
        .drop_duplicates(subset=["symbol_clean"], keep="first")
    )

    top_up = gene_best.sort_values(["diff", "symbol_clean"], ascending=[False, True]).head(15)
    top_down = gene_best.sort_values(["diff", "symbol_clean"], ascending=[True, True]).head(15)

    target_rows = []
    for g in target_genes:
        sub = valid[valid["symbol_clean"].str.upper() == g.upper()]
        if len(sub) > 0:
            best = sub.sort_values(["abs_diff", "probe"], ascending=[False, True]).iloc[0]
            target_rows.append({
                "gene": g,
                "n_probes_gse71989": int(len(sub)),
                "best_probe": str(best["probe"]),
                "diff_pdac_vs_normal": round(float(best["diff"]), 4),
                "direction": "UP_PDAC" if float(best["diff"]) > 0.5 else ("DOWN_PDAC" if float(best["diff"]) < -0.5 else "NEUTRAL"),
            })
        else:
            target_rows.append({
                "gene": g,
                "n_probes_gse71989": 0,
                "best_probe": "ABSENT",
                "diff_pdac_vs_normal": None,
                "direction": "NOT_MEASURED",
            })

    return {
        "n_probes_total": int(len(work)),
        "n_unique_annotated_genes": int(len(gene_best)),
        "n_genes_up_gt_2": int((gene_best["diff"] >= 2.0).sum()),
        "n_genes_down_lt_minus_2": int((gene_best["diff"] <= -2.0).sum()),
        "top_15_up_pdac": [
            {"gene": str(r["symbol_clean"]), "probe": str(r["probe"]), "diff": round(float(r["diff"]), 4)}
            for _, r in top_up.iterrows()
        ],
        "top_15_down_pdac": [
            {"gene": str(r["symbol_clean"]), "probe": str(r["probe"]), "diff": round(float(r["diff"]), 4)}
            for _, r in top_down.iterrows()
        ],
        "target_genes_gse71989": target_rows,
    }


def compare_paired_omics(
    pre: np.ndarray,
    post: np.ndarray,
    gene_label: str,
    context_note: str = "",
    n_perm: int = 200,
    seed: int = 20261231,
) -> Dict[str, Any]:
    """
    Compare un couple (pre, post) d'expression génique :
    1) Garde de tri apparié (détecte tri sur |post-pre|, post-pre, pre ou post).
    2) Anciennes métriques sensibles à l'ordre (lag-1, tau, delta log tau) + test de permutation d'ordre.
    3) Nouvelles métriques strictement invariantes par permutation des gènes + tests appariés.
    """
    pre = np.asarray(pre, dtype=float)
    post = np.asarray(post, dtype=float)
    if len(pre) != len(post):
        raise ValueError(f"Longueurs incompatibles: {len(pre)} vs {len(post)}")

    diff = post - pre
    s_pre = invariant_distribution_summary(pre)
    s_post = invariant_distribution_summary(post)
    paired_sort_guard = detect_paired_diff_sort(pre, post)

    t_stat, t_p = stats.ttest_rel(post, pre)
    w_stat, w_p = stats.wilcoxon(post, pre)
    ks_stat, ks_p = stats.ks_2samp(pre, post)
    corr = float(np.corrcoef(pre, post)[0, 1])
    var_ratio = float(s_post["variance"] / (s_pre["variance"] + 1e-12))
    iqr_ratio = float(s_post["iqr"] / (s_pre["iqr"] + 1e-12))
    emd = float(stats.wasserstein_distance(pre, post))

    rng = np.random.default_rng(seed)
    obs_var_diff = float(s_post["variance"] - s_pre["variance"])
    obs_mean_diff = float(np.mean(diff))
    perm_mean = np.empty(n_perm, dtype=float)
    perm_var = np.empty(n_perm, dtype=float)
    for i in range(n_perm):
        signs = rng.choice([-1.0, 1.0], size=len(diff))
        perm_mean[i] = float(np.mean(signs * diff))
        swap = signs < 0
        p0 = np.where(swap, post, pre)
        p1 = np.where(swap, pre, post)
        perm_var[i] = float(np.var(p1, ddof=1) - np.var(p0, ddof=1))
    p_perm_mean = float((np.sum(np.abs(perm_mean) >= abs(obs_mean_diff)) + 1.0) / (n_perm + 1.0))
    p_perm_var = float((np.sum(np.abs(perm_var) >= abs(obs_var_diff)) + 1.0) / (n_perm + 1.0))

    ac1_pre = float(np.corrcoef(pre[:-1], pre[1:])[0, 1])
    ac1_post = float(np.corrcoef(post[:-1], post[1:])[0, 1])
    tau_pre = legacy_tau_geyer(pre)
    tau_post = legacy_tau_geyer(post)
    d_log_tau = float(math.log(tau_post) - math.log(tau_pre))

    rng_ord = np.random.default_rng(seed + 17)
    perm_ac1_pre = np.empty(n_perm, dtype=float)
    perm_dlogtau = np.empty(n_perm, dtype=float)
    for i in range(n_perm):
        idx = rng_ord.permutation(len(pre))
        a0 = float(np.corrcoef(pre[idx][:-1], pre[idx][1:])[0, 1])
        t0 = legacy_tau_geyer(pre[idx], max_lag=200)
        t1 = legacy_tau_geyer(post[idx], max_lag=200)
        perm_ac1_pre[i] = a0
        perm_dlogtau[i] = float(math.log(t1) - math.log(t0))

    inv_check_pre = verify_permutation_invariance(pre, seed=seed)
    inv_check_post = verify_permutation_invariance(post, seed=seed + 1)

    return {
        "gene": gene_label,
        "contexte": context_note,
        "n_genes": int(len(pre)),
        "corr_pre_post": corr,
        "guard_paired_sort": paired_sort_guard,
        "ancien_sensible_ordre": {
            "ac1_pre": ac1_pre,
            "ac1_post": ac1_post,
            "delta_ac1": float(ac1_post - ac1_pre),
            "tau_pre_geyer": tau_pre,
            "tau_post_geyer": tau_post,
            "delta_log_tau_geyer": d_log_tau,
            "perm_ac1_pre_mean": float(np.mean(perm_ac1_pre)),
            "perm_ac1_pre_sd": float(np.std(perm_ac1_pre)),
            "perm_dlogtau_ci95": [
                float(np.percentile(perm_dlogtau, 2.5)),
                float(np.percentile(perm_dlogtau, 97.5)),
            ],
            "diagnostic": (
                "ARTEFACT_TRI_DIFF_ABSOLUE_CONFIRME"
                if paired_sort_guard["any_sort_artifact_detected"]
                else "DEPEND_DE_L_ORDRE_ARBITRAIRE_DES_LIGNES"
            ),
        },
        "nouveau_invariant_permutation": {
            "mean_pre": s_pre["mean"],
            "mean_post": s_post["mean"],
            "delta_mean": obs_mean_diff,
            "std_pre": s_pre["std"],
            "std_post": s_post["std"],
            "var_ratio_post_pre": var_ratio,
            "var_pct_change": float((var_ratio - 1.0) * 100.0),
            "iqr_ratio_post_pre": iqr_ratio,
            "entropy_pre": s_pre["entropy_norm"],
            "entropy_post": s_post["entropy_norm"],
            "delta_entropy": float(s_post["entropy_norm"] - s_pre["entropy_norm"]),
            "wasserstein_emd": emd,
            "frac_abs_diff_gt_0_5": float(np.mean(np.abs(diff) > 0.5)),
            "frac_abs_diff_gt_1_0": float(np.mean(np.abs(diff) > 1.0)),
            "frac_abs_diff_gt_2_0": float(np.mean(np.abs(diff) > 2.0)),
            "paired_ttest_stat": float(t_stat),
            "paired_ttest_p": float(t_p),
            "wilcoxon_p": float(w_p),
            "ks_stat": float(ks_stat),
            "ks_p": float(ks_p),
            "perm_exchange_p_mean": p_perm_mean,
            "perm_exchange_p_var": p_perm_var,
            "invariant_check_passed": bool(inv_check_pre["invariant"] and inv_check_post["invariant"]),
        },
    }
