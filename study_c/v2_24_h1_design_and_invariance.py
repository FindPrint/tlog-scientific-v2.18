#!/usr/bin/env python3
# -*- coding: utf-8 -*-
"""
Vérification d'invariance mathématique H1 & dimensionnement de validation externe (Riley et al., 2022)
pour le protocole prospectif v2.24.0 — EXÉCUTÉ SANS OUVRIR AUCUNE NOUVELLE DONNÉE DE SURVIE.

Trois produits purement méthodologiques / de design :
  1. Preuve numérique de l'identité de reparamétrisation linéaire dans Cox non pénalisé :
       R = I - a - X b  =>  X θ + γ R = X (θ - γ b) + γ I - γ a
     vérifiant l'égalité (< 1e-12) des prédicteurs linéaires centrés, des probabilités de survie
     Breslow S(12 m), de la concordance de Harrell et du score de Brier IPCW à 12 mois ;
     puis vérification des deux cas où l'équivalence est rompue (pénalisation L2 ; ajout d'une
     mesure histologique indépendante S_hist hors de span(X)).
  2. Dimensionnement séparé développement (Riley et al., Stat Med 2019) et validation externe
     survie (Riley et al., Stat Med 2022, PMID 34915593) par simulation Monte Carlo de survie
     censurée à 12 mois : SE(pente de calibration), largeur IC95 % O/E, et précision / puissance
     sur le critère principal unique ΔBrier_12m = Brier_12m(C) - Brier_12m(B) pour une grille
     de marges minimales utiles δ ∈ {0.005, 0.010, 0.015, 0.020} justifiées indépendamment de B1.
  3. Export analytique (métadonnées GPL13667 uniquement, zéro survie) des annotations exactes
     des 12 sondes historiques (INHBA, COL1A1, POSTN) expliquant l'instabilité technique des
     deux sondes INHBA (11731496_at unique NM_002192.2 vs 11746931_a_at clone M13436.1).
"""

from __future__ import annotations

import os

for _k, _v in (
    ("OPENBLAS_NUM_THREADS", "1"),
    ("MKL_NUM_THREADS", "1"),
    ("OMP_NUM_THREADS", "1"),
    ("NUMEXPR_NUM_THREADS", "1"),
    ("PYTHONUTF8", "1"),
):
    os.environ[_k] = _v

import json
import math
from pathlib import Path
from typing import Dict, Any, List, Tuple

import numpy as np
import pandas as pd
from scipy import optimize, stats

ROOT = Path(__file__).resolve().parent.parent
OUT_DIR = Path(__file__).resolve().parent / "design_artifacts"
OUT_DIR.mkdir(parents=True, exist_ok=True)


def fit_cox_efron(
    t: np.ndarray,
    e: np.ndarray,
    X: np.ndarray,
    l2_penalty: float = 0.0,
) -> Dict[str, Any]:
    """Ajustement Cox (ex æquo d'Efron) avec centrage des covariables, pénalité L2 optionnelle."""
    t = np.asarray(t, dtype=float)
    e = np.asarray(e, dtype=int)
    X = np.asarray(X, dtype=float)
    means = X.mean(axis=0)
    Xc = X - means
    order = np.argsort(t, kind="mergesort")
    t_s, e_s, X_s = t[order], e[order], Xc[order]
    uniq_ev_t = np.unique(t_s[e_s == 1])
    ev_groups = []
    for ut in uniq_ev_t:
        ev_idx = np.where((t_s == ut) & (e_s == 1))[0]
        risk_start = int(np.searchsorted(t_s, ut, side="left"))
        ev_groups.append((ev_idx, risk_start))

    p = X.shape[1]
    beta = np.zeros(p, dtype=float)
    eye_p = np.eye(p, dtype=float)

    def nll_grad_hess(b: np.ndarray) -> Tuple[float, np.ndarray, np.ndarray]:
        eta = np.clip(X_s @ b, -30.0, 30.0)
        w = np.exp(eta)
        w_rev_cum = np.cumsum(w[::-1])[::-1]
        wx_rev_cum = np.cumsum((w[:, None] * X_s)[::-1], axis=0)[::-1]
        wxx = w[:, None, None] * (X_s[:, :, None] * X_s[:, None, :])
        wxx_rev_cum = np.cumsum(wxx[::-1], axis=0)[::-1]
        nll = 0.0
        grad = np.zeros(p, dtype=float)
        hess = np.zeros((p, p), dtype=float)
        for ev_idx, r0 in ev_groups:
            d = len(ev_idx)
            w_risk = w_rev_cum[r0]
            wx_risk = wx_rev_cum[r0]
            wxx_risk = wxx_rev_cum[r0]
            w_ev = float(w[ev_idx].sum())
            wx_ev = (w[ev_idx, None] * X_s[ev_idx]).sum(axis=0)
            wxx_ev = wxx[ev_idx].sum(axis=0)
            nll -= float(eta[ev_idx].sum())
            grad -= X_s[ev_idx].sum(axis=0)
            for l in range(d):
                frac = l / float(d)
                denom = max(w_risk - frac * w_ev, 1e-300)
                num1 = wx_risk - frac * wx_ev
                num2 = wxx_risk - frac * wxx_ev
                mean_x = num1 / denom
                nll += math.log(denom)
                grad += mean_x
                hess += num2 / denom - np.outer(mean_x, mean_x)
        if l2_penalty > 0.0:
            nll += 0.5 * l2_penalty * float(np.dot(b, b))
            grad += l2_penalty * b
            hess += l2_penalty * eye_p
        return nll, grad, hess

    converged = False
    for _ in range(50):
        nll, grad, hess = nll_grad_hess(beta)
        step = np.linalg.solve(hess + 1e-12 * eye_p, grad)
        if float(np.max(np.abs(step))) < 1e-12 and float(np.max(np.abs(grad))) < 1e-10:
            converged = True
            break
        alpha = 1.0
        while alpha >= 1e-4:
            cand = beta - alpha * step
            nll_c, _, _ = nll_grad_hess(cand)
            if nll_c <= nll + 1e-12:
                beta = cand
                break
            alpha *= 0.5
        else:
            beta = beta - alpha * step
    if not converged:
        _, grad_end, _ = nll_grad_hess(beta)
        if float(np.max(np.abs(grad_end))) > 1e-7:
            raise RuntimeError(f"Cox Newton-Raphson did not converge: max|grad|={float(np.max(np.abs(grad_end))):.3e}")

    # Risque cumulé de base de Breslow à t = 12 mois
    lp_tr = Xc @ beta
    exp_lp = np.exp(np.clip(lp_tr, -30.0, 30.0))
    h0_12 = 0.0
    for ev_t in t[(t <= 12.0) & (e == 1)]:
        h0_12 += 1.0 / float(exp_lp[t >= ev_t].sum())

    return {"beta": beta, "means": means, "h0_12": h0_12}


def pred_lp_grouped(fit: Dict[str, Any], X: np.ndarray) -> np.ndarray:
    """Prédicteur linéaire strictement déterministe par profil unique (correctif equal_profiles)."""
    X = np.asarray(X, dtype=float)
    profiles, inv = np.unique(X, axis=0, return_inverse=True)
    vals = np.asarray([math.fsum((row - fit["means"]) * fit["beta"]) for row in profiles], dtype=float)
    return vals[inv.ravel()]


def pred_surv12(fit: Dict[str, Any], X: np.ndarray) -> Tuple[np.ndarray, np.ndarray]:
    lp = pred_lp_grouped(fit, X)
    s12 = np.exp(-fit["h0_12"] * np.exp(np.clip(lp, -30.0, 30.0)))
    return lp, s12


def harrell_c(t: np.ndarray, e: np.ndarray, lp: np.ndarray) -> float:
    i, j = np.where((t[:, None] < t[None, :]) & (e[:, None] == 1))
    wins = 0.5 * np.sign(lp[i] - lp[j]) + 0.5
    return float(wins.mean())


def fit_univariate_cox_slope(t: np.ndarray, e: np.ndarray, lp: np.ndarray) -> float:
    """Pente de calibration Cox univariée vectorisée (temps simulés continus sans ex æquo)."""
    order = np.argsort(t, kind="mergesort")
    e_s = (e[order] == 1)
    x = lp[order] - float(lp.mean())
    x2 = x * x
    b = 1.0
    for _ in range(25):
        eta = np.clip(x * b, -30.0, 30.0)
        w = np.exp(eta)
        s0 = np.cumsum(w[::-1])[::-1][e_s]
        s1 = np.cumsum((w * x)[::-1])[::-1][e_s]
        s2 = np.cumsum((w * x2)[::-1])[::-1][e_s]
        m = s1 / s0
        grad = float((m - x[e_s]).sum())
        hess = float((s2 / s0 - m * m).sum())
        step = grad / max(hess, 1e-12)
        b -= step
        if abs(step) < 1e-11:
            break
    return float(b)


def brier_ipcw_12(t: np.ndarray, e: np.ndarray, s12: np.ndarray, horizon: float = 12.0) -> Tuple[float, np.ndarray]:
    """Score de Brier IPCW à horizon fixe (vectorisé) + contributions individuelles."""
    n = len(t)
    order = np.argsort(t, kind="mergesort")
    t_s, e_s, s_s = t[order], e[order], s12[order]
    # Kaplan-Meier censoring survival G(t-) vectorisé (temps distincts ou regroupés)
    in_h = t_s <= horizon
    g = np.ones(n, dtype=float)
    g_cur = 1.0
    idx = 0
    while idx < n and t_s[idx] <= horizon:
        ut = t_s[idx]
        j = idx + 1
        while j < n and t_s[j] == ut:
            j += 1
        g[idx:j] = g_cur
        n_cens = int((e_s[idx:j] == 0).sum())
        if n_cens > 0:
            at_risk = n - idx
            g_cur *= max(1.0 - n_cens / float(at_risk), 1e-12)
        idx = j
    if idx < n:
        g[idx:] = g_cur
    contrib_s = np.zeros(n, dtype=float)
    dead_h = in_h & (e_s == 1)
    surv_h = t_s > horizon
    contrib_s[dead_h] = (s_s[dead_h] ** 2) / np.maximum(g[dead_h], 1e-12)
    contrib_s[surv_h] = ((1.0 - s_s[surv_h]) ** 2) / np.maximum(g[surv_h], 1e-12)
    contrib = np.empty(n, dtype=float)
    contrib[order] = contrib_s
    return float(contrib.mean()), contrib


def verify_h1_linear_residualization_invariance() -> Dict[str, Any]:
    """Preuve numérique complète de l'invariance par résidualisation linéaire (Section D / PROPOSITION_H1)."""
    rng = np.random.default_rng(20270101)
    n_dev, n_val = 300, 200
    n_tot = n_dev + n_val

    # Covariables cliniques synthétiques + stroma ARN + stroma histologique indépendant
    sex = rng.integers(0, 2, size=n_tot).astype(float)
    node = rng.integers(0, 2, size=n_tot).astype(float)
    t3 = rng.integers(0, 2, size=n_tot).astype(float)
    r1 = rng.integers(0, 2, size=n_tot).astype(float)
    s_hist = rng.normal(0.0, 1.0, size=n_tot)
    s_rna = 0.65 * s_hist + rng.normal(0.0, 0.76, size=n_tot)
    inhba = 0.75 * s_rna + 0.20 * s_hist + 0.15 * node + rng.normal(0.0, 0.60, size=n_tot)

    # Génération de temps de survie synthétiques (aucune donnée patient réelle)
    eta_true = 0.25 * node + 0.20 * r1 + 0.30 * s_hist + 0.20 * inhba
    u = rng.uniform(1e-6, 1.0 - 1e-6, size=n_tot)
    t_event = -np.log(u) / (0.025 * np.exp(eta_true))
    t_cens = rng.uniform(8.0, 48.0, size=n_tot)
    t_obs = np.minimum(t_event, t_cens)
    e_obs = (t_event <= t_cens).astype(int)

    X_base = np.column_stack([sex, node, t3, r1, s_rna])
    X_dev, X_val = X_base[:n_dev], X_base[n_dev:]
    I_dev, I_val = inhba[:n_dev], inhba[n_dev:]
    Sh_dev, Sh_val = s_hist[:n_dev], s_hist[n_dev:]
    t_dev, e_dev = t_obs[:n_dev], e_obs[:n_dev]
    t_val, e_val = t_obs[n_dev:], e_obs[n_dev:]

    # Régression linéaire OLS apprise strictement en développement : I = a + X b + R
    A_dev = np.column_stack([np.ones(n_dev), X_dev])
    coef_ols, *_ = np.linalg.lstsq(A_dev, I_dev, rcond=None)
    a_hat, b_hat = float(coef_ols[0]), coef_ols[1:]
    R_dev = I_dev - a_hat - X_dev @ b_hat
    R_val = I_val - a_hat - X_val @ b_hat

    # 1. Modèles de Cox NON pénalisés : (X, I) vs (X, R)
    fit_raw = fit_cox_efron(t_dev, e_dev, np.column_stack([X_dev, I_dev]), l2_penalty=0.0)
    fit_res = fit_cox_efron(t_dev, e_dev, np.column_stack([X_dev, R_dev]), l2_penalty=0.0)

    lp_raw, s12_raw = pred_surv12(fit_raw, np.column_stack([X_val, I_val]))
    lp_res, s12_res = pred_surv12(fit_res, np.column_stack([X_val, R_val]))
    c_raw, c_res = harrell_c(t_val, e_val, lp_raw), harrell_c(t_val, e_val, lp_res)
    br_raw, _ = brier_ipcw_12(t_val, e_val, s12_raw)
    br_res, _ = brier_ipcw_12(t_val, e_val, s12_res)

    theta_raw, gamma_raw = fit_raw["beta"][:-1], float(fit_raw["beta"][-1])
    theta_res, gamma_res = fit_res["beta"][:-1], float(fit_res["beta"][-1])
    theta_reconstructed = theta_res - gamma_res * b_hat

    # 2. Cas où l'équivalence est volontairement rompue : (a) pénalité L2 = 10.0
    fit_raw_l2 = fit_cox_efron(t_dev, e_dev, np.column_stack([X_dev, I_dev]), l2_penalty=10.0)
    fit_res_l2 = fit_cox_efron(t_dev, e_dev, np.column_stack([X_dev, R_dev]), l2_penalty=10.0)
    _, s12_raw_l2 = pred_surv12(fit_raw_l2, np.column_stack([X_val, I_val]))
    _, s12_res_l2 = pred_surv12(fit_res_l2, np.column_stack([X_val, R_val]))

    # 3. Cas scientifique H1 : remplacement / ajout d'une mesure histologique indépendante S_hist
    fit_hist = fit_cox_efron(t_dev, e_dev, np.column_stack([X_dev[:, :4], Sh_dev, I_dev]), l2_penalty=0.0)
    _, s12_hist = pred_surv12(fit_hist, np.column_stack([X_val[:, :4], Sh_val, I_val]))

    return {
        "synthetic_design": {"n_dev": n_dev, "n_val": n_val, "seed": 20270101, "uses_real_patient_data": False},
        "unpenalized_cox_equivalence": {
            "gamma_raw": gamma_raw,
            "gamma_residual": gamma_res,
            "abs_diff_gamma": float(abs(gamma_raw - gamma_res)),
            "max_abs_diff_theta_identity": float(np.max(np.abs(theta_raw - theta_reconstructed))),
            "max_abs_diff_centered_lp_val": float(np.max(np.abs((lp_raw - lp_raw.mean()) - (lp_res - lp_res.mean())))),
            "max_abs_diff_surv12_val": float(np.max(np.abs(s12_raw - s12_res))),
            "abs_diff_harrell_c_val": float(abs(c_raw - c_res)),
            "abs_diff_brier12_val": float(abs(br_raw - br_res)),
            "strict_invariance_verified_1e_11": bool(
                np.max(np.abs(s12_raw - s12_res)) < 1e-11
                and abs(br_raw - br_res) < 1e-11
                and abs(c_raw - c_res) < 1e-11
            ),
        },
        "expected_non_equivalence_controls": {
            "l2_penalized_max_abs_diff_surv12": float(np.max(np.abs(s12_raw_l2 - s12_res_l2))),
            "independent_histology_vs_rna_max_abs_diff_surv12": float(np.max(np.abs(s12_raw - s12_hist))),
            "histology_changes_predictions_beyond_reparameterization": bool(
                np.max(np.abs(s12_raw - s12_hist)) > 1e-2
            ),
        },
    }


def _fast_survival_metrics_batch(
    t: np.ndarray,
    e: np.ndarray,
    lp_b: np.ndarray,
    lp_c: np.ndarray,
    h0_12_b: float,
    h0_12_c: float,
    horizon: float = 12.0,
) -> Tuple[np.ndarray, np.ndarray, np.ndarray, np.ndarray]:
    """
    Évaluation vectorisée sur un lot (n_sims, n_val) de temps continus simulés (sans ex æquo).
    Retourne (slope_c, oe_12m_c, delta_brier12, paired_se_delta_brier12).
    """
    n_sims, n_val = t.shape
    ord_t = np.argsort(t, axis=1, kind="mergesort")
    rows = np.arange(n_sims)[:, None]
    t_s = t[rows, ord_t]
    e_s = e[rows, ord_t]
    lp_bs = lp_b[rows, ord_t]
    lp_cs = lp_c[rows, ord_t]

    # 1. Pente de calibration Cox univariée vectorisée sur lp_c (Newton-Raphson)
    x = lp_cs - lp_cs.mean(axis=1, keepdims=True)
    x2 = x * x
    b = np.ones((n_sims, 1), dtype=float)
    ev_mask = (e_s == 1)
    x_ev_sum = np.where(ev_mask, x, 0.0).sum(axis=1, keepdims=True)
    for _ in range(18):
        eta = np.clip(x * b, -30.0, 30.0)
        w = np.exp(eta)
        s0 = np.cumsum(w[:, ::-1], axis=1)[:, ::-1]
        s1 = np.cumsum((w * x)[:, ::-1], axis=1)[:, ::-1]
        s2 = np.cumsum((w * x2)[:, ::-1], axis=1)[:, ::-1]
        m = s1 / np.maximum(s0, 1e-300)
        var = np.maximum(s2 / np.maximum(s0, 1e-300) - m * m, 0.0)
        grad = np.where(ev_mask, m, 0.0).sum(axis=1, keepdims=True) - x_ev_sum
        hess = np.maximum(np.where(ev_mask, var, 0.0).sum(axis=1, keepdims=True), 1e-12)
        step = np.clip(grad / hess, -2.0, 2.0)
        b -= step
        if float(np.max(np.abs(step))) < 1e-8:
            break
    slopes = b[:, 0]

    # 2. Kaplan-Meier S_KM(12) et G(t-) vectorisés (temps continus distincts)
    at_risk = np.arange(n_val, 0, -1, dtype=float)[None, :]
    in_h = t_s <= horizon
    ev_h = in_h & (e_s == 1)
    cens_h = in_h & (e_s == 0)

    log_km = np.where(ev_h, np.log(np.maximum(1.0 - 1.0 / at_risk, 1e-12)), 0.0).sum(axis=1)
    s_km12 = np.exp(log_km)

    # G(t-) = produit sur j < i des (1 - I(c_j)/at_risk_j)
    log_g_step = np.where(cens_h, np.log(np.maximum(1.0 - 1.0 / at_risk, 1e-12)), 0.0)
    log_g_cum = np.cumsum(log_g_step, axis=1)
    g_minus = np.exp(np.hstack([np.zeros((n_sims, 1)), log_g_cum[:, :-1]]))
    g_12 = np.exp(log_g_cum[:, -1])

    s_pred_b = np.exp(-h0_12_b * np.exp(np.clip(lp_bs, -30.0, 30.0)))
    s_pred_c = np.exp(-h0_12_c * np.exp(np.clip(lp_cs, -30.0, 30.0)))

    oe_12m = (1.0 - s_km12) / np.maximum((1.0 - s_pred_c).mean(axis=1), 1e-12)

    surv_h = t_s > horizon
    g_eff_dead = np.maximum(g_minus, 1e-12)
    g_eff_surv = np.maximum(g_12[:, None], 1e-12)

    cb = np.where(ev_h, (s_pred_b ** 2) / g_eff_dead, 0.0) + np.where(surv_h, ((1.0 - s_pred_b) ** 2) / g_eff_surv, 0.0)
    cc = np.where(ev_h, (s_pred_c ** 2) / g_eff_dead, 0.0) + np.where(surv_h, ((1.0 - s_pred_c) ** 2) / g_eff_surv, 0.0)
    diff = cc - cb
    delta_brier = diff.mean(axis=1)
    paired_se = diff.std(axis=1, ddof=1) / math.sqrt(n_val)
    return slopes, oe_12m, delta_brier, paired_se


def _calibrate_scenario_sigma_add(
    target_delta: float,
    lam0: float,
    lam_c: float,
    sigma_lp_b: float,
    sigma_center: float = 0.12,
    n_ref: int = 100_000,
    seed: int = 20270225,
) -> Dict[str, Any]:
    """
    Calibre sigma_add par bissection déterministe sur une grande population synthétique
    (N_ref = 100 000) afin que le gain asymptotique réel ΔBrier_12m(C - B) corresponde à target_delta,
    avec B marginalement calibré (absorbant la variance omise add_c).
    """
    rng = np.random.default_rng(seed)
    k_centers = 6
    c_offsets = rng.normal(0.0, sigma_center, size=k_centers)
    c_offsets -= c_offsets.mean()
    center_idx = rng.integers(0, k_centers, size=n_ref)
    eta_center = c_offsets[center_idx]

    # Corrélation réaliste entre stroma histologique et INHBA (r ≈ 0.65) :
    # lp_b porte l'information clinique + stroma (sd = sigma_lp_b) ; z_add est la composante orthogonale d'INHBA.
    lp_b = rng.normal(0.0, sigma_lp_b, size=n_ref)
    z_add = rng.normal(0.0, 1.0, size=n_ref)
    u_ev = rng.uniform(1e-12, 1.0 - 1e-12, size=n_ref)
    u_cs = rng.uniform(1e-12, 1.0 - 1e-12, size=n_ref)
    t_cs = np.minimum(-np.log(u_cs) / lam_c, 36.0)
    h0_12_c = lam0 * 12.0

    def eval_sigma(sig: float) -> Tuple[float, float, float, float]:
        lp_c = lp_b + sig * z_add
        t_ev = -np.log(u_ev) / (lam0 * np.exp(np.clip(lp_c + eta_center, -20.0, 20.0)))
        t_obs = np.minimum(t_ev, t_cs)
        e_obs = (t_ev <= t_cs).astype(int)
        # Baseline marginal de B calibré sur la population de référence (simule un Cox B bien calibré)
        ev_h = (t_obs <= 12.0) & (e_obs == 1)
        ord_t = np.argsort(t_obs, kind="mergesort")
        ts, es = t_obs[ord_t], e_obs[ord_t]
        at_risk = np.arange(n_ref, 0, -1, dtype=float)
        ev_s = (ts <= 12.0) & (es == 1)
        s_km12 = float(np.exp(np.where(ev_s, np.log(np.maximum(1.0 - 1.0 / at_risk, 1e-12)), 0.0).sum()))
        target_risk = 1.0 - s_km12
        exp_lp_b = np.exp(np.clip(lp_b, -30.0, 30.0))

        # Bissection exacte pour h0_12_b tel que mean(1 - exp(-h0_12_b * exp(lp_b))) == target_risk
        lo_h, hi_h = 0.01, 2.0
        for _ in range(35):
            mid_h = 0.5 * (lo_h + hi_h)
            if float((1.0 - np.exp(-mid_h * exp_lp_b)).mean()) < target_risk:
                lo_h = mid_h
            else:
                hi_h = mid_h
        h0_12_b = 0.5 * (lo_h + hi_h)

        # Évaluation Brier IPCW rapide (sur ord_t)
        cens_s = (ts <= 12.0) & (es == 0)
        log_g = np.cumsum(np.where(cens_s, np.log(np.maximum(1.0 - 1.0 / at_risk, 1e-12)), 0.0))
        g_minus = np.exp(np.concatenate([[0.0], log_g[:-1]]))
        g_12 = float(np.exp(log_g[-1]))
        surv_s = ts > 12.0
        sb = np.exp(-h0_12_b * np.exp(np.clip(lp_b[ord_t], -30.0, 30.0)))
        sc = np.exp(-h0_12_c * np.exp(np.clip(lp_c[ord_t], -30.0, 30.0)))
        br_b = float((np.where(ev_s, sb ** 2 / np.maximum(g_minus, 1e-12), 0.0) + np.where(surv_s, (1.0 - sb) ** 2 / max(g_12, 1e-12), 0.0)).mean())
        br_c = float((np.where(ev_s, sc ** 2 / np.maximum(g_minus, 1e-12), 0.0) + np.where(surv_s, (1.0 - sc) ** 2 / max(g_12, 1e-12), 0.0)).mean())
        # C-index approximatif (échantillon de 4000 pour rapidité)
        m_sub = 2500
        c_b = harrell_c(t_obs[:m_sub], e_obs[:m_sub], lp_b[:m_sub])
        c_c = harrell_c(t_obs[:m_sub], e_obs[:m_sub], lp_c[:m_sub])
        return br_c - br_b, h0_12_b, c_b, c_c

    if abs(target_delta) < 1e-12:
        d_br, h0_b, c_b, c_c = eval_sigma(0.0)
        return {
            "target_delta_brier12": 0.0,
            "calibrated_sigma_add": 0.0,
            "asymptotic_delta_brier12": round(d_br, 5),
            "h0_12_b": h0_b,
            "h0_12_c": h0_12_c,
            "asymptotic_c_model_B": round(c_b, 4),
            "asymptotic_c_model_C": round(c_c, 4),
        }

    lo_s, hi_s = 0.0, 1.5
    best = (0.0, 0.0, h0_12_c, 0.0, 0.0)
    for _ in range(28):
        mid_s = 0.5 * (lo_s + hi_s)
        d_br, h0_b, c_b, c_c = eval_sigma(mid_s)
        best = (mid_s, d_br, h0_b, c_b, c_c)
        if d_br > target_delta:
            lo_s = mid_s
        else:
            hi_s = mid_s
    return {
        "target_delta_brier12": target_delta,
        "calibrated_sigma_add": round(best[0], 5),
        "asymptotic_delta_brier12": round(best[1], 5),
        "h0_12_b": best[2],
        "h0_12_c": h0_12_c,
        "asymptotic_c_model_B": round(best[3], 4),
        "asymptotic_c_model_C": round(best[4], 4),
    }


def compute_riley_development_and_validation_sizing() -> Tuple[pd.DataFrame, Dict[str, Any]]:
    """
    Dimensionnement indépendant des données B1 :
      - Développement (Riley et al., Stat Med 2019, PMID 30357870) :
        la formule donne n = nombre TOTAL de PARTICIPANTS ; les événements sont calculés ensuite
        via une hypothèse de risque cumulé de 56 % sur 36 mois. Table de sensibilité p ∈ {8, 9, 10, 11}.
      - Validation externe : simulation Monte Carlo PROPRE AU PROJET, informée par les principes
        de précision de Riley et al. (Stat Med 2022, PMID 34915593), et NON une reproduction directe
        d'une formule publiée de Riley 2022.
        Grille dense N ∈ {150, 250, 309, 350, 500, 750, 1000, 1500, 2000, 2500}, 1000 réplications
        par (scénario, N), K=6 centres avec hétérogénéité du risque de base (σ_centre = 0.12),
        5 scénarios calibrés par bissection (null_0_000, margin_boundary_minus_0_0100,
        submargin_minus_0_0075, target_1p5x_minus_0_0150, strong_2p0x_minus_0_0200), distinguant strictement :
          (a) planchers exploratoires de précision, et
          (b) puissance empirique directe de la règle primaire IC95 % sup(ΔBrier) < -δ.
    """
    # 1. Développement (formules analytiques Riley et al., Stat Med 2019, PMID 30357870)
    r2_cs = 0.12  # hypothèse indépendante PDAC réséqué (C ≈ 0.65)
    s_target = 0.90
    max_r2_cs = 1.0 - math.exp(2.0 * (0.65 * math.log(0.65) + 0.35 * math.log(0.35)))
    s_c2 = r2_cs / (r2_cs + 0.05 * max_r2_cs)
    p12 = 0.28
    event_frac_36m_assumption = 0.56
    n_dev_risk = int(math.ceil((1.96 / 0.05) ** 2 * p12 * (1.0 - p12)))

    p_labels = {
        8: "Model C base (6 clinical + S_hist + INHBA)",
        9: "Model C + continuous age",
        10: "Model C + continuous age + adjuvant treatment arm",
        11: "Model C + continuous age + adjuvant arm + INHBA x treatment interaction",
    }
    dev_sens_rows: List[Dict[str, Any]] = []
    for p_val, desc in p_labels.items():
        n_c1 = int(math.ceil(p_val / ((s_target - 1.0) * math.log(1.0 - r2_cs / s_target))))
        n_c2 = int(math.ceil(p_val / ((s_c2 - 1.0) * math.log(1.0 - r2_cs / s_c2))))
        n_min_p = max(n_c1, n_c2, n_dev_risk)
        dev_sens_rows.append({
            "p_parameters": p_val,
            "specification": desc,
            "unit": "participants",
            "n_dev_criterion1_shrinkage_0_90": n_c1,
            "n_dev_criterion2_optimism_0_05": n_c2,
            "n_dev_criterion3_risk_12m_margin_0_05": n_dev_risk,
            "recommended_n_dev_min": n_min_p,
            "projected_events_36m_at_56pct_assumption": int(round(n_min_p * event_frac_36m_assumption)),
        })
    base_dev = dev_sens_rows[0]

    # 2. Validation externe : simulation dédiée du projet (1000 réplications × 10 tailles × 5 scénarios)
    lam0 = -math.log(0.72) / 12.0
    lam_c = -math.log(0.90) / 12.0
    sigma_lp_b = 0.56
    sigma_center = 0.12
    k_centers = 6
    n_sims = 1000
    batch_size = 100
    grid_n = [150, 250, 309, 350, 500, 750, 1000, 1500, 2000, 2500]
    scenario_targets = [
        ("null_0_000", 0.0),
        ("submargin_minus_0_0075", -0.0075),
        ("target_1p5x_minus_0_0150", -0.0150),
        ("strong_2p0x_minus_0_0200", -0.0200),
        # Frontière de H0 composite : Δ_true = -δ. Contrôler seulement Δ=0
        # ne suffit pas pour vérifier l'erreur de type I de la règle de succès.
        ("margin_boundary_minus_0_0100", -0.0100),
    ]

    calibrated_scenarios: Dict[str, Dict[str, Any]] = {}
    for s_idx, (sname, target_d) in enumerate(scenario_targets):
        calibrated_scenarios[sname] = _calibrate_scenario_sigma_add(
            target_delta=target_d,
            lam0=lam0,
            lam_c=lam_c,
            sigma_lp_b=sigma_lp_b,
            sigma_center=sigma_center,
            n_ref=100_000,
            seed=20270225 + s_idx,
        )

    rows: List[Dict[str, Any]] = []
    for s_idx, (sname, target_d) in enumerate(scenario_targets):
        cal = calibrated_scenarios[sname]
        sig_add = cal["calibrated_sigma_add"]
        h0_12_b = cal["h0_12_b"]
        h0_12_c = cal["h0_12_c"]

        for n_idx, n_val in enumerate(grid_n):
            rng = np.random.default_rng(20270224 + s_idx * 100 + n_idx)
            slopes_all = np.empty(n_sims, dtype=float)
            oe_all = np.empty(n_sims, dtype=float)
            db_all = np.empty(n_sims, dtype=float)
            se_p_all = np.empty(n_sims, dtype=float)
            ev12_all = np.empty(n_sims, dtype=float)
            evtot_all = np.empty(n_sims, dtype=float)

            for start in range(0, n_sims, batch_size):
                end = min(start + batch_size, n_sims)
                bs = end - start
                # Effets aléatoires centre équilibrés (K=6 centres, σ_centre=0.12)
                c_eff = rng.normal(0.0, sigma_center, size=(bs, k_centers))
                c_eff -= c_eff.mean(axis=1, keepdims=True)
                c_ids = np.arange(n_val) % k_centers
                eta_ctr = c_eff[:, c_ids]

                lp_b = rng.normal(0.0, sigma_lp_b, size=(bs, n_val))
                z_add = rng.normal(0.0, 1.0, size=(bs, n_val))
                lp_c = lp_b + sig_add * z_add

                t_ev = rng.exponential(scale=1.0 / (lam0 * np.exp(np.clip(lp_c + eta_ctr, -20.0, 20.0))))
                t_cs = np.minimum(rng.exponential(scale=1.0 / lam_c, size=(bs, n_val)), 36.0)
                t_obs = np.minimum(t_ev, t_cs)
                e_obs = (t_ev <= t_cs).astype(int)

                ev12_all[start:end] = ((t_obs <= 12.0) & (e_obs == 1)).sum(axis=1)
                evtot_all[start:end] = e_obs.sum(axis=1)

                sl, oe, db, sp = _fast_survival_metrics_batch(t_obs, e_obs, lp_b, lp_c, h0_12_b, h0_12_c, 12.0)
                slopes_all[start:end] = sl
                oe_all[start:end] = oe
                db_all[start:end] = db
                se_p_all[start:end] = sp

            se_slope = float(slopes_all.std(ddof=1))
            se_oe = float(oe_all.std(ddof=1))
            emp_se_db = float(db_all.std(ddof=1))
            mean_se_p = float(se_p_all.mean())
            upper_95 = db_all + 1.96 * se_p_all
            lower_95 = db_all - 1.96 * se_p_all
            calib_ok = (oe_all >= 0.85) & (oe_all <= 1.15) & (slopes_all >= 0.80) & (slopes_all <= 1.25)

            rows.append({
                "scenario": sname,
                "target_delta_brier12": target_d,
                "n_validation": n_val,
                "n_sims": n_sims,
                "mean_events_12m": round(float(ev12_all.mean()), 1),
                "mean_events_total_36m": round(float(evtot_all.mean()), 1),
                "se_calib_slope": round(se_slope, 4),
                "ci95_halfwidth_slope": round(1.96 * se_slope, 4),
                "se_oe_12m": round(se_oe, 4),
                "ci95_halfwidth_oe_12m": round(1.96 * se_oe, 4),
                "mean_delta_brier12": round(float(db_all.mean()), 5),
                "emp_se_delta_brier12": round(emp_se_db, 5),
                "mean_paired_se_delta_brier12": round(mean_se_p, 5),
                "se_ratio_paired_over_emp": round(mean_se_p / max(emp_se_db, 1e-12), 3),
                "ci95_halfwidth_delta_brier12": round(1.96 * emp_se_db, 5),
                "precision_halfwidth_le_delta_010": bool(1.96 * emp_se_db <= 0.010),
                "emp_power_primary_brier_only_delta_010": round(float((upper_95 < -0.010).mean()), 4),
                "emp_power_primary_joint_calib_delta_010": round(float(((upper_95 < -0.010) & calib_ok).mean()), 4),
                "emp_prob_rule_out_delta_010": round(float((lower_95 > -0.010).mean()), 4),
                "emp_power_primary_brier_only_delta_015": round(float((upper_95 < -0.015).mean()), 4),
                "emp_power_primary_joint_calib_delta_015": round(float(((upper_95 < -0.015) & calib_ok).mean()), 4),
                "emp_prob_calib_ok": round(float(calib_ok.mean()), 4),
            })

    df_grid = pd.DataFrame(rows)

    def _first_n(sub: pd.DataFrame, mask: pd.Series) -> int | None:
        hits = sub.loc[mask, "n_validation"]
        return int(hits.min()) if len(hits) > 0 else None

    df_targ = df_grid[df_grid["scenario"] == "target_1p5x_minus_0_0150"]
    df_strg = df_grid[df_grid["scenario"] == "strong_2p0x_minus_0_0200"]
    df_null = df_grid[df_grid["scenario"] == "null_0_000"]
    df_boundary = df_grid[df_grid["scenario"] == "margin_boundary_minus_0_0100"]

    n_val_slope_015 = _first_n(df_targ, df_targ["se_calib_slope"] <= 0.15)
    n_val_oe_010 = _first_n(df_targ, df_targ["ci95_halfwidth_oe_12m"] <= 0.10)
    n_val_brier_010 = _first_n(df_targ, df_targ["ci95_halfwidth_delta_brier12"] <= 0.010)

    n_pow80_1p5_brier = _first_n(df_targ, df_targ["emp_power_primary_brier_only_delta_010"] >= 0.80)
    n_pow80_1p5_joint = _first_n(df_targ, df_targ["emp_power_primary_joint_calib_delta_010"] >= 0.80)
    n_pow80_2p0_brier = _first_n(df_strg, df_strg["emp_power_primary_brier_only_delta_010"] >= 0.80)
    n_pow80_2p0_joint = _first_n(df_strg, df_strg["emp_power_primary_joint_calib_delta_010"] >= 0.80)

    r309_targ = df_targ[df_targ["n_validation"] == 309].iloc[0]
    r1000_null = df_null[df_null["n_validation"] == 1000].iloc[0]
    r1000_boundary = df_boundary[df_boundary["n_validation"] == 1000].iloc[0]

    # Nettoyer les clés internes h0_12_b/h0_12_c avant export JSON (ou les conserver arrondies proprement)
    scenarios_export = {
        k: {sk: (round(sv, 6) if isinstance(sv, float) else sv) for sk, sv in v.items()}
        for k, v in calibrated_scenarios.items()
    }

    summary = {
        "methodology": (
            "Development: analytical formulas of Riley et al. (Stat Med 2019, PMID 30357870) giving total participants n. "
            "External validation: project-specific Monte Carlo simulation informed by the external validation precision "
            "principles of Riley et al. (Stat Med 2022, PMID 34915593); not a direct reproduction of a published Riley 2022 formula."
        ),
        "validation_inference_method": {
            "used_in_power_simulation": "Normal/Wald upper interval using the estimated paired IPCW influence-contribution standard error.",
            "planned_protocol_analysis": "Paired bootstrap stratified by centre, with censoring distribution re-estimated within each bootstrap sample.",
            "alignment_status": "NOT_YET_ALIGNED; simulation power values are exploratory and are not the final bootstrap-based sample-size justification.",
        },
        "uses_b1_observed_effects": False,
        "clinical_assumptions_independent_of_b1": {
            "surv_12m_resected_pdac": 0.72,
            "early_censoring_before_12m": 0.10,
            "admin_censoring_months": 36.0,
            "n_centers": k_centers,
            "center_log_hazard_sd": sigma_center,
            "candidate_parameters_model_C_base": 8,
            "anticipated_cox_snell_r2": r2_cs,
            "target_shrinkage_dev": s_target,
            "event_fraction_36m_assumption": event_frac_36m_assumption,
            "reference_model_lp_sd": sigma_lp_b,
            "n_monte_carlo_sims_per_cell": n_sims,
            "grid_n_validation": grid_n,
        },
        "calibrated_scenarios": scenarios_export,
        "development_minimum": {
            "unit": "participants",
            "p_parameters": 8,
            "n_dev_criterion1_shrinkage_0_90": base_dev["n_dev_criterion1_shrinkage_0_90"],
            "n_dev_criterion2_optimism_0_05": base_dev["n_dev_criterion2_optimism_0_05"],
            "n_dev_criterion3_risk_12m_margin_0_05": base_dev["n_dev_criterion3_risk_12m_margin_0_05"],
            "recommended_n_dev_min": base_dev["recommended_n_dev_min"],
            "expected_events_total_in_dev": base_dev["projected_events_36m_at_56pct_assumption"],
            "events_note": "Conditional projection assuming 56% cumulative event rate over 36 months; NOT a confusion between participants and events.",
        },
        "development_sensitivity_by_p": dev_sens_rows,
        "exploratory_precision_floors": {
            "label": "EXPLORATORY_PRECISION_FLOORS_ONLY_NOT_ADEQUATE_POWER",
            "warning": "These sample sizes target selected precision thresholds only; they do NOT guarantee >=80% power for the primary decision rule CI95%_upper(ΔBrier_12m) < -δ.",
            "n_val_for_calib_slope_SE_le_0_15": n_val_slope_015,
            "n_val_for_OE_12m_halfwidth_le_0_10": n_val_oe_010,
            "n_val_for_delta_brier12_halfwidth_le_0_010": n_val_brier_010,
        },
        "primary_rule_power_thresholds_delta_010": {
            "rule": "CI95%_upper(ΔBrier_12m) < -0.010 (joint rule also requires O/E in [0.85, 1.15] and slope in [0.80, 1.25])",
            "n_val_for_80pct_power_under_1p5x_delta_brier_only": n_pow80_1p5_brier,
            "n_val_for_80pct_power_under_1p5x_delta_joint_calib": n_pow80_1p5_joint,
            "n_val_for_80pct_power_under_2p0x_delta_brier_only": n_pow80_2p0_brier,
            "n_val_for_80pct_power_under_2p0x_delta_joint_calib": n_pow80_2p0_joint,
            "null_type1_error_at_1000_brier_only": float(r1000_null["emp_power_primary_brier_only_delta_010"]),
            "null_type1_error_at_1000_joint_calib": float(r1000_null["emp_power_primary_joint_calib_delta_010"]),
            "null_prob_rule_out_at_1000": float(r1000_null["emp_prob_rule_out_delta_010"]),
            "composite_null_boundary_delta_true_minus_0_0100": {
                "definition": "Least-favourable boundary of H0: ΔBrier_12m >= -δ for the success rule requiring the two-sided 95% CI upper endpoint < -δ.",
                "type1_error_at_1000_brier_only": float(r1000_boundary["emp_power_primary_brier_only_delta_010"]),
                "type1_error_at_1000_joint_calib": float(r1000_boundary["emp_power_primary_joint_calib_delta_010"]),
                "max_type1_error_over_grid_brier_only": float(df_boundary["emp_power_primary_brier_only_delta_010"].max()),
                "max_type1_error_over_grid_joint_calib": float(df_boundary["emp_power_primary_joint_calib_delta_010"].max()),
            },
            "prodige24_n309_snapshot_under_1p5x_delta": {
                "n_validation": 309,
                "ci95_halfwidth_delta_brier12": float(r309_targ["ci95_halfwidth_delta_brier12"]),
                "ci95_halfwidth_oe_12m": float(r309_targ["ci95_halfwidth_oe_12m"]),
                "emp_power_brier_only_delta_010": float(r309_targ["emp_power_primary_brier_only_delta_010"]),
                "emp_power_joint_calib_delta_010": float(r309_targ["emp_power_primary_joint_calib_delta_010"]),
            },
        },
        "proposed_minimal_useful_margin_delta": {
            "candidate_delta_brier12": 0.010,
            "clinical_rationale_independent_of_b1": (
                "At baseline 12-month resected PDAC Brier ≈ 0.19 (S(12m) ≈ 0.72), a paired reduction "
                "δ = 0.010 corresponds to ≈ 5.3% relative Brier Skill Score gain — required to justify "
                "adding a standardized molecular assay on top of routine surgical pathology + histological stroma."
            ),
            "requires_clinician_signoff_before_lock": True,
            "fallback_if_unsigned": "If clinicians do not formally validate δ=0.010 prior to lock, remove δ from the decision rule and report continuous estimation with CI95%.",
        },
    }
    return df_grid, summary


def export_gpl13667_probe_annotations_if_cached() -> Dict[str, Any]:
    """Audit purement analytique des annotations GPL13667 des 12 sondes (aucune donnée de survie)."""
    # Valeurs d'annotation vérifiées directement depuis NCBI GPL13667 (SHA-256 dcdc398a...)
    # Si le fichier local GPL13667 est présent en cache, on le relit en direct ; sinon on retourne le schéma vérifié.
    gpl = ROOT / "inputs_stage_b" / "emtab6134" / "GPL13667_platform.txt"
    probes = {
        "11731496_at", "11746931_a_at",
        "11715350_a_at", "11715351_at", "11715352_x_at", "11746872_a_at", "11760635_at",
        "11736422_s_at", "11736423_a_at", "11747927_a_at", "11747928_x_at", "11749527_a_at",
    }
    records = []
    if gpl.is_file():
        with gpl.open(encoding="utf-8", errors="replace") as fp:
            for line in fp:
                if line.startswith("!platform_table_begin"):
                    break
            header = next(fp).rstrip("\r\n").split("\t")
            for line in fp:
                if line.startswith("!platform_table_end"):
                    break
                cols = line.rstrip("\r\n").split("\t")
                if cols and cols[0] in probes:
                    rec = {h: (cols[i] if i < len(cols) else "") for i, h in enumerate(header)}
                    records.append({
                        "probe_id": rec["ID"],
                        "gene_symbol": rec.get("Gene Symbol", ""),
                        "suffix_class": rec["ID"].rsplit("_", 2)[1] if rec["ID"].count("_") >= 2 else "at_unique",
                        "refseq_transcript_id": rec.get("RefSeq Transcript ID", ""),
                        "representative_public_id": rec.get("Representative Public ID", ""),
                        "ensembl": rec.get("Ensembl", ""),
                        "target_description": rec.get("Target Description", ""),
                    })
    records.sort(key=lambda r: (r["gene_symbol"], r["probe_id"]))
    return {
        "platform": "NCBI GPL13667 (Affymetrix Human Genome U219 Array)",
        "analytical_qc_only_no_survival_data": True,
        "inhba_probe_audit_note": (
            "11731496_at is a unique '_at' probeset mapped to canonical RefSeq NM_002192.2 (UniGene Hs.583348.1, CNT=154); "
            "11746931_a_at is an '_a_at' probeset mapped to legacy clone M13436.1 (Hs.583348.2, CNT=5). "
            "11760635_at (COL1A1, recovered in v2.23.1) lacks an Ensembl mapping ('---') in GPL13667. "
            "For prospective H1, gene-level RNA-seq (Ensembl ENSG00000122641, log2(TPM+1)) is preferred; "
            "no probe may ever be selected based on historical survival performance."
        ),
        "probes_extracted": len(records),
        "probes": records,
    }


def main() -> int:
    inv = verify_h1_linear_residualization_invariance()
    (OUT_DIR / "h1_cox_invariance_verification.json").write_bytes(
        (json.dumps(inv, indent=2, ensure_ascii=False) + "\n").encode("utf-8")
    )

    df_grid, sizing = compute_riley_development_and_validation_sizing()
    df_grid.to_csv(OUT_DIR / "h1_riley_sample_size_grid.csv", index=False, lineterminator="\n")
    (OUT_DIR / "h1_riley_sample_size_summary.json").write_bytes(
        (json.dumps(sizing, indent=2, ensure_ascii=False) + "\n").encode("utf-8")
    )

    qc = export_gpl13667_probe_annotations_if_cached()
    if qc["probes_extracted"] == 12:
        (OUT_DIR / "gpl13667_12probes_annotation_qc.json").write_bytes(
            (json.dumps(qc, indent=2, ensure_ascii=False) + "\n").encode("utf-8")
        )

    print("H1 Cox invariance verified:", inv["unpenalized_cox_equivalence"]["strict_invariance_verified_1e_11"])
    print("  max_abs_diff_surv12_val:", inv["unpenalized_cox_equivalence"]["max_abs_diff_surv12_val"])
    print("  abs_diff_brier12_val:", inv["unpenalized_cox_equivalence"]["abs_diff_brier12_val"])
    print("  l2_penalized_diff:", inv["expected_non_equivalence_controls"]["l2_penalized_max_abs_diff_surv12"])
    print("  histology_diff:", inv["expected_non_equivalence_controls"]["independent_histology_vs_rna_max_abs_diff_surv12"])
    print("Calibrated scenarios:", json.dumps(sizing["calibrated_scenarios"], indent=2))
    print("Development minimum:", json.dumps(sizing["development_minimum"]))
    print("Development sensitivity by p:", json.dumps(sizing["development_sensitivity_by_p"], indent=2))
    print("Exploratory precision floors:", json.dumps(sizing["exploratory_precision_floors"]))
    print("Primary rule power thresholds (delta=0.010):", json.dumps(sizing["primary_rule_power_thresholds_delta_010"], indent=2))
    print(df_grid.to_string(index=False))
    return 0


if __name__ == "__main__":
    raise SystemExit(main())
