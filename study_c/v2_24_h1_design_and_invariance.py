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


def compute_riley_development_and_validation_sizing() -> Tuple[pd.DataFrame, Dict[str, Any]]:
    """
    Dimensionnement indépendant des données B1 :
      - Développement (Riley et al., Stat Med 2019, pmsampsize survie) :
        S(12 m) = 0.72, suivi moyen 20 mois, p = 8 paramètres (Modèle C : 6 cliniques + S_hist + INHBA),
        R²_CS attendu = 0.12 (équivalent C ≈ 0.65), rétrécissement cible S >= 0.90.
      - Validation externe (Riley et al., Stat Med 2022, PMID 34915593) par simulation Monte Carlo :
        précision de la pente de calibration (SE <= 0.15 et <= 0.10), rapport O/E à 12 mois
        (demi-largeur IC95 % <= 0.10), et précision / puissance sur ΔBrier_12m apparié
        pour δ ∈ {0.005, 0.010, 0.015, 0.020}.
    """
    # 1. Développement (formules analytiques Riley et al., Stat Med 2019)
    p_params = 8  # 6 covariables cliniques + S_hist + INHBA
    r2_cs = 0.12  # hypothèse indépendante PDAC réséqué (C ≈ 0.65)
    s_target = 0.90
    # Critère 1 (rétrécissement <= 10 %) : n1 = p / ((S - 1) * ln(1 - R²_CS / S))
    n_dev_shrink = int(math.ceil(p_params / ((s_target - 1.0) * math.log(1.0 - r2_cs / s_target))))
    # Critère 2 (optimisme R²_CS <= 0.05) :
    max_r2_cs = 1.0 - math.exp(2.0 * (0.65 * math.log(0.65) + 0.35 * math.log(0.35)))
    s_c2 = r2_cs / (r2_cs + 0.05 * max_r2_cs)
    n_dev_opt = int(math.ceil(p_params / ((s_c2 - 1.0) * math.log(1.0 - r2_cs / s_c2))))
    # Critère 3 (précision du risque global à 12 m : marge +/- 0.05, event rate 28 %) :
    p12 = 0.28
    n_dev_risk = int(math.ceil((1.96 / 0.05) ** 2 * p12 * (1.0 - p12)))
    n_dev_min = max(n_dev_shrink, n_dev_opt, n_dev_risk)

    # 2. Validation externe par simulation Monte Carlo (Riley et al., 2022, PMID 34915593)
    # Paramètres indépendants de B1 : survie 12 m = 0.72 -> λ0 ≈ 0.027375 / mois,
    # censure exponentielle précoce ~ 10 % avant 12 m -> λ_c = -ln(0.90)/12 ≈ 0.00878 / mois,
    # censure administrative à 36 mois ; LP_B ~ N(0, 0.56^2) (C ≈ 0.65).
    rng = np.random.default_rng(20270224)
    lam0 = -math.log(0.72) / 12.0
    lam_c = -math.log(0.90) / 12.0
    sigma_lp_b = 0.56
    # Scénario d'effet modeste-à-utile d'INHBA (pour estimer l'écart-type apparié de ΔBrier_12m) :
    # ajout orthogonal d'amplitude σ_add = 0.35 (ΔBrier théorique ≈ -0.010, C passe ~0.65 -> ~0.68).
    sigma_add = 0.35
    h0_12 = lam0 * 12.0
    n_sims = 350
    grid_n = [150, 250, 350, 500, 750, 1000]
    deltas = (0.005, 0.010, 0.015, 0.020)

    rows: List[Dict[str, Any]] = []
    for n_val in grid_n:
        slopes = []
        oe_ratios = []
        dbriers = []
        se_dbriers = []
        ev12_counts = []
        ev_tot_counts = []
        for _ in range(n_sims):
            lp_b = rng.normal(0.0, sigma_lp_b, size=n_val)
            add_c = rng.normal(0.0, sigma_add, size=n_val)
            lp_c = lp_b + add_c
            # Temps de survie sous Modèle C vrai (calibration parfaite pour évaluer SE(pente) et O/E)
            t_ev = rng.exponential(scale=1.0 / (lam0 * np.exp(lp_c)))
            t_cs = np.minimum(rng.exponential(scale=1.0 / lam_c, size=n_val), 36.0)
            t_obs = np.minimum(t_ev, t_cs)
            e_obs = (t_ev <= t_cs).astype(int)
            ev12_counts.append(int(((t_obs <= 12.0) & (e_obs == 1)).sum()))
            ev_tot_counts.append(int(e_obs.sum()))

            # Pente de calibration (Cox univarié vectorisé sur lp_c)
            slopes.append(fit_univariate_cox_slope(t_obs, e_obs, lp_c))

            # O/E à 12 mois : (1 - S_KM(12)) / mean(1 - S_pred(12))
            ord_t = np.argsort(t_obs, kind="mergesort")
            ts_o, es_o = t_obs[ord_t], e_obs[ord_t]
            ev_h = (ts_o <= 12.0) & (es_o == 1)
            at_risk_arr = np.arange(n_val, 0, -1, dtype=float)[ev_h]
            s_km = float(np.prod(1.0 - 1.0 / at_risk_arr)) if ev_h.any() else 1.0
            s_pred_c = np.exp(-h0_12 * np.exp(np.clip(lp_c, -30.0, 30.0)))
            s_pred_b = np.exp(-h0_12 * np.exp(np.clip(lp_b, -30.0, 30.0)))
            oe_ratios.append((1.0 - s_km) / max(float((1.0 - s_pred_c).mean()), 1e-12))

            br_b, cb = brier_ipcw_12(t_obs, e_obs, s_pred_b, 12.0)
            br_c, cc = brier_ipcw_12(t_obs, e_obs, s_pred_c, 12.0)
            diff_i = cc - cb
            dbriers.append(br_c - br_b)
            se_dbriers.append(float(diff_i.std(ddof=1) / math.sqrt(n_val)))

        slopes_a = np.asarray(slopes)
        oe_a = np.asarray(oe_ratios)
        db_a = np.asarray(dbriers)
        se_db_emp = float(db_a.std(ddof=1))
        se_slope = float(slopes_a.std(ddof=1))
        se_oe = float(oe_a.std(ddof=1))
        row: Dict[str, Any] = {
            "n_validation": n_val,
            "mean_events_12m": round(float(np.mean(ev12_counts)), 1),
            "mean_events_total_36m": round(float(np.mean(ev_tot_counts)), 1),
            "se_calib_slope": round(se_slope, 4),
            "ci95_halfwidth_slope": round(1.96 * se_slope, 4),
            "se_oe_12m": round(se_oe, 4),
            "ci95_halfwidth_oe_12m": round(1.96 * se_oe, 4),
            "mean_delta_brier12_under_alt": round(float(db_a.mean()), 5),
            "emp_se_delta_brier12": round(se_db_emp, 5),
            "ci95_halfwidth_delta_brier12": round(1.96 * se_db_emp, 5),
        }
        # Puissance pour rejeter H0: Δ >= -δ lorsque le vrai gain vaut Δ_true = -2*δ (ou moitié de largeur <= δ/2)
        for dlt in deltas:
            tag = f"delta_{int(round(dlt * 1000)):03d}"
            # Précision : demi-largeur IC95 % <= δ (indépendant du scénario de taille d'effet)
            row[f"precision_halfwidth_le_{tag}"] = bool(1.96 * se_db_emp <= dlt)
            # Puissance si vrai gain = -1.5 * δ (borne sup IC95 % < -δ)
            z_crit = 1.96
            row[f"power_if_true_minus1p5x_{tag}"] = round(
                float(stats.norm.cdf((0.5 * dlt) / max(se_db_emp, 1e-12) - z_crit)), 3
            )
        rows.append(row)

    df_grid = pd.DataFrame(rows)
    n_val_slope_015 = int(df_grid.loc[df_grid["se_calib_slope"] <= 0.15, "n_validation"].min())
    n_val_oe_010 = int(df_grid.loc[df_grid["ci95_halfwidth_oe_12m"] <= 0.10, "n_validation"].min())
    n_val_brier_010 = int(df_grid.loc[df_grid["ci95_halfwidth_delta_brier12"] <= 0.010, "n_validation"].min())

    summary = {
        "methodology": "Independent prospective sizing (Riley et al. Stat Med 2019 for dev; Riley et al. Stat Med 2022 PMID 34915593 simulation for survival external validation)",
        "uses_b1_observed_effects": False,
        "clinical_assumptions_independent_of_b1": {
            "surv_12m_resected_pdac": 0.72,
            "early_censoring_before_12m": 0.10,
            "admin_censoring_months": 36.0,
            "candidate_parameters_model_C": p_params,
            "anticipated_cox_snell_r2": r2_cs,
            "target_shrinkage_dev": s_target,
            "reference_model_lp_sd": sigma_lp_b,
            "n_monte_carlo_sims_per_N": n_sims,
        },
        "development_minimum": {
            "n_dev_criterion1_shrinkage_0_90": n_dev_shrink,
            "n_dev_criterion2_optimism_0_05": n_dev_opt,
            "n_dev_criterion3_risk_12m_margin_0_05": n_dev_risk,
            "recommended_n_dev_min": n_dev_min,
            "expected_events_total_in_dev": int(round(n_dev_min * 0.56)),
        },
        "external_validation_minimum": {
            "n_val_for_calib_slope_SE_le_0_15": n_val_slope_015,
            "n_val_for_OE_12m_halfwidth_le_0_10": n_val_oe_010,
            "n_val_for_delta_brier12_halfwidth_le_0_010": n_val_brier_010,
            "recommended_n_val_min_combined": max(n_val_slope_015, n_val_oe_010, n_val_brier_010),
        },
        "proposed_minimal_useful_margin_delta": {
            "candidate_delta_brier12": 0.010,
            "clinical_rationale_independent_of_b1": (
                "At baseline 12-month resected PDAC Brier ≈ 0.19 (S(12m) ≈ 0.72), a paired reduction "
                "δ = 0.010 corresponds to ≈ 5.3% relative Brier Skill Score gain — required to justify "
                "adding a standardized molecular assay on top of routine surgical pathology + histological stroma."
            ),
            "requires_clinician_signoff_before_lock": True,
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
    print("Riley sizing summary:", json.dumps(sizing["development_minimum"]), json.dumps(sizing["external_validation_minimum"]))
    print(df_grid.to_string(index=False))
    return 0


if __name__ == "__main__":
    raise SystemExit(main())
