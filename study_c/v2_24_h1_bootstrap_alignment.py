#!/usr/bin/env python3
# -*- coding: utf-8 -*-
"""
Audit méthodologique additif v2.24.0 (n'altère aucun fichier suivi de r3 `66796bc`) :
Alignement direct de la simulation H1 avec la procédure d'inférence prévue au SAP :
  - Bootstrap apparié non paramétrique exact stratifié par centre (K = 6 centres) avec
    réestimation de la distribution de censure G(t) dans chaque tirage bootstrap.
  - Comparaison côte à côte sur les MÊMES jeux synthétiques simulés :
      (1) Wald apparié IPCW (estimateur des simulations de puissance r2/r3, sans réestimation bootstrap de G(t))
      (2) Bootstrap stratifié par centre, percentile bilatéral 95 % (q_0.025/q_0.975,
          interpolation linéaire NumPy `method="linear"`).
          Le protocole r4 fixe explicitement percentile; r3 ne précisait pas le type d'intervalle.
      (3) Wald utilisant l'écart-type bootstrap stratifié (isole l'effet variance vs asymétrie de queue)

Note d'optimisation exacte : `Multinomial(n_k, 1/n_k)` est échantillonné via `rng.integers` +
`np.bincount` (distribution mathématiquement identique, ~10× plus rapide que `rng.multinomial`),
vérifié `< 1e-13` contre le calcul `brier_ipcw_12` sur échantillon physiquement dupliqué.
Aucune donnée patient individuelle réelle n'est ouverte ou analysée.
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

from concurrent.futures import ProcessPoolExecutor
import json
import math
import sys
import time
from pathlib import Path
from typing import Any, Dict, List, Tuple

import numpy as np
import pandas as pd

SCRIPT_DIR = Path(__file__).resolve().parent
sys.path.insert(0, str(SCRIPT_DIR))

from v2_24_h1_design_and_invariance import (
    _calibrate_scenario_sigma_add,
    _fast_survival_metrics_batch,
    brier_ipcw_12,
)

OUT_DIR = SCRIPT_DIR / "design_artifacts"
OUT_DIR.mkdir(parents=True, exist_ok=True)


def _stratified_bootstrap_delta_brier(
    rng: np.random.Generator,
    t_s: np.ndarray,
    e_s: np.ndarray,
    s_b_s: np.ndarray,
    s_c_s: np.ndarray,
    center_cols: List[np.ndarray],
    n_boot: int,
    boot_batch: int = 500,
    horizon: float = 12.0,
) -> Tuple[np.ndarray, int]:
    """
    Bootstrap apparié stratifié par centre avec réestimation exacte de G(t-) et G(12)
    dans chaque tirage bootstrap (sur un échantillon déjà trié par temps croissant t_s).
    """
    n_val = len(t_s)
    ev_h = (t_s <= horizon) & (e_s == 1)
    cens_h = (t_s <= horizon) & (e_s == 0)
    surv_h = t_s > horizon

    d_dead = (s_c_s[ev_h] ** 2) - (s_b_s[ev_h] ** 2)
    d_surv = ((1.0 - s_c_s[surv_h]) ** 2) - ((1.0 - s_b_s[surv_h]) ** 2)

    ev_idx = np.where(ev_h)[0]
    cens_idx = np.where(cens_h)[0]
    surv_idx = np.where(surv_h)[0]
    n_cens_before_ev = np.searchsorted(cens_idx, ev_idx, side="left")
    pos_ev = n_cens_before_ev > 0
    pos_cens_pos = n_cens_before_ev[pos_ev] - 1

    out = np.empty(n_boot, dtype=np.float64)
    n_floored = 0
    cached_offsets_bs = -1
    offsets = np.empty((0, 1), dtype=np.int64)

    for start in range(0, n_boot, boot_batch):
        end = min(start + boot_batch, n_boot)
        bs = end - start
        if bs != cached_offsets_bs:
            offsets = (np.arange(bs, dtype=np.int64) * n_val)[:, None]
            cached_offsets_bs = bs

        # Tirage exact Multinomial(n_k, 1/n_k) par centre via integers + single bincount
        flat = np.empty((bs, n_val), dtype=np.int64)
        off = 0
        for cols in center_cols:
            nk = len(cols)
            flat[:, off : off + nk] = cols[rng.integers(0, nk, size=(bs, nk))]
            off += nk
        flat += offsets
        w = np.bincount(flat.ravel(), minlength=bs * n_val).reshape(bs, n_val).astype(np.float64)

        at_risk_w = np.cumsum(w[:, ::-1], axis=1)[:, ::-1]

        if len(cens_idx) > 0:
            ar_c = at_risk_w[:, cens_idx]
            wc = w[:, cens_idx]
            ratio = np.where(ar_c > 0.0, 1.0 - wc / np.maximum(ar_c, 1e-12), 1.0)
            floored_mask = (ratio <= 1e-12) | (ar_c <= 0.0)
            log_g_cens = np.cumsum(np.log(np.maximum(ratio, 1e-12)), axis=1)
            g_12 = np.exp(log_g_cens[:, -1])
            n_floored += int((floored_mask.any(axis=1) | (g_12 <= 1e-6)).sum())
            g_minus_ev = np.ones((bs, len(ev_idx)), dtype=np.float64)
            if pos_ev.any():
                g_minus_ev[:, pos_ev] = np.exp(log_g_cens[:, pos_cens_pos])
        else:
            g_12 = np.ones(bs, dtype=np.float64)
            g_minus_ev = np.ones((bs, len(ev_idx)), dtype=np.float64)

        dead_term = ((w[:, ev_idx] * d_dead[None, :]) / np.maximum(g_minus_ev, 1e-12)).sum(axis=1) if len(ev_idx) > 0 else np.zeros(bs)
        surv_term = (w[:, surv_idx] @ d_surv) / np.maximum(g_12, 1e-12) if len(surv_idx) > 0 else np.zeros(bs)
        out[start:end] = (dead_term + surv_term) / float(n_val)

    return out, n_floored


def _verify_bootstrap_exactness() -> float:
    """Vérifie `< 1e-13` que _stratified_bootstrap_delta_brier coïncide avec brier_ipcw_12 sur échantillons dupliqués."""
    rng = np.random.default_rng(12345)
    n_val = 60
    t = rng.exponential(18.0, size=n_val)
    e = rng.integers(0, 2, size=n_val)
    s_b = np.clip(rng.uniform(0.3, 0.95, size=n_val), 1e-4, 1.0 - 1e-4)
    s_c = np.clip(s_b + rng.normal(0.0, 0.08, size=n_val), 1e-4, 1.0 - 1e-4)
    c_ids = np.arange(n_val) % 6
    ord_t = np.argsort(t, kind="mergesort")
    t_s, e_s, sb_s, sc_s, c_s = t[ord_t], e[ord_t], s_b[ord_t], s_c[ord_t], c_ids[ord_t]
    center_cols = [np.where(c_s == k)[0] for k in range(6)]

    rng_fast = np.random.default_rng(999)
    fast_vals, _ = _stratified_bootstrap_delta_brier(rng_fast, t_s, e_s, sb_s, sc_s, center_cols, n_boot=12, boot_batch=5)

    rng_ref = np.random.default_rng(999)
    max_diff = 0.0
    pos = 0
    for bs in (5, 5, 2):
        offsets = (np.arange(bs, dtype=np.int64) * n_val)[:, None]
        flat = np.empty((bs, n_val), dtype=np.int64)
        off = 0
        for cols in center_cols:
            nk = len(cols)
            flat[:, off : off + nk] = cols[rng_ref.integers(0, nk, size=(bs, nk))]
            off += nk
        flat += offsets
        w_batch = np.bincount(flat.ravel(), minlength=bs * n_val).reshape(bs, n_val)
        for b in range(bs):
            rep_idx = np.repeat(np.arange(n_val), w_batch[b])
            br_b, _ = brier_ipcw_12(t_s[rep_idx], e_s[rep_idx], sb_s[rep_idx], 12.0)
            br_c, _ = brier_ipcw_12(t_s[rep_idx], e_s[rep_idx], sc_s[rep_idx], 12.0)
            max_diff = max(max_diff, abs(float(fast_vals[pos]) - (br_c - br_b)))
            pos += 1

    if max_diff > 1e-13:
        raise RuntimeError(f"Bootstrap exactness check failed: max_diff={max_diff:.3e}")
    return max_diff


def _eval_one_cell(args: Tuple[str, float, float, float, float, int, int, int, int, int, int, float, float, float]) -> Dict[str, Any]:
    (
        sname,
        target_d,
        sig_add,
        h0_12_b,
        h0_12_c,
        n_val,
        m_outer,
        n_boot,
        boot_batch,
        seed_data,
        seed_boot,
        lam0,
        lam_c,
        sigma_lp_b,
    ) = args
    sigma_center = 0.12
    k_centers = 6
    delta = 0.010

    t_cell = time.perf_counter()
    rng_data = np.random.default_rng(seed_data)
    rng_boot = np.random.default_rng(seed_boot)

    c_eff = rng_data.normal(0.0, sigma_center, size=(m_outer, k_centers))
    c_eff -= c_eff.mean(axis=1, keepdims=True)
    c_ids = np.arange(n_val) % k_centers
    eta_ctr = c_eff[:, c_ids]

    lp_b = rng_data.normal(0.0, sigma_lp_b, size=(m_outer, n_val))
    z_add = rng_data.normal(0.0, 1.0, size=(m_outer, n_val))
    lp_c = lp_b + sig_add * z_add

    t_ev = rng_data.exponential(scale=1.0 / (lam0 * np.exp(np.clip(lp_c + eta_ctr, -20.0, 20.0))))
    t_cs = np.minimum(rng_data.exponential(scale=1.0 / lam_c, size=(m_outer, n_val)), 36.0)
    t_obs = np.minimum(t_ev, t_cs)
    e_obs = (t_ev <= t_cs).astype(int)

    slopes, oe_12m, db_0, se_wald = _fast_survival_metrics_batch(t_obs, e_obs, lp_b, lp_c, h0_12_b, h0_12_c, 12.0)
    calib_ok = (oe_12m >= 0.85) & (oe_12m <= 1.15) & (slopes >= 0.80) & (slopes <= 1.25)

    boot_sd = np.empty(m_outer, dtype=np.float64)
    boot_hi95 = np.empty(m_outer, dtype=np.float64)
    boot_lo95 = np.empty(m_outer, dtype=np.float64)
    total_floored = 0

    for m in range(m_outer):
        ord_t = np.argsort(t_obs[m], kind="mergesort")
        t_s = t_obs[m, ord_t]
        e_s = e_obs[m, ord_t]
        sb_s = np.exp(-h0_12_b * np.exp(np.clip(lp_b[m, ord_t], -30.0, 30.0)))
        sc_s = np.exp(-h0_12_c * np.exp(np.clip(lp_c[m, ord_t], -30.0, 30.0)))
        c_s = c_ids[ord_t]
        center_cols = [np.where(c_s == k)[0] for k in range(k_centers)]

        b_vals, n_fl = _stratified_bootstrap_delta_brier(
            rng_boot, t_s, e_s, sb_s, sc_s, center_cols, n_boot=n_boot, boot_batch=boot_batch
        )
        total_floored += n_fl
        boot_sd[m] = float(b_vals.std(ddof=1))
        q_lo, q_hi = np.quantile(b_vals, [0.025, 0.975])
        boot_lo95[m] = float(q_lo)
        boot_hi95[m] = float(q_hi)

    wald_hi95 = db_0 + 1.96 * se_wald
    wald_lo95 = db_0 - 1.96 * se_wald
    bwald_hi95 = db_0 + 1.96 * boot_sd
    bwald_lo95 = db_0 - 1.96 * boot_sd

    emp_sd = float(db_0.std(ddof=1))
    return {
        "scenario": sname,
        "target_delta_brier12": target_d,
        "n_validation": n_val,
        "m_outer": m_outer,
        "n_boot": n_boot,
        "mean_delta_brier12": round(float(db_0.mean()), 5),
        "emp_se_delta_brier12": round(emp_sd, 5),
        "mean_wald_se": round(float(se_wald.mean()), 5),
        "mean_boot_strat_se": round(float(boot_sd.mean()), 5),
        "se_ratio_boot_over_wald": round(float((boot_sd / se_wald).mean()), 4),
        "se_ratio_boot_over_emp": round(float(boot_sd.mean() / max(emp_sd, 1e-12)), 4),
        "se_ratio_wald_over_emp": round(float(se_wald.mean() / max(emp_sd, 1e-12)), 4),
        "coverage95_wald": round(float(((wald_lo95 <= target_d) & (target_d <= wald_hi95)).mean()), 4),
        "coverage95_sap_boot_pct": round(float(((boot_lo95 <= target_d) & (target_d <= boot_hi95)).mean()), 4),
        "coverage95_boot_sd_wald": round(float(((bwald_lo95 <= target_d) & (target_d <= bwald_hi95)).mean()), 4),
        "rate_brier_only_wald": round(float((wald_hi95 < -delta).mean()), 4),
        "rate_brier_only_sap_boot_pct": round(float((boot_hi95 < -delta).mean()), 4),
        "rate_brier_only_boot_sd_wald": round(float((bwald_hi95 < -delta).mean()), 4),
        "rate_joint_calib_wald": round(float(((wald_hi95 < -delta) & calib_ok).mean()), 4),
        "rate_joint_calib_sap_boot_pct": round(float(((boot_hi95 < -delta) & calib_ok).mean()), 4),
        "rule_out_wald": round(float((wald_lo95 > -delta).mean()), 4),
        "rule_out_sap_boot_pct": round(float((boot_lo95 > -delta).mean()), 4),
        "prob_calib_ok": round(float(calib_ok.mean()), 4),
        "floored_g_boot_draws": int(total_floored),
        "cell_seconds": round(time.perf_counter() - t_cell, 2),
    }


def run_alignment_audit() -> Tuple[pd.DataFrame, Dict[str, Any]]:
    t0 = time.perf_counter()
    exactness_diff = _verify_bootstrap_exactness()
    print(f"Bootstrap exactness check vs replicated brier_ipcw_12: max_abs_diff={exactness_diff:.3e} OK", flush=True)

    lam0 = -math.log(0.72) / 12.0
    lam_c = -math.log(0.90) / 12.0
    sigma_lp_b = 0.56
    sigma_center = 0.12
    k_centers = 6
    delta = 0.010

    scenario_targets = [
        ("margin_boundary_minus_0_0100", -0.0100),
        ("target_1p5x_minus_0_0150", -0.0150),
        ("strong_2p0x_minus_0_0200", -0.0200),
    ]
    r3_seed_idx = {
        "target_1p5x_minus_0_0150": 2,
        "strong_2p0x_minus_0_0200": 3,
        "margin_boundary_minus_0_0100": 4,
    }
    calibrated: Dict[str, Dict[str, Any]] = {}
    for sname, target_d in scenario_targets:
        calibrated[sname] = _calibrate_scenario_sigma_add(
            target_delta=target_d,
            lam0=lam0,
            lam_c=lam_c,
            sigma_lp_b=sigma_lp_b,
            sigma_center=sigma_center,
            n_ref=100_000,
            seed=20270225 + r3_seed_idx[sname],
        )

    grid_n = [150, 309, 750, 1000, 1500, 2000, 2500]
    m_outer = 1000
    n_boot = 1000
    boot_batch = 500
    max_workers = min(6, os.cpu_count() or 1)

    tasks = []
    for s_idx, (sname, target_d) in enumerate(scenario_targets):
        cal = calibrated[sname]
        for n_idx, n_val in enumerate(grid_n):
            tasks.append((
                sname,
                target_d,
                cal["calibrated_sigma_add"],
                cal["h0_12_b"],
                cal["h0_12_c"],
                n_val,
                m_outer,
                n_boot,
                boot_batch,
                20270400 + s_idx * 100 + n_idx,
                20270800 + s_idx * 100 + n_idx,
                lam0,
                lam_c,
                sigma_lp_b,
            ))
    # Sensibilité B=5000 (exactement le nombre prévu au SAP) à N=309 et N=1000 sur la frontière -0.010
    cal_b = calibrated["margin_boundary_minus_0_0100"]
    sens_tasks = [
        (
            "margin_boundary_minus_0_0100",
            -0.0100,
            cal_b["calibrated_sigma_add"],
            cal_b["h0_12_b"],
            cal_b["h0_12_c"],
            n_s,
            250,
            5000,
            500,
            20270900 + n_s,
            20270950 + n_s,
            lam0,
            lam_c,
            sigma_lp_b,
        )
        for n_s in (309, 1000)
    ]

    print(f"Running {len(tasks)} main cells ({m_outer} outer x {n_boot} strat. boot) + {len(sens_tasks)} B=5000 checks on {max_workers} workers...", flush=True)
    with ProcessPoolExecutor(max_workers=max_workers) as pool:
        rows = list(pool.map(_eval_one_cell, tasks))
        sens_rows = list(pool.map(_eval_one_cell, sens_tasks))

    for row in rows:
        print(
            f"  [{row['scenario']:28s} N={row['n_validation']:4d}] ({row['cell_seconds']:5.1f}s) "
            f"Wald={row['rate_brier_only_wald']:.3f} vs SAP_boot_pct={row['rate_brier_only_sap_boot_pct']:.3f} "
            f"(joint: {row['rate_joint_calib_wald']:.3f} vs {row['rate_joint_calib_sap_boot_pct']:.3f}) | "
            f"SE_boot/Wald={row['se_ratio_boot_over_wald']:.3f} | cov95: W={row['coverage95_wald']:.3f} B={row['coverage95_sap_boot_pct']:.3f}",
            flush=True,
        )

    df = pd.DataFrame(rows)
    df_b = df[df["scenario"] == "margin_boundary_minus_0_0100"]
    df_t = df[df["scenario"] == "target_1p5x_minus_0_0150"]
    df_s = df[df["scenario"] == "strong_2p0x_minus_0_0200"]
    power_diff_all = (df["rate_brier_only_sap_boot_pct"] - df["rate_brier_only_wald"]).abs()
    power_diff_n309 = power_diff_all[df["n_validation"] >= 309]
    total_bootstrap_draws = len(rows) * m_outer * n_boot + len(sens_rows) * 250 * 5000
    total_floored_g_draws = int(df["floored_g_boot_draws"].sum() + sum(r["floored_g_boot_draws"] for r in sens_rows))

    summary = {
        "purpose": "Side-by-side additive audit aligning H1 simulation with the SAP's center-stratified paired bootstrap with per-draw G(t) re-estimation (does not alter r3 commit 66796bc).",
        "uses_real_patient_data": False,
        "inference_method": {
            "bootstrap": "paired nonparametric resampling with replacement within each center; re-estimate censoring survival G(t) per draw; development models frozen",
        "interval": "two-sided 95% percentile interval; q0.025/q0.975 with NumPy method='linear'",
            "introduced_in": "v2.24.0-protocol-draft-r4",
            "r3_interval_type_was_unspecified": True,
        },
        "bootstrap_exactness_max_abs_diff_vs_replicated_ipcw": exactness_diff,
        "total_bootstrap_draws": total_bootstrap_draws,
        "total_floored_g_boot_draws": total_floored_g_draws,
        "max_abs_brier_power_rate_difference_all_n": float(power_diff_all.max()),
        "max_abs_brier_power_rate_difference_n_ge_309": float(power_diff_n309.max()),
        "design": {
            "m_outer_per_cell": m_outer,
            "m_outer_sensitivity_cells": 250,
            "n_boot_per_dataset": n_boot,
            "n_boot_sensitivity_check": 5000,
            "n_centers": k_centers,
            "center_log_hazard_sd": sigma_center,
            "grid_n_validation": grid_n,
            "delta": delta,
            "parallel_workers": max_workers,
            "seed_scheme": "calibration=20270225 + scenario_index (target=2, strong=3, boundary=4); outer=20270400 + scenario_index*100 + n_index; bootstrap=20270800 + scenario_index*100 + n_index; B5000 sensitivity outer/bootstrap=20270900/20270950 + N",
        },
        "boundary_type1_comparison_delta_minus_0_0100": {
            "wald_range": [float(df_b["rate_brier_only_wald"].min()), float(df_b["rate_brier_only_wald"].max())],
            "sap_boot_pct_range": [float(df_b["rate_brier_only_sap_boot_pct"].min()), float(df_b["rate_brier_only_sap_boot_pct"].max())],
            "sap_boot_joint_calib_range": [float(df_b["rate_joint_calib_sap_boot_pct"].min()), float(df_b["rate_joint_calib_sap_boot_pct"].max())],
            "wald_joint_calib_range": [float(df_b["rate_joint_calib_wald"].min()), float(df_b["rate_joint_calib_wald"].max())],
            "se_ratio_boot_over_wald_range": [float(df_b["se_ratio_boot_over_wald"].min()), float(df_b["se_ratio_boot_over_wald"].max())],
            "se_ratio_boot_over_emp_range": [float(df_b["se_ratio_boot_over_emp"].min()), float(df_b["se_ratio_boot_over_emp"].max())],
            "coverage95_wald_range": [float(df_b["coverage95_wald"].min()), float(df_b["coverage95_wald"].max())],
            "coverage95_sap_boot_pct_range": [float(df_b["coverage95_sap_boot_pct"].min()), float(df_b["coverage95_sap_boot_pct"].max())],
        },
        "power_comparison_snapshots": {
            "target_1p5x_minus_0_0150_N309": df_t[df_t["n_validation"] == 309].iloc[0].to_dict(),
            "target_1p5x_minus_0_0150_N750": df_t[df_t["n_validation"] == 750].iloc[0].to_dict(),
            "target_1p5x_minus_0_0150_N1500": df_t[df_t["n_validation"] == 1500].iloc[0].to_dict(),
            "target_1p5x_minus_0_0150_N2500": df_t[df_t["n_validation"] == 2500].iloc[0].to_dict(),
            "strong_2p0x_minus_0_0200_N1500": df_s[df_s["n_validation"] == 1500].iloc[0].to_dict(),
            "strong_2p0x_minus_0_0200_N2000": df_s[df_s["n_validation"] == 2000].iloc[0].to_dict(),
        },
        "b5000_sensitivity_check": sens_rows,
        "elapsed_seconds": round(time.perf_counter() - t0, 2),
    }
    return df, summary


def main() -> int:
    df, summary = run_alignment_audit()
    df.to_csv(OUT_DIR / "h1_bootstrap_vs_wald_alignment_grid.csv", index=False, lineterminator="\n")
    (OUT_DIR / "h1_bootstrap_vs_wald_alignment_summary.json").write_bytes(
        (json.dumps(summary, indent=2, ensure_ascii=False) + "\n").encode("utf-8")
    )
    print("\n=== SUMMARY ===")
    print(json.dumps(summary, indent=2, ensure_ascii=False))
    return 0


if __name__ == "__main__":
    raise SystemExit(main())
