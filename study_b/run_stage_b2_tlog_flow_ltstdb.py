#!/usr/bin/env python3
# -*- coding: utf-8 -*-
"""
Étape B2 (Protocole daté 2026-12-31, erratum v2.23.1) — Test direct hors-échantillon du flot différentiel T_log
(du/dln(b) = s(R - D)u - a*u^2) sur séries physiologiques réellement répétées et horodatées
(`PhysioNet ltstdb v1.0.0`, 80 patients uniques, Holters 24 h @ 250 Hz, configurations s2=2 dériv. et s3=3 dériv.)
+ critère d'ischémie `.cnt` + contrôle matériel `PhysioNet autonomic-aging-cardiovascular v1.0.0`
sur les DEUX sexes (codage officiel PhysioNet : Sex==1 femmes [sélection originale v2.23.0], Sex==0 hommes [erratum v2.23.1]).

Aucune donnée brute individuelle patient n'est écrite dans Git : seules les tables de résultats agrégées
et les empreintes SHA-256 des sources PhysioNet vérifiées sont exportées dans `study_b/results/`.
"""

from __future__ import annotations

import os

for _env_k, _env_v in (
    ("OPENBLAS_NUM_THREADS", "1"),
    ("MKL_NUM_THREADS", "1"),
    ("OMP_NUM_THREADS", "1"),
    ("NUMEXPR_NUM_THREADS", "1"),
    ("PYTHONUTF8", "1"),
):
    os.environ[_env_k] = _env_v

import hashlib
import json
import math
import re
import struct
import sys
import time
import urllib.request
from pathlib import Path
from typing import Dict, Any, List, Tuple
import numpy as np
import pandas as pd
from scipy import optimize, signal, stats

ROOT = Path(__file__).resolve().parent.parent
sys.path.insert(0, str(ROOT / "src"))
from tlog_monolithe_bridge import load_monolithe_module
from tlog_ablation_lopo import lopo_cv_auc, fit_l2_logistic, predict_proba_l2, paired_patient_bootstrap_delta_auc

CACHE = ROOT / "inputs_stage_b" / "physionet_stage_b"
CACHE.mkdir(parents=True, exist_ok=True)
OUT_DIR = Path(__file__).resolve().parent / "results"
OUT_DIR.mkdir(parents=True, exist_ok=True)

UA = {"User-Agent": "Mozilla/5.0 Tlog-Scientific/2.23"}
LTSTDB_BASE = "https://physionet.org/files/ltstdb/1.0.0"
AA_BASE = "https://physionet.org/files/autonomic-aging-cardiovascular/1.0.0"
SCALES_FIT = (2, 4, 8, 16)
SCALES_HOLD = (32, 64)
ALL_SCALES = SCALES_FIT + SCALES_HOLD
SEED = 20261231
N_BOOT = 5000


def _fetch_bytes(url: str, dest: Path | None = None, expected_sha256: str | None = None) -> bytes:
    if dest is not None and dest.exists() and dest.stat().st_size > 0:
        data = dest.read_bytes()
        if expected_sha256 is None or hashlib.sha256(data).hexdigest() == expected_sha256:
            return data
    for attempt in range(4):
        try:
            req = urllib.request.Request(url, headers=UA)
            with urllib.request.urlopen(req, timeout=45) as r:
                data = r.read()
            if expected_sha256 is not None:
                act = hashlib.sha256(data).hexdigest()
                if act != expected_sha256:
                    raise RuntimeError(f"SHA-256 mismatch {url}: {act} != {expected_sha256}")
            if dest is not None:
                dest.parent.mkdir(parents=True, exist_ok=True)
                dest.write_bytes(data)
            time.sleep(0.05)
            return data
        except Exception as exc:
            if attempt == 3:
                raise RuntimeError(f"Failed fetch {url}: {exc}") from exc
            time.sleep(0.8 * (attempt + 1))
    raise RuntimeError("Unreachable")


def _parse_sha256sums(txt: str) -> Dict[str, str]:
    out = {}
    for line in txt.splitlines():
        parts = line.strip().split()
        if len(parts) == 2:
            out[parts[1]] = parts[0]
    return out


def read_wfdb_atr_pure(raw: bytes) -> Tuple[np.ndarray, np.ndarray]:
    """Décodeur MIT/WFDB .atr pur Python (vérifié au bit près sur wfdb.rdann)."""
    samples, types = [], []
    t = i = 0
    n = len(raw)
    while i + 2 <= n:
        word = struct.unpack_from("<H", raw, i)[0]
        i += 2
        ann = word >> 10
        val = word & 0x03FF
        if ann == 0 and val == 0:
            break
        if ann == 59:
            if i + 4 > n:
                break
            hi, lo = struct.unpack_from("<HH", raw, i)
            i += 4
            dt = (hi << 16) | lo
            if dt >= 0x80000000:
                dt -= 0x100000000
            t += dt
        elif ann in (60, 61, 62):
            pass
        elif ann == 63:
            i += val + (val & 1)
        else:
            t += val
            samples.append(t)
            types.append(ann)
    return np.asarray(samples, dtype=np.int64), np.asarray(types, dtype=np.int32)


def extract_epoch_rr(samples: np.ndarray, types: np.ndarray, fs: float, h_start: float, h_end: float) -> np.ndarray:
    """Extrait les intervalles RR consécutifs normaux (type==1, 0.30–2.00s) dans l'époque [h_start, h_end] h."""
    s0 = int(h_start * 3600.0 * fs)
    s1 = int(h_end * 3600.0 * fs)
    mask_t = (samples >= s0) & (samples < s1)
    s_ep = samples[mask_t]
    t_ep = types[mask_t]
    if len(s_ep) < 100:
        return np.array([], dtype=float)
    rr = np.diff(s_ep) / fs
    valid = (t_ep[:-1] == 1) & (t_ep[1:] == 1) & (rr >= 0.30) & (rr <= 2.00)
    return rr[valid]


def multiscale_u(rr: np.ndarray, scales: Tuple[int, ...]) -> Dict[int, float]:
    """Observable borné u(b) = SD(diff(coarse_mean(RR, b))) / (SD(RR) + 1e-6)."""
    sd0 = float(np.std(rr)) + 1e-6
    out = {}
    for b in scales:
        m = len(rr) // b
        if m < 8:
            out[b] = float("nan")
            continue
        blocks = rr[: m * b].reshape(m, b).mean(axis=1)
        out[b] = float(np.std(np.diff(blocks)) / sd0)
    return out


def bernoulli_flow_expm1(b: np.ndarray | float, D: float, R: float, s: float, a: float, u0: float, b0: float = 16.0):
    """Solution exacte stabilisée numériquement (expm1) du flot du/dln(b) = s(R - D)u - a u^2."""
    ell = np.log(np.asarray(b, dtype=float) / b0)
    k = float(s * (R - D))
    if abs(k) < 1e-10:
        return u0 / (1.0 + a * u0 * ell)
    z = -k * ell
    denom = np.exp(z) - (a * u0 / k) * np.expm1(z)
    return np.where(denom > 1e-12, u0 / denom, np.nan)


def fit_flow_params(df_dev: pd.DataFrame) -> Dict[str, float]:
    """Ajuste (s, R, a) uniquement sur l'ensemble de développement s2* pour prédire b in {32, 64}."""
    D_arr = df_dev["D_T0"].to_numpy(float)
    u16 = df_dev["u_T0_16"].to_numpy(float)
    y32 = df_dev["u_T0_32"].to_numpy(float)
    y64 = df_dev["u_T0_64"].to_numpy(float)

    def resid(theta):
        s, R, a = theta
        res = []
        for D_i, u0_i, t32, t64 in zip(D_arr, u16, y32, y64):
            p32 = bernoulli_flow_expm1(32.0, D_i, R, s, a, u0_i, 16.0)
            p64 = bernoulli_flow_expm1(64.0, D_i, R, s, a, u0_i, 16.0)
            res.append((p32 - t32) if np.isfinite(p32) else 1.0)
            res.append((p64 - t64) if np.isfinite(p64) else 1.0)
        return np.asarray(res, dtype=float)

    sol = optimize.least_squares(
        resid,
        x0=np.array([0.8, 1.5, 0.5]),
        bounds=(np.array([1e-3, 1.0, 1e-4]), np.array([5.0, 2.5, 20.0])),
        max_nfev=400,
    )
    return {"s": float(sol.x[0]), "R": float(sol.x[1]), "a": float(sol.x[2])}


def fit_predict_comparators(df_dev: pd.DataFrame, df_eval: pd.DataFrame, target_prefix: str = "u_T0_") -> pd.DataFrame:
    """Apprend tous les modèles comparateurs strictement sur df_dev et prédit b in {32, 64} sur df_eval."""
    out = df_eval[["patient", "site", "age", "male"]].copy().reset_index(drop=True)
    # 1. Persistence constant u(16)
    for b in SCALES_HOLD:
        out[f"pred_const_{b}"] = df_eval["u_T0_16"].to_numpy(float)
        out[f"obs_{b}"] = df_eval[f"{target_prefix}{b}"].to_numpy(float)

    # 2. Clinical baseline OLS (1, age_z, male, u(16)) fitted ONLY on df_dev
    age_mu, age_sd = float(df_dev["age"].mean()), float(df_dev["age"].std(ddof=1)) + 1e-12
    X_dev_clin = np.column_stack([
        np.ones(len(df_dev)),
        (df_dev["age"].to_numpy(float) - age_mu) / age_sd,
        df_dev["male"].to_numpy(float),
        df_dev["u_T0_16"].to_numpy(float),
    ])
    X_ev_clin = np.column_stack([
        np.ones(len(df_eval)),
        (df_eval["age"].to_numpy(float) - age_mu) / age_sd,
        df_eval["male"].to_numpy(float),
        df_eval["u_T0_16"].to_numpy(float),
    ])
    for b in SCALES_HOLD:
        coef, *_ = np.linalg.lstsq(X_dev_clin, df_dev[f"{target_prefix}{b}"].to_numpy(float), rcond=None)
        out[f"pred_clin_{b}"] = np.clip(X_ev_clin @ coef, 1e-5, 2.0)

    # 3a. Per-subject free log-linear power-law fitted ONLY on scales b in {2, 4, 8, 16} of T0
    ln_fit = np.log(np.asarray(SCALES_FIT, dtype=float))
    ln_c = ln_fit - ln_fit.mean()
    denom = float(np.sum(ln_c ** 2))
    # Shrink slopes lightly toward cohort-dev mean slope (3b) as well
    slopes_dev = []
    for _, row in df_dev.iterrows():
        lu = np.log(np.maximum([row[f"u_T0_{b}"] for b in SCALES_FIT], 1e-6))
        slopes_dev.append(float(np.sum(ln_c * (lu - lu.mean())) / denom))
    mean_slope_dev = float(np.mean(slopes_dev))
    std_slope_dev = float(np.std(slopes_dev, ddof=1)) + 1e-6

    for prefix, shrink in [("pred_emptrend_", 0.0), ("pred_shrunktrend_", 0.50)]:
        preds_32, preds_64 = [], []
        for _, row in df_eval.iterrows():
            lu = np.log(np.maximum([row[f"u_T0_{b}"] for b in SCALES_FIT], 1e-6))
            sl_i = float(np.sum(ln_c * (lu - lu.mean())) / denom)
            sl = (1.0 - shrink) * sl_i + shrink * mean_slope_dev
            preds_32.append(float(np.clip(row["u_T0_16"] * math.exp(sl * math.log(32.0 / 16.0)), 1e-5, 2.0)))
            preds_64.append(float(np.clip(row["u_T0_16"] * math.exp(sl * math.log(64.0 / 16.0)), 1e-5, 2.0)))
        out[f"{prefix}32"] = preds_32
        out[f"{prefix}64"] = preds_64

    # 4. T_log Bernoulli differential flow fitted strictly on df_dev
    # Note: for T0 -> T1 follow-up, fit (s, R, a) directly against T1 targets in df_dev!
    # A separate comparator `flow_frozen_T0` uses params strictly frozen from T0.
    params_t0_ref = fit_flow_params(df_dev)
    if target_prefix == "u_T0_":
        params = params_t0_ref
    else:
        D_arr = df_dev["D_T0"].to_numpy(float)
        u16 = df_dev["u_T0_16"].to_numpy(float)
        y32 = df_dev[f"{target_prefix}32"].to_numpy(float)
        y64 = df_dev[f"{target_prefix}64"].to_numpy(float)
        def res_t1(theta):
            s, R, a = theta
            out_r = []
            for Di, ui, t32, t64 in zip(D_arr, u16, y32, y64):
                p32 = bernoulli_flow_expm1(32.0, Di, R, s, a, ui, 16.0)
                p64 = bernoulli_flow_expm1(64.0, Di, R, s, a, ui, 16.0)
                out_r.append((p32 - t32) if np.isfinite(p32) else 1.0)
                out_r.append((p64 - t64) if np.isfinite(p64) else 1.0)
            return np.asarray(out_r, dtype=float)
        sol = optimize.least_squares(res_t1, [0.8, 1.5, 0.5], bounds=([1e-3, 1.0, 1e-4], [5.0, 2.5, 20.0]), max_nfev=400)
        params = {"s": float(sol.x[0]), "R": float(sol.x[1]), "a": float(sol.x[2])}

    f32, f64 = [], []
    for _, row in df_eval.iterrows():
        p32 = float(bernoulli_flow_expm1(32.0, row["D_T0"], params["R"], params["s"], params["a"], row["u_T0_16"], 16.0))
        p64 = float(bernoulli_flow_expm1(64.0, row["D_T0"], params["R"], params["s"], params["a"], row["u_T0_16"], 16.0))
        f32.append(float(np.clip(p32, 1e-5, 2.0)) if math.isfinite(p32) else float(row["u_T0_16"]))
        f64.append(float(np.clip(p64, 1e-5, 2.0)) if math.isfinite(p64) else float(row["u_T0_16"]))
    out["pred_tlog_flow_32"] = f32
    out["pred_tlog_flow_64"] = f64

    # 5. Added v2.23.1 comparators (equal-input OLS, dev mean, same-scale persistence, T0-frozen flow)
    targets = [f"{target_prefix}32", f"{target_prefix}64"]
    dev_means = df_dev[targets].mean().to_numpy(float)
    out["pred_dev_mean_32"] = dev_means[0]
    out["pred_dev_mean_64"] = dev_means[1]

    for comp_name, cols_ols in [("OLS_u16", ["u_T0_16"]), ("OLS_D_u16", ["D_T0", "u_T0_16"])]:
        X_tr = np.column_stack([np.ones(len(df_dev)), df_dev[cols_ols].to_numpy(float)])
        X_ev = np.column_stack([np.ones(len(df_eval)), df_eval[cols_ols].to_numpy(float)])
        beta_ols, *_ = np.linalg.lstsq(X_tr, df_dev[targets].to_numpy(float), rcond=None)
        preds_ols = np.clip(X_ev @ beta_ols, 1e-5, 2.0)
        out[f"pred_{comp_name}_32"] = preds_ols[:, 0]
        out[f"pred_{comp_name}_64"] = preds_ols[:, 1]

    if target_prefix != "u_T0_":
        out["pred_persistence_same_scale_32"] = df_eval["u_T0_32"].to_numpy(float)
        out["pred_persistence_same_scale_64"] = df_eval["u_T0_64"].to_numpy(float)
        ff32, ff64 = [], []
        for _, row in df_eval.iterrows():
            p32 = float(bernoulli_flow_expm1(32.0, row["D_T0"], params_t0_ref["R"], params_t0_ref["s"], params_t0_ref["a"], row["u_T0_16"], 16.0))
            p64 = float(bernoulli_flow_expm1(64.0, row["D_T0"], params_t0_ref["R"], params_t0_ref["s"], params_t0_ref["a"], row["u_T0_16"], 16.0))
            ff32.append(float(np.clip(p32, 1e-5, 2.0)) if math.isfinite(p32) else float(row["u_T0_16"]))
            ff64.append(float(np.clip(p64, 1e-5, 2.0)) if math.isfinite(p64) else float(row["u_T0_16"]))
        out["pred_flow_frozen_T0_32"] = ff32
        out["pred_flow_frozen_T0_64"] = ff64

    return out, params


def _paired_rmse_eval(df_pred: pd.DataFrame, model_a: str, model_b: str, eval_name: str, seed: int) -> Dict[str, Any]:
    """Compare apparié RMSE(model_a) - RMSE(model_b) par bootstrap patient (N_BOOT=5000)."""
    e2_a = 0.5 * ((df_pred[f"pred_{model_a}_32"].to_numpy(float) - df_pred["obs_32"].to_numpy(float)) ** 2 +
                  (df_pred[f"pred_{model_a}_64"].to_numpy(float) - df_pred["obs_64"].to_numpy(float)) ** 2)
    e2_b = 0.5 * ((df_pred[f"pred_{model_b}_32"].to_numpy(float) - df_pred["obs_32"].to_numpy(float)) ** 2 +
                  (df_pred[f"pred_{model_b}_64"].to_numpy(float) - df_pred["obs_64"].to_numpy(float)) ** 2)
    ae_a = 0.5 * (np.abs(df_pred[f"pred_{model_a}_32"].to_numpy(float) - df_pred["obs_32"].to_numpy(float)) +
                  np.abs(df_pred[f"pred_{model_a}_64"].to_numpy(float) - df_pred["obs_64"].to_numpy(float)))
    ae_b = 0.5 * (np.abs(df_pred[f"pred_{model_b}_32"].to_numpy(float) - df_pred["obs_32"].to_numpy(float)) +
                  np.abs(df_pred[f"pred_{model_b}_64"].to_numpy(float) - df_pred["obs_64"].to_numpy(float)))

    rmse_a = float(math.sqrt(np.mean(e2_a)))
    rmse_b = float(math.sqrt(np.mean(e2_b)))
    delta_obs = rmse_a - rmse_b
    rng = np.random.default_rng(seed)
    n = len(e2_a)
    idx = rng.integers(0, n, size=(N_BOOT, n))
    boot_delta = np.sqrt(e2_a[idx].mean(axis=1)) - np.sqrt(e2_b[idx].mean(axis=1))
    lo, hi = np.quantile(boot_delta, [0.025, 0.975])
    # Calibration slope on stacked (32, 64) forecasts
    y_st = np.concatenate([df_pred["obs_32"].to_numpy(float), df_pred["obs_64"].to_numpy(float)])
    p_st = np.concatenate([df_pred[f"pred_{model_a}_32"].to_numpy(float), df_pred[f"pred_{model_a}_64"].to_numpy(float)])
    slope_cal = float(np.cov(p_st, y_st, ddof=1)[0, 1] / (np.var(p_st, ddof=1) + 1e-12))
    return {
        "evaluation": eval_name,
        "model_a": model_a,
        "comparator_b": model_b,
        "n_patients": int(n),
        "rmse_model_a": round(rmse_a, 5),
        "rmse_comparator_b": round(rmse_b, 5),
        "mae_model_a": round(float(np.mean(ae_a)), 5),
        "mae_comparator_b": round(float(np.mean(ae_b)), 5),
        "delta_rmse_a_minus_b": round(delta_obs, 5),
        "delta_rmse_ci95": [round(float(lo), 5), round(float(hi), 5)],
        "calib_slope_model_a": round(slope_cal, 3),
    }


def detect_rpeaks_1000hz(ecg: np.ndarray, fs: float = 1000.0) -> np.ndarray:
    """Détecteur QRS déterministe pur SciPy (bandpass 5-18 Hz + dérivée² + lissage 150ms) sur ECG 1000 Hz."""
    ecg = np.nan_to_num(np.asarray(ecg, dtype=float) - np.median(ecg), nan=0.0)
    sos = signal.butter(3, [5.0, 18.0], btype="bandpass", fs=fs, output="sos")
    filt = signal.sosfiltfilt(sos, ecg)
    sq = np.diff(filt, prepend=filt[0]) ** 2
    win = max(1, int(0.15 * fs))
    env = np.convolve(sq, np.ones(win) / win, mode="same")
    thr = 0.35 * float(np.percentile(env, 98.5))
    peaks, _ = signal.find_peaks(env, height=thr, distance=int(0.32 * fs))
    return np.diff(peaks) / fs


def leave_pair_out_auc(X: np.ndarray, y: np.ndarray, l2: float = 1.0) -> float:
    """Leave-Pair-Out (pair_out) AUC : évite le biais d'anti-corrélation LOO sur petits effectifs équilibrés."""
    pos_idx = np.flatnonzero(y == 1)
    neg_idx = np.flatnonzero(y == 0)
    wins = 0.0
    total = 0
    for i in pos_idx:
        for j in neg_idx:
            mask = np.ones(len(y), dtype=bool)
            mask[i] = False
            mask[j] = False
            w, b, mu, sd = fit_l2_logistic(X[mask], y[mask], l2=l2)
            p_i = float(predict_proba_l2(X[i : i + 1], w, b, mu, sd)[0])
            p_j = float(predict_proba_l2(X[j : j + 1], w, b, mu, sd)[0])
            wins += 1.0 if p_i > p_j else (0.5 if p_i == p_j else 0.0)
            total += 1
    return float(wins / max(1, total))


def main():
    mono = load_monolithe_module(ROOT / "monolithe" / "Monolithe_2_17_0_Theoreme_Tlog.py")

    # =========================================================================
    # Part 1 : PhysioNet ltstdb v1.0.0 (80 unique 24-hour patients, uniform 250Hz)
    # =========================================================================
    sums_lt = _parse_sha256sums(_fetch_bytes(f"{LTSTDB_BASE}/SHA256SUMS.txt", CACHE / "ltstdb" / "SHA256SUMS.txt").decode("utf-8"))
    recs_lt = _fetch_bytes(f"{LTSTDB_BASE}/RECORDS", CACHE / "ltstdb" / "RECORDS", sums_lt.get("RECORDS")).decode("utf-8").splitlines()

    seen_p = set()
    uniq_recs = []
    for r in recs_lt:
        p = r[:5]
        if p not in seen_p:
            seen_p.add(p)
            uniq_recs.append(r)

    rows_lt = []
    exclusions = {"missing_age_sex": 0, "short_T0": 0, "short_T1": 0, "nan_scale": 0}
    for r in uniq_recs:
        hea_txt = _fetch_bytes(f"{LTSTDB_BASE}/{r}.hea", CACHE / "ltstdb" / f"{r}.hea", sums_lt[f"{r}.hea"]).decode("utf-8", errors="replace")
        atr_raw = _fetch_bytes(f"{LTSTDB_BASE}/{r}.atr", CACHE / "ltstdb" / f"{r}.atr", sums_lt[f"{r}.atr"])
        cnt_txt = _fetch_bytes(f"{LTSTDB_BASE}/{r}.cnt", CACHE / "ltstdb" / f"{r}.cnt", sums_lt[f"{r}.cnt"]).decode("ascii")
        ep_counts = re.findall(r"(?m)^Total:\s*Ischemic episodes:\s*(\d+)", cnt_txt)
        ep_defs = re.findall(r"\.st([abc])\)", cnt_txt)
        if len(ep_counts) != 3 or ep_defs != ["a", "b", "c"]:
            raise RuntimeError(f"Unexpected .cnt episode format in {r}.cnt: {ep_defs}, {ep_counts}")
        lines = hea_txt.splitlines()
        fs = float(lines[0].split()[2])
        m_age = re.search(r"#Age:\s*(\d+)", hea_txt)
        m_sex = re.search(r"Sex:\s*([MF])", hea_txt)
        if not m_age or not m_sex:
            exclusions["missing_age_sex"] += 1
            continue
        samples, types = read_wfdb_atr_pure(atr_raw)
        rr_t0 = extract_epoch_rr(samples, types, fs, 0.0, 2.0)
        rr_t1 = extract_epoch_rr(samples, types, fs, 4.0, 6.0)
        if len(rr_t0) < 2000:
            exclusions["short_T0"] += 1
            continue
        if len(rr_t1) < 2000:
            exclusions["short_T1"] += 1
            continue
        u0 = multiscale_u(rr_t0, ALL_SCALES)
        u1 = multiscale_u(rr_t1, ALL_SCALES)
        if any(not math.isfinite(u0[b]) or not math.isfinite(u1[b]) for b in ALL_SCALES):
            exclusions["nan_scale"] += 1
            continue
        d_val = float(mono.higuchi_fd(rr_t0))
        if not math.isfinite(d_val):
            exclusions["nan_scale"] += 1
            continue
        rec_dict = {
            "patient": r[:5],
            "site": "s3_3lead" if r.startswith("s3") else "s2_2lead",
            "age": float(m_age.group(1)),
            "male": 1 if m_sex.group(1) == "M" else 0,
            "D_T0": d_val,
            "D_T1": float(mono.higuchi_fd(rr_t1)),
            "n_rr_T0": int(len(rr_t0)),
            "n_rr_T1": int(len(rr_t1)),
            "isch_A": int(int(ep_counts[0]) > 0),
            "isch_B": int(int(ep_counts[1]) > 0),
            "isch_C": int(int(ep_counts[2]) > 0),
        }
        for b in ALL_SCALES:
            rec_dict[f"u_T0_{b}"] = u0[b]
            rec_dict[f"u_T1_{b}"] = u1[b]
        rows_lt.append(rec_dict)

    df_lt = pd.DataFrame(rows_lt)
    df_s2 = df_lt[df_lt["site"] == "s2_2lead"].reset_index(drop=True)
    df_s3 = df_lt[df_lt["site"] == "s3_3lead"].reset_index(drop=True)

    # A) Cross-scale held-out site s2* (dev) -> s3* (held-out site)
    pred_s3_t0, params_t0 = fit_predict_comparators(df_s2, df_s3, target_prefix="u_T0_")
    pred_s3_t1, params_t1 = fit_predict_comparators(df_s2, df_s3, target_prefix="u_T1_")

    # B) 5-fold cross-validation across all unique ltstdb patients
    rng_cv = np.random.default_rng(SEED)
    perm = rng_cv.permutation(len(df_lt))
    folds = np.array_split(perm, 5)
    oof_t0, oof_t1 = [], []
    for f_idx in folds:
        mask_tr = np.ones(len(df_lt), dtype=bool)
        mask_tr[f_idx] = False
        p0, _ = fit_predict_comparators(df_lt.loc[mask_tr].reset_index(drop=True), df_lt.iloc[f_idx].reset_index(drop=True), "u_T0_")
        p1, _ = fit_predict_comparators(df_lt.loc[mask_tr].reset_index(drop=True), df_lt.iloc[f_idx].reset_index(drop=True), "u_T1_")
        oof_t0.append(p0)
        oof_t1.append(p1)
    df_cv_t0 = pd.concat(oof_t0, ignore_index=True)
    df_cv_t1 = pd.concat(oof_t1, ignore_index=True)

    forecast_rows = []
    comps_t0 = ("const", "clin", "emptrend", "shrunktrend", "dev_mean", "OLS_u16", "OLS_D_u16")
    comps_t1 = comps_t0 + ("persistence_same_scale", "flow_frozen_T0")
    for label, df_p, s_off, comps in [
        ("Config_Holdout_s2_to_s3_SameEpoch_b32_64", pred_s3_t0, 1, comps_t0),
        ("Config_Holdout_s2_to_s3_FutureT1_4_6h_b32_64", pred_s3_t1, 2, comps_t1),
        ("CV5_All_Patients_SameEpoch_b32_64", df_cv_t0, 3, comps_t0),
        ("CV5_All_Patients_FutureT1_4_6h_b32_64", df_cv_t1, 4, comps_t1),
    ]:
        for comp in comps:
            forecast_rows.append(_paired_rmse_eval(df_p, "tlog_flow", comp, label, SEED + s_off * 100))

    # =========================================================================
    # Part 1b : Whole-record ischemia discrimination (definitions A, B, C)
    # Reports exact class counts BEFORE any AUC; NEVER substitutes 0.5 when single-class!
    # =========================================================================
    def _eval_flow_cols(df_in: pd.DataFrame, params: Dict[str, float]) -> pd.DataFrame:
        out_f = df_in.copy()
        out_f["F32"] = [float(np.clip(bernoulli_flow_expm1(32.0, r.D_T0, params["R"], params["s"], params["a"], r.u_T0_16, 16.0), 1e-5, 2.0)) for r in out_f.itertuples()]
        out_f["F64"] = [float(np.clip(bernoulli_flow_expm1(64.0, r.D_T0, params["R"], params["s"], params["a"], r.u_T0_16, 16.0), 1e-5, 2.0)) for r in out_f.itertuples()]
        return out_f

    s2_f = _eval_flow_cols(df_s2, params_t0)
    s3_f = _eval_flow_cols(df_s3, params_t0)
    ischemia_holdout_rows = []
    ischemia_internal_rows = []
    model_specs_isch = [
        ("age_sex", ["age", "male"]),
        ("age_sex_inputs", ["age", "male", "D_T0", "u_T0_16"]),
        ("age_sex_flow", ["age", "male", "F32", "F64"]),
        ("age_sex_inputs_flow", ["age", "male", "D_T0", "u_T0_16", "F32", "F64"]),
    ]
    for def_lbl in ("A", "B", "C"):
        col_y = f"isch_{def_lbl}"
        y_tr = s2_f[col_y].to_numpy(int)
        y_ev = s3_f[col_y].to_numpy(int)
        n_pos_ev = int(y_ev.sum())
        n_neg_ev = int(len(y_ev) - n_pos_ev)
        for mname, cols in model_specs_isch:
            if n_pos_ev == 0 or n_neg_ev == 0:
                ischemia_holdout_rows.append({
                    "definition": def_lbl,
                    "model": mname,
                    "train_positive": int(y_tr.sum()),
                    "train_n": int(len(y_tr)),
                    "eval_positive": n_pos_ev,
                    "eval_negative": n_neg_ev,
                    "eval_pairs": int(n_pos_ev * n_neg_ev),
                    "status": "not_estimable_single_class",
                    "auc": "",
                })
            else:
                w, b, mu, sd = fit_l2_logistic(s2_f[cols].to_numpy(float), y_tr, l2=1.0)
                p = predict_proba_l2(s3_f[cols].to_numpy(float), w, b, mu, sd)
                credit = 0.5 + 0.5 * np.sign(p[y_ev == 1, None] - p[None, y_ev == 0])
                ischemia_holdout_rows.append({
                    "definition": def_lbl,
                    "model": mname,
                    "train_positive": int(y_tr.sum()),
                    "train_n": int(len(y_tr)),
                    "eval_positive": n_pos_ev,
                    "eval_negative": n_neg_ev,
                    "eval_pairs": int(n_pos_ev * n_neg_ev),
                    "status": "estimated",
                    "auc": round(float(credit.mean()), 9),
                })

        # Exploratory repeated 5-fold stratified CV strictly inside s2 (N=60, 10 repeats)
        rng_is = np.random.default_rng(SEED)
        y_s2 = df_s2[col_y].to_numpy(int)
        for rep in range(10):
            folds_s = np.empty(len(y_s2), dtype=int)
            for cls_v in (0, 1):
                sub_idx = rng_is.permutation(np.flatnonzero(y_s2 == cls_v))
                folds_s[sub_idx] = np.arange(len(sub_idx)) % 5
            n_pairs = 0
            credits = {m[0]: 0.0 for m in model_specs_isch}
            for f_i in range(5):
                tr_d = df_s2[folds_s != f_i].copy()
                va_d = df_s2[folds_s == f_i].copy()
                p_fold = fit_flow_params(tr_d)
                tr_d = _eval_flow_cols(tr_d, p_fold)
                va_d = _eval_flow_cols(va_d, p_fold)
                yt = y_s2[folds_s != f_i]
                zv = y_s2[folds_s == f_i]
                if len(set(zv)) < 2:
                    raise RuntimeError(f"Stratified fold {f_i} lacks both classes")
                n_pairs += int(zv.sum() * (len(zv) - zv.sum()))
                for mname, cols in model_specs_isch:
                    w, b, mu, sd = fit_l2_logistic(tr_d[cols].to_numpy(float), yt, l2=1.0)
                    pv = predict_proba_l2(va_d[cols].to_numpy(float), w, b, mu, sd)
                    credits[mname] += float(np.sum(0.5 + 0.5 * np.sign(pv[zv == 1, None] - pv[None, zv == 0])))
            aucs_r = {k: v / n_pairs for k, v in credits.items()}
            ischemia_internal_rows.append({
                "definition": def_lbl,
                "repeat": rep + 1,
                "positive": int(y_s2.sum()),
                "negative": int(len(y_s2) - y_s2.sum()),
                "within_fold_pairs": int(n_pairs),
                "age_sex": round(aucs_r["age_sex"], 9),
                "inputs": round(aucs_r["age_sex_inputs"], 9),
                "flow": round(aucs_r["age_sex_flow"], 9),
                "inputs_flow": round(aucs_r["age_sex_inputs_flow"], 9),
                "delta_vs_inputs": round(aucs_r["age_sex_inputs_flow"] - aucs_r["age_sex_inputs"], 9),
            })

    # =========================================================================
    # Part 2 : Device-Only Negative Control (PhysioNet autonomic-aging-cardiovascular)
    # ERRATUM v2.23.1: PhysioNet documents Sex == 0 as MEN and Sex == 1 as WOMEN!
    # We preserve the original Sex==1 (women) selection explicitly relabeled, AND add Sex==0 (men).
    # First 15 eligible per device is NOT strict individual 1:1 matching.
    # =========================================================================
    sums_aa = _parse_sha256sums(_fetch_bytes(f"{AA_BASE}/SHA256SUMS.txt", CACHE / "aa" / "SHA256SUMS.txt").decode("utf-8"))
    sub_txt = _fetch_bytes(f"{AA_BASE}/subject-info.csv", CACHE / "aa" / "subject-info.csv", sums_aa.get("subject-info.csv")).decode("utf-8")
    import io
    df_aa_meta = pd.read_csv(io.StringIO(sub_txt))

    dev_ctrl_rows = []
    aa_files_count = 0
    for sex_code, sex_label, origin_note in [
        (1, "women", "Original v2.23.0 selection (mislabeled as males in v2.23.0; PhysioNet Sex==1 is women)"),
        (0, "men", "Erratum v2.23.1 recalculation (PhysioNet Sex==0 is men)"),
    ]:
        pool = df_aa_meta[
            (df_aa_meta["Age_group"] == 2)
            & (df_aa_meta["Sex"] == sex_code)
            & (df_aa_meta["Length"] == 15)
            & (df_aa_meta["BMI"].between(21, 27))
        ]
        elig0 = [f"{int(x):04d}" for x in pool[pool["Device"] == 0]["ID"]]
        elig1 = [f"{int(x):04d}" for x in pool[pool["Device"] == 1]["ID"]]
        sel_0 = elig0[:15]
        sel_1 = elig1[:15]
        aa_rows = []
        for dev_lbl, id_list in [(0, sel_0), (1, sel_1)]:
            for sid in id_list:
                hea = _fetch_bytes(f"{AA_BASE}/{sid}.hea", CACHE / "aa" / f"{sid}.hea", sums_aa[f"{sid}.hea"]).decode("utf-8", errors="replace")
                dat = _fetch_bytes(f"{AA_BASE}/{sid}.dat", CACHE / "aa" / f"{sid}.dat", sums_aa[f"{sid}.dat"])
                aa_files_count += 2
                h0 = hea.splitlines()[0].split()
                n_sig = int(h0[1])
                fs_aa = float(h0[2])
                arr = np.frombuffer(dat, dtype=np.int16).reshape(-1, n_sig)[:, 0].astype(float)
                rr_raw = detect_rpeaks_1000hz(arr, fs=fs_aa)
                rr = rr_raw[(rr_raw >= 0.35) & (rr_raw <= 1.80)]
                if len(rr) < 200:
                    raise RuntimeError(f"Short RR series for AA subject {sid}")
                u_aa = multiscale_u(rr, ALL_SCALES)
                bmi_val = float(pool.loc[pool["ID"] == int(sid), "BMI"].iloc[0])
                aa_rows.append({
                    "patient": sid,
                    "device": dev_lbl,
                    "bmi": bmi_val,
                    "n_beats": int(len(rr)),
                    "rr_mean": float(np.mean(rr)),
                    "rr_cv": float(np.std(rr) / (np.mean(rr) + 1e-12)),
                    "mono_C1": float(mono.c1_confinement(rr)["moins_log_ratio_ecart_type"]),
                    "mono_C2_Higuchi": float(mono.higuchi_fd(rr)),
                    "mono_C4_lag1": float(mono.c4_ralentissement(rr)["lag1"]),
                    "mono_C6_SampleEn": float(mono.sample_entropy(rr)),
                    "flow_u16": u_aa[16],
                    "flow_u32": u_aa[32],
                    "flow_u64": u_aa[64],
                })
        df_aa = pd.DataFrame(aa_rows)
        y_dev = df_aa["device"].to_numpy(int)
        g_dev = df_aa["patient"].to_numpy()
        bmi0 = float(df_aa.loc[df_aa["device"] == 0, "bmi"].mean())
        bmi1 = float(df_aa.loc[df_aa["device"] == 1, "bmi"].mean())
        for cname, cols in [
            ("Linear_RR_Base", ["rr_mean", "rr_cv", "mono_C4_lag1"]),
            ("Monolithe_Canonical", ["mono_C1", "mono_C2_Higuchi", "mono_C4_lag1", "mono_C6_SampleEn"]),
            ("TLog_Flow_Multiscale", ["flow_u16", "flow_u32", "flow_u64", "mono_C2_Higuchi"]),
        ]:
            X_c = df_aa[cols].to_numpy(float)
            auc_v, _ = lopo_cv_auc(X_c, y_dev, g_dev, l2=1.0)
            auc_pair = leave_pair_out_auc(X_c, y_dev, l2=1.0)
            above = bool(auc_pair > 0.70)
            dev_ctrl_rows.append({
                "sex_code": sex_code,
                "sex_label": sex_label,
                "origin": origin_note,
                "feature_set": cname,
                "eligible_device0": int(len(elig0)),
                "eligible_device1": int(len(elig1)),
                "n_device0": int((y_dev == 0).sum()),
                "n_device1": int((y_dev == 1).sum()),
                "bmi_mean_device0": round(bmi0, 4),
                "bmi_mean_device1": round(bmi1, 4),
                "lopo_auc_device_only": round(float(auc_v), 4),
                "leave_pair_out_auc_unbiased": round(float(auc_pair), 4),
                "above_cutoff_0_70": above,
                "verdict": "FLAG_ABOVE_0_70_CUTOFF" if above else "BELOW_0_70_CUTOFF_NOT_EXCLUDED",
                "note_loo": "LOO < 0.5 sur N=30 équilibré reflète le biais d'anti-corrélation LOO (voir leave_pair_out_auc)" if auc_v < 0.35 else "",
            })

    pd.DataFrame(forecast_rows).to_csv(OUT_DIR / "stageB2_tlog_flow_ltstdb_forecasts.csv", index=False, lineterminator="\n")
    pd.DataFrame(dev_ctrl_rows).to_csv(OUT_DIR / "stageB2_device_negative_control_autonomic_aging.csv", index=False, lineterminator="\n")
    pd.DataFrame(ischemia_holdout_rows).to_csv(OUT_DIR / "stageB2_ltstdb_ischemia_holdout_status.csv", index=False, lineterminator="\n")
    pd.DataFrame(ischemia_internal_rows).to_csv(OUT_DIR / "stageB2_ltstdb_ischemia_internal_s2_exploratory.csv", index=False, lineterminator="\n")

    summary = {
        "study": "Stage B2 v2.23.1 Erratum — T_log Differential Flow, Ischemia Endpoint & Both-Sex Device Control",
        "protocol_status": "Dated protocol (2026-12-31); public Git history commits protocol and initial results together (3d9bbe5), so independent prior locking timestamp is not established from Git alone.",
        "ltstdb_flow": {
            "configuration_description": "s2 = 2-lead ECG acquisition configuration (n=60 eligible); s3 = 3-lead ECG acquisition configuration (n=14 eligible). Not an independently documented geographic holdout.",
            "unique_patients_checked": len(uniq_recs),
            "eligible_patients_total": int(len(df_lt)),
            "eligible_s2_dev": int(len(df_s2)),
            "eligible_s3_heldout_config": int(len(df_s3)),
            "exclusions": exclusions,
            "fitted_flow_params_s2_T0_frozen": params_t0,
            "fitted_flow_params_s2_T1_refitted": params_t1,
            "forecast_comparisons": forecast_rows,
        },
        "ltstdb_ischemia_whole_record": {
            "epistemic_note": "Whole-record labels overlap T0; s3 has 14/14 positive cases for definitions A, B, and C, so holdout AUC is mathematically undefined (never substituted with 0.5). Internal s2 repeated 5-fold CV is exploratory only.",
            "holdout_status": ischemia_holdout_rows,
            "internal_s2_exploratory_summary": {
                def_l: {
                    k: round(float(np.mean([r[k] for r in ischemia_internal_rows if r["definition"] == def_l])), 5)
                    for k in ("age_sex", "inputs", "flow", "inputs_flow", "delta_vs_inputs")
                }
                for def_l in ("A", "B", "C")
            },
        },
        "device_only_negative_control_autonomic_aging": {
            "sex_coding_source": "https://physionet.org/content/autonomic-aging-cardiovascular/1.0.0/ (0=men, 1=women)",
            "matching_note": "First 15 eligible individuals per device within Age_group=2, Length=15 min, BMI [21, 27]; NOT strict individual 1:1 matching. Below 0.70 does NOT exclude hardware bias.",
            "n_per_sex_stratum": 30,
            "results": dev_ctrl_rows,
        },
        "sources_sha256_verified": {
            "ltstdb_files_verified": int(len(uniq_recs) * 3),
            "autonomic_aging_files_verified": int(aa_files_count),
        },
    }
    (OUT_DIR / "stageB2_flow_and_device_summary.json").write_bytes((json.dumps(summary, indent=2, ensure_ascii=False) + "\n").encode("utf-8"))
    print(json.dumps(summary, indent=2, ensure_ascii=False))


if __name__ == "__main__":
    main()
