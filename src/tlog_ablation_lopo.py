#!/usr/bin/env python3
# -*- coding: utf-8 -*-
"""
Module d'ablation et de validation croisée Leave-One-Patient-Out (LOPO) — v2.20.0.

Exécute une évaluation hors-échantillon stricte (zéro fuite patient) sur DEUX bases cliniques réelles PhysioNet :
  1) Volet A2 — PhysioNet BIDMC v1.0.0 (12 patients ICU, ODC-By 1.0, DOI 10.13026/C2208R) :
     Discrimination de canaux physiologiques (PLETH vs ECG II ; HR vs RESP 1 Hz) — test méthodologique.
  2) Volet A3 — PhysioNet Gait in Neurodegenerative Disease Database (`gaitndd` v1.0.0,
     64 sujets humains réels, ODC-By 1.0, DOI 10.13026/C27G6C) :
     Classification clinique RÉELLE maladie vs contrôle sain :
       - Parkinson (15) vs Contrôles sains (16)
       - Huntington (20) vs Contrôles sains (16)
       - SLA / ALS (13) vs Contrôles sains (16)
       - Toutes maladies neurodégénératives (48) vs Contrôles sains (16)
     Comparaison : C7/C8 seul (brut vs pré-blanchi AR(1)), Baselines dynamiques seules,
     Baselines complètes (incluant moyenne & CV), et Modèles combinés (+ bootstrap patient IC95 %).
"""

from __future__ import annotations

import math
from pathlib import Path
from typing import Dict, Any, List, Tuple
import numpy as np
import pandas as pd
from scipy import optimize, stats

from tlog_longitudinal import evaluate_c7_c8_loo


def ar1_prewhiten(x: np.ndarray) -> Tuple[np.ndarray, float]:
    """Pré-blanchiment AR(1) : e_t = x_t - phi * x_{t-1} (phi borné dans [-0.95, 0.95])."""
    x = np.asarray(x, dtype=float)
    xm = x - np.mean(x)
    denom = float(np.dot(xm[:-1], xm[:-1]))
    phi = float(np.dot(xm[:-1], xm[1:]) / denom) if denom > 1e-12 else 0.0
    phi = float(np.clip(phi, -0.95, 0.95))
    resid = xm[1:] - phi * xm[:-1]
    return resid, phi


def _sigmoid(z: np.ndarray) -> np.ndarray:
    z = np.clip(z, -35.0, 35.0)
    return 1.0 / (1.0 + np.exp(-z))


def fit_l2_logistic(X: np.ndarray, y: np.ndarray, l2: float = 1.0) -> Tuple[np.ndarray, float, np.ndarray, np.ndarray]:
    """Régression logistique binaire L2 standardisée (pure SciPy L-BFGS-B)."""
    mu = np.mean(X, axis=0)
    sd = np.std(X, axis=0)
    sd = np.where(sd < 1e-12, 1.0, sd)
    Xs = (X - mu) / sd
    n, d = Xs.shape

    def loss_and_grad(params):
        w = params[:d]
        b = params[d]
        p = _sigmoid(Xs @ w + b)
        eps = 1e-12
        loss = -np.mean(y * np.log(p + eps) + (1.0 - y) * np.log(1.0 - p + eps)) + 0.5 * l2 * np.sum(w ** 2) / n
        diff = (p - y) / n
        gw = Xs.T @ diff + (l2 / n) * w
        gb = float(np.sum(diff))
        return float(loss), np.concatenate([gw, [gb]])

    res = optimize.minimize(loss_and_grad, np.zeros(d + 1), jac=True, method="L-BFGS-B")
    return res.x[:d], float(res.x[d]), mu, sd


def predict_proba_l2(X: np.ndarray, w: np.ndarray, b: float, mu: np.ndarray, sd: np.ndarray) -> np.ndarray:
    Xs = (X - mu) / sd
    return _sigmoid(Xs @ w + b)


def roc_auc_score_exact(y_true: np.ndarray, y_score: np.ndarray) -> float:
    """AUC ROC signée exacte via rangs moyens (identique à Mann-Whitney U / (n_pos * n_neg), sans pliage)."""
    y_true = np.asarray(y_true, dtype=int)
    y_score = np.asarray(y_score, dtype=float)
    pos_mask = y_true == 1
    n_pos = int(np.sum(pos_mask))
    n_neg = len(y_true) - n_pos
    if n_pos == 0 or n_neg == 0:
        return 0.5
    ranks = stats.rankdata(y_score, method="average")
    u = float(np.sum(ranks[pos_mask]) - n_pos * (n_pos + 1) / 2.0)
    return float(u / (n_pos * n_neg))


def lopo_cv_auc(X: np.ndarray, y: np.ndarray, groups: np.ndarray, l2: float = 1.0) -> Tuple[float, np.ndarray]:
    """Validation croisée stricte Leave-One-Patient-Out (LOPO)."""
    uniq = np.unique(groups)
    preds = np.zeros(len(y), dtype=float)
    for g in uniq:
        te = groups == g
        tr = ~te
        w, b, mu, sd = fit_l2_logistic(X[tr], y[tr], l2=l2)
        preds[te] = predict_proba_l2(X[te], w, b, mu, sd)
    return roc_auc_score_exact(y, preds), preds


def paired_patient_bootstrap_delta_auc(
    y: np.ndarray,
    preds_base: np.ndarray,
    preds_comb: np.ndarray,
    groups: np.ndarray,
    n_boot: int = 500,
    seed: int = 20261231,
) -> Dict[str, Any]:
    """Bootstrap apparié par grappe (patient) pour l'IC95 % de ΔAUC = AUC_comb - AUC_base."""
    rng = np.random.default_rng(seed)
    uniq = np.unique(groups)
    deltas = []
    for _ in range(n_boot):
        sampled = rng.choice(uniq, size=len(uniq), replace=True)
        idx = np.concatenate([np.where(groups == g)[0] for g in sampled])
        yb = y[idx]
        if len(np.unique(yb)) < 2:
            continue
        ab = roc_auc_score_exact(yb, preds_base[idx])
        ac = roc_auc_score_exact(yb, preds_comb[idx])
        deltas.append(ac - ab)
    deltas = np.asarray(deltas, dtype=float)
    obs = roc_auc_score_exact(y, preds_comb) - roc_auc_score_exact(y, preds_base)
    p_two = float(2.0 * min(np.mean(deltas <= 0.0), np.mean(deltas >= 0.0)))
    return {
        "delta_auc_obs": float(obs),
        "ci95": [float(np.percentile(deltas, 2.5)), float(np.percentile(deltas, 97.5))],
        "p_boot_vs_zero": float(min(1.0, max(1.0 / (len(deltas) + 1.0), p_two))),
        "n_boot_valid": int(len(deltas)),
    }


def extract_window_features(x: np.ndarray, rng: np.random.Generator, n_null: int = 39) -> Dict[str, Any]:
    """Extrait les descripteurs bruts + après pré-blanchiment AR(1)."""
    res_raw = evaluate_c7_c8_loo(x, rng, n_null=n_null, shrink=0.20, n_iaaft_iter=10)
    resid, phi = ar1_prewhiten(x)
    res_pw = evaluate_c7_c8_loo(resid, rng, n_null=n_null, shrink=0.20, n_iaaft_iter=10)
    mean_v = float(np.mean(x))
    std_v = float(np.std(x))
    cv_v = float(std_v / abs(mean_v)) if abs(mean_v) > 1e-12 else 0.0
    return {
        "dM_C7": res_raw["dM_C7"],
        "dM_C8": res_raw["dM_C8"],
        "dM_C7_pw": res_pw["dM_C7"],
        "dM_C8_pw": res_pw["dM_C8"],
        "mean": mean_v,
        "std": std_v,
        "cv": cv_v,
        "lag1": res_raw["C4_lag1"],
        "phi_ar1": phi,
        "variance": res_raw["baseline_variance"],
        "spectral_entropy": res_raw["baseline_spectral_entropy"],
        "cusum_max": res_raw["baseline_cusum_max"],
        "non_stat_raw": int(res_raw["stationarity"]["non_stationary_flag"]),
        "non_stat_pw": int(res_pw["stationarity"]["non_stationary_flag"]),
        "p_C7_raw": res_raw["p_C7"],
        "p_C8_raw": res_raw["p_C8"],
        "p_C7_pw": res_pw["p_C7"],
        "p_C8_pw": res_pw["p_C8"],
    }


def _evaluate_lopo_task(
    df: pd.DataFrame,
    task_name: str,
    task_nature: str,
    base_cols: List[str],
    feature_mode: str,
    seed: int,
    l2: float = 1.0,
) -> Dict[str, Any]:
    y = df["label"].to_numpy(dtype=int)
    groups = df["patient"].to_numpy()
    c7c8_cols = ["dM_C7", "dM_C8"] if feature_mode == "raw" else ["dM_C7_pw", "dM_C8_pw"]
    comb_cols = base_cols + c7c8_cols

    auc_tlog, _ = lopo_cv_auc(df[c7c8_cols].to_numpy(float), y, groups, l2=l2)
    auc_base, p_base = lopo_cv_auc(df[base_cols].to_numpy(float), y, groups, l2=l2)
    auc_comb, p_comb = lopo_cv_auc(df[comb_cols].to_numpy(float), y, groups, l2=l2)
    boot = paired_patient_bootstrap_delta_auc(y, p_base, p_comb, groups, n_boot=500, seed=seed)

    lo, hi = boot["ci95"]
    if boot["delta_auc_obs"] > 0.02 and lo > 0.0:
        verdict = "GAIN_SIGNIFICATIF_C7_C8"
    elif boot["delta_auc_obs"] > 0.0:
        verdict = "GAIN_NUMERIQUE_NON_SIGNIFICATIF"
    else:
        verdict = "AUCUN_GAIN_AJOUTE_PAR_C7_C8"

    return {
        "tache": task_name,
        "nature_tache": task_nature,
        "mode_signal": feature_mode,
        "n_segments": int(len(df)),
        "n_patients": int(len(np.unique(groups))),
        "n_positifs": int(np.sum(y == 1)),
        "n_controles": int(np.sum(y == 0)),
        "auc_lopo_C7_C8_seul": round(auc_tlog, 4),
        "auc_lopo_baselines_seules": round(auc_base, 4),
        "auc_lopo_combine": round(auc_comb, 4),
        "delta_auc_combine_minus_base": round(boot["delta_auc_obs"], 4),
        "ci95_delta_auc": [round(lo, 4), round(hi, 4)],
        "p_boot_delta_auc": round(boot["p_boot_vs_zero"], 4),
        "taux_non_stat_raw": round(float(df["non_stat_raw"].mean()), 4),
        "taux_non_stat_apres_preblanchiment": round(float(df["non_stat_pw"].mean()), 4),
        "verdict": verdict,
    }


def run_ablation_bidmc(bidmc_dir: Path, results_dir: Path, seed: int = 20261231) -> Dict[str, Any]:
    """Volet A2 : Ablation LOPO sur PhysioNet BIDMC (discrimination de canaux physiologiques)."""
    rng = np.random.default_rng(seed + 500)
    base_cols = ["lag1", "variance", "spectral_entropy", "cusum_max"]

    rows_wave = []
    for sid in ["01", "02", "03", "04", "05", "06"]:
        p = bidmc_dir / f"bidmc_{sid}_Signals_12.5Hz.csv"
        if not p.exists():
            continue
        df = pd.read_csv(p)
        df.columns = [c.strip() for c in df.columns]
        for col, lab in [("PLETH", 1), ("II", 0)]:
            if col not in df.columns:
                continue
            vals = df[col].dropna().to_numpy(float)
            for w_idx, start in enumerate([200, 1000]):
                if start + 400 <= len(vals):
                    f = extract_window_features(vals[start:start + 400], rng, n_null=39)
                    f.update({"patient": f"bidmc_{sid}", "canal": col, "window": w_idx, "label": lab})
                    rows_wave.append(f)

    rows_num = []
    for sid in [f"{i:02d}" for i in range(1, 13)]:
        p = bidmc_dir / f"bidmc_{sid}_Numerics.csv"
        if not p.exists():
            continue
        df = pd.read_csv(p)
        df.columns = [c.strip() for c in df.columns]
        for col, lab in [("HR", 1), ("RESP", 0)]:
            if col not in df.columns:
                continue
            vals = df[col].dropna().to_numpy(float)
            if len(vals) >= 240:
                f = extract_window_features(vals[:240], rng, n_null=39)
                f.update({"patient": f"bidmc_{sid}", "canal": f"{col}_1Hz", "window": 0, "label": lab})
                rows_num.append(f)

    df_wave = pd.DataFrame(rows_wave)
    df_num = pd.DataFrame(rows_num)
    summary = {
        "tache_1_PLETH_vs_ECG_brut": _evaluate_lopo_task(df_wave, "PLETH_vs_ECG_II_12.5Hz", "DISCRIMINATION_CANAL_NON_MALADIE", base_cols, "raw", seed),
        "tache_1_PLETH_vs_ECG_preblanchi_AR1": _evaluate_lopo_task(df_wave, "PLETH_vs_ECG_II_12.5Hz", "DISCRIMINATION_CANAL_NON_MALADIE", base_cols, "prewhitened", seed),
        "tache_2_HR_vs_RESP_brut": _evaluate_lopo_task(df_num, "HR_vs_RESP_1Hz_12patients", "DISCRIMINATION_CANAL_NON_MALADIE", base_cols, "raw", seed),
        "tache_2_HR_vs_RESP_preblanchi_AR1": _evaluate_lopo_task(df_num, "HR_vs_RESP_1Hz_12patients", "DISCRIMINATION_CANAL_NON_MALADIE", base_cols, "prewhitened", seed),
    }

    pd.DataFrame(list(summary.values())).to_csv(results_dir / "voletA2_ablation_lopo_bidmc.csv", index=False)
    pd.DataFrame(rows_wave + rows_num).to_csv(results_dir / "voletA2_ablation_segments_bidmc_12patients.csv", index=False)
    return summary


def _parse_gaitndd_metadata(meta_path: Path) -> Dict[str, Dict[str, Any]]:
    meta = {}
    lines = meta_path.read_text(encoding="utf-8").splitlines()
    for line in lines[1:]:
        parts = line.strip().split("\t")
        if len(parts) < 2:
            parts = line.strip().split()
        if len(parts) < 2:
            continue
        sid = parts[0].strip()
        grp = parts[1].strip().lower()
        age = parts[2] if len(parts) > 2 else ""
        speed = parts[6] if len(parts) > 6 else ""
        meta[sid] = {"group": grp, "age": age, "gait_speed": speed}
    return meta


def run_ablation_gaitndd(gait_dir: Path, results_dir: Path, seed: int = 20261231) -> Dict[str, Any]:
    """
    Volet A3 (NOUVEAU v2.20.0) : Évaluation clinique RÉELLE multi-maladies neurodégénératives
    sur PhysioNet `gaitndd` v1.0.0 (64 sujets humains : 16 Contrôles, 15 Parkinson, 20 Huntington, 13 SLA/ALS).
    Utilise l'intervalle de foulée gauche (colonne 1, indice 1 après le temps) après filtrage des artefacts
    extrêmes (> 5*MAD autour de la médiane, sans fuite inter-sujets).
    """
    rng = np.random.default_rng(seed + 900)
    meta = _parse_gaitndd_metadata(gait_dir / "subject-description.txt")
    ts_files = sorted(gait_dir.glob("*.ts"))

    rows = []
    for fpath in ts_files:
        sid = fpath.stem
        info = meta.get(sid, {})
        # Canonical PhysioNet gaitndd cohort assignment from filename prefix
        # (note: subject-description.txt labels als1..als13 as "subjects" in column 2)
        if sid.startswith("control"):
            grp = "control"
        elif sid.startswith("park"):
            grp = "park"
        elif sid.startswith("hunt"):
            grp = "hunt"
        elif sid.startswith("als"):
            grp = "als"
        else:
            continue
        arr = np.loadtxt(fpath, dtype=float)
        if arr.ndim != 2 or arr.shape[1] < 4:
            continue
        # Col 1 = Left Stride Interval (sec), Col 3 = Left Swing Interval (sec)
        stride_l = arr[:, 1]
        stride_l = stride_l[np.isfinite(stride_l)]
        # Robust single-subject outlier clip (turning artifacts > 5*MAD) — strictly per-subject, zero leakage
        med = float(np.median(stride_l))
        mad = float(np.median(np.abs(stride_l - med))) + 1e-6
        clean = stride_l[np.abs(stride_l - med) <= 5.0 * 1.4826 * mad]
        if len(clean) < 60:
            clean = stride_l
        feats = extract_window_features(clean, rng, n_null=49)
        feats.update({
            "patient": sid,
            "group": grp,
            "n_strides_raw": int(len(stride_l)),
            "n_strides_clean": int(len(clean)),
            "age": info.get("age", ""),
            "gait_speed_m_s": info.get("gait_speed", ""),
        })
        rows.append(feats)

    df_all = pd.DataFrame(rows)
    df_all.to_csv(results_dir / "voletA3_physionet_gaitndd_64patients.csv", index=False)

    # Group descriptive summary
    group_summary = {}
    for grp, gdf in df_all.groupby("group"):
        group_summary[grp] = {
            "n_patients": int(len(gdf)),
            "mean_stride_sec": round(float(gdf["mean"].mean()), 4),
            "cv_stride_moy": round(float(gdf["cv"].mean()), 4),
            "dM_C7_raw_moy": round(float(gdf["dM_C7"].mean()), 4),
            "dM_C8_raw_moy": round(float(gdf["dM_C8"].mean()), 4),
            "dM_C7_pw_moy": round(float(gdf["dM_C7_pw"].mean()), 4),
            "dM_C8_pw_moy": round(float(gdf["dM_C8_pw"].mean()), 4),
            "taux_C7_raw_sig_0_05": round(float((gdf["p_C7_raw"] <= 0.05).mean()), 4),
            "taux_C8_raw_sig_0_05": round(float((gdf["p_C8_raw"] <= 0.05).mean()), 4),
            "taux_C8_pw_sig_0_05": round(float((gdf["p_C8_pw"] <= 0.05).mean()), 4),
            "taux_non_stat_raw": round(float(gdf["non_stat_raw"].mean()), 4),
            "taux_non_stat_pw": round(float(gdf["non_stat_pw"].mean()), 4),
        }

    # Clinical disease vs healthy LOPO tasks
    dyn_bases = ["lag1", "variance", "spectral_entropy", "cusum_max"]
    full_bases = ["mean", "cv", "lag1", "spectral_entropy", "cusum_max"]

    comparisons = [
        ("Parkinson_vs_Control", ["park"]),
        ("Huntington_vs_Control", ["hunt"]),
        ("ALS_vs_Control", ["als"]),
        ("All_Neurodegenerative_vs_Control", ["park", "hunt", "als"]),
    ]
    lopo_rows = []
    lopo_dict = {}
    for comp_name, pos_groups in comparisons:
        sub = df_all[df_all["group"].isin(["control"] + pos_groups)].copy()
        sub["label"] = sub["group"].isin(pos_groups).astype(int)
        for mode in ["raw", "prewhitened"]:
            r_dyn = _evaluate_lopo_task(
                sub,
                f"{comp_name}__bases_dynamiques",
                "CLINIQUE_REEL_MALADIE_VS_SAIN",
                dyn_bases,
                mode,
                seed + 10,
                l2=1.0,
            )
            r_full = _evaluate_lopo_task(
                sub,
                f"{comp_name}__bases_completes_mean_cv",
                "CLINIQUE_REEL_MALADIE_VS_SAIN",
                full_bases,
                mode,
                seed + 20,
                l2=1.0,
            )
            lopo_rows.extend([r_dyn, r_full])
            lopo_dict[f"{comp_name}_dyn_{mode}"] = r_dyn
            lopo_dict[f"{comp_name}_full_{mode}"] = r_full

    pd.DataFrame(lopo_rows).to_csv(results_dir / "voletA3_ablation_lopo_neurodegeneratif.csv", index=False)
    return {
        "source": "PhysioNet_gaitndd_v1.0.0_REEL",
        "doi": "10.13026/C27G6C",
        "licence": "ODC-By 1.0",
        "n_patients_total": int(len(df_all)),
        "synthese_par_groupe": group_summary,
        "ablation_lopo_maladies": lopo_dict,
    }
