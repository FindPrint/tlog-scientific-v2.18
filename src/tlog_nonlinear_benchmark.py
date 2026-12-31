#!/usr/bin/env python3
# -*- coding: utf-8 -*-
"""
Volet A5 (v2.22.0) — Banc non linéaire pré-enregistré à 4 bras (sans cherry-picking) + correction FDR
Benjamini-Hochberg (m = 10 tâches découverte) + réplication cardiologique externe indépendante (N = 83),
utilisant DIRECTEMENT les vraies ancres canoniques du Monolithe 2.17.0.

Compare sur les MÊMES séries réelles et en validation croisée Leave-One-Patient-Out (LOPO) stricte :
  - Bras 1 : Baselines linéaires scalaires (lag-1, variance, entropie spectrale, CUSUM ; + mean/CV en clinique)
  - Bras 2 : Baselines non linéaires classiques seules (SampleEn seul ; PermEn seul ; SampleEn + PermEn)
  - Bras 3 : 6 proxies rapides C7/C8 avec pré-blanchiment AR(1) CONDITIONNEL à la garde de stationnarité
  - Bras 4 : VRAIES ancres canoniques du Monolithe 2.17.0 (`c1_confinement`, `higuchi_fd`, `two_nn_series`,
             `c4_ralentissement`, `levina_bickel_series`, `sample_entropy` + `C6_vol`)

Quatre bancs complémentaires (174 sujets humains réels au total avec BIDMC + gaitndd + chaos-hr + chf2db/nsr2db) :
  - A5a : Contrôle positif iso-spectral (27 paires réelles vs substituts IAAFT exacts).
  - A5b : Cohorte cardiologique découverte PhysioNet `chaos-heart-rate` (15 patients : 5 NSR, 5 CHF, 5 AF).
  - A5c : Cohorte neurodégénérative réelle PhysioNet `gaitndd` (64 patients) avec vraies ancres Monolithe.
  - A5d : Réplication cardiologique EXTERNE indépendante PhysioNet `chf2db` (29 CHF) + `nsr2db` (54 NSR) = 83 patients.
"""

from __future__ import annotations

import math
from pathlib import Path
from typing import Dict, Any, List
import numpy as np
import pandas as pd
from scipy import stats

from tlog_longitudinal import (
    evaluate_c7_c8_loo,
    iaaft_surrogate,
    stationarity_guard,
    tlog_features_6,
    spectral_entropy,
    cusum_max_stat,
)
from tlog_ablation_lopo import (
    ar1_prewhiten,
    lopo_cv_auc,
    paired_patient_bootstrap_delta_auc,
)
from tlog_monolithe_bridge import load_monolithe_module


def _safe_float(val: Any, default: float = 0.0) -> float:
    if isinstance(val, (int, float)) and math.isfinite(float(val)):
        return float(val)
    return float(default)


def extract_4arm_features(
    x: np.ndarray,
    mono,
    rng: np.random.Generator,
    n_null: int = 39,
) -> Dict[str, Any]:
    """Extrait les descripteurs des 4 bras (linéaires, SampleEn/PermEn, C7/C8 conditionnel, Monolithe canonique)."""
    x = np.asarray(x, dtype=float)
    st = stationarity_guard(x)
    # Pré-blanchiment AR(1) CONDITIONNEL à la garde de stationnarité
    if st["non_stationary_flag"]:
        x_eval, phi = ar1_prewhiten(x)
        pw_applied = 1
    else:
        x_eval = x
        _, phi = ar1_prewhiten(x)
        pw_applied = 0

    res_c78 = evaluate_c7_c8_loo(x_eval, rng, n_null=n_null, shrink=0.20, n_iaaft_iter=10)
    f6 = tlog_features_6(x)

    def _call_mono(fn, default):
        try:
            return _safe_float(fn(), default)
        except Exception:
            return float(default)

    c1_mono = _call_mono(lambda: mono.c1_confinement(x)["moins_log_ratio_ecart_type"], 0.0)
    c2_higuchi = _call_mono(lambda: mono.higuchi_fd(x), 1.5)
    c2_permen = _call_mono(lambda: mono.permutation_entropy(x), 0.5)
    c3_twonn = _call_mono(lambda: mono.two_nn_series(x), 3.0)
    c4_lag1 = _call_mono(lambda: mono.c4_ralentissement(x)["lag1"], 0.0)
    c5_lb = _call_mono(lambda: mono.levina_bickel_series(x), 3.0)
    c6_sampen = _call_mono(lambda: mono.sample_entropy(x), 1.0)
    c6_vol = float(f6[5])

    mean_v = float(np.mean(x))
    std_v = float(np.std(x))
    cv_v = float(std_v / abs(mean_v)) if abs(mean_v) > 1e-12 else 0.0

    return {
        "mean": mean_v,
        "std": std_v,
        "cv": cv_v,
        "variance": float(np.var(x)),
        "lag1": c4_lag1,
        "spectral_entropy": spectral_entropy(x),
        "cusum_max": cusum_max_stat(x),
        "mono_SampleEn": c6_sampen,
        "mono_PermEn": c2_permen,
        "dM_C7_cond": float(res_c78["dM_C7"]),
        "dM_C8_cond": float(res_c78["dM_C8"]),
        "p_C8_cond": float(res_c78["p_C8"]),
        "non_stat_flag": int(st["non_stationary_flag"]),
        "ar1_pw_applied": pw_applied,
        "phi_ar1": float(phi),
        "mono_C1": c1_mono,
        "mono_C2_Higuchi": c2_higuchi,
        "mono_C3_TwoNN": c3_twonn,
        "mono_C4_lag1": c4_lag1,
        "mono_C5_LB": c5_lb,
        "mono_C6_SampleEn": c6_sampen,
        "mono_C6_vol": c6_vol,
    }


def _eval_4arms_lopo(
    df: pd.DataFrame,
    task_name: str,
    task_type: str,
    fdr_family: str,
    linear_cols: List[str],
    seed: int,
) -> Dict[str, Any]:
    y = df["label"].to_numpy(dtype=int)
    groups = df["patient"].to_numpy()

    mono_cols = ["mono_C1", "mono_C2_Higuchi", "mono_C3_TwoNN", "mono_C4_lag1", "mono_C5_LB", "mono_C6_SampleEn", "mono_C6_vol"]
    c78_cols = ["dM_C7_cond", "dM_C8_cond"]
    sampen_cols = ["mono_SampleEn"]
    permen_cols = ["mono_PermEn"]
    nl_base_cols = ["mono_SampleEn", "mono_PermEn"]
    comb_lin_mono = linear_cols + mono_cols
    comb_lin_c78 = linear_cols + c78_cols
    comb_lin_nl = linear_cols + nl_base_cols

    auc_lin, p_lin = lopo_cv_auc(df[linear_cols].to_numpy(float), y, groups, l2=1.0)
    auc_sampen, _ = lopo_cv_auc(df[sampen_cols].to_numpy(float), y, groups, l2=1.0)
    auc_permen, _ = lopo_cv_auc(df[permen_cols].to_numpy(float), y, groups, l2=1.0)
    auc_nl2, p_nl2 = lopo_cv_auc(df[nl_base_cols].to_numpy(float), y, groups, l2=1.0)
    auc_c78, p_c78 = lopo_cv_auc(df[c78_cols].to_numpy(float), y, groups, l2=1.0)
    auc_mono, p_mono = lopo_cv_auc(df[mono_cols].to_numpy(float), y, groups, l2=1.0)
    auc_lin_c78, p_lin_c78 = lopo_cv_auc(df[comb_lin_c78].to_numpy(float), y, groups, l2=1.0)
    auc_lin_mono, p_lin_mono = lopo_cv_auc(df[comb_lin_mono].to_numpy(float), y, groups, l2=1.0)
    auc_lin_nl, _ = lopo_cv_auc(df[comb_lin_nl].to_numpy(float), y, groups, l2=1.0)

    boot_c78_vs_lin = paired_patient_bootstrap_delta_auc(y, p_lin, p_lin_c78, groups, n_boot=500, seed=seed + 1)
    boot_mono_vs_lin = paired_patient_bootstrap_delta_auc(y, p_lin, p_lin_mono, groups, n_boot=500, seed=seed + 2)
    boot_mono_vs_nl2 = paired_patient_bootstrap_delta_auc(y, p_nl2, p_mono, groups, n_boot=500, seed=seed + 3)
    boot_c78_vs_nl2 = paired_patient_bootstrap_delta_auc(y, p_nl2, p_c78, groups, n_boot=500, seed=seed + 4)

    return {
        "tache": task_name,
        "type_tache": task_type,
        "famille_fdr": fdr_family,
        "n_segments": int(len(df)),
        "n_patients": int(len(np.unique(groups))),
        "taux_ar1_conditionnel_applique": round(float(df["ar1_pw_applied"].mean()), 4),
        "auc_arm1_lineaires": round(auc_lin, 4),
        "auc_arm2a_SampleEn_seul": round(auc_sampen, 4),
        "auc_arm2b_PermEn_seul": round(auc_permen, 4),
        "auc_arm2c_SampleEn_PermEn": round(auc_nl2, 4),
        "auc_arm3_C7_C8_cond_AR1": round(auc_c78, 4),
        "auc_arm4_Monolithe_canonique": round(auc_mono, 4),
        "auc_comb_Lin_plus_NL2": round(auc_lin_nl, 4),
        "auc_comb_Lin_plus_C7C8": round(auc_lin_c78, 4),
        "auc_comb_Lin_plus_Monolithe": round(auc_lin_mono, 4),
        "delta_LinC7C8_minus_Lin": round(boot_c78_vs_lin["delta_auc_obs"], 4),
        "p_LinC7C8_vs_Lin": round(boot_c78_vs_lin["p_boot_vs_zero"], 4),
        "q_BH_LinC7C8_vs_Lin": None,
        "delta_LinMono_minus_Lin": round(boot_mono_vs_lin["delta_auc_obs"], 4),
        "ci95_LinMono_vs_Lin": [round(v, 4) for v in boot_mono_vs_lin["ci95"]],
        "p_LinMono_vs_Lin": round(boot_mono_vs_lin["p_boot_vs_zero"], 4),
        "q_BH_LinMono_vs_Lin": None,
        "delta_Mono_minus_NL2": round(boot_mono_vs_nl2["delta_auc_obs"], 4),
        "p_Mono_vs_NL2": round(boot_mono_vs_nl2["p_boot_vs_zero"], 4),
        "q_BH_Mono_vs_NL2": None,
        "delta_C7C8_minus_NL2": round(boot_c78_vs_nl2["delta_auc_obs"], 4),
        "p_C7C8_vs_NL2": round(boot_c78_vs_nl2["p_boot_vs_zero"], 4),
        "q_BH_C7C8_vs_NL2": None,
    }


def _apply_bh_to_family(rows: List[Dict[str, Any]], family_tag: str) -> None:
    idxs = [i for i, r in enumerate(rows) if r["famille_fdr"] == family_tag]
    if not idxs:
        return
    for p_col, q_col in [
        ("p_LinC7C8_vs_Lin", "q_BH_LinC7C8_vs_Lin"),
        ("p_LinMono_vs_Lin", "q_BH_LinMono_vs_Lin"),
        ("p_Mono_vs_NL2", "q_BH_Mono_vs_NL2"),
        ("p_C7C8_vs_NL2", "q_BH_C7C8_vs_NL2"),
    ]:
        pvals = np.array([rows[i][p_col] for i in idxs], dtype=float)
        qvals = stats.false_discovery_control(pvals, method="bh")
        for idx, qv in zip(idxs, qvals):
            rows[idx][q_col] = round(float(qv), 4)


def run_volet_a5_nonlinear_4arms(
    root_dir: Path,
    data_dir: Path,
    results_dir: Path,
    seed: int = 20261231,
) -> Dict[str, Any]:
    """Exécute le banc non linéaire 4 bras (A5a–A5c + FDR BH) + réplication externe cardiologique A5d (N=83)."""
    mono = load_monolithe_module(root_dir / "monolithe" / "Monolithe_2_17_0_Theoreme_Tlog.py")
    rng = np.random.default_rng(seed + 1500)

    # A5a : Contrôle positif iso-spectral (27 paires réelles vs IAAFT)
    iso_rows = []
    bidmc_dir = data_dir / "raw_physionet_bidmc"
    for sid in ["01", "02", "03", "04", "05", "06"]:
        df_s = pd.read_csv(bidmc_dir / f"bidmc_{sid}_Signals_12.5Hz.csv")
        df_s.columns = [c.strip() for c in df_s.columns]
        for col in ("PLETH", "II"):
            seg = df_s[col].dropna().to_numpy(float)[200:500]
            surr = iaaft_surrogate(seg, rng, n_iter=20)
            f_real = extract_4arm_features(seg, mono, rng, n_null=39)
            f_real.update({"patient": f"iso_bidmc_{sid}_{col}", "source_domaine": "BIDMC", "label": 1})
            f_surr = extract_4arm_features(surr, mono, rng, n_null=39)
            f_surr.update({"patient": f"iso_bidmc_{sid}_{col}", "source_domaine": "BIDMC_IAAFT", "label": 0})
            iso_rows.extend([f_real, f_surr])

    hr_dir = data_dir / "raw_physionet_chaos_hr"
    for prefix in ("n", "c", "a"):
        for idx in range(1, 6):
            rr = pd.read_csv(hr_dir / f"{prefix}{idx}rr_2000beats.csv")["rr_sec"].to_numpy(float)[:350]
            surr = iaaft_surrogate(rr, rng, n_iter=20)
            f_real = extract_4arm_features(rr, mono, rng, n_null=39)
            f_real.update({"patient": f"iso_hr_{prefix}{idx}", "source_domaine": "CHAOS_HR", "label": 1})
            f_surr = extract_4arm_features(surr, mono, rng, n_null=39)
            f_surr.update({"patient": f"iso_hr_{prefix}{idx}", "source_domaine": "CHAOS_HR_IAAFT", "label": 0})
            iso_rows.extend([f_real, f_surr])

    df_iso = pd.DataFrame(iso_rows)
    df_iso.to_csv(results_dir / "voletA5a_controle_isospectral_segments.csv", index=False, lineterminator="\n")

    # A5b : Cohorte clinique cardiologique découverte (chaos-heart-rate : 15 patients × 3 fenêtres = 45 segments)
    hr_rows = []
    for prefix, grp in [("n", "NSR"), ("c", "CHF"), ("a", "AF")]:
        for idx in range(1, 6):
            rr_full = pd.read_csv(hr_dir / f"{prefix}{idx}rr_2000beats.csv")["rr_sec"].to_numpy(float)
            for w_idx, start in enumerate([0, 600, 1200]):
                seg = rr_full[start:start + 400]
                f = extract_4arm_features(seg, mono, rng, n_null=39)
                f.update({"patient": f"{prefix}{idx}", "group": grp, "window": w_idx})
                hr_rows.append(f)
    df_hr = pd.DataFrame(hr_rows)
    df_hr.to_csv(results_dir / "voletA5b_physionet_chaos_hr_45segments.csv", index=False, lineterminator="\n")

    # A5c : Cohorte neurodégénérative réelle gaitndd (64 patients) avec VRAIES ancres du Monolithe 2.17.0
    gait_dir = data_dir / "raw_physionet_gaitndd"
    gait_rows = []
    for fpath in sorted(gait_dir.glob("*.ts")):
        sid = fpath.stem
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
        stride_l = arr[:, 1]
        stride_l = stride_l[np.isfinite(stride_l)]
        med = float(np.median(stride_l))
        mad = float(np.median(np.abs(stride_l - med))) + 1e-6
        clean = stride_l[np.abs(stride_l - med) <= 5.0 * 1.4826 * mad]
        if len(clean) < 60:
            clean = stride_l
        f = extract_4arm_features(clean, mono, rng, n_null=39)
        f.update({"patient": sid, "group": grp})
        gait_rows.append(f)
    df_gait = pd.DataFrame(gait_rows)
    df_gait.to_csv(results_dir / "voletA5c_gaitndd_64patients_monolithe_ancres.csv", index=False, lineterminator="\n")

    # Évaluations LOPO à 4 bras (10 tâches découverte A5a-A5c)
    lin_iso = ["lag1", "variance", "spectral_entropy", "cusum_max"]
    lin_clin = ["mean", "cv", "lag1", "spectral_entropy", "cusum_max"]
    fam_disc = "A5_DECOUVERTE_10_TACHES"

    results_rows = []
    results_rows.append(_eval_4arms_lopo(df_iso, "A5a_IsoSpectral_All_27paires_vs_IAAFT", "CONTROLE_POSITIF_ISOSPECTRAL", fam_disc, lin_iso, seed + 10))
    results_rows.append(_eval_4arms_lopo(df_iso[df_iso["source_domaine"].str.startswith("BIDMC")].copy(), "A5a_IsoSpectral_BIDMC_12paires_vs_IAAFT", "CONTROLE_POSITIF_ISOSPECTRAL", fam_disc, lin_iso, seed + 20))
    results_rows.append(_eval_4arms_lopo(df_iso[df_iso["source_domaine"].str.startswith("CHAOS_HR")].copy(), "A5a_IsoSpectral_CardiacRR_15paires_vs_IAAFT", "CONTROLE_POSITIF_ISOSPECTRAL", fam_disc, lin_iso, seed + 30))

    for cname, pos_grps in [
        ("A5b_Cardiac_CHF_vs_NSR", ["CHF"]),
        ("A5b_Cardiac_AF_vs_NSR", ["AF"]),
        ("A5b_Cardiac_AllPathology_CHF_AF_vs_NSR", ["CHF", "AF"]),
    ]:
        sub = df_hr[df_hr["group"].isin(["NSR"] + pos_grps)].copy()
        sub["label"] = sub["group"].isin(pos_grps).astype(int)
        results_rows.append(_eval_4arms_lopo(sub, cname, "CLINIQUE_REEL_CARDIOLOGIE", fam_disc, lin_clin, seed + 100))

    for cname, pos_grps in [
        ("A5c_Neuro_Parkinson_vs_Control_Monolithe", ["park"]),
        ("A5c_Neuro_Huntington_vs_Control_Monolithe", ["hunt"]),
        ("A5c_Neuro_ALS_vs_Control_Monolithe", ["als"]),
        ("A5c_Neuro_All48_vs_Control16_Monolithe", ["park", "hunt", "als"]),
    ]:
        sub = df_gait[df_gait["group"].isin(["control"] + pos_grps)].copy()
        sub["label"] = sub["group"].isin(pos_grps).astype(int)
        results_rows.append(_eval_4arms_lopo(sub, cname, "CLINIQUE_REEL_NEURODEGENERATIF_MONOLITHE", fam_disc, lin_clin, seed + 200))

    # Appliquer la correction Benjamini-Hochberg exacte sur les 10 tâches découverte A5a-A5c
    _apply_bh_to_family(results_rows, fam_disc)

    # A5d : Réplication cardiologique EXTERNE indépendante (PhysioNet chf2db 29 CHF + nsr2db 54 NSR = 83 patients)
    ext_dir = data_dir / "raw_physionet_chf_nsr_83"
    ext_manifest = ext_dir / "MANIFEST_SLICES.csv"
    ext_summary = None
    if ext_manifest.exists():
        rng_ext = np.random.default_rng(seed + 2500)
        mf = pd.read_csv(ext_manifest)
        ext_rows = []
        for _, mrow in mf.iterrows():
            rr = pd.read_csv(ext_dir / str(mrow["slice_file"]))["rr_sec"].to_numpy(float)[:400]
            f = extract_4arm_features(rr, mono, rng_ext, n_null=39)
            f.update({
                "patient": str(mrow["record"]),
                "database": str(mrow["database"]),
                "group": str(mrow["group"]),
                "label": 1 if str(mrow["group"]) == "CHF" else 0,
            })
            ext_rows.append(f)
        df_ext = pd.DataFrame(ext_rows)
        df_ext.to_csv(results_dir / "voletA5d_physionet_chf_nsr_83patients_replication.csv", index=False, lineterminator="\n")
        ext_summary = _eval_4arms_lopo(
            df_ext,
            "A5d_External_Cardiac_CHF29_vs_NSR54_83patients",
            "REPLICATION_EXTERNE_CARDIOLOGIE_N83",
            "A5d_REPLICATION_EXTERNE_N83",
            lin_clin,
            seed + 300,
        )
        # Single pre-registered external replication test (m = 1 -> q = p)
        ext_summary["q_BH_LinC7C8_vs_Lin"] = ext_summary["p_LinC7C8_vs_Lin"]
        ext_summary["q_BH_LinMono_vs_Lin"] = ext_summary["p_LinMono_vs_Lin"]
        ext_summary["q_BH_Mono_vs_NL2"] = ext_summary["p_Mono_vs_NL2"]
        ext_summary["q_BH_C7C8_vs_NL2"] = ext_summary["p_C7C8_vs_NL2"]
        results_rows.append(ext_summary)

    df_summary = pd.DataFrame(results_rows)
    df_summary.to_csv(results_dir / "voletA5_banc_nonlineaire_4bras_complet.csv", index=False, lineterminator="\n")
    return {
        "protocole": "4_bras_preenregistre_anti_cherry_picking_FDR_BH_Monolithe_2_17_0",
        "correction_fdr": "Benjamini-Hochberg exacte sur les 10 tâches découverte (A5a–A5c) ; A5d (N=83) évalué en test de réplication externe unique (m=1)",
        "n_taches_evaluees": len(results_rows),
        "replication_externe_cardiologie_N83": ext_summary,
        "table_csv": "results/voletA5_banc_nonlineaire_4bras_complet.csv",
        "resultats": results_rows,
    }


if __name__ == "__main__":
    root = Path(__file__).resolve().parent.parent
    out = run_volet_a5_nonlinear_4arms(root, root / "data", root / "results", seed=20261231)
    df = pd.DataFrame(out["resultats"])
    cols = [
        "tache", "n_patients", "auc_arm1_lineaires", "auc_arm3_C7_C8_cond_AR1",
        "auc_arm4_Monolithe_canonique", "auc_comb_Lin_plus_Monolithe",
        "delta_LinMono_minus_Lin", "p_LinMono_vs_Lin", "q_BH_LinMono_vs_Lin",
    ]
    print(df[cols].to_string(index=False))
