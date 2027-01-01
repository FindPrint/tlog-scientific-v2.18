#!/usr/bin/env python3
# -*- coding: utf-8 -*-
"""
Volet 0 (v2.20.0) — Pont direct avec le Monolithe 2.17.0 et le Théorème T_log.

Ce module relie explicitement et vérifie numériquement bout-en-bout :
  1. L'exécution directe en ligne de commande du Monolithe original
     `monolithe/Monolithe_2_17_0_Theoreme_Tlog.py --theoreme-tlog --enable-theoreme-tlog`
     (Théorème 1 unicité axiomatique + garde de support C2 ; Théorème 2 non-injectivité
     de la moyenne sur C1–C8 ; Théorème 3 bifurcation transcritique du flot de Bernoulli).
  2. La comparaison numérique côte à côte (test de non-régression) entre les fonctions
     originales du Monolithe (`c1_confinement`, `c4_ralentissement`, `ancres_classes_base`,
     `tlog_canonique`, `tlog_intensif`, `flot_bernoulli_exact`) et les modules extraits de `src/`
     sur les MÊMES séries cliniques réelles (PhysioNet BIDMC, PhysioNet gaitndd, GSE71989).
  3. L'audit transparent distinguant :
       - les opérateurs partagés vérifiés à l'identique (`max_abs_diff < 1e-12` : C1, C4 lag-1,
         variance, T_log, tau_log, flot de Bernoulli) ;
       - les ancres canoniques complètes du Monolithe (C2 Higuchi, C3 TwoNN, C4 tau intégré,
         C5 Levina-Bickel, C6 SampleEn) affichées côte à côte avec les proxies rapides de
         `tlog_longitudinal.py` (C2_roughness, C5_sq, C6_asym, C6_vol).
"""

from __future__ import annotations

import hashlib
import importlib.util
import json
import math
import subprocess
import sys
from pathlib import Path
from typing import Dict, Any, List
import numpy as np
import pandas as pd

from tlog_longitudinal import tlog_features_6

EXPECTED_MONOLITHE_SHA256 = "dab8ea820beacd763d5d1efbf6a36b56b46466c311dc6764c131cb169f614667"


def sha256_file(path: Path) -> str:
    h = hashlib.sha256()
    with path.open("rb") as f:
        for chunk in iter(lambda: f.read(65536), b""):
            h.update(chunk)
    return h.hexdigest()


def load_monolithe_module(monolithe_path: Path):
    """Charge dynamiquement le Monolithe 2.17.0 intact sans le modifier."""
    spec = importlib.util.spec_from_file_location("monolithe_tlog_2_17_0", str(monolithe_path))
    if spec is None or spec.loader is None:
        raise RuntimeError(f"Impossible de charger le monolithe : {monolithe_path}")
    mod = importlib.util.module_from_spec(spec)
    spec.loader.exec_module(mod)
    return mod


def _modular_tlog(b: float, D: float, R: float = 4.0, s: float = 1.0) -> float:
    return float(s * (D - R) * math.log(b))


def _modular_tau_log(D: float, R: float = 4.0, s: float = 1.0) -> float:
    return float(s * (D - R))


def _modular_bernoulli(b: float, D: float, R: float = 4.0, s: float = 1.0, a: float = 0.5, u0: float = 0.2, b0: float = 1.0) -> float:
    """Forme analytique stabilisée via expm1 (évite l'annulation catastrophique près du point critique D -> R)."""
    ell = math.log(b / b0)
    k = s * (R - D)
    if abs(k) < 1e-12:
        return float(u0 / (1.0 + a * u0 * ell))
    z = -k * ell
    return float(u0 / (math.exp(z) - (a * u0 / k) * math.expm1(z)))


def _audit_theoreme_precision_et_additivite(mono) -> Dict[str, Any]:
    """Vérifie l'additivité réelle en D sur 96 cas + stabilité numérique expm1 au point critique."""
    from decimal import Decimal, localcontext
    from itertools import product

    add_errs = []
    for b, d1, d2, s in product((0.5, 1.0, 2.0, 8.0), (-2.0, 1.5, 4.0, 6.0), (1.0, 4.0, 7.2), (-1.0, 0.7)):
        lhs = float(mono.tlog_canonique(b, d1 + d2 - 4.0, 4.0, s))
        rhs = float(mono.tlog_canonique(b, d1, 4.0, s)) + float(mono.tlog_canonique(b, d2, 4.0, s))
        add_errs.append(abs(lhs - rhs))

    d_crit = 4.0 - 1.5e-12
    with localcontext() as ctx:
        ctx.prec = 60
        k_dec = Decimal(4) - Decimal.from_float(d_crit)
        e_dec = (k_dec * Decimal(2).ln()).exp()
        u_dec, a_dec = Decimal.from_float(0.2), Decimal.from_float(0.5)
        ref_60 = float(u_dec * e_dec / (1 + a_dec * u_dec * (e_dec - 1) / k_dec))

    val_mono = float(mono.flot_bernoulli_exact(2.0, d_crit))
    val_expm1 = _modular_bernoulli(2.0, d_crit)
    return {
        "theoreme1_hypothese_regularite_requise": "Continuité (ou monotonie locale) de D -> F(e, D) au point R pour exclure les contre-exemples de base de Hamel",
        "theoreme1_additivite_D_grille_cas": len(add_errs),
        "theoreme1_additivite_D_erreur_max": float(max(add_errs)),
        "note_monolithe_A3": "Dans Monolithe 2.17.0, theoreme_tlog_axiomes L.17042 énonce l'additivité en D et L.17068 teste l'inversion d'échelle b -> 1/b.",
        "theoreme3_point_critique_D": d_crit,
        "theoreme3_monolithe_erreur_abs": abs(val_mono - ref_60),
        "theoreme3_expm1_erreur_abs": abs(val_expm1 - ref_60),
        "separation_methodologique": "--survie ajuste Cox/KM classiques et ne constitue pas une validation du flot différentiel T_log.",
    }


def _load_benchmark_series(data_dir: Path, seed: int) -> List[tuple[str, str, np.ndarray]]:
    """Charge 10 séries réelles représentatives (BIDMC ICU + gaitndd Neuro + GSE71989 PDAC trié vs mélangé)."""
    series: List[tuple[str, str, np.ndarray]] = []

    # 1. PhysioNet BIDMC (signaux 12,5 Hz et numériques 1 Hz)
    p_sig = data_dir / "raw_physionet_bidmc" / "bidmc_01_Signals_12.5Hz.csv"
    df_sig = pd.read_csv(p_sig)
    df_sig.columns = [c.strip() for c in df_sig.columns]
    series.append(("BIDMC_01_PLETH_12.5Hz", "PhysioNet_BIDMC_ICU", df_sig["PLETH"].dropna().to_numpy(float)[200:600]))
    series.append(("BIDMC_01_ECG_II_12.5Hz", "PhysioNet_BIDMC_ICU", df_sig["II"].dropna().to_numpy(float)[200:600]))

    p_num = data_dir / "raw_physionet_bidmc" / "bidmc_01_Numerics.csv"
    df_num = pd.read_csv(p_num)
    df_num.columns = [c.strip() for c in df_num.columns]
    series.append(("BIDMC_01_HR_1Hz", "PhysioNet_BIDMC_ICU", df_num["HR"].dropna().to_numpy(float)[:240]))
    series.append(("BIDMC_01_RESP_1Hz", "PhysioNet_BIDMC_ICU", df_num["RESP"].dropna().to_numpy(float)[:240]))

    # 2. PhysioNet gaitndd (1 patient réel par groupe clinique : Contrôle, Parkinson, Huntington, SLA)
    gait_dir = data_dir / "raw_physionet_gaitndd"
    for sid, label in [
        ("control1", "PhysioNet_gaitndd_Control"),
        ("park1", "PhysioNet_gaitndd_Parkinson"),
        ("hunt1", "PhysioNet_gaitndd_Huntington"),
        ("als1", "PhysioNet_gaitndd_ALS"),
    ]:
        arr = np.loadtxt(gait_dir / f"{sid}.ts", dtype=float)
        x = arr[:, 1]
        x = x[np.isfinite(x)]
        med = float(np.median(x))
        mad = float(np.median(np.abs(x - med))) + 1e-6
        clean = x[np.abs(x - med) <= 5.0 * 1.4826 * mad]
        series.append((f"GAITNDD_{sid}_stride", label, clean))

    # 3. GSE71989 PDAC (sous-échantillon ordonné vs mélangé : prouve directement l'artefact dans le Monolithe)
    df_gse = pd.read_csv(data_dir / "omics_package" / "gene_diff_ranked_with_symbols.csv")
    vals_500 = df_gse["diff"].to_numpy(dtype=float)[:500]
    rng = np.random.default_rng(seed + 77)
    series.append(("GSE71989_PDAC_top500_TRIE", "NCBI_GEO_PDAC_artefact_ordre", vals_500))
    series.append(("GSE71989_PDAC_top500_MELANGE", "NCBI_GEO_PDAC_permutation", rng.permutation(vals_500)))

    return series


def run_volet_0_monolithe_bridge(
    root_dir: Path,
    data_dir: Path,
    results_dir: Path,
    seed: int = 20261231,
) -> Dict[str, Any]:
    """Exécute le Monolithe 2.17.0 directement et prouve la correspondance numérique avec les modules."""
    monolithe_path = root_dir / "monolithe" / "Monolithe_2_17_0_Theoreme_Tlog.py"
    if not monolithe_path.exists():
        raise FileNotFoundError(f"Monolithe 2.17.0 introuvable : {monolithe_path}")

    mono_sha = sha256_file(monolithe_path)
    if mono_sha != EXPECTED_MONOLITHE_SHA256:
        raise RuntimeError(f"SHA-256 du Monolithe altéré : {mono_sha} != {EXPECTED_MONOLITHE_SHA256}")

    # 1. Exécution CLI officielle : --theoreme-tlog --enable-theoreme-tlog --mode complet
    theoreme_out = results_dir / "volet0_theoreme_tlog_monolithe.json"
    subprocess.run(
        [
            sys.executable,
            str(monolithe_path),
            "--theoreme-tlog",
            "--enable-theoreme-tlog",
            "--mode",
            "complet",
            "--seed",
            str(seed),
            "--output",
            str(theoreme_out),
        ],
        check=True,
        capture_output=True,
        text=True,
    )
    theoreme_data = json.loads(theoreme_out.read_text(encoding="utf-8"))
    # Normalize LF on JSON
    theoreme_out.write_bytes((json.dumps(theoreme_data, indent=2, ensure_ascii=False) + "\n").encode("utf-8"))

    # 2. Exécution CLI --verify pour traçabilité explicite du sceau
    verify_proc = subprocess.run(
        [sys.executable, str(monolithe_path), "--verify"],
        check=False,
        capture_output=True,
        text=True,
    )
    verify_data = json.loads(verify_proc.stdout)

    # 3. Chargement direct des fonctions originales du Monolithe pour preuve de non-régression exacte
    mono = load_monolithe_module(monolithe_path)

    # 3A. Vérification exacte des équations du Théorème (T_log, tau_log, flot de Bernoulli)
    max_err_tlog = 0.0
    max_err_tau = 0.0
    max_err_bern = 0.0
    for b in (1.5, 2.0, 4.0, 16.0, 64.0):
        for D in (2.0, 3.0, 4.0, 5.0, 6.0):
            e1 = abs(float(mono.tlog_canonique(b, D, R=4.0, s=1.0)) - _modular_tlog(b, D, R=4.0, s=1.0))
            e2 = abs(float(mono.tlog_intensif(D, R=4.0, s=1.0)) - _modular_tau_log(D, R=4.0, s=1.0))
            e3 = abs(float(mono.flot_bernoulli_exact(b, D, R=4.0, s=1.0, a=0.5, u0=0.2, b0=1.0)) - _modular_bernoulli(b, D, R=4.0, s=1.0, a=0.5, u0=0.2, b0=1.0))
            max_err_tlog = max(max_err_tlog, e1)
            max_err_tau = max(max_err_tau, e2)
            max_err_bern = max(max_err_bern, e3)

    # 3B. Exécution côte à côte Monolithe 2.17.0 vs Modules src/ sur 10 séries réelles
    bench_series = _load_benchmark_series(data_dir, seed=seed)
    rows: List[Dict[str, Any]] = []
    max_diff_c1 = 0.0
    max_diff_c4 = 0.0
    max_diff_var = 0.0

    for name, domain, x in bench_series:
        c1_m = mono.c1_confinement(x)
        c4_m = mono.c4_ralentissement(x)
        anc_m = mono.ancres_classes_base(x, n_null=0, seed=seed)
        f_mod = tlog_features_6(x)
        var_mod = float(np.var(x))

        mono_c1_val = float(c1_m["moins_log_ratio_ecart_type"])
        mod_c1_val = float(f_mod[0])
        diff_c1 = abs(mono_c1_val - mod_c1_val)

        mono_c4_val = float(c4_m["lag1"])
        mod_c4_val = float(f_mod[2])
        diff_c4 = abs(mono_c4_val - mod_c4_val)

        mono_var_val = float(c4_m["susceptibilite_variance"])
        diff_var = abs(mono_var_val - var_mod)

        max_diff_c1 = max(max_diff_c1, diff_c1)
        max_diff_c4 = max(max_diff_c4, diff_c4)
        max_diff_var = max(max_diff_var, diff_var)

        cls = anc_m["classes"]
        c2_higuchi = cls["C2"]["champs"].get("Higuchi")
        c3_twonn = cls["C3"]["champs"].get("TwoNN")
        c5_lb = cls["C5"]["champs"].get("LevinaBickel")
        c6_sampen = cls["C6"]["champs"].get("SampleEn")

        rows.append({
            "serie": name,
            "domaine": domain,
            "n_points": int(len(x)),
            "mono_C1_moins_log_ratio_std": round(mono_c1_val, 8),
            "mod_C1_confinement": round(mod_c1_val, 8),
            "ecart_abs_C1": float(f"{diff_c1:.3e}"),
            "mono_C4_lag1": round(mono_c4_val, 8),
            "mod_C4_lag1": round(mod_c4_val, 8),
            "ecart_abs_C4_lag1": float(f"{diff_c4:.3e}"),
            "mono_C4_variance": round(mono_var_val, 8),
            "mod_variance": round(var_mod, 8),
            "ecart_abs_variance": float(f"{diff_var:.3e}"),
            "mono_C4_tau_integre": round(float(c4_m["tau_integre"]), 4) if c4_m["tau_integre"] is not None else None,
            "mono_C2_Higuchi_canonique": round(float(c2_higuchi), 4) if isinstance(c2_higuchi, (int, float)) else None,
            "mod_C2_roughness_proxy": round(float(f_mod[1]), 4),
            "mono_C3_TwoNN_canonique": round(float(c3_twonn), 4) if isinstance(c3_twonn, (int, float)) else None,
            "mono_C5_LevinaBickel_canonique": round(float(c5_lb), 4) if isinstance(c5_lb, (int, float)) else None,
            "mod_C5_sq_proxy": round(float(f_mod[3]), 4),
            "mono_C6_SampleEn_canonique": round(float(c6_sampen), 4) if isinstance(c6_sampen, (int, float)) else None,
            "mod_C6_asym_proxy": round(float(f_mod[4]), 4),
            "mod_C6_vol_proxy": round(float(f_mod[5]), 4),
        })

    df_bridge = pd.DataFrame(rows)
    df_bridge.to_csv(results_dir / "volet0_correspondance_monolithe_vs_modules.csv", index=False)

    # 3C. Vérification CLI --ancres sur un CSV réel propre (bidmc_01_PLETH sans trous)
    clean_csv = results_dir / "_tmp_bidmc01_pleth_clean.csv"
    pd.DataFrame({"value": bench_series[0][2]}).to_csv(clean_csv, index=False)
    ancres_cli_out = results_dir / "volet0_monolithe_ancres_cli_bidmc01_pleth.json"
    try:
        subprocess.run(
            [
                sys.executable,
                str(monolithe_path),
                "--ancres",
                "--input",
                str(clean_csv),
                "--column",
                "value",
                "--n-null",
                "0",
                "--seed",
                str(seed),
                "--output",
                str(ancres_cli_out),
            ],
            check=True,
            capture_output=True,
            text=True,
        )
        ancres_cli = json.loads(ancres_cli_out.read_text(encoding="utf-8"))
        # Sanitize EVERY local path field so JSON outputs are 100% portable & bit-identical across machines/OS
        if "contrat_route_effectif" in ancres_cli and "arguments_effectifs" in ancres_cli["contrat_route_effectif"]:
            ancres_cli["contrat_route_effectif"]["arguments_effectifs"]["--input"] = "bidmc_01_PLETH_200_600_clean.csv"
            ancres_cli["contrat_route_effectif"]["arguments_effectifs"]["--output"] = "results/volet0_monolithe_ancres_cli_bidmc01_pleth.json"
        if "fichier" in ancres_cli:
            ancres_cli["fichier"] = "bidmc_01_PLETH_200_600_clean.csv"
        if "source" in ancres_cli:
            ancres_cli["source"] = "results/_tmp_bidmc01_pleth_clean.csv"
        ancres_cli_out.write_bytes((json.dumps(ancres_cli, indent=2, ensure_ascii=False) + "\n").encode("utf-8"))
        if "contrat_route_effectif" in theoreme_data and "arguments_effectifs" in theoreme_data["contrat_route_effectif"]:
            theoreme_data["contrat_route_effectif"]["arguments_effectifs"]["--output"] = "results/volet0_theoreme_tlog_monolithe.json"
        if "source" in theoreme_data and isinstance(theoreme_data["source"], str):
            theoreme_data["source"] = "monolithe/Monolithe_2_17_0_Theoreme_Tlog.py"
        theoreme_out.write_bytes((json.dumps(theoreme_data, indent=2, ensure_ascii=False) + "\n").encode("utf-8"))
    finally:
        if clean_csv.exists():
            clean_csv.unlink()

    audit_math = _audit_theoreme_precision_et_additivite(mono)
    higuchi_gt_2 = [r["mono_C2_Higuchi_canonique"] for r in rows if isinstance(r["mono_C2_Higuchi_canonique"], (int, float)) and r["mono_C2_Higuchi_canonique"] > 2.0]

    return {
        "monolithe_path": "monolithe/Monolithe_2_17_0_Theoreme_Tlog.py",
        "monolithe_sha256": mono_sha,
        "monolithe_verify_verdict": verify_data.get("verdict"),
        "monolithe_seal_verified": verify_data.get("seal_verified"),
        "monolithe_routes_count": len(verify_data.get("routes_canoniques", [])),
        "theoreme_tlog_cli_statut": theoreme_data.get("statut"),
        "theoreme_tlog_volet1_statut": theoreme_data["volets"]["volet_1_axiomatique"]["statut"],
        "theoreme_tlog_volet2_statut": theoreme_data["volets"]["volet_2_non_convergence"]["statut"],
        "theoreme_tlog_volet2_perte_moyennage": round(
            float(theoreme_data["volets"]["volet_2_non_convergence"]["comparaison_moyenne_vs_triangulation"]["ratio_perte_information_moyennage"]),
            6,
        ),
        "theoreme_tlog_volet3_statut": theoreme_data["volets"]["volet_3_flot_local"]["statut"],
        "theoreme_tlog_volet3_err_rk4": float(
            theoreme_data["volets"]["volet_3_flot_local"]["verification_analytique"]["erreur_max_rk4_vs_bernoulli"]
        ),
        "audit_mathematique_v2_23": {
            **audit_math,
            "higuchi_estime_gt_2_support_fini": higuchi_gt_2,
        },
        "ancres_cli_bidmc01_pleth_statut": ancres_cli.get("statut", "OK"),
        "equivalence_exacte_operateurs_partages": {
            "max_abs_diff_tlog_canonique": max_err_tlog,
            "max_abs_diff_tau_intensif": max_err_tau,
            "max_abs_diff_flot_bernoulli": max_err_bern,
            "max_abs_diff_C1_confinement": max_diff_c1,
            "max_abs_diff_C4_lag1": max_diff_c4,
            "max_abs_diff_C4_variance": max_diff_var,
            "tous_operateurs_partages_identiques_1e_12": bool(
                max(max_err_tlog, max_err_tau, max_err_bern, max_diff_c1, max_diff_c4, max_diff_var) < 1e-12
            ),
        },
        "n_series_reelles_comparees": len(rows),
        "note_transparence_proxies": (
            "Les opérateurs C1 (confinement), C4 (lag-1 et variance), T_log, tau_log et flot de Bernoulli "
            "sont vérifiés numériquement à l'identique (< 1e-12) entre le Monolithe 2.17.0 et les modules src/. "
            "Pour les ablations LOPO rapides (Volets A1-A4), les 4 autres composantes de tlog_features_6 "
            "(C2_roughness, C5_sq, C6_asym, C6_vol) sont des proxies rapides distincts des estimateurs lourds "
            "du Monolithe (C2 Higuchi, C3 TwoNN, C5 Levina-Bickel, C6 SampleEn), tous deux exportés côte à côte "
            "dans results/volet0_correspondance_monolithe_vs_modules.csv."
        ),
    }
