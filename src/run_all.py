#!/usr/bin/env python3
# -*- coding: utf-8 -*-
"""
Orchestrateur reproductible et bit-déterministe du dépôt tlog-scientific-v2.18 (v2.23.0 — Révision scientifique & Étape B).

Exécute :
  - Volet 0  : Exécution directe du Monolithe 2.17.0 (--theoreme-tlog, --ancres) + audit mathématique (additivité D, expm1)
  - Volet A1 : PhysioNet BIDMC v1.0.0 (12 patients ICU réels, 42 séries physiologiques)
  - Volet A2 : Ablation LOPO + pré-blanchiment AR(1) sur BIDMC (discrimination de canaux)
  - Volet A3 : PhysioNet gaitndd v1.0.0 (64 patients humains réels : Parkinson, Huntington, SLA/ALS vs Contrôles)
  - Volet A4 : Benchmark synthétique calibré (strictement étiqueté SYNTHETIQUE_CALIBRE_NON_CLINIQUE)
  - Volet A5 : Banc non linéaire 4 bras + FDR BH + réplication externe N=83 (confusions documentées)
  - Volet B  : Audit omique invariant par permutation + garde de tri apparié |post-pre| + biologie GSE71989 PDAC
  - Volet C  : Audit thérapeutique & sécurité descriptif (TCGA 9 cancers + Open Targets/DepMap + ChEMBL + ClinicalTrials)
  - Volet C2 : Survie via `Monolithe 2.17.0 --survie` (4 TCGA + CPTAC-3, N=889, FDR BH) + audit 3D PDB (9ZL4/8VEY)

NOTE DE REPRODUCTIBILITÉ STRICTE :
Les variables mono-thread BLAS/OMP sont figées avant tout import numérique et aucun horodatage
d'exécution ni chemin absolu local n'est écrit dans les JSON/CSV exportés.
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
    os.environ.setdefault(_env_k, _env_v)

import hashlib
import json
import math
import time
import warnings
from pathlib import Path
import numpy as np
import pandas as pd

warnings.filterwarnings("ignore")

ROOT = Path(__file__).resolve().parent.parent
DATA = ROOT / "data"
RESULTS = ROOT / "results"
RESULTS.mkdir(exist_ok=True)

from tlog_monolithe_bridge import run_volet_0_monolithe_bridge
from tlog_omics_invariant import (
    analyze_unpaired_omics,
    analyze_gse71989_biology,
    compare_paired_omics,
)
from tlog_longitudinal import (
    evaluate_c7_c8_loo,
    wilson_ci,
    auc_mann_whitney_signed,
    auc_mann_whitney_unsigned,
    tlog_features_6,
    spectral_entropy,
    cusum_max_stat,
)
from tlog_ablation_lopo import run_ablation_bidmc, run_ablation_gaitndd
from tlog_nonlinear_benchmark import run_volet_a5_nonlinear_4arms
from tlog_therapeutic_audit import run_volet_c_therapeutic_audit
from tlog_survival_monolithe import run_volet_c2_monolithe_survival

SEED = 20261231
PIPELINE_VERSION = "2.23.0-audited-revision-stage-b"


def sha256_file(path: Path) -> str:
    h = hashlib.sha256()
    with path.open("rb") as f:
        for chunk in iter(lambda: f.read(65536), b""):
            h.update(chunk)
    return h.hexdigest()


def run_volet_a1_real_bidmc() -> dict:
    bidmc_dir = DATA / "raw_physionet_bidmc"
    rng = np.random.default_rng(SEED + 10)
    rows = []
    manifest = {}

    for sid in [f"{i:02d}" for i in range(1, 7)]:
        p = bidmc_dir / f"bidmc_{sid}_Signals_12.5Hz.csv"
        if not p.exists():
            continue
        manifest[p.name] = sha256_file(p)
        df = pd.read_csv(p)
        df.columns = [c.strip() for c in df.columns]
        for col in ["RESP", "PLETH", "II"]:
            if col not in df.columns:
                continue
            vals = df[col].dropna().to_numpy(dtype=float)
            if len(vals) < 600:
                continue
            seg = vals[200:600]
            res = evaluate_c7_c8_loo(seg, rng, n_null=49, shrink=0.20, n_iaaft_iter=12)
            rows.append({
                "source": "PhysioNet_BIDMC_v1.0.0_REEL",
                "sujet": f"bidmc_{sid}",
                "canal": col,
                "freq_hz": 12.5,
                "n_points": int(len(seg)),
                "C1_confinement": round(res["C1_confinement"], 4),
                "C4_lag1": round(res["C4_lag1"], 4),
                "C6_vol": round(res["C6_vol"], 4),
                "dM_C7": round(res["dM_C7"], 4),
                "p_C7": round(res["p_C7"], 4),
                "dM_C8": round(res["dM_C8"], 4),
                "p_C8": round(res["p_C8"], 4),
                "non_stat_flag": res["stationarity"]["non_stationary_flag"],
                "trend_r2": round(res["stationarity"]["trend_r2"], 4),
                "baseline_variance": round(res["baseline_variance"], 6),
                "baseline_spectral_entropy": round(res["baseline_spectral_entropy"], 4),
                "baseline_cusum_max": round(res["baseline_cusum_max"], 4),
            })

    for sid in [f"{i:02d}" for i in range(1, 13)]:
        p = bidmc_dir / f"bidmc_{sid}_Numerics.csv"
        if not p.exists():
            continue
        manifest[p.name] = sha256_file(p)
        df = pd.read_csv(p)
        df.columns = [c.strip() for c in df.columns]
        for col in ["HR", "RESP"]:
            if col not in df.columns:
                continue
            vals = df[col].dropna().to_numpy(dtype=float)
            if len(vals) < 240:
                continue
            seg = vals[:240]
            res = evaluate_c7_c8_loo(seg, rng, n_null=49, shrink=0.20, n_iaaft_iter=12)
            rows.append({
                "source": "PhysioNet_BIDMC_v1.0.0_REEL",
                "sujet": f"bidmc_{sid}",
                "canal": f"{col}_1Hz",
                "freq_hz": 1.0,
                "n_points": int(len(seg)),
                "C1_confinement": round(res["C1_confinement"], 4),
                "C4_lag1": round(res["C4_lag1"], 4),
                "C6_vol": round(res["C6_vol"], 4),
                "dM_C7": round(res["dM_C7"], 4),
                "p_C7": round(res["p_C7"], 4),
                "dM_C8": round(res["dM_C8"], 4),
                "p_C8": round(res["p_C8"], 4),
                "non_stat_flag": res["stationarity"]["non_stationary_flag"],
                "trend_r2": round(res["stationarity"]["trend_r2"], 4),
                "baseline_variance": round(res["baseline_variance"], 6),
                "baseline_spectral_entropy": round(res["baseline_spectral_entropy"], 4),
                "baseline_cusum_max": round(res["baseline_cusum_max"], 4),
            })

    df_out = pd.DataFrame(rows)
    df_out.to_csv(RESULTS / "voletA1_physionet_bidmc_reel.csv", index=False)
    summary = {}
    for ch, grp in df_out.groupby("canal"):
        summary[ch] = {
            "n_series": int(len(grp)),
            "taux_C7_sig_0_05": round(float((grp["p_C7"] <= 0.05).mean()), 4),
            "taux_C8_sig_0_05": round(float((grp["p_C8"] <= 0.05).mean()), 4),
            "taux_non_stat_flag": round(float(grp["non_stat_flag"].mean()), 4),
            "dM_C7_moy": round(float(grp["dM_C7"].mean()), 4),
            "dM_C8_moy": round(float(grp["dM_C8"].mean()), 4),
            "spectral_entropy_moy": round(float(grp["baseline_spectral_entropy"].mean()), 4),
            "cusum_max_moy": round(float(grp["baseline_cusum_max"].mean()), 4),
        }
    return {"manifest_sha256": manifest, "n_series_analysees": len(rows), "synthese_par_canal": summary}


def run_volet_a4_synthetic_stress_test(n_rep: int = 30, n_pts: int = 250, n_null: int = 49) -> dict:
    """
    Banc synthétique contrôlé de régimes mathématiques (strictement NON CLINIQUE).
    Les noms des régimes reflètent leur nature mathématique exacte (et non de fausses étiquettes cliniques).
    """
    rng = np.random.default_rng(SEED + 100)

    def ar1(phi):
        x = np.zeros(n_pts)
        x[0] = rng.normal(0, 1)
        for t in range(1, n_pts):
            x[t] = phi * x[t - 1] + rng.normal(0, 1)
        return x

    def csd_drift():
        x = np.zeros(n_pts)
        for t in range(1, n_pts):
            phi = 0.50 + 0.44 * (t / n_pts)
            x[t] = phi * x[t - 1] + rng.normal(0, 1.0 + 0.4 * (t / n_pts))
        return x

    def garch11():
        x = np.zeros(n_pts)
        s2 = 1.0
        for t in range(1, n_pts):
            s2 = 0.08 + 0.25 * (x[t - 1] ** 2) + 0.68 * s2
            x[t] = rng.normal(0, math.sqrt(min(s2, 100.0)))
        return x

    def logistic_chaos():
        x = np.zeros(n_pts + 50)
        x[0] = rng.uniform(0.1, 0.9)
        for t in range(1, n_pts + 50):
            x[t] = 3.95 * x[t - 1] * (1.0 - x[t - 1])
        y = x[50:]
        return (y - y.mean()) / (y.std() + 1e-12)

    def asym_oscillator():
        ph = 0.0
        x = np.zeros(n_pts)
        for i in range(n_pts):
            ph += 0.35 + 0.12 * math.sin(0.07 * i) + rng.normal(0, 0.04)
            x[i] = math.sin(ph) + 0.45 * math.sin(2.0 * ph + 0.5) + rng.normal(0, 0.15)
        return (x - x.mean()) / (x.std() + 1e-12)

    def late_csd_ramp():
        x = np.zeros(n_pts)
        for t in range(1, n_pts):
            prog = max(0.0, (t - n_pts * 0.4) / (n_pts * 0.6))
            x[t] = (0.40 + 0.48 * prog) * x[t - 1] + rng.normal(0, 1.0 + 1.5 * prog)
        return x

    def random_walk():
        return np.cumsum(rng.normal(0, 1.0, n_pts))

    specs = [
        ("Synthetique_AR1_stationnaire_phi060", "nul_lineaire_stationnaire", lambda: ar1(0.60)),
        ("Synthetique_CSD_rampe_continue", "ralentissement_critique", csd_drift),
        ("Synthetique_GARCH11_bursts", "non_lineaire_stochastique", garch11),
        ("Synthetique_Logistique_r395", "non_lineaire_deterministe", logistic_chaos),
        ("Synthetique_Oscillateur_asymetrique", "non_lineaire_deterministe", asym_oscillator),
        ("Synthetique_CSD_rampe_tardive", "transition_non_stationnaire", late_csd_ramp),
        ("Synthetique_Marche_aleatoire_non_stat", "piege_non_stationnaire_C8", random_walk),
    ]

    out = {}
    csv_rows = []
    neg_samples = [ar1(0.60) for _ in range(n_rep)]
    neg_ac1 = np.array([tlog_features_6(s)[2] for s in neg_samples])
    neg_ent = np.array([spectral_entropy(s) for s in neg_samples])
    neg_cusum = np.array([cusum_max_stat(s) for s in neg_samples])

    for name, nature, fn in specs:
        c7_hits = c8_hits = ns_hits = 0
        dm_tot, ac1_l, ent_l, cus_l = [], [], [], []
        for _ in range(n_rep):
            x = fn()
            r = evaluate_c7_c8_loo(x, rng, n_null=n_null, shrink=0.20, n_iaaft_iter=10)
            c7_hits += int(r["p_C7"] <= 0.05)
            c8_hits += int(r["p_C8"] <= 0.05)
            ns_hits += int(r["stationarity"]["non_stationary_flag"])
            dm_tot.append(r["dM_total"])
            ac1_l.append(r["C4_lag1"])
            ent_l.append(r["baseline_spectral_entropy"])
            cus_l.append(r["baseline_cusum_max"])

        is_ctrl = name == "Synthetique_AR1_stationnaire_phi060"
        auc_ac1_s = 0.5 if is_ctrl else auc_mann_whitney_signed(np.array(ac1_l), neg_ac1)
        auc_ent_s = 0.5 if is_ctrl else auc_mann_whitney_signed(np.array(ent_l), neg_ent)
        auc_cus_s = 0.5 if is_ctrl else auc_mann_whitney_signed(np.array(cus_l), neg_cusum)
        auc_ac1_u = 0.5 if is_ctrl else auc_mann_whitney_unsigned(np.array(ac1_l), neg_ac1)
        out[name] = {
            "source": "SYNTHETIQUE_CALIBRE_NON_CLINIQUE",
            "nature": nature,
            "n_rep": n_rep,
            "rate_C7": round(c7_hits / n_rep, 4),
            "ci95_C7": [round(v, 4) for v in wilson_ci(c7_hits, n_rep)],
            "rate_C8": round(c8_hits / n_rep, 4),
            "ci95_C8": [round(v, 4) for v in wilson_ci(c8_hits, n_rep)],
            "rate_non_stat_flag": round(ns_hits / n_rep, 4),
            "mean_dM_total": round(float(np.mean(dm_tot)), 4),
            "auc_signed_ac1": round(auc_ac1_s, 4),
            "auc_unsigned_ac1": round(auc_ac1_u, 4),
            "auc_signed_spectral_entropy": round(auc_ent_s, 4),
            "auc_signed_cusum": round(auc_cus_s, 4),
        }
        csv_rows.append({
            "modele": name,
            "source": "SYNTHETIQUE_CALIBRE_NON_CLINIQUE",
            "nature": nature,
            "C7_pct": round(100 * c7_hits / n_rep, 1),
            "C8_pct": round(100 * c8_hits / n_rep, 1),
            "non_stat_flag_pct": round(100 * ns_hits / n_rep, 1),
            "dM_total_moy": round(float(np.mean(dm_tot)), 3),
            "AUC_signed_lag1": round(auc_ac1_s, 3),
            "AUC_signed_entropie_spectrale": round(auc_ent_s, 3),
            "AUC_signed_CUSUM": round(auc_cus_s, 3),
        })

    pd.DataFrame(csv_rows).to_csv(RESULTS / "voletA4_synthetique_multimaladies.csv", index=False)
    return out


def run_volet_b_omics() -> dict:
    omics_dir = DATA / "omics_package"
    g71989 = pd.read_csv(omics_dir / "gene_diff_ranked_with_symbols.csv")
    res_71989 = analyze_unpaired_omics(
        g71989["diff"].to_numpy(dtype=float),
        label="GSE71989_PDAC_diff_54675_sondes",
        seed=SEED + 3,
    )
    target_genes = [
        "WDR77", "PRMT5", "MTAP", "MAT2A", "KRAS", "CDKN2A",
        "ZBTB17", "E4F1", "ATP6V1A", "PLK1", "CDC5L", "PHF5A",
        "NRF1", "CDK1", "INHBA",
    ]
    bio_71989 = analyze_gse71989_biology(g71989, target_genes)

    # Export clean gene-level biology table
    bio_rows = []
    for r in bio_71989["top_15_up_pdac"]:
        bio_rows.append({"section": "TOP_15_UP_PDAC", "gene": r["gene"], "probe": r["probe"], "diff_pdac_vs_normal": r["diff"]})
    for r in bio_71989["top_15_down_pdac"]:
        bio_rows.append({"section": "TOP_15_DOWN_PDAC", "gene": r["gene"], "probe": r["probe"], "diff_pdac_vs_normal": r["diff"]})
    for r in bio_71989["target_genes_gse71989"]:
        bio_rows.append({"section": "SHORTLIST_ET_BENCHMARK_15", "gene": r["gene"], "probe": r["best_probe"], "diff_pdac_vs_normal": r["diff_pdac_vs_normal"]})
    pd.DataFrame(bio_rows).to_csv(RESULTS / "voletB_gse71989_pdac_top_genes_et_cibles.csv", index=False)

    w_pre = pd.read_csv(omics_dir / "wdr77_pre_control.csv")["value"].to_numpy(dtype=float)
    w_post = pd.read_csv(omics_dir / "wdr77_post_kd.csv")["value"].to_numpy(dtype=float)
    p_pre = pd.read_csv(omics_dir / "prmt5_pre_control.csv")["value"].to_numpy(dtype=float)
    p_post = pd.read_csv(omics_dir / "prmt5_post_kd.csv")["value"].to_numpy(dtype=float)

    res_wdr77 = compare_paired_omics(
        w_pre, w_post, "WDR77_KD",
        context_note="GSE75741 (PMID 28977470) — lignée cancer du sein MDA-MB-231 (et NON PDAC)",
        n_perm=200, seed=SEED + 1,
    )
    res_prmt5 = compare_paired_omics(
        p_pre, p_post, "PRMT5_KD",
        context_note="GSE75741 (PMID 28977470) — lignée cancer du sein MDA-MB-231 (et NON PDAC)",
        n_perm=200, seed=SEED + 2,
    )
    rows = []
    for r in [res_wdr77, res_prmt5]:
        rows.append({
            "cible": r["gene"],
            "jeu_donnees": "GSE75741 (MDA-MB-231, sein)",
            "tri_abs_diff_detecte": r["guard_paired_sort"]["any_sort_artifact_detected"],
            "axes_tri_detectes": ";".join(r["guard_paired_sort"]["detected_axes"]),
            "ancien_delta_ac1": round(r["ancien_sensible_ordre"]["delta_ac1"], 5),
            "ancien_delta_log_tau": round(r["ancien_sensible_ordre"]["delta_log_tau_geyer"], 4),
            "ancien_ac1_pre_perm_moy": round(r["ancien_sensible_ordre"]["perm_ac1_pre_mean"], 5),
            "nouveau_var_pct_change": round(r["nouveau_invariant_permutation"]["var_pct_change"], 2),
            "nouveau_iqr_ratio": round(r["nouveau_invariant_permutation"]["iqr_ratio_post_pre"], 4),
            "nouveau_delta_entropy": round(r["nouveau_invariant_permutation"]["delta_entropy"], 5),
            "nouveau_wasserstein_emd": round(r["nouveau_invariant_permutation"]["wasserstein_emd"], 4),
            "nouveau_frac_abs_diff_gt_1": round(r["nouveau_invariant_permutation"]["frac_abs_diff_gt_1_0"], 4),
            "nouveau_perm_p_var": round(r["nouveau_invariant_permutation"]["perm_exchange_p_var"], 4),
            "invariance_verifiee": r["nouveau_invariant_permutation"]["invariant_check_passed"],
        })
    pd.DataFrame(rows).to_csv(RESULTS / "voletB_omique_comparatif_ancien_vs_invariant.csv", index=False)
    return {
        "GSE71989_PDAC_audit_ordre": res_71989,
        "GSE71989_PDAC_biologie_genes": bio_71989,
        "GSE75741_WDR77": res_wdr77,
        "GSE75741_PRMT5": res_prmt5,
        "corr_inter_temoins_wdr77_pre_vs_prmt5_pre": round(float(np.corrcoef(w_pre, p_pre)[0, 1]), 6),
    }


def main():
    t0 = time.time()
    print("[1/9] Volet 0  : Exécution directe Monolithe 2.17.0 (--theoreme-tlog, --ancres) & preuve de non-régression...")
    v0 = run_volet_0_monolithe_bridge(ROOT, DATA, RESULTS, seed=SEED)
    print(f"      -> Théorème={v0['theoreme_tlog_cli_statut']} | Équivalence exacte (<1e-12)={v0['equivalence_exacte_operateurs_partages']['tous_operateurs_partages_identiques_1e_12']}")

    print("[2/9] Volet A1 : PhysioNet BIDMC v1.0.0 (12 patients ICU, 42 séries réelles)...")
    va1 = run_volet_a1_real_bidmc()
    print(f"      -> {va1['n_series_analysees']} séries physiologiques réelles analysées.")

    print("[3/9] Volet A2 : Ablation LOPO + pré-blanchiment AR(1) sur BIDMC (canaux)...")
    va2 = run_ablation_bidmc(DATA / "raw_physionet_bidmc", RESULTS, seed=SEED)

    print("[4/9] Volet A3 : PhysioNet gaitndd v1.0.0 (64 patients réels : Parkinson, Huntington, SLA vs Contrôles)...")
    va3 = run_ablation_gaitndd(DATA / "raw_physionet_gaitndd", RESULTS, seed=SEED)
    print(f"      -> {va3['n_patients_total']} patients cliniques réels évalués en LOPO strict.")

    print("[5/9] Volet A4 : Stress-test mathématique synthétique (NON CLINIQUE)...")
    va4 = run_volet_a4_synthetic_stress_test(n_rep=30, n_pts=250, n_null=49)

    print("[6/9] Volet A5 : Banc non linéaire 4 bras + FDR BH + réplication externe cardiologique (N=83) via Monolithe 2.17.0...")
    va5 = run_volet_a5_nonlinear_4arms(ROOT, DATA, RESULTS, seed=SEED)
    print(f"      -> {va5['n_taches_evaluees']} tâches évaluées (10 découverte FDR BH + réplication externe N=83).")

    print("[7/9] Volet B  : Omique invariant par permutation + garde de tri apparié + biologie GSE71989...")
    vb = run_volet_b_omics()

    print("[8/9] Volet C  : Audit thérapeutique & sécurité PDAC / 9 cancers (TCGA + Open Targets + ChEMBL + ClinicalTrials)...")
    vc = run_volet_c_therapeutic_audit(
        DATA / "biomed_evidence",
        RESULTS,
        gse71989_targets=vb["GSE71989_PDAC_biologie_genes"]["target_genes_gse71989"],
    )

    print("[9/9] Volet C2 : Survie réelle via Monolithe 2.17.0 --survie (4 TCGA + CPTAC-3 PDAC externe, N=889, FDR BH) + 3D PDB...")
    vc2 = run_volet_c2_monolithe_survival(ROOT, DATA / "biomed_evidence", RESULTS, seed=SEED)
    pdb_audit_path = DATA / "biomed_evidence" / "pdb_prmt5_wdr77_structural_audit.json"
    pdb_audit = json.loads(pdb_audit_path.read_text(encoding="utf-8")) if pdb_audit_path.exists() else {}
    vc2["audit_structural_3d_pdb"] = {
        "source": pdb_audit.get("source"),
        "structures_resume": [
            {
                "pdb_id": s["pdb_id"],
                "resolution_angstrom": s["resolution_angstrom"],
                "inhibitor_name": s["inhibitor_name"],
                "mta_to_inhibitor_min_A": s["distances_angstrom"]["mta_to_inhibitor_min"],
                "prmt5_to_wdr77_atom_contacts_le_4A": s["distances_angstrom"]["prmt5_to_wdr77_atom_contacts_le_4A"],
                "inhibitor_to_wdr77_min_A": s["distances_angstrom"]["inhibitor_to_wdr77_min"],
                "mta_to_wdr77_min_A": s["distances_angstrom"]["mta_to_wdr77_min"],
            }
            for s in pdb_audit.get("structures", [])
        ],
        "epistemic_note": "Geometric proximity alone cannot prove clinical synergy, safety, or treatment efficacy.",
        "interpretation": pdb_audit.get("structural_interpretation"),
    }
    print(f"      -> {vc2['n_analyses_monolithe_survie']} exécutions Monolithe --survie qualifiées sur {vc2['n_patients_total']} patients.")

    summary = {
        "version_pipeline": PIPELINE_VERSION,
        "date_reference": "2026-12-31",
        "seed": SEED,
        "determinism_note": "Portable normalized JSON/CSV outputs; wall-clock runtime excluded; single-thread BLAS/OMP enforced.",
        "volet_0_monolithe_2_17_0_et_theoreme_tlog": v0,
        "volet_A1_physionet_bidmc_reel": va1,
        "volet_A2_ablation_lopo_bidmc": va2,
        "volet_A3_physionet_gaitndd_neurodegeneratif_64patients": va3,
        "volet_A4_stress_test_synthetique_non_clinique": va4,
        "volet_A5_banc_nonlineaire_4bras_monolithe": va5,
        "volet_B_omique_invariant_et_biologie_pdac": vb,
        "volet_C_audit_therapeutique_pdac_et_9cancers": vc,
        "volet_C2_survie_monolithe_et_structure_3d_pdb": vc2,
    }
    out_json = RESULTS / "resultats_complets_v2_23_0.json"
    out_json.write_bytes((json.dumps(summary, indent=2, ensure_ascii=False) + "\n").encode("utf-8"))
    # Normalize CSV line endings to LF for cross-platform bit-for-bit SHA256 determinism
    for csv_p in sorted(RESULTS.glob("*.csv")):
        raw = csv_p.read_bytes()
        if b"\r\n" in raw:
            csv_p.write_bytes(raw.replace(b"\r\n", b"\n"))
    elapsed = round(time.time() - t0, 2)
    print(f"Terminé en {elapsed}s (déterministe bit-à-bit) -> {out_json}")


if __name__ == "__main__":
    main()
