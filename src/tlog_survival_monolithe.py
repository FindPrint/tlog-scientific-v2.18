#!/usr/bin/env python3
# -*- coding: utf-8 -*-
"""
Volet C2 (v2.22.0) — Analyse de survie clinique réelle exécutée DIRECTEMENT via le Monolithe 2.17.0 (`--survie`)
sur 4 cohortes TCGA PanCancer Atlas 2018 (N = 755 : PDAC 170, GBM 100, MESO 84, BLCA 401)
+ 1 cohorte PDAC externe indépendante CPTAC-3 Cell 2021 (N = 134, 76 décès, 43.3 % censurés)
= N = 889 patients réels (13 exécutions qualifiées du Monolithe `--survie`).

Inclut :
  - Correction de tests multiples Benjamini-Hochberg (FDR) :
      * Famille log-rank TCGA (m = 12 tests : 4 cancers × 3 stratifications) -> `logrank_q_bh_tcga12`
      * Famille Cox multivarié TCGA (m = 4 modèles indépendants, 1 par cancer) -> `cox_q_bh_inhba_tcga4`, `cox_q_bh_mtap_tcga4`
  - Réplication externe PDAC indépendante (`CPTAC-3 Cell 2021`, `paad_cptac_2021`, `N = 134`)
  - Méta-analyse à effets fixes (variance inverse) de `inhba_z` sur les 2 cohortes PDAC indépendantes (`N = 304`)

DISCIPLINE ÉPISTÉMIQUE :
Tous les résultats (significatifs, limites après FDR, ou non significatifs en réplication externe) sont exportés intégralement.
"""

from __future__ import annotations

import json
import math
import subprocess
import sys
from pathlib import Path
from typing import Dict, Any, List
import numpy as np
import pandas as pd
from scipy import stats


TCGA_COHORTS = [
    ("PAAD_PDAC", "tcga_paad_pdac_survival.csv", "PDAC (TCGA PAAD, N=170)", "inhba_z,mtap_homdel,kras_mut,age"),
    ("GBM", "tcga_gbm_survival.csv", "Glioblastome (TCGA GBM, N=100)", "inhba_z,mtap_homdel,age"),
    ("MESO", "tcga_meso_survival.csv", "Mésothéliome (TCGA MESO, N=84)", "inhba_z,mtap_homdel,age"),
    ("BLCA", "tcga_blca_survival.csv", "Vessie (TCGA BLCA, N=401)", "inhba_z,mtap_homdel,kras_mut,age"),
]

STRATIFICATIONS = [
    ("MTAP_homdel_vs_WT", "group_mtap"),
    ("INHBA_high_vs_low", "group_inhba"),
    ("MTAP_del_AND_INHBA_high_vs_Other", "group_highrisk_combo"),
]


def _wald_p(z: float | None) -> float | None:
    if z is None or not math.isfinite(z):
        return None
    return float(2.0 * stats.norm.sf(abs(z)))


def _km_median_from_table(km_obj: Dict[str, Any]) -> float | None:
    if not isinstance(km_obj, dict):
        return None
    if isinstance(km_obj.get("mediane"), (int, float)):
        return float(km_obj["mediane"])
    for row in km_obj.get("table") or []:
        s = row.get("survie")
        if isinstance(s, (int, float)) and s <= 0.5:
            return float(row["temps"])
    return None


def _run_monolithe_survie(
    monolithe_path: Path,
    csv_path: Path,
    group_col: str,
    covariables: str,
    out_json: Path,
    seed: int = 20261231,
    n_perm: int = 199,
) -> Dict[str, Any]:
    cmd = [
        sys.executable,
        str(monolithe_path),
        "--survie",
        "--input",
        str(csv_path),
        "--duree",
        "os_months",
        "--evenement",
        "os_event",
        "--groupe",
        group_col,
        "--id",
        "patient_id",
        "--covariables",
        covariables,
        "--folds",
        "5",
        "--n-perm",
        str(n_perm),
        "--exchangeability",
        "iid",
        "--seed",
        str(seed),
        "--output",
        str(out_json),
    ]
    proc = subprocess.run(cmd, capture_output=True, text=True, check=False)
    if not out_json.exists():
        raise RuntimeError(f"Monolithe --survie n'a pas écrit {out_json}: rc={proc.returncode} stderr={proc.stderr[:400]}")
    data = json.loads(out_json.read_text(encoding="utf-8"))
    if "source" in data:
        data["source"] = f"data/biomed_evidence/{csv_path.name}"
    if "contrat_route_effectif" in data and "arguments_effectifs" in data["contrat_route_effectif"]:
        args_eff = data["contrat_route_effectif"]["arguments_effectifs"]
        args_eff["--input"] = f"data/biomed_evidence/{csv_path.name}"
        args_eff["--output"] = f"results/{out_json.name}"
    out_json.write_bytes((json.dumps(data, indent=2, ensure_ascii=False) + "\n").encode("utf-8"))
    return data


def _extract_survie_metrics(
    code: str,
    label: str,
    role: str,
    strat_name: str,
    data: Dict[str, Any],
) -> Dict[str, Any]:
    qual = data.get("qualification") or {}
    lr = data.get("logrank") or {}
    lr_perm = lr.get("permutation") or {}
    cox = data.get("cox") or {}
    ho = data.get("hors_echantillon") or {}
    brier = ho.get("brier_ipcw") or {}
    conc = ho.get("concordance_harrell_hors_echantillon") or {}
    par_g = data.get("par_groupe") or {}

    meds = {}
    for gname, ginfo in par_g.items():
        if isinstance(ginfo, dict):
            m = _km_median_from_table(ginfo.get("kaplan_meier") or {})
            rmst_obj = ginfo.get("rmst_tau_commun") or {}
            rmst_v = rmst_obj.get("rmst") if isinstance(rmst_obj, dict) else None
            m_str = f"{m:.1f}m" if m is not None else "NR"
            r_str = f",RMST={rmst_v:.1f}m" if isinstance(rmst_v, (int, float)) else ""
            meds[gname] = f"n={ginfo.get('n')},ev={ginfo.get('evenements')},med={m_str}{r_str}"

    param_map = {}
    for item in (cox.get("parametres") or []):
        if isinstance(item, dict) and item.get("parametre"):
            param_map[item["parametre"]] = item

    def get_cox(name: str):
        it = param_map.get(name) or {}
        hr = it.get("rapport_risque")
        beta = it.get("beta_par_unite_origine")
        se = it.get("erreur_type")
        lo = it.get("ic_bas")
        hi = it.get("ic_haut")
        z = it.get("z_wald")
        p = _wald_p(float(z)) if isinstance(z, (int, float)) else None
        return (
            round(float(hr), 4) if isinstance(hr, (int, float)) else None,
            f"[{lo:.2f}; {hi:.2f}]" if isinstance(lo, (int, float)) and isinstance(hi, (int, float)) else "",
            round(p, 5) if p is not None else None,
            round(float(beta), 6) if isinstance(beta, (int, float)) else None,
            round(float(se), 6) if isinstance(se, (int, float)) else None,
        )

    hr_inhba, ci_inhba, p_inhba, beta_inhba, se_inhba = get_cox("inhba_z")
    hr_mtap, ci_mtap, p_mtap, _, _ = get_cox("mtap_homdel")
    hr_kras, ci_kras, p_kras, _, _ = get_cox("kras_mut")
    hr_age, _, p_age, _, _ = get_cox("age")

    return {
        "cohort": code,
        "cohort_label": label,
        "role": role,
        "stratification": strat_name,
        "monolithe_statut": data.get("statut"),
        "monolithe_qualifie": bool(qual.get("qualifie")),
        "n_patients": qual.get("n"),
        "n_evenements": qual.get("evenements"),
        "taux_censure": round(float(qual["taux_censure"]), 4) if isinstance(qual.get("taux_censure"), (int, float)) else None,
        "logrank_chi2": round(float(lr["statistique_chi2"]), 4) if isinstance(lr.get("statistique_chi2"), (int, float)) else None,
        "logrank_p_asymp": round(float(lr["p_asymptotique"]), 5) if isinstance(lr.get("p_asymptotique"), (int, float)) else None,
        "logrank_p_perm": round(float(lr_perm["p_permutation"]), 4) if isinstance(lr_perm.get("p_permutation"), (int, float)) else None,
        "logrank_q_bh_tcga12": None,
        "cox_statut": cox.get("statut"),
        "cox_beta_inhba_z": beta_inhba,
        "cox_se_inhba_z": se_inhba,
        "cox_hr_inhba_z": hr_inhba,
        "cox_ci95_inhba_z": ci_inhba,
        "cox_p_inhba_z": p_inhba,
        "cox_q_bh_inhba_tcga4": None,
        "cox_hr_mtap_homdel": hr_mtap,
        "cox_ci95_mtap_homdel": ci_mtap,
        "cox_p_mtap_homdel": p_mtap,
        "cox_q_bh_mtap_tcga4": None,
        "cox_hr_kras_mut": hr_kras,
        "cox_ci95_kras_mut": ci_kras,
        "cox_p_kras_mut": p_kras,
        "cox_hr_age": hr_age,
        "cox_p_age": p_age,
        "cv5_harrell_c_index": round(float(conc["valeur"]), 4) if isinstance(conc.get("valeur"), (int, float)) else None,
        "cv5_brier_cox": round(float(brier["modele_cox"]), 4) if isinstance(brier.get("modele_cox"), (int, float)) else None,
        "cv5_brier_km_baseline": round(float(brier["baseline_km_global"]), 4) if isinstance(brier.get("baseline_km_global"), (int, float)) else None,
        "km_groups_summary": " | ".join(f"{k}: {v}" for k, v in sorted(meds.items())),
    }


def _fixed_effects_meta(betas: List[float], ses: List[float]) -> Dict[str, Any]:
    """Méta-analyse à effets fixes par variance inverse (exacte, pur NumPy/SciPy)."""
    b = np.asarray(betas, dtype=float)
    v = np.asarray(ses, dtype=float) ** 2
    w = 1.0 / v
    b_pool = float(np.sum(w * b) / np.sum(w))
    se_pool = float(math.sqrt(1.0 / np.sum(w)))
    z = b_pool / se_pool
    p = float(2.0 * stats.norm.sf(abs(z)))
    q_het = float(np.sum(w * (b - b_pool) ** 2))
    p_het = float(stats.chi2.sf(q_het, df=max(1, len(b) - 1)))
    return {
        "n_cohorts": int(len(b)),
        "pooled_beta": round(b_pool, 5),
        "pooled_se": round(se_pool, 5),
        "pooled_hr": round(math.exp(b_pool), 4),
        "pooled_ci95": [round(math.exp(b_pool - 1.959964 * se_pool), 4), round(math.exp(b_pool + 1.959964 * se_pool), 4)],
        "pooled_p": round(p, 5),
        "cochran_Q": round(q_het, 4),
        "heterogeneity_p": round(p_het, 4),
    }


def run_volet_c2_monolithe_survival(
    root_dir: Path,
    biomed_dir: Path,
    results_dir: Path,
    seed: int = 20261231,
) -> Dict[str, Any]:
    """Exécute Monolithe 2.17.0 --survie sur 4 cohortes TCGA (12 runs + FDR BH) + CPTAC-3 PDAC externe (1 run)."""
    monolithe_path = root_dir / "monolithe" / "Monolithe_2_17_0_Theoreme_Tlog.py"
    rows: List[Dict[str, Any]] = []
    persisted_jsons: List[str] = []

    # 1. 4 TCGA PanCancer Atlas cohorts (12 runs)
    for idx_c, (code, csv_name, label, covs) in enumerate(TCGA_COHORTS):
        csv_path = biomed_dir / csv_name
        if not csv_path.exists():
            continue
        for idx_s, (strat_name, grp_col) in enumerate(STRATIFICATIONS):
            persist = code == "PAAD_PDAC"
            out_json = results_dir / (
                f"voletC2_monolithe_survie_{code.lower()}_{strat_name.lower()}.json"
                if persist
                else f"_tmp_survie_{code.lower()}_{strat_name.lower()}.json"
            )
            data = _run_monolithe_survie(
                monolithe_path,
                csv_path,
                grp_col,
                covs,
                out_json,
                seed=seed + idx_c * 10 + idx_s,
                n_perm=199,
            )
            rows.append(_extract_survie_metrics(code, label, "DISCOVERY_TCGA_PANCANCER", strat_name, data))
            if persist:
                persisted_jsons.append(f"results/{out_json.name}")
            elif out_json.exists():
                out_json.unlink()

    # Exact Benjamini-Hochberg FDR across the 12 TCGA log-rank tests & 4 independent TCGA Cox models
    tcga_indices = [i for i, r in enumerate(rows) if r["role"] == "DISCOVERY_TCGA_PANCANCER"]
    lr_pvals = np.array([rows[i]["logrank_p_asymp"] for i in tcga_indices], dtype=float)
    lr_qvals = stats.false_discovery_control(lr_pvals, method="bh")
    for idx, qv in zip(tcga_indices, lr_qvals):
        rows[idx]["logrank_q_bh_tcga12"] = round(float(qv), 5)

    # 4 independent cohort Cox models (one per TCGA cancer)
    cohort_order = []
    p_inhba_4, p_mtap_4 = [], []
    for idx in tcga_indices:
        c = rows[idx]["cohort"]
        if c not in cohort_order:
            cohort_order.append(c)
            p_inhba_4.append(float(rows[idx]["cox_p_inhba_z"]))
            p_mtap_4.append(float(rows[idx]["cox_p_mtap_homdel"]))
    q_inhba_map = dict(zip(cohort_order, stats.false_discovery_control(np.array(p_inhba_4), method="bh")))
    q_mtap_map = dict(zip(cohort_order, stats.false_discovery_control(np.array(p_mtap_4), method="bh")))
    for idx in tcga_indices:
        c = rows[idx]["cohort"]
        rows[idx]["cox_q_bh_inhba_tcga4"] = round(float(q_inhba_map[c]), 5)
        rows[idx]["cox_q_bh_mtap_tcga4"] = round(float(q_mtap_map[c]), 5)

    # 2. Independent external PDAC replication cohort (CPTAC-3 Cell 2021, N=134)
    cptac_csv = biomed_dir / "cptac_2021_pdac_external_survival.csv"
    pdac_meta = None
    if cptac_csv.exists():
        ext_json = results_dir / "voletC2_monolithe_survie_cptac3_pdac_external_inhba.json"
        ext_data = _run_monolithe_survie(
            monolithe_path,
            cptac_csv,
            "group_inhba",
            "inhba_z,age",
            ext_json,
            seed=seed + 99,
            n_perm=199,
        )
        ext_row = _extract_survie_metrics(
            "CPTAC3_PDAC_EXT",
            "PDAC Externe (CPTAC-3 Cell 2021, N=134)",
            "REPLICATION_EXTERNE_PDAC",
            "INHBA_high_vs_low",
            ext_data,
        )
        rows.append(ext_row)
        persisted_jsons.append(f"results/{ext_json.name}")

        paad_row = next(r for r in rows if r["cohort"] == "PAAD_PDAC")
        if (
            paad_row["cox_beta_inhba_z"] is not None
            and paad_row["cox_se_inhba_z"] is not None
            and ext_row["cox_beta_inhba_z"] is not None
            and ext_row["cox_se_inhba_z"] is not None
        ):
            pdac_meta = _fixed_effects_meta(
                [paad_row["cox_beta_inhba_z"], ext_row["cox_beta_inhba_z"]],
                [paad_row["cox_se_inhba_z"], ext_row["cox_se_inhba_z"]],
            )
            pdac_meta["cohorts_inclus"] = ["TCGA PAAD (N=170)", "CPTAC-3 PDAC Cell 2021 (N=134)"]
            pdac_meta["n_patients_pdac_total"] = int(paad_row["n_patients"]) + int(ext_row["n_patients"])
            pdac_meta["n_evenements_pdac_total"] = int(paad_row["n_evenements"]) + int(ext_row["n_evenements"])

    df = pd.DataFrame(rows)
    df.to_csv(results_dir / "voletC2_monolithe_survie_4cancers_tcga.csv", index=False, lineterminator="\n")
    return {
        "moteur": "monolithe/Monolithe_2_17_0_Theoreme_Tlog.py --survie (route native L. 13666)",
        "correction_fdr": "Benjamini-Hochberg exacte (m=12 log-rank TCGA ; m=4 modèles Cox indépendants TCGA)",
        "n_cohortes": int(df["cohort"].nunique()),
        "n_patients_total": int(df.drop_duplicates("cohort")["n_patients"].fillna(0).sum()),
        "n_analyses_monolithe_survie": len(rows),
        "meta_analyse_pdac_inhba_tcga_plus_cptac3": pdac_meta,
        "table_csv": "results/voletC2_monolithe_survie_4cancers_tcga.csv",
        "persisted_pdac_jsons": persisted_jsons,
        "resultats_synthese": rows,
    }


if __name__ == "__main__":
    root = Path(__file__).resolve().parent.parent
    res = run_volet_c2_monolithe_survival(root, root / "data" / "biomed_evidence", root / "results", seed=20261231)
    df = pd.DataFrame(res["resultats_synthese"])
    cols = [
        "cohort", "role", "stratification", "n_patients", "logrank_p_asymp", "logrank_q_bh_tcga12",
        "cox_hr_inhba_z", "cox_p_inhba_z", "cox_q_bh_inhba_tcga4", "cox_hr_mtap_homdel", "cox_q_bh_mtap_tcga4",
        "cv5_harrell_c_index",
    ]
    print(df[cols].to_string(index=False))
    print("\nPDAC Meta-analysis (TCGA + CPTAC-3):", json.dumps(res["meta_analyse_pdac_inhba_tcga_plus_cptac3"], indent=2))
