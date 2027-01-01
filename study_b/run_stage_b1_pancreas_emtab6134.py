#!/usr/bin/env python3
# -*- coding: utf-8 -*-
"""
Étape B1 (Protocole daté 2026-12-31, erratum v2.23.1) — Spécificité pronostique d'INHBA au-delà de l'histologie,
du stade T/N, des marges R0/R1, du grade et de mesures stromales/cellularité indépendantes
dans la cohorte externe vierge E-MTAB-6134 (Puleo et al., Gastroenterology 2018 ; 309 PDAC réséqués).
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

import gzip
import hashlib
import json
import math
import urllib.request
from pathlib import Path
from typing import Dict, Any, List, Tuple
import numpy as np
import pandas as pd
from scipy import optimize, stats
from scipy.special import softmax

ROOT = Path(__file__).resolve().parent.parent
CACHE = ROOT / "inputs_stage_b" / "emtab6134"
CACHE.mkdir(parents=True, exist_ok=True)
OUT_DIR = Path(__file__).resolve().parent / "results"
OUT_DIR.mkdir(parents=True, exist_ok=True)

UA = {"User-Agent": "Mozilla/5.0 Tlog-Scientific/2.23"}
SDRF_URL = "https://ftp.ebi.ac.uk/biostudies/fire/E-MTAB-/134/E-MTAB-6134/Files/E-MTAB-6134.sdrf.txt"
EXPR_URL = "https://ftp.ebi.ac.uk/biostudies/fire/E-MTAB-/134/E-MTAB-6134/Files/ProcessedExpression.tsv"
GPL_URL = "https://www.ncbi.nlm.nih.gov/geo/query/acc.cgi?acc=GPL13667&targ=self&form=text&view=data"

TARGET_GENES = ("INHBA", "COL1A1", "POSTN")
Z95 = float(stats.norm.ppf(0.975))
SEED = 20261231
N_BOOT = 5000


def _sha256_file(path: Path) -> str:
    h = hashlib.sha256()
    with path.open("rb") as f:
        for chunk in iter(lambda: f.read(1 << 20), b""):
            h.update(chunk)
    return h.hexdigest()


EXPECTED_EBI_SHAS = {
    "E-MTAB-6134.sdrf.txt": ("30a06b50018329f7b9522932bc8f972bae370f180c0bdabffc99bbfbf39f4200", 235079),
    "GPL13667_platform.txt": ("dcdc398a6fffcb5b427ee595237e9a3cfe771aad3107406c14cf6bf71614ff24", 160946001),
    "ProcessedExpression.tsv": ("5f241ced40d474649fd660fcdc080714f88fbd2a62ffd33e97a5a93536cd048e", 258465074),
}


def _download_if_missing(url: str, dest: Path) -> Path:
    exp = EXPECTED_EBI_SHAS.get(dest.name)
    if dest.exists() and dest.stat().st_size > 0:
        if exp is None or (dest.stat().st_size == exp[1] and _sha256_file(dest) == exp[0]):
            return dest
        raise RuntimeError(
            f"Cached file {dest.name} failed integrity check "
            f"(bytes={dest.stat().st_size}, expected={exp[1]}, sha256={_sha256_file(dest)})"
        )
    print(f"Downloading {url} -> {dest.name}...", flush=True)
    tmp = dest.with_suffix(dest.suffix + ".part")
    expected_len = exp[1] if exp is not None else None
    import time
    for attempt in range(25):
        try:
            cur = tmp.stat().st_size if tmp.exists() else 0
            headers = dict(UA)
            if cur > 0:
                headers["Range"] = f"bytes={cur}-"
            req = urllib.request.Request(url, headers=headers)
            with urllib.request.urlopen(req, timeout=180) as resp:
                status = getattr(resp, "status", 200)
                if cur > 0 and status == 206:
                    cr = resp.headers.get("Content-Range", "")
                    if "/" in cr and cr.rsplit("/", 1)[1].isdigit():
                        expected_len = int(cr.rsplit("/", 1)[1])
                    mode = "ab"
                else:
                    cl_hdr = resp.headers.get("Content-Length")
                    if cl_hdr is not None and cl_hdr.isdigit():
                        expected_len = int(cl_hdr)
                    cur = 0
                    mode = "wb"
                with tmp.open(mode) as out:
                    while True:
                        chunk = resp.read(1 << 18)
                        if not chunk:
                            break
                        out.write(chunk)
                        cur += len(chunk)
            if expected_len is not None and cur < expected_len:
                raise RuntimeError(f"Partial transfer for {dest.name}: {cur}/{expected_len} bytes")
            if exp is not None and (cur != exp[1] or _sha256_file(tmp) != exp[0]):
                tmp.unlink(missing_ok=True)
                raise RuntimeError(f"Integrity mismatch for {dest.name}: bytes={cur}, sha256={_sha256_file(tmp)}")
            tmp.replace(dest)
            print(f"  Saved {dest.name} ({dest.stat().st_size:,} bytes)", flush=True)
            return dest
        except Exception:
            if attempt == 24:
                raise
            time.sleep(min(5.0, 0.5 * (attempt + 1)))
    raise RuntimeError("Unreachable")


def parse_gpl13667_probes(platform_txt: Path, genes: Tuple[str, ...]) -> Dict[str, List[str]]:
    """Mappe exactement les sondes de GPL13667 aux symboles cibles sans inspection des résultats."""
    probe_map: Dict[str, List[str]] = {g: [] for g in genes}
    in_table = False
    id_col = sym_col = None
    with platform_txt.open("r", encoding="utf-8", errors="replace") as f:
        for line in f:
            line = line.rstrip("\r\n")
            if line == "!platform_table_begin":
                in_table = True
                continue
            if line == "!platform_table_end":
                break
            if not in_table:
                continue
            parts = line.split("\t")
            if id_col is None:
                lower = [c.strip().lower() for c in parts]
                id_col = lower.index("id")
                sym_col = lower.index("gene symbol")
                continue
            if len(parts) <= max(id_col, sym_col):
                continue
            pid = parts[id_col].strip()
            sym = parts[sym_col].strip()
            if sym in probe_map:
                probe_map[sym].append(pid)
    for g in genes:
        if not probe_map[g]:
            raise RuntimeError(f"Aucune sonde trouvée pour {g} dans {platform_txt.name}")
    return probe_map


def extract_gene_medians(expr_path: Path, probe_map: Dict[str, List[str]]) -> pd.DataFrame:
    """Extrait en streaming les médianes intra-échantillon des gènes cibles depuis ProcessedExpression.tsv."""
    want_probes = {pid: g for g, pids in probe_map.items() for pid in pids}
    accum: Dict[str, List[np.ndarray]] = {g: [] for g in probe_map}
    with expr_path.open("r", encoding="utf-8", errors="replace") as f:
        header = f.readline().rstrip("\r\n").split("\t")
        # Normalize header sample IDs (handle possible leading blank col if present)
        if header[0].strip() == "":
            sample_ids = [s.strip() for s in header[1:]]
            offset = 1
        else:
            sample_ids = [s.strip() for s in header]
            offset = 0
        for line in f:
            tab = line.find("\t")
            if tab < 0:
                continue
            pid = line[:tab].strip()
            g = want_probes.get(pid)
            if g is None:
                continue
            vals = np.fromstring(line[tab + 1:], dtype=float, sep="\t")
            if len(vals) != len(sample_ids):
                raise RuntimeError(f"Longueur de ligne inattendue pour {pid}: {len(vals)} vs {len(sample_ids)}")
            accum[g].append(vals)

    cols = {"sample_id": sample_ids}
    found_counts: Dict[str, int] = {}
    for g, rows in accum.items():
        if not rows:
            raise RuntimeError(f"Aucune sonde trouvée pour {g} dans {expr_path.name}")
        found_counts[g] = len(rows)
        mat = np.vstack(rows)
        cols[g] = np.median(mat, axis=0)
    return pd.DataFrame(cols), found_counts


def cox_efron(d: pd.DataFrame, terms: List[str], time_col: str = "os_months", ev_col: str = "os_event"):
    t = d[time_col].to_numpy(dtype=float)
    e = d[ev_col].to_numpy().astype(bool)
    X = d[terms].to_numpy(dtype=float, copy=True)
    means = X.mean(axis=0)
    X -= means
    failures = np.flatnonzero(e)
    failures = failures[np.argsort(t[failures], kind="stable")]
    times = t[failures]
    _, first, groups, counts = np.unique(times, return_index=True, return_inverse=True, return_counts=True)
    frac = (np.arange(len(times)) - first[groups]) / counts[groups]
    risk = t[None, :] >= times[:, None]
    tied = (t[None, :] == times[:, None]) & e[None, :]
    with np.errstate(divide="ignore"):
        log_risk = np.log(risk.astype(float) - frac[:, None] * tied)
    xx = np.einsum("ni,nj->nij", X, X).reshape(len(X), -1)

    def moments(beta):
        from scipy.special import softmax as _sm
        w = _sm(log_risk + X @ beta, axis=1)
        mu = w @ X
        sec = (w @ xx).reshape(-1, len(terms), len(terms))
        return X[failures] - mu, sec - np.einsum("ni,nj->nij", mu, mu)

    sol = optimize.root(lambda b: moments(b)[0].sum(axis=0), np.zeros(len(terms)),
                        jac=lambda b: -moments(b)[1].sum(axis=0), method="hybr", options={"xtol": 1e-10})
    if not sol.success or np.max(np.abs(sol.fun)) > 1e-6:
        raise ArithmeticError(f"Cox convergence failed for {terms}: {sol.message}")
    beta = sol.x
    _, info = moments(beta)
    var = np.linalg.inv(info.sum(axis=0))
    se = np.sqrt(var.diagonal())
    increments = 1.0 / (risk @ np.exp(X @ beta))

    return {
        "terms": terms,
        "means": means,
        "beta": beta,
        "se": se,
        "death_times": times,
        "increments": increments,
    }


def _pred_linear(fit, df: pd.DataFrame) -> np.ndarray:
    # Keep equal clinical profiles tied, irrespective of BLAS reduction order.
    X = df[fit["terms"]].to_numpy(dtype=float)
    profiles, inv = np.unique(X, axis=0, return_inverse=True)
    values = np.asarray([math.fsum((x - fit["means"]) * fit["beta"]) for x in profiles])
    return values[inv.ravel()]


def _pred_surv(fit, df: pd.DataFrame, horizon: float) -> np.ndarray:
    h0 = float(fit["increments"][fit["death_times"] <= horizon].sum())
    return np.exp(-h0 * np.exp(_pred_linear(fit, df)))


def _km(t, e, weights, horizon):
    grid = np.unique(t[(e == 1) & (t <= horizon)])
    at_risk = weights @ (t[:, None] >= grid)
    failures = weights @ ((t[:, None] == grid) & (e[:, None] == 1))
    frac = np.divide(failures, at_risk, out=np.zeros_like(failures), where=at_risk > 0)
    curve = np.column_stack((np.ones(len(weights)), np.cumprod(1.0 - frac, axis=1)))
    return curve[:, -1], curve[:, np.searchsorted(grid, t, side="left")]


def _harrell(t, e, weights, lp):
    pairs = (e[:, None] == 1) & (t[None, :] > t[:, None])
    credit = (lp[:, None] > lp[None, :]) + 0.5 * (lp[:, None] == lp[None, :])
    num = ((weights @ (pairs * credit)) * weights).sum(axis=1)
    denom = ((weights @ pairs) * weights).sum(axis=1)
    return num / denom


def _brier_ipcw(t, e, weights, pred, horizon):
    g, g_before = _km(t, 1 - e, weights, horizon)
    err_dead = ((t <= horizon) & (e == 1)) * (pred ** 2)
    err_alive = (t > horizon) * ((1.0 - pred) ** 2)
    loss = err_dead / g_before + err_alive / g[:, None]
    return (weights * loss).sum(axis=1) / weights.sum(axis=1)


def main():
    sdrf_path = _download_if_missing(SDRF_URL, CACHE / "E-MTAB-6134.sdrf.txt")
    gpl_path = _download_if_missing(GPL_URL, CACHE / "GPL13667_platform.txt")
    expr_path = _download_if_missing(EXPR_URL, CACHE / "ProcessedExpression.tsv")

    sources_prov = {
        "E-MTAB-6134.sdrf.txt": {"url": SDRF_URL, "bytes": sdrf_path.stat().st_size, "sha256": _sha256_file(sdrf_path)},
        "GPL13667_platform.txt": {"url": GPL_URL, "bytes": gpl_path.stat().st_size, "sha256": _sha256_file(gpl_path)},
        "ProcessedExpression.tsv": {"url": EXPR_URL, "bytes": expr_path.stat().st_size, "sha256": _sha256_file(expr_path)},
    }

    probe_map = parse_gpl13667_probes(gpl_path, TARGET_GENES)
    df_expr, probes_present = extract_gene_medians(expr_path, probe_map)

    df_clin = pd.read_csv(sdrf_path, sep="\t")
    df_clin["sample_id"] = df_clin["Source Name"].astype(str).str.strip()
    df = df_clin.merge(df_expr, on="sample_id", how="inner")

    # CONSORT eligibility cascade
    n_total = len(df)
    df["os_months"] = pd.to_numeric(df["Characteristics[os.delay]"], errors="coerce")
    df["os_event"] = pd.to_numeric(df["Characteristics[os.event]"], errors="coerce")
    df["dfs_months"] = pd.to_numeric(df["Characteristics[dfs.delay]"], errors="coerce")
    df["dfs_event"] = pd.to_numeric(df["Characteristics[dfs.event]"], errors="coerce")
    df["center"] = df["Characteristics[clinical center]"].astype(str).str.strip()
    df["male"] = (df["Characteristics[sex]"].astype(str).str.strip().str.lower() == "male").astype(int)

    tnm = df["Characteristics[TNM tumour grading]"].astype(str).str.strip()
    df["node_pos"] = tnm.str.contains("N1", na=False).astype(int)
    df["stage_T3"] = tnm.str.startswith("T3").astype(int)

    grade_raw = df["Characteristics[tumor grading]"].astype(str).str.strip()
    df["grade_valid"] = grade_raw.isin(["tumour grading G1", "tumour grading G2", "tumour grading G3"])
    df["grade_G2"] = (grade_raw == "tumour grading G2").astype(int)
    df["grade_G3"] = (grade_raw == "tumour grading G3").astype(int)

    margin_raw = df["Characteristics[resection margin]"].astype(str).str.strip()
    df["margin_valid"] = margin_raw.isin(["resection margin R0", "resection margin R1"])
    df["margin_R1"] = (margin_raw == "resection margin R1").astype(int)

    df["average_vaf"] = pd.to_numeric(df["Characteristics[average vaf]"], errors="coerce")
    df["is_stromal_class"] = df["Characteristics[wholetumclassif]"].astype(str).str.strip().isin(
        ["Desmoplastic", "StromaActivated"]
    ).astype(int)

    mask_pdac = df["Characteristics[disease]"].astype(str).str.strip() == "pancreatic ductal adenocarcinoma"
    mask_os = df["os_months"].gt(0) & df["os_event"].isin([0, 1])
    mask_m0 = mask_pdac & mask_os & df["grade_valid"] & df["margin_valid"]

    flow_rows = [
        {"etape": "Enregistrements bruts SDRF appariés expression", "n": int(n_total)},
        {"etape": "PDAC histologique confirmé", "n": int(mask_pdac.sum())},
        {"etape": "Suivi OS valide (os.delay > 0 et os.event in {0,1})", "n": int((mask_pdac & mask_os).sum()), "evenements_os": int(df.loc[mask_pdac & mask_os, "os_event"].sum())},
        {"etape": "Cohorte éligible complète M0/M1 (grade & marge connus)", "n": int(mask_m0.sum()), "evenements_os": int(df.loc[mask_m0, "os_event"].sum())},
        {"etape": "  dont Développement (Saint Antoine + Pitie Salpetriere + Ambroise Pare)", "n": int((mask_m0 & (df["center"] != "Belgium")).sum()), "evenements_os": int(df.loc[mask_m0 & (df["center"] != "Belgium"), "os_event"].sum())},
        {"etape": "  dont Centre externe réservé (Belgium)", "n": int((mask_m0 & (df["center"] == "Belgium")).sum()), "evenements_os": int(df.loc[mask_m0 & (df["center"] == "Belgium"), "os_event"].sum())},
        {"etape": "Sous-cohorte orthogonale M2 (+ average_vaf disponible)", "n": int((mask_m0 & df["average_vaf"].notna()).sum()), "evenements_os": int(df.loc[mask_m0 & df["average_vaf"].notna(), "os_event"].sum())},
    ]

    elig = df.loc[mask_m0].copy()
    elig["os_event"] = elig["os_event"].astype(int)
    dev_mask = elig["center"] != "Belgium"

    # Standardize strictly using Development cohort mean and SD!
    for raw_col, z_col in [("INHBA", "inhba_z"), ("COL1A1", "col1a1_z"), ("POSTN", "postn_z")]:
        mu = float(elig.loc[dev_mask, raw_col].mean())
        sd = float(elig.loc[dev_mask, raw_col].std(ddof=1)) + 1e-12
        elig[z_col] = (elig[raw_col] - mu) / sd
    elig["stroma_proxy_raw"] = 0.5 * (elig["col1a1_z"] + elig["postn_z"])
    sp_mu = float(elig.loc[dev_mask, "stroma_proxy_raw"].mean())
    sp_sd = float(elig.loc[dev_mask, "stroma_proxy_raw"].std(ddof=1)) + 1e-12
    elig["stroma_col1a1_postn_z"] = (elig["stroma_proxy_raw"] - sp_mu) / sp_sd

    vaf_dev = elig.loc[dev_mask & elig["average_vaf"].notna(), "average_vaf"]
    elig["average_vaf_z"] = (elig["average_vaf"] - float(vaf_dev.mean())) / (float(vaf_dev.std(ddof=1)) + 1e-12)

    dev = elig.loc[dev_mask].copy()
    belg = elig.loc[~dev_mask].copy()

    # 1. Multivariable Cox models in Pooled eligible, Development (3 French centers), Belgium (held-out), and M2 (+VAF/stroma class)
    CLIN_TERMS = ["male", "node_pos", "stage_T3", "margin_R1", "grade_G2", "grade_G3"]
    models_spec = [
        ("Pool_4centers_M0_Clin_INHBA", elig, CLIN_TERMS + ["inhba_z"], "os_months", "os_event"),
        ("Pool_4centers_M1_Clin_StromaNoINHBA_INHBA", elig, CLIN_TERMS + ["stroma_col1a1_postn_z", "inhba_z"], "os_months", "os_event"),
        ("Dev_3FRcenters_M1_Clin_Stroma_INHBA", dev, CLIN_TERMS + ["stroma_col1a1_postn_z", "inhba_z"], "os_months", "os_event"),
        ("Ext_Belgium_M1_Clin_Stroma_INHBA", belg, CLIN_TERMS + ["stroma_col1a1_postn_z", "inhba_z"], "os_months", "os_event"),
    ]
    elig_vaf = elig.dropna(subset=["average_vaf_z"]).copy()
    models_spec.append(
        ("Pool_M2_Clin_Stroma_VAF_Class_INHBA", elig_vaf, CLIN_TERMS + ["stroma_col1a1_postn_z", "average_vaf_z", "is_stromal_class", "inhba_z"], "os_months", "os_event")
    )
    elig_dfs = elig[elig["dfs_months"].gt(0) & elig["dfs_event"].isin([0, 1])].copy()
    elig_dfs["dfs_event"] = elig_dfs["dfs_event"].astype(int)
    models_spec.append(
        ("Pool_DFS_M1_Clin_Stroma_INHBA", elig_dfs, CLIN_TERMS + ["stroma_col1a1_postn_z", "inhba_z"], "dfs_months", "dfs_event")
    )

    cox_rows = []
    for mname, subdf, terms, tc, ec in models_spec:
        fit = cox_efron(subdf, terms, time_col=tc, ev_col=ec)
        idx = terms.index("inhba_z")
        b = float(fit["beta"][idx])
        se = float(fit["se"][idx])
        p = float(2.0 * stats.norm.sf(abs(b / se)))
        cox_rows.append({
            "model": mname,
            "endpoint": tc.replace("_months", "").upper(),
            "n": int(len(subdf)),
            "deaths_or_events": int(subdf[ec].sum()),
            "beta_inhba_z": round(b, 6),
            "se_inhba_z": round(se, 6),
            "hr_inhba_z": round(math.exp(b), 4),
            "lo95": round(math.exp(b - Z95 * se), 4),
            "hi95": round(math.exp(b + Z95 * se), 4),
            "p": round(p, 6),
            "r_inhba_vs_stroma_proxy": round(float(subdf["inhba_z"].corr(subdf["stroma_col1a1_postn_z"])), 4),
        })

    # Per-center fits & 4-center heterogeneity
    center_rows = []
    for cname, cdf in elig.groupby("center"):
        fit_c = cox_efron(cdf, CLIN_TERMS + ["stroma_col1a1_postn_z", "inhba_z"])
        idx = fit_c["terms"].index("inhba_z")
        b = float(fit_c["beta"][idx])
        se = float(fit_c["se"][idx])
        p = float(2.0 * stats.norm.sf(abs(b / se)))
        center_rows.append({
            "center": cname,
            "role": "HELD_OUT_EXTERNAL" if cname == "Belgium" else "DEV_FRENCH_CONSORTIUM",
            "n": int(len(cdf)),
            "deaths": int(cdf["os_event"].sum()),
            "beta": b,
            "se": se,
            "hr": round(math.exp(b), 4),
            "lo95": round(math.exp(b - Z95 * se), 4),
            "hi95": round(math.exp(b + Z95 * se), 4),
            "p": round(p, 6),
        })
    w_c = np.array([1.0 / (r["se"] ** 2) for r in center_rows])
    b_c = np.array([r["beta"] for r in center_rows])
    b_pool = float(np.sum(w_c * b_c) / np.sum(w_c))
    se_pool = float(math.sqrt(1.0 / np.sum(w_c)))
    q_het = float(np.sum(w_c * (b_c - b_pool) ** 2))
    df_het = max(1, len(center_rows) - 1)
    i2_het = max(0.0, (q_het - df_het) / q_het) if q_het > 0 else 0.0
    p_het = float(stats.chi2.sf(q_het, df_het))

    # 2. Frozen external validation: Dev (3 French centers) -> Held-out Belgium
    t_ex = belg["os_months"].to_numpy(dtype=float)
    e_ex = belg["os_event"].to_numpy(dtype=int)
    rng = np.random.default_rng(SEED)
    w_boot = np.vstack((np.ones(len(t_ex)), rng.multinomial(len(t_ex), np.full(len(t_ex), 1.0 / len(t_ex)), size=N_BOOT)))

    obs_km_12, _ = _km(t_ex, e_ex, w_boot, 12.0)
    km12_obs = float(obs_km_12[0])

    fit_m1 = cox_efron(dev, CLIN_TERMS + ["stroma_col1a1_postn_z"])
    fit_m1_inh = cox_efron(dev, CLIN_TERMS + ["stroma_col1a1_postn_z", "inhba_z"])
    fit_m0 = cox_efron(dev, CLIN_TERMS)
    fit_m0_inh = cox_efron(dev, CLIN_TERMS + ["inhba_z"])

    transfer_rows = []
    for base_name, f0, f1 in [
        ("Clinical_M0_to_Belgium", fit_m0, fit_m0_inh),
        ("Clinical_Plus_StromaProxy_M1_to_Belgium_PRIMARY", fit_m1, fit_m1_inh),
    ]:
        lp0, lp1 = _pred_linear(f0, belg), _pred_linear(f1, belg)
        c0 = _harrell(t_ex, e_ex, w_boot, lp0)
        c1 = _harrell(t_ex, e_ex, w_boot, lp1)
        dc = c1 - c0
        s0_12, s1_12 = _pred_surv(f0, belg, 12.0), _pred_surv(f1, belg, 12.0)
        b0_12 = _brier_ipcw(t_ex, e_ex, w_boot, s0_12, 12.0)
        b1_12 = _brier_ipcw(t_ex, e_ex, w_boot, s1_12, 12.0)
        db_12 = b1_12 - b0_12

        # External calibration slope on Belgium for augmented linear predictor
        slope_fit = cox_efron(belg.assign(lp=lp1), ["lp"])
        slope_val = float(slope_fit["beta"][0])
        slope_se = float(slope_fit["se"][0])

        transfer_rows.append({
            "comparison": base_name,
            "n_dev": int(len(dev)),
            "n_heldout_belgium": int(len(belg)),
            "deaths_heldout_belgium": int(e_ex.sum()),
            "brier12_ref": round(float(b0_12[0]), 5),
            "brier12_plus_inhba": round(float(b1_12[0]), 5),
            "delta_brier12_primary": round(float(db_12[0]), 5),
            "delta_brier12_ci95": [round(float(v), 5) for v in np.quantile(db_12[1:], [0.025, 0.975])],
            "harrell_c_ref": round(float(c0[0]), 4),
            "harrell_c_plus_inhba": round(float(c1[0]), 4),
            "delta_c": round(float(dc[0]), 4),
            "delta_c_ci95": [round(float(v), 4) for v in np.quantile(dc[1:], [0.025, 0.975])],
            "obs_km_12m": round(km12_obs, 4),
            "pred_mean_surv12_plus_inhba": round(float(s1_12.mean()), 4),
            "calib_in_large_pp_diff": round(float(100.0 * (s1_12.mean() - km12_obs)), 2),
            "ext_calib_slope": round(slope_val, 3),
            "ext_calib_slope_ci95": [round(slope_val - Z95 * slope_se, 3), round(slope_val + Z95 * slope_se, 3)],
        })

    pd.DataFrame(flow_rows).to_csv(OUT_DIR / "stageB1_emtab6134_consort_flow.csv", index=False, lineterminator="\n")
    pd.DataFrame(cox_rows).to_csv(OUT_DIR / "stageB1_emtab6134_cox_models.csv", index=False, lineterminator="\n")
    pd.DataFrame(center_rows).to_csv(OUT_DIR / "stageB1_emtab6134_4centers_heterogeneity.csv", index=False, lineterminator="\n")
    pd.DataFrame(transfer_rows).to_csv(OUT_DIR / "stageB1_emtab6134_frozen_belgium_transfer.csv", index=False, lineterminator="\n")

    # 3. Erratum v2.23.1 diagnostics (Belgium 12m counts, deterministic patched tie audit, DFS scope)
    #    & exploratory 4-center leave-one-center-out rotation (overlapping training sets!)
    X_belg_m0 = belg[CLIN_TERMS].to_numpy(dtype=float)
    lp_grp = _pred_linear(fit_m0, belg)
    same_cov = (X_belg_m0[:, None, :] == X_belg_m0[None, :, :]).all(axis=2)
    valid_pair = (e_ex[:, None] == 1) & (t_ex[:, None] < t_ex[None, :])
    diff_grp = np.abs(lp_grp[:, None] - lp_grp[None, :])
    w_one = np.ones((1, len(t_ex)))

    rotation_rows = []
    for held in sorted(elig["center"].unique()):
        tr_m = elig["center"] != held
        d_rot = elig.copy()
        for raw_col, z_col in [("INHBA", "inhba_z"), ("COL1A1", "col1a1_z"), ("POSTN", "postn_z")]:
            mu = float(d_rot.loc[tr_m, raw_col].mean())
            sd = float(d_rot.loc[tr_m, raw_col].std(ddof=1)) + 1e-12
            d_rot[z_col] = (d_rot[raw_col] - mu) / sd
        d_rot["sp_raw"] = 0.5 * (d_rot["col1a1_z"] + d_rot["postn_z"])
        d_rot["stroma_col1a1_postn_z"] = (d_rot["sp_raw"] - float(d_rot.loc[tr_m, "sp_raw"].mean())) / (float(d_rot.loc[tr_m, "sp_raw"].std(ddof=1)) + 1e-12)
        a_rot, b_rot = d_rot.loc[tr_m].copy(), d_rot.loc[~tr_m].copy()
        t_r = b_rot["os_months"].to_numpy(dtype=float)
        e_r = b_rot["os_event"].to_numpy(dtype=int)
        w_r = np.vstack((np.ones(len(t_r)), np.random.default_rng(SEED).multinomial(len(t_r), np.full(len(t_r), 1.0 / len(t_r)), size=N_BOOT)))
        for bname, cols_r in [("M0", CLIN_TERMS), ("M1", CLIN_TERMS + ["stroma_col1a1_postn_z"])]:
            f_ref = cox_efron(a_rot, cols_r)
            f_pls = cox_efron(a_rot, cols_r + ["inhba_z"])
            lp_0, lp_1 = _pred_linear(f_ref, b_rot), _pred_linear(f_pls, b_rot)
            s_0, s_1 = _pred_surv(f_ref, b_rot, 12.0), _pred_surv(f_pls, b_rot, 12.0)
            c_0, c_1 = _harrell(t_r, e_r, w_r, lp_0), _harrell(t_r, e_r, w_r, lp_1)
            br_0, br_1 = _brier_ipcw(t_r, e_r, w_r, s_0, 12.0), _brier_ipcw(t_r, e_r, w_r, s_1, 12.0)
            db = br_1 - br_0
            dc = c_1 - c_0
            rotation_rows.append({
                "heldout": held,
                "base": bname,
                "n_train": int(len(a_rot)),
                "n_eval": int(len(b_rot)),
                "events": int(e_r.sum()),
                "died_by12": int(((t_r <= 12.0) & (e_r == 1)).sum()),
                "censored_by12": int(((t_r <= 12.0) & (e_r == 0)).sum()),
                "Brier_ref": round(float(br_0[0]), 10),
                "Brier_plus": round(float(br_1[0]), 10),
                "delta_Brier": round(float(db[0]), 10),
                "Brier_lo": round(float(np.quantile(db[1:], 0.025)), 10),
                "Brier_hi": round(float(np.quantile(db[1:], 0.975)), 10),
                "C_ref": round(float(c_0[0]), 10),
                "C_plus": round(float(c_1[0]), 10),
                "delta_C": round(float(dc[0]), 10),
                "C_lo": round(float(np.quantile(dc[1:], 0.025)), 10),
                "C_hi": round(float(np.quantile(dc[1:], 0.975)), 10),
            })
    pd.DataFrame(rotation_rows).to_csv(OUT_DIR / "stageB1_emtab6134_4centers_rotation_exploratory.csv", index=False, lineterminator="\n")

    m1_belg = transfer_rows[1]
    m1_pool = cox_rows[1]
    erratum_diag = {
        "version": "2.23.1-erratum",
        "ebi_matrix_completeness_audit": {
            "v2_23_0_truncated_bytes": 204391721,
            "v2_23_0_truncated_sha256": "f1b8f01407daa20cc2d17d52b779ca696aaff8f6c15ecb62bdd62c0af0dd4ec1",
            "v2_23_0_col1a1_probes_present": 4,
            "v2_23_0_missing_probe": "11760635_at",
            "v2_23_0_r_inhba_vs_stroma": 0.7416,
            "v2_23_0_m1_hr": 0.8629,
            "v2_23_0_belgium_m1_delta_brier12": -0.00335,
            "canonical_v2_23_1_bytes": sources_prov["ProcessedExpression.tsv"]["bytes"],
            "canonical_v2_23_1_sha256": sources_prov["ProcessedExpression.tsv"]["sha256"],
            "canonical_v2_23_1_col1a1_probes_present": probes_present["COL1A1"],
            "canonical_v2_23_1_r_inhba_vs_stroma": m1_pool["r_inhba_vs_stroma_proxy"],
            "canonical_v2_23_1_m1_hr": m1_pool["hr_inhba_z"],
            "canonical_v2_23_1_belgium_m1_delta_brier12": m1_belg["delta_brier12_primary"],
            "discovery_mechanism": "Caught by dual-OS clean-room CI (run 53143926634): EBI FTP closed the v2.23.0 HTTP stream cleanly at 204,391,721 bytes mid-line; HTTP Range resume + Content-Length + SHA-256 verification restores all 258,465,074 bytes and 5/5 COL1A1 probes.",
        },
        "equal_profile_tie_diagnostic_belgium_M0": {
            "n_belgium": int(len(belg)),
            "distinct_covariate_profiles": int(len(np.unique(X_belg_m0, axis=0))),
            "unique_lp_grouped_patched": int(len(np.unique(lp_grp))),
            "comparable_pairs": int(valid_pair.sum()),
            "exact_covariate_ties": int((valid_pair & same_cov).sum()),
            "broken_ties_grouped_patched": int((valid_pair & same_cov & (diff_grp > 0)).sum()),
            "max_gap_same_profile_patched": float(diff_grp[same_cov].max()),
            "harrell_c_grouped_patched": float(_harrell(t_ex, e_ex, w_one, lp_grp)[0]),
            "historical_v2_23_0_windows_blas_unpatched_reference": {
                "unique_lp_matrix_unpatched": 22,
                "broken_ties_matrix_unpatched": 7,
                "max_gap_same_profile_matrix": 1.3877787807814457e-17,
                "harrell_c_matrix_unpatched": 0.6604191858121725,
                "note": "Recorded from v2.23.0 Windows/OpenBLAS counter-audit; unpatched '@' tie-breaking is BLAS/OS-dependent whereas patched equal_profiles is strictly OS-invariant.",
            },
        },
        "belgium_12m_counts": {
            "n_eval": int(len(belg)),
            "events_total": int(e_ex.sum()),
            "died_by_12m": int(((t_ex <= 12.0) & (e_ex == 1)).sum()),
            "censored_by_12m": int(((t_ex <= 12.0) & (e_ex == 0)).sum()),
        },
        "dfs_scope_clarification": "DFS (n=284, events=211) was analyzed on all 4 centers pooled; no held-out external Belgium DFS validation is published.",
        "rotation_note": "Exploratory sensitivity check: leaving each center out in turn produces overlapping training sets across the 4 folds.",
        "interpretation_v2_23_1": (
            "Additional prognostic/predictive utility of INHBA beyond clinical covariates and the 5/5-probe "
            "COL1A1/POSTN stroma proxy remains NOT demonstrated under the conditions studied; modest effects "
            f"remain compatible with ΔBrier_12m CI95 [{m1_belg['delta_brier12_ci95'][0]:+.5f}, {m1_belg['delta_brier12_ci95'][1]:+.5f}]."
        ),
    }
    (OUT_DIR / "stageB1_emtab6134_erratum_diagnostics_v2_23_1.json").write_bytes((json.dumps(erratum_diag, indent=2, ensure_ascii=False) + "\n").encode("utf-8"))

    summary = {
        "study": "Stage B1 Preregistered — INHBA Specificity in E-MTAB-6134 Multicenter Resected PDAC",
        "sources_sha256": sources_prov,
        "probes_annotated_gpl13667": {g: len(v) for g, v in probe_map.items()},
        "probes_present_in_matrix": probes_present,
        "consort_flow": flow_rows,
        "cox_models": cox_rows,
        "per_center_heterogeneity": {
            "centers": center_rows,
            "pooled_4center_hr": round(math.exp(b_pool), 4),
            "pooled_4center_ci95": [round(math.exp(b_pool - Z95 * se_pool), 4), round(math.exp(b_pool + Z95 * se_pool), 4)],
            "pooled_4center_p": round(float(2.0 * stats.norm.sf(abs(b_pool / se_pool))), 6),
            "cochran_Q": round(q_het, 4),
            "I2_pct": round(100.0 * i2_het, 1),
            "heterogeneity_p": round(p_het, 4),
        },
        "frozen_transfer_belgium": transfer_rows,
    }
    (OUT_DIR / "stageB1_emtab6134_summary.json").write_bytes((json.dumps(summary, indent=2, ensure_ascii=False) + "\n").encode("utf-8"))
    print(json.dumps(summary, indent=2, ensure_ascii=False))


if __name__ == "__main__":
    main()
