"""Offline aggregate reproducibility and sensitivity checks for v2.22.0."""
from __future__ import annotations

import argparse
import ast
from collections import Counter
from decimal import Decimal, localcontext
from hashlib import sha256
from itertools import product
import json
import math
from pathlib import Path
import sys
from zipfile import ZipFile

import numpy as np
import pandas as pd
from scipy.special import expit

HERE = Path(__file__).resolve().parent
ROOT = HERE.parents[1]
DATA, RESULTS = ROOT / "data", ROOT / "results"
MONO = ROOT / "monolithe" / "Monolithe_2_17_0_Theoreme_Tlog.py"
EXPECTED = "dab8ea820beacd763d5d1efbf6a36b56b46466c311dc6764c131cb169f614667"
sys.path[:0] = [str(MONO.parent), str(ROOT / "src")]


def read_json(path):
    return json.loads(path.read_text(encoding="utf-8"))


def check_archive(folder, source):
    """Optional independent comparison with the original ZIP, without extraction."""
    lines = (folder / "SHA256SUMS.txt").read_text(encoding="utf-8").splitlines()
    seen = set()
    for line in lines:
        if not line.strip():
            continue
        expected, name = line.split("  ", 1)
        if name in seen or sha256((folder / name).read_bytes()).hexdigest() != expected:
            raise ValueError(f"Archive entry mismatch or duplicate: {name}")
        seen.add(name)
    files = [p for p in (folder / "archive_contenu").rglob("*") if p.is_file()]
    if {p.relative_to(folder).as_posix() for p in files} != {
        name for name in seen if name.startswith("archive_contenu/")
    }:
        raise ValueError("Archive inventory mismatch")
    with ZipFile(source) as z:
        archive = Counter(sha256(z.read(i)).hexdigest() for i in z.infolist() if not i.is_dir())
    if archive != Counter(sha256(p.read_bytes()).hexdigest() for p in files):
        raise ValueError("ZIP content mismatch")
    print(f"Archive OK. Manifest entries {len(seen)}, matching ZIP contents {len(files)}.")


def math_checks():
    if sha256(MONO.read_bytes()).hexdigest() != EXPECTED:
        raise ValueError("Expected the archived v2.17.0 monolith")
    import Monolithe_2_17_0_Theoreme_Tlog as mono
    eps = []
    for b, d1, d2, s in product((0.5, 1, 2, 8), (-2, 1.5, 4, 6), (1, 4, 7.2), (-1, 0.7)):
        def f(d):
            return mono.tlog_canonique(b, d, 4, s)
        eps.append(abs(f(d1 + d2 - 4) - f(d1) - f(d2)))
    # High-precision evaluation with the same binary64 D, not rounded decimal D.
    d = 4.0 - 1.5e-12
    with localcontext() as ctx:
        ctx.prec = 60
        k = Decimal(4) - Decimal.from_float(d)
        e = (k * Decimal(2).ln()).exp()
        u, a = Decimal.from_float(0.2), Decimal.from_float(0.5)
        ref = float(u * e / (1 + a * u * (e - 1) / k))
    val = float(mono.flot_bernoulli_exact(2, d))
    k = 4.0 - d
    z = -k * math.log(2.0)
    stable = 0.2 / (math.exp(z) - 0.1 * math.expm1(z) / k)
    bridge = pd.read_csv(RESULTS / "volet0_correspondance_monolithe_vs_modules.csv")
    th = read_json(RESULTS / "volet0_theoreme_tlog_monolithe.json")["volets"]
    return {
        "D_additivity_grid_cases": len(eps),
        "D_additivity_max_abs_error": max(eps),
        "flow_near_critical": {"b": 2, "D": d, "R": 4, "s": 1, "u0": 0.2,
                               "a": 0.5, "b0": 1, "value": val, "reference_60_digits_rounded": ref,
                               "absolute_error": abs(val-ref), "expm1_absolute_error": abs(stable-ref)},
        "Higuchi_above_2_in_bridge": bridge.loc[
            bridge.mono_C2_Higuchi_canonique > 2, "mono_C2_Higuchi_canonique"].tolist(),
        "support_boundary_1_to_2_at_R2": {
            "declared_sign": mono.verifier_compatibilite_support(2, 1, 2)["signe_fige_pour_b_gt_1"],
            "observed_T_at_D2_b2": mono.tlog_canonique(2, 2, 2, 1),
        },
        "theorem_two_example": th["volet_2_non_convergence"]["source_paire"],
        "flow_out_of_sample": th["volet_3_flot_local"]["validation_empirique_hors_echantillon"],
    }


def held_pair_auc(x, y):
    """A standardized ridge fit excludes each case-control pair before ranking it."""
    x = np.asarray(x, dtype=float)
    y = np.asarray(y, dtype=float)
    if not (np.isfinite(x).all() and set(y) == {0, 1}):
        raise ValueError("Require finite input and two classes")
    wins = []
    for i, j in product(np.flatnonzero(y == 1), np.flatnonzero(y == 0)):
        tr = np.ones(len(y), dtype=bool)
        tr[[i, j]] = False
        sd = x[tr].std(axis=0)
        z = (x - x[tr].mean(axis=0)) / np.where(sd < 1e-12, 1.0, sd)
        z = np.column_stack((np.ones(len(y)), z))
        a = z[tr]
        penalty = np.eye(a.shape[1])
        penalty[0, 0] = 0.0
        beta = np.zeros(a.shape[1])
        for _ in range(50):
            p = expit(a @ beta)
            grad = a.T @ (p - y[tr]) + penalty @ beta
            if np.linalg.norm(grad, ord=np.inf) < 1e-9:
                break
            hess = a.T @ ((p * (1 - p))[:, None] * a) + penalty
            beta -= np.linalg.solve(hess, grad)
        else:
            raise RuntimeError("No convergence in a held-pair fit")
        margin = (z[i] - z[j]) @ beta
        wins.append(1.0 if margin > 0 else 0.5 if margin == 0 else 0.0)
    return round(float(np.mean(wins)), 6)


def gait_checks():
    df = pd.read_csv(RESULTS / "voletA3_physionet_gaitndd_64patients.csv", na_values="MISSING")
    if len(df) != 64 or df.patient.nunique() != 64:
        raise ValueError("Expected one gait row per participant")
    base = ["mean", "cv", "lag1", "spectral_entropy", "cusum_max"]
    extra = ["dM_C7", "dM_C8"]
    designs = {"age": ["age"], "cv": ["cv"], "base": base, "base_C78": base + extra,
               "age_base": ["age"] + base, "age_base_C78": ["age"] + base + extra}
    out = {"mean_age": df.groupby("group").age.mean().round(3).to_dict()}
    for group in ("park", "hunt", "als", "all"):
        subset = df if group == "all" else df[df.group.isin([group, "control"])]
        y = (subset.group != "control").astype(int).to_numpy()
        metrics = {key: held_pair_auc(subset[cols], y) for key, cols in designs.items()}
        out[group] = {"cases": int(y.sum()), "controls": int((1 - y).sum()),
                      "pairs": int(y.sum() * (1 - y).sum()), "auc": metrics}
    return out


def spectral_checks():
    """Recover the exact sequence of A5a surrogates and check their spectrum."""
    from tlog_longitudinal import iaaft_surrogate, spectral_entropy, stationarity_guard
    saved = pd.read_csv(RESULTS / "voletA5a_controle_isospectral_segments.csv")
    table = saved[saved.label == 0].set_index("patient")
    rng = np.random.default_rng(20261231 + 1500)
    errors = {"BIDMC": [], "CHAOS_HR": []}
    all_segments = []
    for sid in range(1, 7):
        path = DATA / "raw_physionet_bidmc" / f"bidmc_{sid:02d}_Signals_12.5Hz.csv"
        df = pd.read_csv(path)
        df.columns = df.columns.str.strip()
        for ch in ("PLETH", "II"):
            signal = df[ch].dropna().to_numpy(float)[200:500]
            all_segments.append(("BIDMC", f"iso_bidmc_{sid:02d}_{ch}", signal))
    for prefix in ("n", "c", "a"):
        for idx in range(1, 6):
            path = DATA / "raw_physionet_chaos_hr" / f"{prefix}{idx}rr_2000beats.csv"
            signal = pd.read_csv(path).rr_sec.to_numpy(float)[:350]
            all_segments.append(("CHAOS_HR", f"iso_hr_{prefix}{idx}", signal))
    for source, key, signal in all_segments:
        surrogate = iaaft_surrogate(signal, rng, n_iter=20)
        if not np.array_equal(np.sort(signal), np.sort(surrogate)):
            raise ValueError("Surrogate marginal mismatch")
        if abs(spectral_entropy(surrogate) - table.loc[key, "spectral_entropy"]) > 1e-10:
            raise ValueError("Cannot reproduce surrogate from the released random stream")
        # Advance the RNG as in extract_4arm_features and evaluate_c7_c8_loo.
        for x in (signal, surrogate):
            n = len(x) - int(stationarity_guard(x)["non_stationary_flag"])
            for _ in range(39):
                rng.normal(0.0, 1.0, n)
            for _ in range(39):
                rng.permutation(n)
        fft_x = np.abs(np.fft.rfft(signal))[1:]
        fft_s = np.abs(np.fft.rfft(surrogate))[1:]
        errors[source].append(float(np.linalg.norm(fft_s - fft_x) / np.linalg.norm(fft_x)))
    return {key: {"pairs": len(val), "min": round(min(val), 7), "max": round(max(val), 7),
                  "median": round(float(np.median(val)), 7)}
            for key, val in errors.items()}


def snapshots():
    raw = pd.read_csv(DATA / "omics_package" / "gene_diff_ranked_with_symbols.csv")
    raw["symbol"] = raw["symbol"].fillna("").str.strip()
    valid = raw[raw.symbol.ne("")]
    groups = valid.groupby("symbol")["diff"]
    best = (valid.assign(magnitude=valid["diff"].abs())
            .sort_values(["magnitude", "probe"], ascending=[False, True])
            .drop_duplicates("symbol").set_index("symbol")["diff"])
    ranks = {}
    for rule, v in (("max_absolute", best), ("median", groups.median()), ("mean", groups.mean())):
        ranks[rule] = {"contrast": round(float(v["INHBA"]), 6),
                       "descending_rank": int(v.rank(ascending=False, method="min")["INHBA"])}
    bio = DATA / "biomed_evidence"
    ct = read_json(bio / "ct_pdac_kras_recruiting.json")
    ct_table = pd.read_csv(RESULTS / "voletC_clinical_trials_pdac_mtap.csv")
    c = pd.read_csv(RESULTS / "voletC_tcga_9cancers_mtap_kras.csv")
    source = ast.parse((ROOT / "src" / "tlog_therapeutic_audit.py").read_text(encoding="utf-8"))
    specs = next(ast.literal_eval(n.value) for n in ast.walk(source)
                 if isinstance(n, ast.Assign) and isinstance(n.targets[0], ast.Name)
                 and n.targets[0].id == "chembl_specs")
    matches = sum(any(m["molecule_chembl_id"] == cid for m in read_json(bio / file)["molecules"])
                  for file, _, _, cid in specs)
    return {
        "GSE71989": {"probes": len(raw), "symbol_strings": len(best),
                     "INHBA_probe_contrasts": groups.get_group("INHBA").round(6).tolist(),
                     "INHBA_summary": ranks},
        "trial_table": {"rows": len(ct_table), "distinct_registry_ids": ct_table.nct_id.nunique()},
        "ct_pdac_kras_recruiting": {"advertised": ct["totalCount"], "stored": len(ct["studies"]),
                                     "next_page": bool(ct.get("nextPageToken"))},
        "tcga_summary": {"cohorts": len(c), "total_profiled": int(c.n_profiled_complete.sum())},
        "chembl_id_match": {"requested": len(specs), "present": matches},
    }


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--archive", type=Path, help="Optional historical repository directory")
    parser.add_argument("--source-zip", type=Path, help="Optional original historical archive")
    parser.add_argument("--output", type=Path, default=HERE / "checks.json")
    args = parser.parse_args()
    if bool(args.archive) != bool(args.source_zip):
        parser.error("--archive and --source-zip must be given together")
    if args.archive:
        check_archive(args.archive, args.source_zip)
    result = {"scope": "Exploratory audit of the v2.22.0 snapshots",
              "mathematics": math_checks(), "gait_leave_pair_out": gait_checks(),
              "iaaft_relative_amplitude_error_excluding_dc": spectral_checks(),
              "snapshots": snapshots()}
    args.output.write_text(json.dumps(result, indent=2, allow_nan=False) + "\n",
                           encoding="utf-8", newline="\n")
    print("Wrote", args.output.name)


if __name__ == "__main__":
    main()
