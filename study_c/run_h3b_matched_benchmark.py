"""Matched-budget synthetic H3b benchmark, fully offline."""
from __future__ import annotations

import argparse
import csv
import json
import os
from pathlib import Path
import sys
from tempfile import TemporaryDirectory

ROOT = Path(__file__).resolve().parents[1]
sys.path.insert(0, str(ROOT))
if __name__ == "__main__":
    for key in ("OPENBLAS_NUM_THREADS", "MKL_NUM_THREADS", "OMP_NUM_THREADS", "NUMEXPR_NUM_THREADS"):
        os.environ[key] = "1"

import numpy as np
from scipy.optimize import LinearConstraint, least_squares, minimize

from study_c.h3_scale import fit, flow, generate
from study_c.run_h3_synthetic import Paths
from study_c.h3_scale import to_ab

SEED = 20270102
N = 4096
FOLDS = 4
BOOTSTRAP = 2000
SCENARIOS = (
    "stationary", "drift", "break", "output_noise", "x_noise", "D_noise",
    "xD_noise", "no_D", "off_flow",
)
FILES = ("h3b_summary.json", "h3b_metrics.csv", "h3b_contrasts.csv")
MODELS = ("persistence", "flow_frozen", "flow_anchor_linear", "flow_D_free",
          "OLS_D_x", "history_linear", "history_poly3", "history_flow")
CONTRASTS = (
    ("flow_frozen", "persistence"),
    ("flow_anchor_linear", "flow_frozen"),
    ("flow_anchor_linear", "persistence"),
    ("history_flow", "history_linear"),
    ("history_flow", "history_poly3"),
    ("history_poly3", "history_linear"),
    ("flow_frozen", "flow_D_free"),
    ("history_linear", "flow_anchor_linear"),
)


def simulate(case, group):
    if case not in SCENARIOS or group not in (0, 1):
        raise ValueError((case, group))
    chunks = []
    times = np.array([-3., -2., -1., 0., 1.])
    for block in range(4):
        base = np.random.default_rng(np.random.SeedSequence([SEED, group, block, 0]))
        drift = np.random.default_rng(np.random.SeedSequence([SEED, group, block, 1]))
        shock = np.random.default_rng(np.random.SeedSequence([SEED, group, block, 2]))
        xerr = np.random.default_rng(np.random.SeedSequence([SEED, group, block, 3]))
        derr = np.random.default_rng(np.random.SeedSequence([SEED, group, block, 4]))
        yerr = np.random.default_rng(np.random.SeedSequence([SEED, group, block, 5]))
        n = N // 4
        x0, d = base.uniform(0.22, 0.58, n), base.uniform(1.05, 1.95, n)
        x = np.repeat(x0[:, None], len(times), axis=1)
        if case == "drift":
            x += drift.uniform(-0.04, 0.04, (n, 1)) * times
        elif case == "break":
            x[:, -1] += shock.choice([-0.14, 0.14], n)
        if case == "off_flow":
            y = np.stack((0.08 + 0.8*x - 0.04*d[:, None],
                          0.15 + 0.5*x + 0.03*d[:, None]), axis=-1)
        else:
            k = 0.32 if case == "no_D" else 0.8 * (1.9 - d[:, None])
            y = generate(x, k, 1.2)
        if case == "output_noise":
            y += yerr.normal(0, 0.02, y.shape)
        xm = x.copy()
        dm = d.copy()
        if case in ("x_noise", "xD_noise"):
            xm += xerr.normal(0, 0.02, xm.shape)
        if case in ("D_noise", "xD_noise"):
            dm += derr.normal(0, 0.10, dm.shape)
        chunks.append((dm, xm[:, :-1], y[:, :-1], y[:, -1]))
    return Paths(*(np.concatenate([p[j] for p in chunks], axis=0) for j in range(4)))


def flow_centered(theta, d, x, dbar, *, derivative=False):
    gamma, beta, a = theta
    alpha = gamma + beta*dbar
    params = (alpha, beta, a)
    if not derivative:
        return flow(params, d, x, "ab")
    value, jac = flow(params, d, x, "ab", derivative=True)
    transform = np.array([[1.0, dbar, 0.0], [0.0, 1.0, 0.0], [0.0, 0.0, 1.0]])
    return value, jac @ transform


def fit_centered(d, x, y, dbar):
    starts = [np.array([s*(r-dbar), s, a]) for s, r, a in
              ((0.4, 1.3, 0.6), (1.0, 2.0, 1.5), (1.8, 2.4, 3.0))]
    lower, upper = (1.0-dbar), (2.5-dbar)
    constraint = LinearConstraint([[1.0, -lower, 0], [-1.0, upper, 0]],
                                  [0.0, 0.0], [np.inf, np.inf])
    bounds = [(None, None), (0.001, 5.0), (0.0001, 20.0)]

    def residual(theta):
        return (flow_centered(theta, d, x, dbar) - y).ravel()

    def jac(theta):
        return flow_centered(theta, d, x, dbar, derivative=True)[1]

    def objective(theta):
        e = residual(theta)
        return e @ e / y.size, 2.0*(jac(theta).T @ e)/y.size

    candidates, failures = [], []
    for i, start in enumerate(starts):
        result = minimize(objective, start, method="SLSQP", jac=True, bounds=bounds,
                          constraints=[constraint], options={"ftol": 1e-15, "maxiter": 1000})
        alpha = result.x[0] + result.x[1]*dbar
        admissible = (0.001-1e-10 <= result.x[1] <= 5+1e-10
                      and result.x[1]-1e-10 <= alpha <= 2.5*result.x[1]+1e-10
                      and 0.0001-1e-10 <= result.x[2] <= 20+1e-10)
        mse = float(np.mean(residual(result.x)**2))
        if result.success and admissible and np.isfinite(mse):
            candidates.append((mse, result.x))
        else:
            failures.append((i, int(result.status)))
    if not candidates:
        raise RuntimeError(f"No feasible centered fit: {failures}")
    mse, theta = min(candidates, key=lambda z: z[0])
    return theta, mse, failures


def condition(jac):
    singular = np.linalg.svd(jac, compute_uv=False)
    rank = int(np.count_nonzero(singular > singular[0]*max(jac.shape)*np.finfo(float).eps))
    return {"rank": rank, "condition_2": float(singular[0]/singular[-1]) if rank == 3 else None}


def anchor_linear_forecast(p):
    t = np.array([-3., -2., -1., 0.])
    tc = t - t.mean()
    slope = ((p.anchors - p.anchors.mean(axis=1, keepdims=True)) @ tc) / (tc @ tc)
    return p.anchors.mean(axis=1) + (1.0-t.mean())*slope


def history_design(p, standard=None, include_poly=False):
    core = np.column_stack((np.ones(len(p.d)), p.d, p.anchors, p.outputs.reshape(len(p.d), -1)))
    if not include_poly:
        return core, standard
    if standard is None:
        md, sd = float(p.d.mean()), float(p.d.std())
        mx, sx = float(p.anchors[:, -1].mean()), float(p.anchors[:, -1].std())
        standard = (md, sd, mx, sx)
    md, sd, mx, sx = standard
    z, w = (p.d-md)/sd, (p.anchors[:, -1]-mx)/sx
    poly = np.column_stack((z*z, z*w, w*w, z**3, z*z*w, z*w*w, w**3))
    return np.column_stack((core, poly)), standard


def ols(a, y, b):
    coef, _, rank, _ = np.linalg.lstsq(a, y, rcond=1e-10)
    return b @ coef, int(rank)


def forecasts(train, test):
    theta, flow_mse, fail_flow = fit(train.d, train.anchors[:, -1],
                                     train.outputs[:, -1, :], "sr")
    theta_free, free_mse, fail_free = fit(train.d, train.anchors[:, -1],
                                          train.outputs[:, -1, :], "no_D")
    dbar = float(train.d.mean())
    center, center_mse, fail_center = fit_centered(
        train.d, train.anchors[:, -1], train.outputs[:, -1, :], dbar
    )
    center_alpha = center[0] + center[1]*dbar
    center_sr = np.array([center[1], center_alpha/center[1], center[2]])
    centered_test = flow_centered(center, test.d, test.anchors[:, -1], dbar)
    original_test = flow(theta, test.d, test.anchors[:, -1])
    frozen = original_test
    future_anchor = anchor_linear_forecast(test)
    anchored = flow(theta, test.d, future_anchor)
    free = flow(theta_free, test.d, test.anchors[:, -1], "no_D")

    oof = np.empty((len(train.d), 2))
    fold_failures = []
    indices = np.array_split(np.arange(len(train.d)), FOLDS)
    for valid in indices:
        fit_ix = np.setdiff1d(np.arange(len(train.d)), valid, assume_unique=True)
        fold_theta, _, fails = fit(train.d[fit_ix], train.anchors[fit_ix, -1],
                                   train.outputs[fit_ix, -1, :], "sr")
        oof[valid] = flow(fold_theta, train.d[valid], train.anchors[valid, -1])
        fold_failures.extend(fails)

    direct_train = np.column_stack((np.ones(len(train.d)), train.d,
                                    train.anchors[:, -1]))
    direct_test = np.column_stack((np.ones(len(test.d)), test.d, test.anchors[:, -1]))
    direct_coef, _, direct_rank, _ = np.linalg.lstsq(direct_train, train.target, rcond=1e-10)
    direct = direct_test @ direct_coef

    hist_train, _ = history_design(train)
    hist_test, _ = history_design(test)
    history, rank_hist = ols(hist_train, train.target, hist_test)
    poly_train, standard = history_design(train, include_poly=True)
    poly_test, _ = history_design(test, standard, include_poly=True)
    history_poly, rank_poly = ols(poly_train, train.target, poly_test)
    hist_flow_train = np.column_stack((hist_train, oof))
    hist_flow_test = np.column_stack((hist_test, frozen))
    history_flow, rank_hist_flow = ols(hist_flow_train, train.target, hist_flow_test)

    models = {
        "persistence": test.outputs[:, -1, :],
        "flow_frozen": frozen,
        "flow_anchor_linear": anchored,
        "flow_D_free": free,
        "OLS_D_x": direct,
        "history_linear": history,
        "history_poly3": history_poly,
        "history_flow": history_flow,
    }
    j_sr = flow(theta, train.d, train.anchors[:, -1], derivative=True)[1]
    theta_ab = to_ab(theta)
    j_ab = flow(theta_ab, train.d, train.anchors[:, -1], "ab", derivative=True)[1]
    j_c = flow_centered(center, train.d, train.anchors[:, -1], dbar, derivative=True)[1]
    diag = {
        "n_train_paths_all_models": len(train.d), "n_test_paths": len(test.d),
        "n_oof_folds": FOLDS, "oof_fold_n": len(train.d)//FOLDS,
        "fit_s_R_a": theta.tolist(), "fit_no_D_k_a": theta_free.tolist(),
        "fit_centered_gamma_beta_a": center.tolist(), "Dbar_train_measured": dbar,
        "centered_fit_as_s_R_a": center_sr.tolist(),
        "scale_mse_sr": flow_mse, "scale_mse_centered": center_mse,
        "scale_mse_no_D": free_mse,
        "max_abs_test_output_difference_sr_vs_centered": float(np.max(np.abs(frozen-centered_test))),
        "jacobian_sr": condition(j_sr), "jacobian_ab": condition(j_ab),
        "jacobian_centered": condition(j_c),
        "ols_ranks": {"direct": int(direct_rank), "history_linear": rank_hist,
                      "history_poly3": rank_poly, "history_flow": rank_hist_flow},
        "fit_failures": {"flow": fail_flow, "flow_D_free": fail_free,
                         "centered": fail_center, "oof_flow": fold_failures},
    }
    return models, diag


def paired_bootstrap(losses, rng):
    names = list(losses)
    mat = np.column_stack([losses[name] for name in names])
    boot = np.empty((BOOTSTRAP, len(names)))
    for start in range(0, BOOTSTRAP, 32):
        stop = min(start+32, BOOTSTRAP)
        ix = rng.integers(0, len(mat), size=(stop-start, len(mat)))
        boot[start:stop] = np.sqrt(mat[ix].mean(axis=1))
    return {name: boot[:, j] for j, name in enumerate(names)}


def benchmark(case):
    train, test = simulate(case, 0), simulate(case, 1)
    models, info = forecasts(train, test)
    scores, losses, metrics = {}, {}, []
    for name, pred in models.items():
        sq = (pred-test.target)**2
        if sq.shape != (len(test.d), 2) or not np.isfinite(sq).all():
            raise RuntimeError(f"Invalid predictions {case}/{name}")
        losses[name] = sq.mean(axis=1)
        scores[name] = float(np.sqrt(losses[name].mean()))
        by_scale = np.sqrt(sq.mean(axis=0))
        metrics.append({"scenario": case, "model": name, "n": len(test.d),
                        "rmse_32": float(by_scale[0]), "rmse_64": float(by_scale[1]),
                        "rmse_joint": scores[name]})
    rng = np.random.default_rng(np.random.SeedSequence([SEED, SCENARIOS.index(case), 80]))
    boot = paired_bootstrap(losses, rng)
    contrasts = []
    for first, second in CONTRASTS:
        delta = scores[first]-scores[second]
        lo, hi = np.quantile(boot[first]-boot[second], [0.025, 0.975])
        contrasts.append({"scenario": case, "first": first, "second": second,
                          "n": len(test.d), "delta_rmse": delta,
                          "low": float(lo), "high": float(hi)})
    return info, metrics, contrasts


def write_outputs(out):
    summary = {"plan_commit": "cf15672", "seed": SEED, "n_train": N,
               "n_test": N, "folds": FOLDS, "bootstrap": BOOTSTRAP, "scenarios": {}}
    metrics, contrasts = [], []
    for case in SCENARIOS:
        info, rows, deltas = benchmark(case)
        summary["scenarios"][case] = info
        metrics.extend(rows)
        contrasts.extend(deltas)
    (out/FILES[0]).write_text(json.dumps(summary, indent=2, allow_nan=False)+"\n",
                              encoding="utf-8", newline="\n")
    for filename, rows in ((FILES[1], metrics), (FILES[2], contrasts)):
        with (out/filename).open("w", encoding="utf-8", newline="") as stream:
            writer = csv.DictWriter(stream, fieldnames=rows[0].keys(), lineterminator="\n")
            writer.writeheader()
            writer.writerows(rows)


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    group = parser.add_mutually_exclusive_group(required=True)
    group.add_argument("--write", action="store_true", help="write reference results")
    group.add_argument("--check", action="store_true", help="recompute and compare")
    args = parser.parse_args()
    ref = ROOT/"study_c"/"design_artifacts"
    with TemporaryDirectory() as tmp:
        out = Path(tmp)
        write_outputs(out)
        if args.write:
            for name in FILES:
                (ref/name).write_bytes((out/name).read_bytes())
            print(f"H3b wrote {len(FILES)} reference files")
        else:
            from scripts.verify_ci_contract import compare_artifact_pair
            for name in FILES:
                diff = compare_artifact_pair(out/name, (ref/name).read_bytes(),
                                             rel_tol=1e-7, abs_tol=1e-8)
                print(f"H3b {name} identical={(out/name).read_bytes()==(ref/name).read_bytes()} max_abs={diff[0]:.3g}")
            print(f"H3b REPLAY OK | {len(SCENARIOS)} scenarios | "
                  f"{len(SCENARIOS)*len(MODELS)} metrics | "
                  f"{len(SCENARIOS)*len(CONTRASTS)} contrasts")


if __name__ == "__main__":
    main()
