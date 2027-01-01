"""Reproduce the H3 r11 synthetic protocol. Offline, no patient records."""
from __future__ import annotations

import argparse
import csv
import json
import os
from pathlib import Path
import sys
from tempfile import TemporaryDirectory
from typing import NamedTuple

ROOT = Path(__file__).resolve().parents[1]
sys.path.insert(0, str(ROOT))
if __name__ == "__main__":
    for key in ("OPENBLAS_NUM_THREADS", "MKL_NUM_THREADS", "OMP_NUM_THREADS", "NUMEXPR_NUM_THREADS"):
        os.environ[key] = "1"

from study_c.h3_scale import SEED, fit, flow, generate, identification
import numpy as np

REF = ROOT / "study_c" / "design_artifacts"
SCENARIOS = ("stationary", "drift", "break", "noise", "missing", "no_D", "off_flow")
N, B = 2048, 2000
FILES = ("h3_summary.json", "h3_profiles.csv", "h3_metrics.csv", "h3_contrasts.csv")


class Paths(NamedTuple):
    d: np.ndarray
    anchors: np.ndarray   # history only
    outputs: np.ndarray   # history only
    target: np.ndarray    # held separately


def simulate(case, lot):
    """Independent lots, common random numbers across scenarios within a lot."""
    if case not in SCENARIOS or lot not in (1, 2, 3):
        raise ValueError((case, lot))
    base, drift, shock, noise, missing = (
        np.random.default_rng(np.random.SeedSequence([SEED, lot, i])) for i in range(5)
    )
    x0 = base.uniform(0.22, 0.58, N)
    d = base.uniform(1.05, 1.95, N)
    x = np.repeat(x0[:, None], 5, axis=1)
    if case in ("drift", "missing"):
        x += drift.uniform(-0.04, 0.04, (N, 1)) * np.arange(-3, 2)
    if case == "break":
        x[:, -1] += shock.choice([-0.14, 0.14], N)
    if case == "off_flow":
        y = np.stack([0.08 + 0.8*x - 0.04*d[:, None], 0.15 + 0.5*x + 0.03*d[:, None]], -1)
    else:
        k = 0.32 if case == "no_D" else 0.8 * (1.9 - d[:, None])
        y = generate(x, k, 1.2)
    if case in ("noise", "missing", "no_D", "off_flow"):
        y += noise.normal(0, 0.02, y.shape)
    keep = np.ones(N, dtype=bool)
    if case == "missing":
        keep = (missing.random((N, 4)) >= 0.15).all(axis=1)
    return Paths(d[keep], x[keep, :-1], y[keep, :-1], y[keep, -1])


def design(p, history=False, extra=None):
    cols = [np.ones(len(p.d)), p.d]
    if history:
        cols.extend([p.anchors, p.outputs.reshape(len(p.d), -1)])
    else:
        cols.append(p.anchors[:, -1])
    if extra is not None:
        cols.append(extra)
    return np.column_stack(cols)


def predict(cal, train, test):
    """No use of test.target. Only the history and persistence models see test.outputs."""
    params, failures, ranks = {}, {}, {}
    for mode in ("sr", "no_D"):
        params[mode], _, failures[mode] = fit(
            cal.d, cal.anchors[:, -1], cal.outputs[:, -1], mode
        )

    def frozen(p, mode="sr"):
        return flow(params[mode], p.d, p.anchors[:, -1], mode)

    def ols(name, a, y, b):
        weights, _, rank, _ = np.linalg.lstsq(a, y, rcond=1e-10)
        ranks[name] = int(rank)
        return b @ weights

    at_zero = {"flow": frozen(test), "no_D": frozen(test, "no_D")}
    future = at_zero.copy()
    at_zero["ols"] = ols("scale", design(cal), cal.outputs[:, -1], design(test))
    future["persistence"] = test.outputs[:, -1]
    future["ols"] = ols("direct", design(train), train.target, design(test))
    future["history"] = ols("history", design(train, True), train.target, design(test, True))
    future["history_flow"] = ols(
        "history_flow", design(train, True, frozen(train)), train.target,
        design(test, True, at_zero["flow"]),
    )
    info = {
        "n_calibration": len(cal.d), "n_time_train": len(train.d), "n_test": len(test.d),
        "failed_starts": failures, "ols_ranks": ranks,
        "scale_s_R_a": params["sr"].tolist(), "scale_no_D_k_a": params["no_D"].tolist(),
    }
    return {"scale": at_zero, "future": future}, info


def paired(losses, rng):
    """Resample entire test paths, synchronised over tasks, scales and models."""
    loss = np.column_stack(list(losses.values()))
    n = len(loss)
    reps = np.empty((B, loss.shape[1]))
    for start in range(0, B, 40):
        stop = min(start + 40, B)
        idx = rng.integers(n, size=(stop - start, n))
        reps[start:stop] = np.sqrt(loss[idx].mean(axis=1))
    return dict(zip(losses, reps.T))


def benchmark(case):
    cal, train, test = (simulate(case, i) for i in (1, 2, 3))
    forecasts, info = predict(cal, train, test)
    metrics, contrasts, losses, scores = [], [], {}, {}
    for task, target in (("scale", test.outputs[:, -1]), ("future", test.target)):
        for name, pred in forecasts[task].items():
            err2 = (pred - target)**2
            if err2.shape != (len(test.d), 2) or not np.isfinite(err2).all():
                raise ValueError((case, task, name))
            losses[task, name] = err2.mean(axis=1)
            joint = scores[task, name] = float(np.sqrt(losses[task, name].mean()))
            r32, r64 = np.sqrt(err2.mean(axis=0))
            metrics.append(dict(scenario=case, task=task, model=name, n=len(test.d),
                                rmse_32=r32, rmse_64=r64, rmse_joint=joint))
    rng = np.random.default_rng(np.random.SeedSequence([SEED, 4, SCENARIOS.index(case)]))
    reps = paired(losses, rng)
    for task, first, second in (
        ("future", "flow", "persistence"), ("future", "flow", "ols"),
        ("scale", "flow", "ols"), ("future", "history_flow", "history"),
        ("scale", "flow", "no_D"), ("future", "flow", "no_D"),
    ):
        diff = scores[task, first] - scores[task, second]
        low, high = np.quantile(reps[task, first] - reps[task, second], [0.025, 0.975])
        contrasts.append(dict(scenario=case, task=task, first=first, second=second,
                              n=len(test.d), delta_rmse=diff, low=low, high=high))
    return info, metrics, contrasts


def reproduce(folder):
    id_summary, profiles = identification()
    summary = {
        "plan_commit": "6466c642404904d643e229e81dd7e801644b5700",
        "seed": SEED, "n_per_lot": N, "bootstrap": B,
        "identification": id_summary, "scenarios": {},
    }
    metrics, contrasts = [], []
    for case in SCENARIOS:
        info, rows, deltas = benchmark(case)
        summary["scenarios"][case] = info
        metrics.extend(rows)
        contrasts.extend(deltas)
    (folder / FILES[0]).write_text(json.dumps(summary, indent=2, allow_nan=False) + "\n",
                                   encoding="utf-8", newline="\n")
    for name, rows in zip(FILES[1:], (profiles, metrics, contrasts)):
        with (folder / name).open("w", newline="", encoding="utf-8") as f:
            w = csv.DictWriter(f, fieldnames=rows[0].keys(), lineterminator="\n")
            w.writeheader()
            w.writerows(rows)


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    group = parser.add_mutually_exclusive_group(required=True)
    group.add_argument("--write", action="store_true", help="replace all four reference outputs")
    group.add_argument("--check", action="store_true", help="recompute in isolation and compare")
    args = parser.parse_args()
    with TemporaryDirectory() as tmp:
        out = Path(tmp)
        reproduce(out)
        if args.write:
            for name in FILES:
                (REF / name).write_bytes((out / name).read_bytes())
            print("H3 wrote four synthetic references")
        else:
            from scripts.verify_ci_contract import compare_artifact_pair
            for name in FILES:
                ref = (REF / name).read_bytes()
                # A generic absolute floor of 1e-8 would obscure the narrow-D profile.
                floor = 1e-13 if name == "h3_profiles.csv" else 1e-8
                diff = compare_artifact_pair(out / name, ref, abs_tol=floor)
                print(f"H3 {name} identical={(out / name).read_bytes() == ref} max_abs={diff[0]:.3g}")
            print("H3 REPLAY OK | 5 identification cases | 155 profile points | 7 scenarios")


if __name__ == "__main__":
    main()
