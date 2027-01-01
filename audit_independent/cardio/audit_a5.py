"""Post hoc A5 audit. Execute with Python 3.11 and the repository dependencies.

Reads released A5 features and RR slices. No network, per-person output or
changes to the original pipeline. Outputs are written alongside this file.
"""
from __future__ import annotations

import itertools
import json
import os
from pathlib import Path
import sys

for variable in ("OPENBLAS_NUM_THREADS", "MKL_NUM_THREADS", "OMP_NUM_THREADS"):
    os.environ[variable] = "1"
sys.dont_write_bytecode = True
import numpy as np
import pandas as pd
from scipy.special import expit
from scipy.stats import false_discovery_control

OUT = Path(__file__).resolve().parent
ROOT = OUT.parents[1]
sys.path.insert(0, str(ROOT / "src"))
from tlog_nonlinear_benchmark import extract_4arm_features
from tlog_monolithe_bridge import load_monolithe_module

SEED, BOOT = 420217, 10000
LIN = ["mean", "cv", "lag1", "spectral_entropy", "cusum_max"]
ISO = ["lag1", "variance", "spectral_entropy", "cusum_max"]
MONO = ["mono_C1", "mono_C2_Higuchi", "mono_C3_TwoNN", "mono_C4_lag1",
        "mono_C5_LB", "mono_C6_SampleEn", "mono_C6_vol"]
NL = ["mono_SampleEn", "mono_PermEn"]
C78 = ["dM_C7_cond", "dM_C8_cond"]
MODELS = {"Lin": LIN, "NL2": NL, "C78": C78, "Mono": MONO,
          "Lin_C78": LIN + C78, "Lin_Mono": LIN + MONO,
          "Lin_Mono_unique": LIN + [s for s in MONO if s != "mono_C4_lag1"]}


def require(ok, detail):
    if not ok:
        raise ValueError(detail)


def score(x, y, test):
    """Train-only scaling and Newton fit. Sum log loss plus ||slope||^2 / 2."""
    m, s = x.mean(axis=0), x.std(axis=0)
    s[s < 1e-12] = 1
    z = np.column_stack([np.ones(len(x)), (x - m) / s])
    w = np.zeros(z.shape[1])
    penalty = np.eye(w.size)
    penalty[0, 0] = 0
    for _ in range(50):
        p = expit(z @ w)
        grad = z.T @ (p - y) + penalty @ w
        if np.max(np.abs(grad)) < 1e-8:
            return expit(w[0] + (test - m) / s @ w[1:])
        hess = z.T @ ((p * (1 - p))[:, None] * z) + penalty
        w -= np.linalg.solve(hess, grad)
    raise RuntimeError("Logistic fit did not converge")


def concordance(a, b):
    return (a > b) + 0.5 * (a == b)


def auc(y, pred):
    return float(concordance(pred[y == 1, None], pred[y == 0]).mean())


def lopo(x, y, groups):
    pred = np.empty(len(y))
    for g in np.unique(groups):
        test = groups == g
        pred[test] = score(x[~test], y[~test], x[test])
    return auc(y, pred)


def leave_pair_out(x, y):
    # One row per subject. All positive-negative pairs share the same train
    # prevalence. Each comparison uses two scores from a single fitted model.
    total, pairs = 0.0, 0
    for i, j in itertools.product(np.flatnonzero(y == 1), np.flatnonzero(y == 0)):
        train = np.ones(len(y), bool)
        train[[i, j]] = False
        pi, pj = score(x[train], y[train], x[[i, j]])
        total += concordance(pi, pj)
        pairs += 1
    return float(total / pairs)


def bootstrap_auc(y, preds):
    """Same stratified subject draws for every frozen predictor."""
    rng = np.random.default_rng(SEED)
    n1, n0 = int(sum(y)), int(len(y) - sum(y))
    pos = rng.multinomial(n1, np.full(n1, 1 / n1), size=BOOT) / n1
    neg = rng.multinomial(n0, np.full(n0, 1 / n0), size=BOOT) / n0
    samples = {}
    for model, v in preds.items():
        u = concordance(v[y == 1, None], v[y == 0])
        samples[model] = ((pos @ u) * neg).sum(axis=1)
    return samples


def transfer(train, test, scenario):
    # Every subject contributes the same number of windows within each cohort.
    for table in (train, test):
        require(table.groupby("patient").size().nunique() == 1, "Unbalanced windows")
        require(table.groupby("patient").label.nunique().max() == 1, "Label conflict")
    require(set(train.patient).isdisjoint(test.patient), "Record ID collision")
    y = test.groupby("patient").label.first().to_numpy()
    preds = {}
    for name, cols in MODELS.items():
        raw = score(train[cols].to_numpy(float), train.label.to_numpy(),
                    test[cols].to_numpy(float))
        preds[name] = pd.Series(raw).groupby(test.patient.to_numpy()).mean().to_numpy()
    samples = bootstrap_auc(y, preds)
    out = []
    for name, pred in preds.items():
        a = auc(y, pred)
        lo, hi = np.quantile(samples[name], [0.025, 0.975])
        for ref in ["Lin"] + (["NL2"] if name in ("Mono", "C78") else []):
            dl, dh = np.quantile(samples[name] - samples[ref], [0.025, 0.975])
            out.append(dict(scenario=scenario, n_train=train.patient.nunique(),
                            n_test=len(y), model=name, auc=a, low=lo, high=hi,
                            comparator=ref, delta=a - auc(y, preds[ref]),
                            delta_low=dl, delta_high=dh))
    return out


def resample_both(train, test, n=5000):
    """Bootstrap the full train/transfer comparison, stratifying within cohort."""
    rng = np.random.default_rng(SEED + 1)
    def draws(df):
        samples = []
        for label in (0, 1):
            groups = [idx for idx in df.groupby("patient").indices.values()
                      if df.label.iloc[idx[0]] == label]
            picks = rng.integers(0, len(groups), size=(n, len(groups)))
            samples.append(np.asarray(groups)[picks].reshape(n, -1))
        return np.column_stack(samples)
    tr, te = draws(train), draws(test)
    require(test.patient.is_unique, "Expected a single window per test subject")
    names = ["Lin", "Lin_Mono", "Mono", "NL2", "Lin_C78"]
    ys, yt = train.label.to_numpy(), test.label.to_numpy()
    estimates = {}
    for name in names:
        a = train[MODELS[name]].to_numpy()
        b = test[MODELS[name]].to_numpy()
        estimates[name] = np.array([auc(yt[j], score(a[i], ys[i], b[j]))
                                    for i, j in zip(tr, te)])
    result = {"n_bootstrap": n}
    for first, second in (("Lin_Mono", "Lin"), ("Lin_C78", "Lin"), ("Mono", "NL2")):
        diff = estimates[first] - estimates[second]
        result[first + "_minus_" + second] = np.quantile(diff, [0.025, 0.975]).tolist()
    return result


def audit_bidmc(df):
    df = df[df.source_domaine.str.startswith("BIDMC")].copy()
    groups = df.patient.str.replace("_(PLETH|II)$", "", regex=True).to_numpy()
    require(len(df) == 24 and len(np.unique(groups)) == 6, "Unexpected BIDMC structure")
    y = df.label.to_numpy()
    cols = {"Lin": ISO, "Lin_NL2": ISO + NL, "Mono": MONO, "Lin_Mono": ISO + MONO,
            "Lin_Mono_unique": ISO + [s for s in MONO if s != "mono_C4_lag1"]}
    results = []
    for name, group in [("channel_pairs", df.patient.to_numpy()), ("records", groups)]:
        row = dict(grouping=name, groups=len(np.unique(group)))
        row.update({k: lopo(df[c].to_numpy(), y, group) for k, c in cols.items()})
        row["delta"] = row["Lin_Mono"] - row["Lin"]
        results.append(row)
    # Test a joint real/surrogate swap null, not an equal-model-performance null.
    swapped = []
    _, index = np.unique(groups, return_inverse=True)
    for flips in itertools.product([0, 1], repeat=6):
        perm = y ^ np.asarray(flips)[index]
        swapped.append(lopo(df[ISO + MONO].to_numpy(), perm, groups)
                       - lopo(df[ISO].to_numpy(), perm, groups))
    h = df.pivot(index="patient", columns="label", values="spectral_entropy")
    return dict(results=results, spectral_entropy_diff_gt_1e_10=int(((h[1]-h[0]).abs() > 1e-10).sum()),
                swap_delta_ge_observed=int(sum(x >= swapped[0]-1e-12 for x in swapped)),
                swap_count=len(swapped))


def rr_windows(train, test):
    """Verify RR sources, measure digitization and make two sensitivity sets."""
    mono = load_monolithe_module(ROOT / "monolithe" / "Monolithe_2_17_0_Theoreme_Tlog.py")
    train_grid, train_matched, test_more, probes = [], [], [], {}
    for stage, folder, features in [
        ("A5b", "raw_physionet_chaos_hr", train),
        ("A5d", "raw_physionet_chf_nsr_83", test)
    ]:
        d = ROOT / "data" / folder
        mf = pd.read_csv(d / "MANIFEST_SLICES.csv").query("group in ['CHF','NSR']")
        probe, labels = [], []
        for j, row in enumerate(mf.itertuples()):
            subject, filename = ((row.subject, row.extracted_file) if stage == "A5b"
                                 else (row.record, row.slice_file))
            rr = pd.read_csv(d / filename).rr_sec.to_numpy()
            require(len(rr) == 2000 and np.isfinite(rr).all(), "RR input")
            orig = features[features.patient == subject]
            require(orig.group.unique().tolist() == [row.group], "Input labels")
            require(abs(orig["mean"].iloc[0] - rr[:400].mean()) < 1e-10, "Slice mapping")
            gap = np.abs(rr[:400] - np.rint(rr[:400] * 128) / 128)
            probe.append(float(np.mean(gap > 0.000501)))
            labels.append(int(row.group == "CHF"))
            for w, start in enumerate([0, 600, 1200]):
                if stage == "A5d" and w == 0:
                    continue
                x = rr[start:start+400]
                if stage == "A5b":
                    # Keep the same random stream in both arms of this perturbation.
                    raw = extract_4arm_features(x, mono, np.random.default_rng([SEED, 0, j, w]), n_null=39)
                    raw.update(patient=subject, group=row.group, label=labels[-1], window=w)
                    train_matched.append(raw)
                    x = np.round(np.rint(x * 128) / 128, 6)
                rng = np.random.default_rng([SEED, int(stage == "A5d"), j, w])
                f = extract_4arm_features(x, mono, rng, n_null=39)
                f.update(patient=subject, group=row.group, label=labels[-1], window=w)
                (train_grid if stage == "A5b" else test_more).append(f)
        labels, probe = np.array(labels), np.array(probe)
        probes[stage] = dict(n=len(labels), auc=auc(labels, probe),
                             min_CHF=float(min(probe[labels == 1])),
                             max_CHF=float(max(probe[labels == 1])),
                             max_NSR=float(max(probe[labels == 0])))
    return (probes, pd.DataFrame(train_grid), pd.DataFrame(train_matched),
            pd.concat([test, pd.DataFrame(test_more)], ignore_index=True))


def main():
    def read(prefix):
        path, = (ROOT / "results").glob("voletA5" + prefix + "_*.csv")
        return pd.read_csv(path)

    require(auc(np.array([0, 1]), np.zeros(2)) == 0.5, "AUC ties")
    disc = read("b")
    train = disc[disc.group.isin(["CHF", "NSR"])].copy()
    train["label"] = (train.group == "CHF").astype(int)
    test, gait = read("d"), read("c")
    meta = pd.read_csv(ROOT / "data/raw_physionet_gaitndd/subject-description.txt",
                       sep="\t", index_col=0)
    # Use only matched record IDs. A disconnected continuation line has no ID.
    gait["age"] = gait.patient.map(meta["AGE(YRS)"])
    gait["male"] = gait.patient.map(meta.gender.map({"m": 1, "f": 0}))
    require(not gait[["age", "male"]].isna().any().any(), "Gait metadata alignment")
    mf = pd.read_csv(ROOT / "data/raw_physionet_chf_nsr_83/MANIFEST_SLICES.csv")
    age = mf.header_meta.str.extract(r"Age:\s*(\d+(?:\.\d+)?)", expand=False).astype(float)
    test["age"] = test.patient.map(dict(zip(mf.record, age)))
    require(np.isfinite(test.age).all(), "Cardiac metadata alignment")
    require(len(train) == 30 and train.patient.nunique() == 10, "A5b subjects")
    require(len(test) == 83 and test.label.sum() == 29, "A5d subjects")
    require(test.database.nunique() == 2 and test.groupby("database").label.nunique().max() == 1,
            "Review confounding on changed data")
    for table in (train, test, gait):
        require(np.array_equal(table.lag1, table.mono_C4_lag1), "Reassess duplicate predictor")
    summary = {"BIDMC": audit_bidmc(read("a"))}
    summary["mean_age_years_gait"] = gait.groupby("group").age.mean().round(2).to_dict()
    summary["mean_age_years_A5d"] = test.groupby("group").age.mean().round(2).to_dict()
    probes, train_grid, train_matched, test_more = rr_windows(train, test)
    summary["fraction_off_128Hz_grid"] = probes
    summary["A5d_source_count_by_label"] = pd.crosstab(test.database, test.group).to_dict()
    published = read("")
    pcols = [k for k in published.columns if k.startswith("p_")]
    p = published.iloc[-1][pcols].to_numpy(float)
    summary["A5d_BH_four_reported_tests"] = dict(zip(pcols, false_discovery_control(p)))
    summary["three_to_one_resample_both_95"] = resample_both(train, test)
    studies = [
        (train, test, "three_to_one"),
        (train[train.window == 0], test, "one_to_one"),
        (train, test_more, "three_to_three"),
        (train_matched, test, "reseed_three_to_one"),
        (train_grid, test, "grid_three_to_one"),
    ]
    transfers = pd.DataFrame([r for x, z, name in studies for r in transfer(x, z, name)])
    print(transfers.to_string(index=False), flush=True)
    print(summary, flush=True)
    rows = []
    for name, df, positives in [
        ("A5b_CHF", train[train.window == 0], ["CHF"]),
        ("A5b_CHF_grid", train_grid[train_grid.window == 0], ["CHF"]),
        ("A5b_AF", disc[(disc.window == 0) & (disc.group != "CHF")], ["AF"]),
        ("A5c_Parkinson", gait[gait.group.isin(["park", "control"])], ["park"]),
        ("A5c_Huntington", gait[gait.group.isin(["hunt", "control"])], ["hunt"]),
        ("A5c_ALS", gait[gait.group.isin(["als", "control"])], ["als"]),
        ("A5c_any", gait, ["park", "hunt", "als"]),
        ("A5d_CHF", test, ["CHF"])
    ]:
        require(df.patient.is_unique, "Pair-out requires one row per subject")
        y = df.group.isin(positives).astype(int).to_numpy()
        models = MODELS.copy()
        if name.startswith(("A5c", "A5d")):
            demo = ["age", "male"] if name.startswith("A5c") else ["age"]
            models["Demo"] = demo
            models["Demo_Lin"] = demo + LIN
            models["Demo_Lin_Mono_unique"] = demo + MODELS["Lin_Mono_unique"]
        for model, cols in models.items():
            x = df[cols].to_numpy()
            require(np.isfinite(x).all(), "Nonfinite features")
            rows.append(dict(task=name, n=len(y), positives=int(y.sum()), model=model,
                             pooled_lopo=lopo(x, y, df.patient.to_numpy()),
                             pair_out=leave_pair_out(x, y)))
    pair = pd.DataFrame(rows)
    print(pair.pivot(index="task", columns="model", values="pair_out").to_string())
    for name, frame in [("frozen_transfer", transfers), ("pair_out", pair)]:
        frame.to_csv(OUT / (name + ".csv"), index=False, float_format="%.6f", lineterminator="\n")
    with (OUT / "control_checks.json").open("w", encoding="utf8", newline="\n") as f:
        json.dump(summary, f, indent=2, allow_nan=False)
        f.write("\n")


if __name__ == "__main__":
    main()
