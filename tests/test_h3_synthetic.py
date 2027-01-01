"""H3 analytic identities, synthetic design integrity and replay guards."""
import csv
import json

import numpy as np
import pytest

from study_c.h3_scale import (
    admissible_ab, conditioning, flow, generate, to_ab, to_sr,
)
from study_c.run_h3_synthetic import REF, ROOT, SCENARIOS, predict, simulate
from tlog_monolithe_bridge import load_monolithe_module


def test_coupled_region_and_separate_control():
    for s in (0.001, 0.8, 5):
        for r in (1, 1.9, 2.5):
            ab = to_ab((s, r, 1.2))
            assert admissible_ab(ab)
            np.testing.assert_allclose(to_sr(ab), [s, r, 1.2])
    for alpha, beta in ((0.9, 1), (2.6, 1), (0.32, 0), (0.0, 0)):
        assert not admissible_ab((alpha, beta, 1.2))
    with pytest.raises(ValueError):
        to_sr((0.32, 0, 1.2))
    out = flow((0.32, 1.2), [1, 2], [0.33, 0.33], "no_D")
    np.testing.assert_array_equal(out[0], out[1])


def test_reciprocal_flow_against_monolithe_and_generator():
    module = load_monolithe_module(ROOT / "monolithe/Monolithe_2_17_0_Theoreme_Tlog.py")
    d = np.array([1.2, 1.9, 1.97])
    x = np.array([0.24, 0.41, 0.57])
    theta = (0.8, 1.9, 1.2)
    expected = np.array([
        module.flot_bernoulli_exact([32, 64], dim, R=1.9, s=0.8, a=1.2, u0=u, b0=16)
        for dim, u in zip(d, x)
    ])
    for actual in (flow(theta, d, x), flow(to_ab(theta), d, x, "ab"),
                   generate(x, 0.8 * (1.9 - d), 1.2)):
        np.testing.assert_allclose(actual, expected, rtol=1e-12, atol=1e-14)


def test_jacobians_across_zero():
    d = np.array([1.3, 1.9 - 1e-7, 1.9, 1.9 + 1e-7, 2.0])
    x = np.linspace(0.24, 0.65, len(d))
    for mode, params in (("sr", [0.8, 1.9, 1.2]), ("ab", [1.52, 0.8, 1.2]),
                         ("no_D", [0, 1.2]), ("profile", [0.8, 1.2])):
        theta = np.array(params)
        arg = 1.9 - d if mode == "profile" else d
        _, jac = flow(theta, arg, x, mode, derivative=True)
        for j, step in enumerate(np.eye(len(theta)) * 1e-6):
            diff = flow(theta + step, arg, x, mode) - flow(theta - step, arg, x, mode)
            np.testing.assert_allclose(jac[:, j], diff.ravel()/2e-6, rtol=1e-6, atol=1e-9)


def test_inverse_three_scales_and_equilibrium():
    h = np.log(2)
    for k in (-0.1, 0.0, 0.32):
        v = 1 / np.r_[0.39, generate(0.39, k, 1.2)]
        q = (v[2] - v[1]) / (v[1] - v[0])
        estimated = -np.log(q) / h
        b = h if abs(estimated) < 1e-12 else -np.expm1(-estimated*h)/estimated
        assert abs(k - estimated) < 1e-12
        assert abs((v[1] - q*v[0])/b - 1.2) < 1e-12
    for a in (1.0, 2.0):
        np.testing.assert_allclose(generate(0.4, a*0.4, a), [0.4, 0.4])


def test_rank_and_constant_dimension_ridge():
    x = np.linspace(0.15, 0.65, 80)
    d = np.full_like(x, 1.5)
    p, q = (0.8, 1.9, 1.2), (0.4, 2.3, 1.2)
    np.testing.assert_allclose(flow(p, d, x), flow(q, d, x), atol=1e-14)
    for mode, par in (("sr", p), ("ab", to_ab(p))):
        assert conditioning(par, d, x, mode) == {"rank": 2, "condition_2": None}
        assert conditioning(par, d + 0.1*np.sin(31*x), x, mode)["rank"] == 3


def test_identical_past_different_future():
    ell = np.linspace(-3, 3, 21)
    def u(t, coefficient):
        c = 1 + coefficient * max(t, 0)**3
        return np.exp(ell) / (np.exp(ell) + c)
    for t in (-10, -1, 0):
        np.testing.assert_array_equal(u(t, 0), u(t, 1))
    i = len(ell) // 2
    endpoints = np.array([u(1, 0)[i], u(1, 1)[i]])
    np.testing.assert_allclose(endpoints, [1/2, 1/3])
    np.testing.assert_allclose((endpoints - 5/12)**2, [1/144, 1/144])
    for t in (-1, 0, 1):
        for j in (0, 1):
            np.testing.assert_allclose(generate(u(t, j)[i], 1.0, 1.0),
                                       np.array([2, 4]) / (np.array([2, 4]) + 1 + j*max(t, 0)**3))


def test_disjoint_lots_mask_and_matched_break_histories():
    parts = [simulate("stationary", j) for j in (1, 2, 3)]
    assert len(np.unique(np.concatenate([p.d for p in parts]))) == 3 * 2048
    for j, p in enumerate(parts, 1):
        shock = simulate("break", j)
        for a, b in zip(shock[:-1], p[:-1]):
            np.testing.assert_array_equal(a, b)
        assert np.all(shock.target != p.target)
        missing = simulate("missing", j)
        assert 0 < len(missing.d) < 2048
        assert np.isin(missing.d, p.d).all()


def test_test_targets_do_not_change_any_prediction():
    cal, train, test = (simulate("missing", j) for j in (1, 2, 3))
    pred, _ = predict(cal, train, test)
    altered, _ = predict(cal._replace(target=cal.target * 99), train,
                         test._replace(target=np.full_like(test.target, np.nan)))
    for task in pred:
        for name, forecast in pred[task].items():
            np.testing.assert_array_equal(forecast, altered[task][name])


def test_reference_counts_bounds_profiles_and_contrasts():
    summary = json.loads((REF / "h3_summary.json").read_text(encoding="utf-8"))
    def rows(name):
        with (REF / f"h3_{name}.csv").open(encoding="utf-8") as f:
            return list(csv.DictReader(f))
    metrics = rows("metrics")
    scores = {(r["scenario"], r["task"], r["model"]): float(r["rmse_joint"]) for r in metrics}
    assert len(scores) == len(metrics) == 9 * len(SCENARIOS)
    for row in metrics:
        assert int(row["n"]) == summary["scenarios"][row["scenario"]]["n_test"]
        assert np.isclose(2*float(row["rmse_joint"])**2,
                          float(row["rmse_32"])**2 + float(row["rmse_64"])**2, atol=1e-15)
    contrasts = rows("contrasts")
    assert len(contrasts) == 6 * len(SCENARIOS)
    for r in contrasts:
        key = r["scenario"], r["task"]
        expected = scores[key + (r["first"],)] - scores[key + (r["second"],)]
        assert abs(expected - float(r["delta_rmse"])) < 1e-14
        assert float(r["low"]) <= float(r["high"])
    profiles = rows("profiles")
    assert len(profiles) == 155
    for case, item in summary["identification"].items():
        grid = [r for r in profiles if r["case"] == case]
        np.testing.assert_allclose([float(r["R"]) for r in grid], np.linspace(1, 2.5, 31))
        assert min(float(r["mse"]) for r in grid) >= item["mse_sr"] - 1e-12
        for par in (item["fit_sr"], item["fit_ab_as_sr"]):
            if case == "constant":
                assert par is None
            else:
                assert admissible_ab(to_ab(par), tol=1e-10)
                if case == "boundary":
                    assert abs(par[1] - 2.5) < 1e-8
