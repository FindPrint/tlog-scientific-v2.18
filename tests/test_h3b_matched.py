"""Tests for the H3b matched-budget design."""
import numpy as np
import pytest
import csv
import json

from study_c.run_h3b_matched_benchmark import (
    SCENARIOS, anchor_linear_forecast, fit_centered, flow_centered, forecasts,
    simulate, ROOT,
)
from study_c.h3_scale import flow


def test_centered_coordinates_have_same_feasible_predictions_and_jacobian():
    train = simulate("stationary", 0)
    dbar = float(train.d.mean())
    d, x = train.d[:32], train.anchors[:32, -1]
    s, r, a = 0.8, 1.9, 1.2
    centered = np.array([s*(r-dbar), s, a])
    sr = np.array([s, r, a])
    np.testing.assert_allclose(flow_centered(centered, d, x, dbar), flow(sr, d, x),
                               atol=1e-14, rtol=1e-13)
    _, jac = flow_centered(centered, d, x, dbar, derivative=True)
    for j in range(3):
        shift = np.zeros(3)
        shift[j] = 1e-6
        numeric = (flow_centered(centered+shift, d, x, dbar)-
                   flow_centered(centered-shift, d, x, dbar)).ravel()/2e-6
        np.testing.assert_allclose(jac[:, j], numeric, rtol=1e-6, atol=1e-9)


def test_centered_optimizer_recovers_stationary_flow():
    train = simulate("stationary", 0)
    dbar = float(train.d.mean())
    theta, mse, failures = fit_centered(train.d, train.anchors[:, -1],
                                        train.outputs[:, -1, :], dbar)
    assert not failures
    assert mse < 1e-14
    alpha = theta[0] + theta[1]*dbar
    assert 1 <= alpha/theta[1] <= 2.5
    np.testing.assert_allclose(theta[1], 0.8, rtol=1e-7)
    np.testing.assert_allclose(alpha/theta[1], 1.9, rtol=1e-7)
    np.testing.assert_allclose(theta[2], 1.2, rtol=1e-7)


def test_matched_scenarios_share_truth_but_break_future():
    stationary, break_ = simulate("stationary", 1), simulate("break", 1)
    assert len(stationary.d) == len(break_.d) == 4096
    np.testing.assert_array_equal(stationary.d, break_.d)
    np.testing.assert_array_equal(stationary.anchors, break_.anchors)
    np.testing.assert_array_equal(stationary.outputs, break_.outputs)
    assert np.all(stationary.target != break_.target)


def test_input_error_scenarios_change_only_observations():
    clean, xn, dn = (simulate(case, 0) for case in ("stationary", "x_noise", "D_noise"))
    np.testing.assert_array_equal(clean.outputs, xn.outputs)
    np.testing.assert_array_equal(clean.target, xn.target)
    np.testing.assert_array_equal(clean.outputs, dn.outputs)
    assert not np.array_equal(clean.anchors, xn.anchors)
    assert not np.array_equal(clean.d, dn.d)


def test_temporal_linear_anchor_forecast_is_exact_under_linear_drift():
    p = simulate("drift", 1)
    pred = anchor_linear_forecast(p)
    expected = 2*p.anchors[:, -1]-p.anchors[:, -2]
    np.testing.assert_allclose(pred, expected, rtol=0, atol=1e-14)


def test_separate_training_and_test_lots():
    train, test = simulate("stationary", 0), simulate("stationary", 1)
    assert len(train.d) == len(test.d) == 4096
    assert not np.array_equal(train.d, test.d)
    assert not np.array_equal(train.anchors, test.anchors)


def test_test_targets_do_not_enter_model_predictions():
    train, test = simulate("xD_noise", 0), simulate("xD_noise", 1)
    prediction, info = forecasts(train, test)
    changed, changed_info = forecasts(train, test._replace(target=np.full_like(test.target, np.nan)))
    assert info == changed_info
    assert prediction.keys() == changed.keys()
    for key in prediction:
        np.testing.assert_array_equal(prediction[key], changed[key])


@pytest.mark.parametrize("case", SCENARIOS)
def test_all_scenarios_have_positive_anchors_and_finite_observations(case):
    p = simulate(case, 0)
    assert p.anchors.shape == (4096, 4)
    assert p.outputs.shape == (4096, 4, 2)
    assert p.target.shape == (4096, 2)
    assert np.isfinite(p.d).all() and np.isfinite(p.anchors).all()
    assert np.isfinite(p.outputs).all() and np.isfinite(p.target).all()
    assert np.all(p.anchors > 0)


def test_reference_tables_and_centered_predictions():
    ref = ROOT / "study_c" / "design_artifacts"
    summary = json.loads((ref/"h3b_summary.json").read_text(encoding="utf-8"))
    with (ref/"h3b_metrics.csv").open(encoding="utf-8") as f:
        metrics = list(csv.DictReader(f))
    with (ref/"h3b_contrasts.csv").open(encoding="utf-8") as f:
        contrasts = list(csv.DictReader(f))
    assert len(metrics) == 8*len(SCENARIOS)
    assert len(contrasts) == 8*len(SCENARIOS)
    assert all(len(summary["scenarios"][c]["fit_failures"]["oof_flow"]) == 0
               for c in SCENARIOS)
    assert all(summary["scenarios"][c]["max_abs_test_output_difference_sr_vs_centered"]
               < 3e-8 for c in SCENARIOS)
    scores = {(r["scenario"],r["model"]):float(r["rmse_joint"]) for r in metrics}
    for row in contrasts:
        expected = scores[(row["scenario"],row["first"])]-scores[(row["scenario"],row["second"])]
        assert abs(expected-float(row["delta_rmse"])) < 1e-14
        assert float(row["low"]) <= float(row["high"])
    drift = next(r for r in contrasts if r["scenario"]=="drift"
                 and r["first"]=="flow_anchor_linear" and r["second"]=="flow_frozen")
    assert float(drift["high"]) < 0
    noise = next(r for r in contrasts if r["scenario"]=="output_noise"
                 and r["first"]=="history_flow" and r["second"]=="history_poly3")
    assert float(noise["low"]) < 0 < float(noise["high"])
