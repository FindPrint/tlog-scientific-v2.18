import numpy as np
import pandas as pd

from study_c.run_h2_ltstdb_timed_st import (
    Record, _bootstrap_primary, _median_lead_minutes, _metric_at_threshold,
    _parse_st_intervals, _predict_residual, _roc_auc,
)


def test_st_interval_parser_preserves_left_and_right_censoring_and_unions_leads():
    samples = np.asarray([100, 200, 300, 400, 500, 600], dtype=np.int64)
    notes = [
        "(st0-51", "(st1-51", "st0-50)", "st1-50)",
        "st2-50)", "(st0-51",
    ]
    intervals, counts = _parse_st_intervals(samples, notes, n_samples=1000, fs=1.0)
    assert intervals == [(0.0, 500.0, False), (600.0, 1000.0, True)]
    assert counts["ischemic_starts"] == 3
    assert counts["ischemic_ends"] == 3
    assert counts["left_censored_ischemic_ends"] == 1
    assert counts["right_censored_ischemic_starts"] == 1


def test_alarm_matching_counts_one_event_and_applies_refractory_period():
    rec = Record(
        record="s20011", patient="s2001", site="s2", fs=1.0, n_samples=10_000,
        age=60.0, sex="M", qrs_samples=np.empty(0, dtype=np.int64),
        qrs_types=np.empty(0, dtype=np.int32),
        ischemic_intervals=[(1200.0, 1500.0, True)],
    )
    frame = pd.DataFrame({
        "patient": ["s2001"] * 4,
        "time_s": [0.0, 900.0, 1800.0, 2700.0],
        "score": [0.9, 0.8, 0.1, 0.95],
    })
    per_patient, totals = _metric_at_threshold(frame, {"s2001": rec}, {"s2001": 0.8})
    assert per_patient["s2001"]["events"] == 1
    assert per_patient["s2001"]["detected"] == 1
    assert per_patient["s2001"]["false_alarms"] == 0
    assert totals["sensitivity"] == 1.0
    assert totals["false_alarms_per_24h"] == 0.0


def test_tlog_residualizer_matches_the_bernoulli_flow_solution():
    frame = pd.DataFrame({
        "D": [1.2, 1.5, 1.8],
        "u16": [0.12, 0.20, 0.31],
        "u32": [0.10, 0.18, 0.25],
        "u64": [0.09, 0.16, 0.22],
    })
    params = np.asarray([0.8, 1.5, 0.5])
    residual = _predict_residual({"kind": "tlog", "params": params}, frame)
    s, R, a = params
    expected = []
    for b in (32.0, 64.0):
        ell = np.log(b / 16.0)
        rows = []
        for D, u16, observed in zip(frame["D"], frame["u16"], frame[f"u{int(b)}"]):
            k = s * (R - D)
            if abs(k) < 1e-10:
                predicted = u16 / (1.0 + a * u16 * ell)
            else:
                z = -k * ell
                denominator = np.exp(z) - (a * u16 / k) * np.expm1(z)
                predicted = u16 / denominator if denominator > 1e-12 else u16
            rows.append(observed - predicted)
        expected.append(rows)
    np.testing.assert_allclose(residual, np.asarray(expected).T, rtol=1e-13, atol=1e-13)


def test_patient_bootstrap_reports_paired_intervals_for_all_h2_metrics():
    patient_metrics = {}
    for model, detected in (("base", [0, 1, 0, 1]), ("linear", [0, 1, 1, 1]), ("tlog", [1, 1, 1, 1])):
        patient_metrics[model] = {}
        for idx, pid in enumerate(("p1", "p2", "p3", "p4")):
            patient_metrics[model][pid] = {
                "events": 1,
                "detected": detected[idx],
                "false_alarms": idx % 2,
                "hours": 12.0,
                "lead_times": [float(600 + idx * 60)] if detected[idx] else [],
            }

    patient_scores = {
        model: {
            "p1": (np.asarray([1]), np.asarray([0.4])),
            "p2": (np.asarray([0]), np.asarray([0.3])),
            "p3": (np.asarray([0]), np.asarray([0.2])),
            "p4": (np.asarray([0]), np.asarray([0.1])),
        }
        for model in ("base", "linear", "tlog")
    }
    result = _bootstrap_primary(patient_metrics, patient_scores)
    assert result["metrics"]["tlog"]["event_sensitivity"] == [1.0, 1.0]
    assert result["metrics"]["tlog"]["false_alarms_per_24h"] == [0.0, 2.0]
    assert result["metrics"]["tlog"]["ppv"] == [0.5, 1.0]
    assert result["metrics"]["tlog"]["median_lead_minutes"][0] > 0
    assert result["delta_event_sensitivity"]["tlog_minus_linear"][0] <= 0.25
    assert result["delta_event_sensitivity"]["tlog_minus_linear"][1] >= 0.25
    assert result["valid_replicates"]["tlog"]["median_lead_minutes"] == 5000
    assert result["valid_replicates"]["tlog"]["window_level_pr_auc_descriptive"] == 5000
    assert result["metrics"]["tlog"]["window_level_pr_auc_descriptive"] == [0.0, 1.0]
    assert result["paired_delta"]["window_level_pr_auc_descriptive"]["tlog_minus_linear"] == [0.0, 0.0]


def test_fold_diagnostics_helpers_report_auc_and_missing_lead_as_nan():
    assert _roc_auc(np.asarray([0, 1, 0, 1]), np.asarray([0.1, 0.8, 0.8, 0.9])) == 0.875
    assert _roc_auc(np.asarray([0, 0]), np.asarray([0.1, 0.8])) is None
    assert _median_lead_minutes({"p1": {"lead_times": [1200.0, 2400.0]}, "p2": {"lead_times": []}}) == 30.0
    assert np.isnan(_median_lead_minutes({"p1": {"lead_times": []}}))
