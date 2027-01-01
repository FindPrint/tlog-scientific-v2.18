"""Synthetic edge cases for the offline H2 audit and the published r9 CSV."""
import csv
from itertools import combinations

import numpy as np
import pytest

from study_c import audit_h2_ltstdb as audit


def test_oracle_uses_open_guard_closed_horizon_and_inclusive_refractory():
    result = audit.oracle([3600, 0], [300, 301, 3600, 3900, 7200, 7201])
    assert result["evaluable"] == 3
    assert result["positive_slots"] == result["distinct_first"] == 2
    assert result["exact_dp"] == result["greedy"] == 2
    assert audit.oracle([0, 3599], [301, 7100])["exact_dp"] == 1
    assert audit.oracle([], [3600])["exact_dp"] == 0
    assert audit.oracle([900], [])["exact_dp"] == 0


def test_oracle_matches_exhaustive_alarm_schedules():
    # Enumerate every subset and actually match onsets, independently of the DP.
    times = range(0, 7201, 900)
    events = [301, 950, 1201, 3600, 4100, 4500, 6300, 7200, 9901]
    best = 0
    for size in range(len(times) + 1):
        for alarms in combinations(times, size):
            if any(b - a < 3600 for a, b in zip(alarms, alarms[1:])):
                continue
            remaining = events.copy()
            for alarm in alarms:
                for event in remaining:
                    if 300 < event - alarm <= 3600:
                        remaining.remove(event)
                        break
            best = max(best, len(events) - len(remaining))
    assert audit.oracle(times, events)["exact_dp"] == best == 3


def test_first_eligible_onset_is_not_always_the_next_onset():
    assert audit.history(1800, [(2100, 2140, True)], [])["onset_in_guard"]
    result = audit.oracle([1800, 2700], [2100, 3100, 3200])
    assert result["positive_slots"] == result["evaluable"] == 2
    assert result["distinct_first"] == result["exact_dp"] == 1


def test_censored_start_and_endpoint_only_contact():
    flags = audit.history(1800, [(0, 100, False)], [(1800, 2000, True)])
    assert flags["st_positive_duration_left_censored"] and not flags["st_strict"]
    assert flags["rtst_closed"] and not flags["rtst_positive_duration"]
    flags = audit.history(2700, [(0, 1000, False)], [(0, 900, False)])
    assert flags["st_strict"] and flags["st_strict_left_censored"]
    assert flags["rtst_closed"] and not flags["rtst_positive_duration"]


def test_rate_union_excludes_ischemic_markers_and_closes_both_edges():
    notes = ["rtst0-20)", "(st0-80", "(rtst0-25", "(rtst1-30", "rtst0-20)", "st0-77)"]
    rates = audit.rate_intervals(np.arange(1, 7), notes, 9, 1)
    assert rates == [(0, 1, False), (3, 9, True)]


def test_rr_terminal_rejection_and_interior_bridge_are_distinct():
    rr = np.array([0.5, 0.75, 1.75, 1.25, 1.5])
    assert audit.rr_diagnostics(rr, np.array([1, 1, 1, 1, 0], bool)) == (True, False, 0.0)
    transition, bridge, change = audit.rr_diagnostics(rr, np.array([1, 1, 0, 1, 1], bool))
    assert transition and bridge
    assert change == pytest.approx(np.sqrt(2) - 1)
    assert audit.rr_diagnostics(rr, np.array([1, 0, 1, 0, 1], bool))[2] is None
    assert audit.rr_diagnostics(np.ones(4), np.ones(4, bool))[2] is None


def test_invalid_cache_fails_before_decoding_without_repair(tmp_path):
    with pytest.raises(ValueError, match="Missing"):
        audit.read_cache(tmp_path)
    manifest = tmp_path / "SHA256SUMS.txt"
    manifest.write_bytes(b"corrupt")
    with pytest.raises(ValueError, match="SHA-256 mismatch"):
        audit.read_cache(tmp_path)
    assert manifest.read_bytes() == b"corrupt"
    assert list(tmp_path.iterdir()) == [manifest]


def test_published_lead_times_have_no_zero_sentinel():
    path = audit.SUMMARY.with_name("h2_ltstdb_timed_st_by_configuration.csv")
    with path.open(encoding="utf-8", newline="") as stream:
        rows = list(csv.DictReader(stream))
    assert len(rows) == 21
    for row in rows:
        lead = row["median_lead_minutes"]
        if int(row["detected_events"]) == 0:
            assert lead == ""
        elif row["configuration"].startswith("outer_fold_"):
            if row["configuration"] == "outer_fold_2":
                assert row["model"] == "tlog"
                assert float(lead) == pytest.approx((1580 + 1704) / 120)
            else:
                assert row["configuration"] == "outer_fold_4"
                assert float(lead) == pytest.approx(2278 / 60)
        else:
            assert 5 < float(lead) <= 60
