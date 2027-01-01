#!/usr/bin/env python3
"""Read-only post hoc audit of H2 r9. Print aggregates only. No download or fit."""
from __future__ import annotations

import argparse
from bisect import bisect_right
from collections import Counter
import hashlib
import json
from pathlib import Path
import sys

ROOT = Path(__file__).resolve().parents[1]
sys.path.insert(0, str(ROOT))
from study_c import run_h2_ltstdb_timed_st as h2  # noqa: E402
from tlog_monolithe_bridge import EXPECTED_MONOLITHE_SHA256  # noqa: E402
import numpy as np  # noqa: E402
import wfdb  # noqa: E402

REFERENCE = ROOT / "study_c/design_artifacts/h2_r9_audit.json"
SUMMARY = ROOT / "study_c/results/h2_ltstdb_timed_st_summary.json"
ENGINE_SHA = "682044886b1660cdca7b10238b0d5c5fdbc794e910bdaf77a5ca6846a2e04a30"
MODELS = ("base", "linear", "tlog")


def verified(path: Path, expected: str) -> bytes:
    if not path.is_file():
        raise ValueError(f"Missing {path.suffix} input. Populate the cache with the H2 runner first.")
    data = path.read_bytes()
    if hashlib.sha256(data).hexdigest() != expected:
        raise ValueError(f"SHA-256 mismatch in {path.suffix} input. Audit stopped.")
    return data


def rate_intervals(samples, notes, n_samples, fs):
    """Reuse the locked union/censoring rules with only rtst markers selected."""
    rate_notes = []
    for raw in notes:
        note = (raw or "").strip()
        match = h2.START_RE.fullmatch(note) or h2.END_RE.fullmatch(note)
        rate_notes.append(note.replace("rtst", "st") if match and match.group(1) else "")
    intervals, _ = h2._parse_st_intervals(samples, rate_notes, n_samples, fs)
    return intervals


def read_cache(cache: Path):
    # The r9 loader can repair its cache over the network. Here every read must
    # succeed offline and a missing or corrupt input must fail without repair.
    if wfdb.__version__ != "7.2.0":
        raise ValueError("Expected wfdb==7.2.0")
    manifest = h2._parse_manifest(verified(cache / "SHA256SUMS.txt", h2.EXPECTED_MANIFEST_SHA))
    names = verified(cache / "RECORDS", h2.EXPECTED_RECORDS_SHA).decode().splitlines()
    if manifest["RECORDS"] != h2.EXPECTED_RECORDS_SHA:
        raise ValueError("Inconsistent RECORDS digest")
    records, rates = [], {}
    for name in names:
        patient = name[:5]
        if patient in rates:
            continue
        files = {ext: verified(cache / (name + ext), manifest[name + ext])
                 for ext in (".hea", ".atr", ".sta")}
        first = files[".hea"].decode(errors="replace").splitlines()[0].split()
        fs, length = float(first[2]), int(first[3])
        samples, types = h2._read_wfdb_atr_pure(files[".atr"])
        ann = wfdb.read_annotations(str(cache / f"{name}.sta"))
        ischemic, _ = h2._parse_st_intervals(ann.sample, ann.aux_note, length, fs)
        rates[patient] = rate_intervals(ann.sample, ann.aux_note, length, fs)
        # Age and sex have no role in the r9 window/feature quality gates.
        records.append(h2.Record(name, patient, name[:2], fs, length, None, "U",
                                 samples, types, ischemic))
    if len(records) != 80:
        raise ValueError("Unexpected first-record cohort size")
    return records, rates


def oracle(times, onsets):
    """Exact patient maximum for the r9 guard, horizon and refractory period."""
    onsets = sorted(onsets)
    eligible = set()
    first = set()
    positive = []
    for t in sorted(times):
        left = bisect_right(onsets, t + h2.GUARD_SECONDS)
        right = bisect_right(onsets, t + h2.HORIZON_SECONDS)
        if left < right:
            eligible.update(range(left, right))
            first.add(left)
            positive.append(t)

    # Non-overlapping target horizons imply one distinct first match per
    # selected positive slot. Negative slots cannot improve this maximum.
    best = [0]
    greedy, next_allowed = 0, -np.inf
    for i, t in enumerate(positive):
        compatible = bisect_right(positive, t - h2.HORIZON_SECONDS, hi=i)
        best.append(max(best[i], 1 + best[compatible]))
        if t >= next_allowed:
            greedy += 1
            next_allowed = t + h2.HORIZON_SECONDS
    if best[-1] != greedy or not best[-1] <= len(first) <= len(eligible):
        raise ValueError("Inconsistent patient-level oracle")
    return Counter(evaluable=len(eligible), distinct_first=len(first), positive_slots=len(positive),
                   exact_dp=best[-1], greedy=greedy)


def history(t, ischemic, rates):
    """Keep the reviewer's endpoint conventions separate from actual overlap."""
    start = t - h2.WINDOW_SECONDS
    return {
        "st_strict": any(a < start < b <= t for a, b, _ in ischemic),
        "st_strict_left_censored": any(not obs and a < start < b <= t for a, b, obs in ischemic),
        "st_positive_duration": any(max(a, start) < min(b, t) for a, b, _ in ischemic),
        "st_positive_duration_left_censored": any(
            not obs and max(a, start) < min(b, t) for a, b, obs in ischemic
        ),
        "rtst_closed": any(a <= t and b >= start for a, b, _ in rates),
        "rtst_positive_duration": any(max(a, start) < min(b, t) for a, b, _ in rates),
        "onset_in_guard": any(obs and t < a <= t + h2.GUARD_SECONDS for a, _, obs in ischemic),
    }


def rr_diagnostics(rr, valid):
    """Compare adjacent retained entries with truly contiguous pairs."""
    indices = np.flatnonzero(valid)
    transition = bool(np.any(valid[:-1] & ~valid[1:]))
    bridge = bool(np.any(np.diff(indices) > 1))
    paired = np.diff(rr)[valid[:-1] & valid[1:]]
    if not len(paired):
        return transition, bridge, None
    contiguous = float(np.sqrt(np.mean(paired ** 2)))
    if contiguous == 0:
        return transition, bridge, None
    joined = float(np.sqrt(np.mean(np.diff(rr[valid]) ** 2)))
    return transition, bridge, (joined - contiguous) / contiguous


def rr_at(record, t):
    lo, hi = np.searchsorted(record.qrs_samples,
                             [(t - h2.WINDOW_SECONDS) * record.fs, t * record.fs])
    types = record.qrs_types[lo:hi]
    rr = np.diff(record.qrs_samples[lo:hi]).astype(float) / record.fs
    valid = (types[:-1] == 1) & (types[1:] == 1) & (rr >= 0.30) & (rr <= 2.00)
    if not np.array_equal(rr[valid], h2._rr_window(record, t)):
        raise ValueError("RR selection differs from r9")
    return rr_diagnostics(rr, valid)


def fold_diagnostics(summary):
    correlations = {}
    for model in MODELS:
        folds = summary["outer_fold_scoring_diagnostics"][model]
        rows = [folds[str(i)] for i in range(h2.OUTER_FOLDS)]
        x = [[r["train_patient_weighted_prevalence"], r["test_window_prevalence"],
              r["test_mean_score"]] for r in rows]
        train, test = np.corrcoef(x, rowvar=False)[:2, 2]
        correlations[model] = {"train_patient_weighted_vs_mean_score": round(float(train), 6),
                               "test_window_vs_mean_score": round(float(test), 6)}
    fits = {}
    for model in ("linear", "tlog"):
        rows = summary["outer_fold_residualizer_diagnostics"][model]
        fits[model] = {(r["outer_fold"], r["stage"], r.get("residual_fold")): r for r in rows}
        if len(fits[model]) != len(rows) or len(rows) != h2.OUTER_FOLDS * (h2.INNER_FOLDS + 1):
            raise ValueError("Incomplete or duplicate residualizer diagnostics")
    if fits["linear"].keys() != fits["tlog"].keys():
        raise ValueError("Unpaired residualizer fits")
    comparison = Counter()
    for key, row in fits["tlog"].items():
        other = fits["linear"][key]
        if any(row[k] != other[k] for k in ("patients", "windows")):
            raise ValueError("Inconsistent training sizes")
        at_bound = abs(row["parameters_s_R_a"][1] - 2.5) <= 1e-8
        if row["R_upper_bound_active"] != at_bound:
            raise ValueError("Inconsistent bound flag")
        for group in ("all", "final" if key[2] is None else "crossfit"):
            comparison[group + "_fits"] += 1
            comparison[group + "_R_at_bound"] += int(at_bound)
            for scale in ("u32", "u64"):
                metric = "training_wrmse_" + scale
                comparison[group + "_tlog_higher_wrmse_" + scale] += int(row[metric] > other[metric])
    return {"pearson_across_five_folds": correlations, "paired_fits": dict(comparison)}


def audit():
    verified(Path(h2.__file__), ENGINE_SHA)
    mono_path = ROOT / "monolithe/Monolithe_2_17_0_Theoreme_Tlog.py"
    verified(mono_path, EXPECTED_MONOLITHE_SHA256)
    records, rates = read_cache(h2.CACHE)
    frame, counts = h2.make_features(records, h2.load_monolithe_module(mono_path))
    summary = json.loads(SUMMARY.read_text(encoding="utf-8"))
    quality = {**counts, **h2.feature_quality_gate(records, frame)}
    if quality != summary["ecg_feature_quality"]:
        raise ValueError("Reconstructed window quality or fold counts differ from H2")
    source = summary["source"]
    if (source["manifest_sha256"] != h2.EXPECTED_MANIFEST_SHA
            or source["records_sha256"] != h2.EXPECTED_RECORDS_SHA
            or source["verified_records"] != len(records)
            or source["verified_target_files"] != 3 * len(records)):
        raise ValueError("H2 summary and LTSTDB cache provenance differ")

    # Feed the true future label to the frozen matcher solely to check that
    # the scheduling bound is attainable under the actual r9 alert rules.
    matched, totals = h2._metric_at_threshold(
        frame.assign(score=frame["y"]), {r.patient: r for r in records},
        {r.patient: 1.0 for r in records},
    )
    schedule = Counter()
    windows, positives = Counter(), Counter()
    for record in records:
        group = frame.loc[frame["patient"] == record.patient]
        onsets = record.event_onsets
        maximum = oracle(group["time_s"], onsets)
        actual = matched.get(record.patient, {"events": 0, "detected": 0})
        if maximum["evaluable"] != actual["events"] or maximum["exact_dp"] != actual["detected"]:
            raise ValueError("The r9 matcher and exact patient oracle disagree")
        schedule.update(maximum)
        schedule["observed_onsets"] += len(onsets)
        for t, y in group[["time_s", "y"]].itertuples(index=False, name=None):
            flags = history(t, record.ischemic_intervals, rates[record.patient])
            hits = sum(t + h2.GUARD_SECONDS < a <= t + h2.HORIZON_SECONDS for a in onsets)
            if bool(hits) != bool(y):
                raise ValueError("H2 label differs from admissible onset rule")
            transition, bridge, change = rr_at(record, t)
            flags.update({
                "multiple_admissible_onsets": hits > 1,
                "rr_valid_to_invalid": transition,
                "rr_nonadjacent_pair": bridge,
                "rmssd_relative_defined": change is not None,
                "rmssd_abs_relative_gt_10pct": change is not None and abs(change) > 0.10,
                "rmssd_increase_gt_10pct": change is not None and change > 0.10,
                "rmssd_decrease_gt_10pct": change is not None and change < -0.10,
            })
            for key, flag in flags.items():
                windows[key] += int(flag)
                positives[key] += int(flag) * y

    schedule["r9_matcher_with_known_labels"] = int(totals["detected"])
    if (totals["false_alarms"] or schedule["evaluable"] != quality["evaluable_events"]
            or schedule["positive_slots"] != quality["valid_positive_windows"]
            or any(summary["metrics"][m]["events"] != schedule["evaluable"] for m in MODELS)):
        raise ValueError("Event or slot denominators disagree")
    return {
        "scope": "H2 r9 retrospective audit, fixed eligibility and matching, no refit",
        "engine_sha256": ENGINE_SHA,
        "source": {k: source[k] for k in ("dataset", "manifest_sha256", "records_sha256",
                                         "verified_records", "verified_target_files", "wfdb_version")},
        "valid_slots": len(frame),
        "positive_slots": int(frame["y"].sum()),
        "patients_with_slots": int(frame["patient"].nunique()),
        "window_counts": {k: {"all": windows[k], "positive": positives[k]} for k in windows},
        "oracle": dict(schedule),
        "summary_diagnostics": fold_diagnostics(summary),
    }


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--check", action="store_true", help="Require equality with the published audit")
    args = parser.parse_args()
    output = json.dumps(audit(), sort_keys=True, indent=2, allow_nan=False)
    if args.check:
        if output + "\n" != REFERENCE.read_text(encoding="utf-8"):
            print(output)
            raise SystemExit("H2 audit differs from the published reference")
        print("H2 AUDIT OK: all aggregate fields match the published reference")
    else:
        print(output)


if __name__ == "__main__":
    main()
