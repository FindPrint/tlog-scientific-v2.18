#!/usr/bin/env python3
# -*- coding: utf-8 -*-
"""Reproduce H2 LTSTDB analysis under r5/r6/r7 and the r9 r8-counter-review.

Raw PhysioNet inputs are verified and kept under inputs_stage_b (Git-ignored).
Only aggregate feasibility and model metrics are written under study_c/results.
"""
from __future__ import annotations

import hashlib
import json
import math
import os
import re
import struct
import sys
import time
import urllib.request
from dataclasses import dataclass
from pathlib import Path
from typing import Any

for _key in ("OPENBLAS_NUM_THREADS", "MKL_NUM_THREADS", "OMP_NUM_THREADS", "NUMEXPR_NUM_THREADS"):
    os.environ[_key] = "1"

import numpy as np
import pandas as pd
import scipy
import wfdb
from scipy import optimize
from scipy.special import expit
from scipy.stats import rankdata

ROOT = Path(__file__).resolve().parent.parent
CACHE = ROOT / "inputs_stage_b" / "physionet_stage_b" / "ltstdb"
OUT = ROOT / "study_c" / "results"
BASE_URL = "https://physionet.org/files/ltstdb/1.0.0"
EXPECTED_MANIFEST_SHA = "88b8c6d17451d758defb3355526430d607f0eeccf7fc9bb7dc992cde212c220e"
EXPECTED_RECORDS_SHA = "9b959ea7d31f4b14a28e8271ee4758ace6bcd436a8f044c912cbf232b5ba6ec7"
SEED = 20261231
BOOTSTRAPS = 5000
WINDOW_SECONDS = 30 * 60
GUARD_SECONDS = 5 * 60
HORIZON_SECONDS = 60 * 60
STEP_SECONDS = 15 * 60
MIN_VALID_RR = 1000
SCALES = (2, 4, 8, 16, 32, 64)
OUTER_FOLDS = 5
INNER_FOLDS = 4
MAX_FALSE_ALERTS_PER_24H = 1.0
TLOG_R_UPPER_BOUND = 2.5
TLOG_R_BOUND_TOLERANCE = 1e-8
START_RE = re.compile(r"^\((rt)?st([0-2])(?:[+-]\d+)?$")
END_RE = re.compile(r"^(rt)?st([0-2])(?:[+-]\d+)?\)$")

sys.path.insert(0, str(ROOT / "src"))
from tlog_monolithe_bridge import load_monolithe_module  # noqa: E402


class NonEstimableError(RuntimeError):
    pass


@dataclass
class Record:
    record: str
    patient: str
    site: str
    fs: float
    n_samples: int
    age: float | None
    sex: str
    qrs_samples: np.ndarray
    qrs_types: np.ndarray
    ischemic_intervals: list[tuple[float, float, bool]]

    @property
    def duration_s(self) -> float:
        return self.n_samples / self.fs

    @property
    def event_onsets(self) -> list[float]:
        return [a for a, _b, observed in self.ischemic_intervals if observed]


def sha256(data: bytes) -> str:
    return hashlib.sha256(data).hexdigest()


def _fetch_bytes(url: str, path: Path | None = None, expected: str | None = None) -> bytes:
    if path is not None and path.is_file():
        data = path.read_bytes()
        if expected is None or sha256(data) == expected:
            return data
    for attempt in range(4):
        try:
            request = urllib.request.Request(url, headers={"User-Agent": "TLog-Scientific-H2/2.24.0"})
            with urllib.request.urlopen(request, timeout=60) as response:
                data = response.read()
            if expected is not None and sha256(data) != expected:
                raise RuntimeError(f"SHA-256 mismatch for {url}: {sha256(data)} != {expected}")
            if path is not None:
                path.parent.mkdir(parents=True, exist_ok=True)
                path.write_bytes(data)
            return data
        except Exception as exc:
            if attempt == 3:
                raise RuntimeError(f"Fetch failed for {url}: {exc}") from exc
            time.sleep(0.5 * (attempt + 1))
    raise RuntimeError("unreachable")


def _parse_manifest(raw: bytes) -> dict[str, str]:
    result: dict[str, str] = {}
    for line in raw.decode("utf-8").splitlines():
        parts = line.strip().split()
        if len(parts) == 2:
            result[parts[1]] = parts[0].lower()
    return result


def _read_wfdb_atr_pure(raw: bytes) -> tuple[np.ndarray, np.ndarray]:
    """Decode MIT/WFDB beat annotations; matches the Stage B decoder contract."""
    samples: list[int] = []
    types: list[int] = []
    t = i = 0
    while i + 2 <= len(raw):
        word = struct.unpack_from("<H", raw, i)[0]
        i += 2
        ann, value = word >> 10, word & 0x03FF
        if ann == 0 and value == 0:
            break
        if ann == 59:
            if i + 4 > len(raw):
                raise ValueError("Truncated WFDB SKIP annotation")
            hi, lo = struct.unpack_from("<HH", raw, i)
            i += 4
            delta = (hi << 16) | lo
            if delta >= 0x80000000:
                delta -= 0x100000000
            t += delta
        elif ann in (60, 61, 62):
            continue
        elif ann == 63:
            i += value + (value & 1)
        else:
            t += value
            samples.append(t)
            types.append(ann)
    return np.asarray(samples, dtype=np.int64), np.asarray(types, dtype=np.int32)


def _parse_st_intervals(
    samples: np.ndarray, aux_notes: list[str | None], n_samples: int, fs: float
) -> tuple[list[tuple[float, float, bool]], dict[str, int]]:
    """Return unioned ischemic intervals as (start_s,end_s,onset_observed).

    Left-censored intervals are active from record start but do not contribute a
    target onset. Right-censored intervals retain their observed start and end at
    the record boundary. Unexpected nesting or malformed event markers fail.
    """
    if len(samples) != len(aux_notes):
        raise ValueError("WFDB sample/aux_note length mismatch")
    opened: dict[tuple[bool, int], int] = {}
    intervals: list[tuple[float, float, bool, bool]] = []
    counts = {"ischemic_starts": 0, "ischemic_ends": 0,
              "rate_starts": 0, "rate_ends": 0,
              "left_censored_ischemic_ends": 0, "left_censored_rate_ends": 0,
              "right_censored_ischemic_starts": 0, "right_censored_rate_starts": 0}
    for sample, raw_note in zip(samples, aux_notes):
        note = (raw_note or "").strip()
        match = START_RE.fullmatch(note)
        if match:
            rate = bool(match.group(1))
            lead = int(match.group(2))
            key = (rate, lead)
            if key in opened:
                raise ValueError(f"Unexpected nested ST start on lead {lead}: {note}")
            opened[key] = int(sample)
            counts["rate_starts" if rate else "ischemic_starts"] += 1
            continue
        match = END_RE.fullmatch(note)
        if match:
            rate = bool(match.group(1))
            lead = int(match.group(2))
            key = (rate, lead)
            counts["rate_ends" if rate else "ischemic_ends"] += 1
            if key not in opened:
                counts["left_censored_rate_ends" if rate else "left_censored_ischemic_ends"] += 1
                if not rate:
                    intervals.append((0.0, int(sample) / fs, True, False))
            else:
                begin = opened.pop(key)
                intervals.append((begin / fs, int(sample) / fs, not rate, True))
            continue
        if (note.startswith("(") or note.endswith(")")) and "st" in note.lower():
            raise ValueError(f"Malformed ST episode marker: {note!r}")
    duration_s = n_samples / fs
    for (rate, _lead), begin in opened.items():
        counts["right_censored_rate_starts" if rate else "right_censored_ischemic_starts"] += 1
        if not rate:
            intervals.append((begin / fs, duration_s, True, True))

    ischemic = sorted((a, b, observed) for a, b, is_ischemic, observed in intervals if is_ischemic)
    merged: list[tuple[float, float, bool]] = []
    for start, end, observed in ischemic:
        if merged and start <= merged[-1][1]:
            old_start, old_end, old_observed = merged[-1]
            start_observed = old_observed and (observed if start == old_start else True)
            merged[-1] = (old_start, max(old_end, end), start_observed)
        else:
            merged.append((start, end, observed))
    return merged, counts


def load_records() -> tuple[list[Record], dict[str, Any]]:
    if wfdb.__version__ != "7.2.0":
        raise RuntimeError(f"Expected wfdb==7.2.0, got {wfdb.__version__}")
    CACHE.mkdir(parents=True, exist_ok=True)
    manifest_raw = _fetch_bytes(f"{BASE_URL}/SHA256SUMS.txt", CACHE / "SHA256SUMS.txt")
    manifest_hash = sha256(manifest_raw)
    if manifest_hash != EXPECTED_MANIFEST_SHA:
        raise RuntimeError(f"LTSTDB source manifest changed: {manifest_hash}")
    manifest = _parse_manifest(manifest_raw)
    records_raw = _fetch_bytes(f"{BASE_URL}/RECORDS", CACHE / "RECORDS", manifest["RECORDS"])
    if sha256(records_raw) != EXPECTED_RECORDS_SHA:
        raise RuntimeError("LTSTDB RECORDS source hash differs from the locked plan")
    seen: set[str] = set()
    selected: list[str] = []
    for name in records_raw.decode("utf-8").splitlines():
        patient = name[:5]
        if patient not in seen:
            seen.add(patient)
            selected.append(name)
    if len(selected) != 80:
        raise RuntimeError(f"Expected 80 first-per-patient records, got {len(selected)}")

    patients: list[Record] = []
    source_files: list[dict[str, str | int]] = []
    total_markers = {key: 0 for key in (
        "ischemic_starts", "ischemic_ends", "rate_starts", "rate_ends",
        "left_censored_ischemic_ends", "left_censored_rate_ends",
        "right_censored_ischemic_starts", "right_censored_rate_starts")}
    for name in selected:
        file_bytes: dict[str, bytes] = {}
        for extension in ("hea", "atr", "sta"):
            relative = f"{name}.{extension}"
            expected = manifest[relative]
            file_bytes[extension] = _fetch_bytes(
                f"{BASE_URL}/{relative}", CACHE / relative, expected
            )
            source_files.append({"file": relative, "sha256": expected, "bytes": len(file_bytes[extension])})
        header = file_bytes["hea"].decode("utf-8", errors="replace")
        first = header.splitlines()[0].split()
        fs, n_samples = float(first[2]), int(first[3])
        age_match = re.search(r"(?im)^#Age:\s*(\d+)", header)
        sex_match = re.search(r"(?i)Sex:\s*([MF])", header)
        age = float(age_match.group(1)) if age_match else None
        sex = sex_match.group(1) if sex_match else "U"
        qrs_samples, qrs_types = _read_wfdb_atr_pure(file_bytes["atr"])
        st = wfdb.read_annotations(str(CACHE / f"{name}.sta"))
        intervals, marker_counts = _parse_st_intervals(st.sample, st.aux_note, n_samples, fs)
        for key, value in marker_counts.items():
            total_markers[key] += value
        patients.append(Record(
            record=name, patient=name[:5], site="s2" if name.startswith("s2") else "s3",
            fs=fs, n_samples=n_samples, age=age, sex=sex,
            qrs_samples=qrs_samples, qrs_types=qrs_types,
            ischemic_intervals=intervals,
        ))
    meta = {
        "dataset": "PhysioNet LTSTDB 1.0.0",
        "manifest_sha256": manifest_hash,
        "records_sha256": sha256(records_raw),
        "wfdb_version": wfdb.__version__,
        "python_version": f"{sys.version_info.major}.{sys.version_info.minor}",
        "records_selected": len(patients),
        "input_file_count": len(source_files),
        "input_files": source_files,
        "lead_annotation_markers": total_markers,
    }
    return patients, meta


def _potential_schedule(record: Record) -> list[tuple[float, int]]:
    starts = [a for a, _b, observed in record.ischemic_intervals if observed]
    result: list[tuple[float, int]] = []
    t = float(WINDOW_SECONDS)
    while t <= record.duration_s - HORIZON_SECONDS + 1e-9:
        active = any(a <= t <= b for a, b, _obs in record.ischemic_intervals)
        recent = any(t - WINDOW_SECONDS <= onset <= t for onset in starts)
        if not active and not recent:
            y = int(any(t + GUARD_SECONDS < onset <= t + HORIZON_SECONDS for onset in starts))
            result.append((t, y))
        t += STEP_SECONDS
    return result


def feasibility_summary(records: list[Record], source: dict[str, Any]) -> dict[str, Any]:
    schedules = {r.patient: _potential_schedule(r) for r in records}
    positive_patients = sum(bool(r.event_onsets) for r in records)
    negative_patients = len(records) - positive_patients
    event_count = sum(len(r.event_onsets) for r in records)
    positive_windows = sum(y for rows in schedules.values() for _t, y in rows)
    negative_windows = sum(1 - y for rows in schedules.values() for _t, y in rows)
    fold_rows: list[dict[str, int]] = []
    for fold in range(OUTER_FOLDS):
        members = [r for r in records if _fold(r.patient, "TLOG-H2-v1|", OUTER_FOLDS) == fold]
        fold_rows.append({"fold": fold, "patients": len(members),
                          "positive_patients": sum(bool(r.event_onsets) for r in members),
                          "events": sum(len(r.event_onsets) for r in members)})
    eligible_hours = (positive_windows + negative_windows) * STEP_SECONDS / 3600.0
    stops = []
    if positive_patients < 30: stops.append("positive_patients_lt_30")
    if negative_patients < 15: stops.append("negative_patients_lt_15")
    if event_count < 100: stops.append("combined_onsets_lt_100")
    if eligible_hours < 500: stops.append("potential_eligible_hours_lt_500")
    if any(row["positive_patients"] == 0 for row in fold_rows): stops.append("outer_fold_without_positive_patient")
    return {
        "status": "GO_TO_ECG_QUALITY_GATE" if not stops else "NO_GO_BEFORE_FEATURES",
        "patients_positive": positive_patients,
        "patients_without_event": negative_patients,
        "combined_observed_ischemic_onsets": event_count,
        "potential_positive_windows": positive_windows,
        "potential_negative_windows": negative_windows,
        "potential_excluded_windows": sum(
            max(0, math.floor((r.duration_s - HORIZON_SECONDS - WINDOW_SECONDS) / STEP_SECONDS) + 1)
            - len(schedules[r.patient]) for r in records
        ),
        "potential_eligible_patient_hours": round(eligible_hours, 6),
        "outer_folds": fold_rows,
        "stop_conditions": stops,
        "source": source,
    }


def _rr_window(record: Record, t: float) -> np.ndarray:
    low = int((t - WINDOW_SECONDS) * record.fs)
    high = int(t * record.fs)
    left = int(np.searchsorted(record.qrs_samples, low, side="left"))
    right = int(np.searchsorted(record.qrs_samples, high, side="left"))
    samples = record.qrs_samples[left:right]
    types = record.qrs_types[left:right]
    if len(samples) < 2:
        return np.empty(0, dtype=float)
    rr = np.diff(samples).astype(float) / record.fs
    valid = (types[:-1] == 1) & (types[1:] == 1) & (rr >= 0.30) & (rr <= 2.00)
    return rr[valid]


def _multiscale_u(rr: np.ndarray) -> dict[int, float]:
    sd0 = float(np.std(rr, ddof=0)) + 1e-6
    out: dict[int, float] = {}
    for b in SCALES:
        m = len(rr) // b
        if m < 8:
            out[b] = float("nan")
            continue
        block_means = rr[:m * b].reshape(m, b).mean(axis=1)
        out[b] = float(np.std(np.diff(block_means), ddof=0) / sd0)
    return out


def make_features(records: list[Record], mono: Any) -> tuple[pd.DataFrame, dict[str, int]]:
    rows: list[dict[str, Any]] = []
    counts = {"potential_slots": 0, "valid_slots": 0, "rr_below_minimum": 0,
              "invalid_hfd_or_scale": 0, "positive_valid_slots": 0, "negative_valid_slots": 0}
    for record in records:
        starts = record.event_onsets
        for t, y in _potential_schedule(record):
            counts["potential_slots"] += 1
            rr = _rr_window(record, t)
            if len(rr) < MIN_VALID_RR:
                counts["rr_below_minimum"] += 1
                continue
            D = mono.higuchi_fd(rr)
            scale = _multiscale_u(rr)
            if D is None or not math.isfinite(float(D)) or any(not math.isfinite(scale[b]) for b in SCALES):
                counts["invalid_hfd_or_scale"] += 1
                continue
            differences = np.diff(rr)
            age_missing = record.age is None
            rows.append({
                "patient": record.patient, "record": record.record, "site": record.site,
                "time_s": t, "y": int(y), "age": np.nan if age_missing else float(record.age),
                "age_missing": int(age_missing), "sex": record.sex,
                "hr_mean": 60.0 / float(np.mean(rr)), "sdnn": float(np.std(rr, ddof=1)),
                "rmssd": float(np.sqrt(np.mean(differences ** 2))) if len(differences) else 0.0,
                "pnn50": float(np.mean(np.abs(differences) > 0.05)) if len(differences) else 0.0,
                "D": float(D), "u16": scale[16], "u32": scale[32], "u64": scale[64],
                "n_rr": int(len(rr)),
            })
            counts["valid_slots"] += 1
            counts["positive_valid_slots" if y else "negative_valid_slots"] += 1
    frame = pd.DataFrame(rows)
    if not frame.empty:
        frame = frame.sort_values(["patient", "time_s"]).reset_index(drop=True)
    return frame, counts


def feature_quality_gate(records: list[Record], frame: pd.DataFrame) -> dict[str, Any]:
    by_patient = {str(pid): part["time_s"].to_numpy(float)
                  for pid, part in frame.groupby("patient", sort=True)} if not frame.empty else {}
    patient_events: dict[str, int] = {}
    fold_rows = []
    for record in records:
        times = by_patient.get(record.patient, np.empty(0, dtype=float))
        evaluable = sum(
            int(np.any((times + GUARD_SECONDS < onset) & (onset <= times + HORIZON_SECONDS)))
            for onset in record.event_onsets
        )
        patient_events[record.patient] = evaluable
    for fold in range(OUTER_FOLDS):
        members = [r for r in records if _fold(r.patient, "TLOG-H2-v1|", OUTER_FOLDS) == fold]
        fold_rows.append({
            "fold": fold,
            "patients_with_evaluable_event": sum(patient_events[r.patient] > 0 for r in members),
            "patients_without_record_event": sum(not r.event_onsets and len(by_patient.get(r.patient, [])) > 0 for r in members),
            "evaluable_events": sum(patient_events[r.patient] for r in members),
        })
    positive_patients = sum(value > 0 for value in patient_events.values())
    negative_patients = sum(not r.event_onsets and len(by_patient.get(r.patient, [])) > 0 for r in records)
    event_count = sum(patient_events.values())
    eligible_hours = len(frame) * STEP_SECONDS / 3600.0
    stops = []
    if positive_patients < 30: stops.append("quality_positive_patients_lt_30")
    if negative_patients < 15: stops.append("quality_negative_patients_lt_15")
    if event_count < 100: stops.append("quality_evaluable_events_lt_100")
    if eligible_hours < 500: stops.append("quality_eligible_hours_lt_500")
    if any(row["patients_with_evaluable_event"] == 0 for row in fold_rows):
        stops.append("quality_outer_fold_without_positive_patient")
    return {
        "status": "GO_TO_MODEL_FITTING" if not stops else "NO_GO_AFTER_ECG_QUALITY_GATE",
        "patients_with_evaluable_events": positive_patients,
        "patients_without_record_event_with_valid_windows": negative_patients,
        "evaluable_events": event_count,
        "valid_positive_windows": int(frame["y"].sum()) if not frame.empty else 0,
        "valid_negative_windows": int(len(frame) - int(frame["y"].sum())) if not frame.empty else 0,
        "valid_patient_hours": round(eligible_hours, 6),
        "outer_folds": fold_rows,
        "stop_conditions": stops,
    }


def _fold(patient: str, prefix: str, n: int) -> int:
    digest = hashlib.sha256((prefix + patient).encode("utf-8")).hexdigest()
    return int(digest[:8], 16) % n


def _patient_weights(frame: pd.DataFrame) -> np.ndarray:
    counts = frame.groupby("patient")["patient"].transform("count").to_numpy(float)
    return 1.0 / counts


def _fit_residualizer(
    frame: pd.DataFrame,
    kind: str,
    diagnostics: list[dict[str, Any]] | None = None,
    context: dict[str, Any] | None = None,
) -> dict[str, Any]:
    if frame["patient"].nunique() < 3:
        raise NonEstimableError(f"Too few patients for {kind} residualizer")
    X = frame[["D", "u16"]].to_numpy(float)
    Y = frame[["u32", "u64"]].to_numpy(float)
    sw = _patient_weights(frame)
    if kind == "linear":
        design = np.column_stack([np.ones(len(frame)), X])
        beta, *_ = np.linalg.lstsq(design * np.sqrt(sw)[:, None], Y * np.sqrt(sw)[:, None], rcond=None)
        model = {"kind": kind, "beta": beta}
        if diagnostics is not None:
            residuals = _predict_residual(model, frame)
            wrmse = np.sqrt(np.sum(sw[:, None] * residuals ** 2, axis=0) / np.sum(sw))
            diagnostics.append({
                **(context or {}), "kind": kind,
                "patients": int(frame["patient"].nunique()), "windows": int(len(frame)),
                "training_wrmse_u32": float(wrmse[0]), "training_wrmse_u64": float(wrmse[1]),
            })
        return model
    if kind != "tlog":
        raise ValueError(kind)

    def residual(theta: np.ndarray) -> np.ndarray:
        s, R, a = theta
        k = s * (R - X[:, 0])
        values = []
        for j, b in enumerate((32.0, 64.0)):
            ell = math.log(b / 16.0)
            z = -k * ell
            small = np.abs(k) < 1e-10
            pred = np.empty(len(X), dtype=float)
            pred[small] = X[small, 1] / (1.0 + a * X[small, 1] * ell)
            denom = np.exp(z[~small]) - (a * X[~small, 1] / k[~small]) * np.expm1(z[~small])
            good = denom > 1e-12
            pred[~small] = np.nan
            pred_idx = np.flatnonzero(~small)
            pred[pred_idx[good]] = X[pred_idx[good], 1] / denom[good]
            bad = ~np.isfinite(pred)
            pred[bad] = X[bad, 1]
            values.extend(((pred - Y[:, j]) * np.sqrt(sw)).tolist())
        return np.asarray(values, dtype=float)

    fit = optimize.least_squares(
        residual, x0=np.array([0.8, 1.5, 0.5]),
        bounds=(np.array([0.001, 1.0, 0.0001]), np.array([5.0, TLOG_R_UPPER_BOUND, 20.0])),
        max_nfev=400,
    )
    if not fit.success or not np.all(np.isfinite(fit.x)):
        raise NonEstimableError(f"TLog residualizer failed: {fit.message}")
    model = {"kind": kind, "params": fit.x}
    if diagnostics is not None:
        residuals = _predict_residual(model, frame)
        wrmse = np.sqrt(np.sum(sw[:, None] * residuals ** 2, axis=0) / np.sum(sw))
        diagnostics.append({
            **(context or {}), "kind": kind,
            "patients": int(frame["patient"].nunique()), "windows": int(len(frame)),
            "parameters_s_R_a": [float(value) for value in fit.x],
            "R_upper_bound": TLOG_R_UPPER_BOUND,
            "R_upper_bound_tolerance": TLOG_R_BOUND_TOLERANCE,
            "R_upper_bound_active": bool(abs(TLOG_R_UPPER_BOUND - fit.x[1]) <= TLOG_R_BOUND_TOLERANCE),
            "training_wrmse_u32": float(wrmse[0]), "training_wrmse_u64": float(wrmse[1]),
            "optimizer_cost": float(fit.cost), "optimizer_optimality": float(fit.optimality),
        })
    return model


def _predict_residual(model: dict[str, Any], frame: pd.DataFrame) -> np.ndarray:
    X = frame[["D", "u16"]].to_numpy(float)
    Y = frame[["u32", "u64"]].to_numpy(float)
    if model["kind"] == "linear":
        pred = np.column_stack([np.ones(len(frame)), X]) @ model["beta"]
    else:
        s, R, a = model["params"]
        k = s * (R - X[:, 0])
        pred = np.empty_like(Y)
        for j, b in enumerate((32.0, 64.0)):
            ell = math.log(b / 16.0)
            z = -k * ell
            small = np.abs(k) < 1e-10
            pred[small, j] = X[small, 1] / (1.0 + a * X[small, 1] * ell)
            denom = np.exp(z[~small]) - (a * X[~small, 1] / k[~small]) * np.expm1(z[~small])
            indices = np.flatnonzero(~small)
            good = denom > 1e-12
            pred[indices[good], j] = X[indices[good], 1] / denom[good]
            pred[indices[~good], j] = X[indices[~good], 1]
    return Y - pred


def _crossfit_residuals(
    frame: pd.DataFrame,
    kind: str,
    diagnostics: list[dict[str, Any]] | None = None,
    context: dict[str, Any] | None = None,
) -> np.ndarray:
    result = np.full((len(frame), 2), np.nan, dtype=float)
    folds = np.asarray([_fold(str(p), "TLOG-H2-RESID-v1|", INNER_FOLDS) for p in frame["patient"]])
    for fold in range(INNER_FOLDS):
        valid = folds == fold
        train = ~valid
        if not np.any(valid):
            continue
        if frame.loc[train, "patient"].nunique() < 3:
            raise NonEstimableError(f"Residual cross-fit {kind} has too few training patients")
        fit_context = {**(context or {}), "stage": "residual_crossfit", "residual_fold": fold}
        model = _fit_residualizer(frame.loc[train], kind, diagnostics, fit_context if diagnostics is not None else None)
        result[valid] = _predict_residual(model, frame.loc[valid])
    if not np.all(np.isfinite(result)):
        raise NonEstimableError(f"Missing cross-fitted residuals for {kind}")
    return result


def _base_features(train: pd.DataFrame, evaluate: pd.DataFrame) -> tuple[np.ndarray, np.ndarray]:
    age_median = float(train["age"].median())
    if not math.isfinite(age_median):
        raise NonEstimableError("No training age values for median imputation")

    def matrix(frame: pd.DataFrame) -> np.ndarray:
        age = frame["age"].fillna(age_median).to_numpy(float)
        sex = frame["sex"].to_numpy(str)
        return np.column_stack([
            age, frame["age_missing"].to_numpy(float),
            (sex == "M").astype(float), (sex == "U").astype(float),
            frame[["hr_mean", "sdnn", "rmssd", "pnn50"]].to_numpy(float),
        ])
    return matrix(train), matrix(evaluate)


def _design_matrices(
    train: pd.DataFrame,
    evaluate: pd.DataFrame,
    kind: str,
    diagnostics: list[dict[str, Any]] | None = None,
    context: dict[str, Any] | None = None,
) -> tuple[np.ndarray, np.ndarray]:
    base_train, base_eval = _base_features(train, evaluate)
    if kind == "base":
        return base_train, base_eval
    train_resid = _crossfit_residuals(train, kind, diagnostics, context)
    eval_context = {**(context or {}), "stage": "outer_training_fit_for_evaluation"}
    eval_model = _fit_residualizer(train, kind, diagnostics, eval_context if diagnostics is not None else None)
    eval_resid = _predict_residual(eval_model, evaluate)
    return np.column_stack([base_train, train_resid]), np.column_stack([base_eval, eval_resid])


def _fit_weighted_logistic(X: np.ndarray, y: np.ndarray, patients: np.ndarray) -> tuple[np.ndarray, float, np.ndarray, np.ndarray]:
    if len(np.unique(y)) < 2:
        raise NonEstimableError("Training fold has only one class")
    _, inverse, counts = np.unique(patients, return_inverse=True, return_counts=True)
    sw = 1.0 / counts[inverse]
    sw_sum = float(sw.sum())
    mu = np.sum(X * sw[:, None], axis=0) / sw_sum
    sd = np.sqrt(np.sum(((X - mu) ** 2) * sw[:, None], axis=0) / sw_sum)
    sd = np.where(sd < 1e-12, 1.0, sd)
    Xs = (X - mu) / sd
    n_features = Xs.shape[1]

    def objective(params: np.ndarray) -> tuple[float, np.ndarray]:
        coef, intercept = params[:n_features], params[n_features]
        z = Xs @ coef + intercept
        p = expit(np.clip(z, -35.0, 35.0))
        loss = float(np.sum(sw * (np.logaddexp(0.0, z) - y * z)) + 0.5 * np.dot(coef, coef))
        error = sw * (p - y)
        grad = np.concatenate([Xs.T @ error + coef, [float(error.sum())]])
        return loss, grad

    fit = optimize.minimize(objective, np.zeros(n_features + 1), jac=True, method="L-BFGS-B")
    if not fit.success or not np.all(np.isfinite(fit.x)):
        raise NonEstimableError(f"Logistic fit failed: {fit.message}")
    return fit.x[:n_features], float(fit.x[n_features]), mu, sd


def _predict_logistic(X: np.ndarray, fit: tuple[np.ndarray, float, np.ndarray, np.ndarray]) -> np.ndarray:
    coef, intercept, mu, sd = fit
    return expit(np.clip(((X - mu) / sd) @ coef + intercept, -35.0, 35.0))


def _event_context(frame: pd.DataFrame, records: dict[str, Record]) -> dict[str, dict[str, Any]]:
    result: dict[str, dict[str, Any]] = {}
    for patient, part in frame.groupby("patient", sort=True):
        times = part["time_s"].to_numpy(float)
        scores = part["score"].to_numpy(float) if "score" in part else None
        record = records[str(patient)]
        eligible_events = [
            onset for onset in record.event_onsets
            if np.any((times + GUARD_SECONDS < onset) & (onset <= times + HORIZON_SECONDS))
        ]
        result[str(patient)] = {"times": times, "scores": scores, "events": eligible_events,
                                "hours": len(times) * STEP_SECONDS / 3600.0}
    return result


def _metric_at_threshold(
    frame: pd.DataFrame, records: dict[str, Record], thresholds: dict[str, float],
    context: dict[str, dict[str, Any]] | None = None,
) -> tuple[dict[str, dict[str, Any]], dict[str, float]]:
    if context is None:
        context = _event_context(frame, records)
    per_patient: dict[str, dict[str, Any]] = {}
    all_leads: list[float] = []
    for patient, patient_context in context.items():
        threshold = thresholds[patient]
        times = patient_context["times"]
        scores = patient_context["scores"]
        alarms: list[float] = []
        next_allowed = -float("inf")
        for t, score in zip(times, scores):
            if score >= threshold and t >= next_allowed:
                alarms.append(float(t))
                next_allowed = float(t) + HORIZON_SECONDS
        events = patient_context["events"]
        detected: set[int] = set()
        false_alarms = 0
        leads: list[float] = []
        for alarm in alarms:
            candidates = [i for i, onset in enumerate(events)
                          if i not in detected and alarm + GUARD_SECONDS < onset <= alarm + HORIZON_SECONDS]
            if candidates:
                event_idx = candidates[0]
                detected.add(event_idx)
                leads.append(events[event_idx] - alarm)
            else:
                false_alarms += 1
        all_leads.extend(leads)
        per_patient[patient] = {
            "events": len(events), "detected": len(detected), "false_alarms": false_alarms,
            "hours": float(patient_context["hours"]), "lead_times": leads,
        }
    totals = {
        "events": float(sum(v["events"] for v in per_patient.values())),
        "detected": float(sum(v["detected"] for v in per_patient.values())),
        "false_alarms": float(sum(v["false_alarms"] for v in per_patient.values())),
        "hours": float(sum(v["hours"] for v in per_patient.values())),
    }
    totals["sensitivity"] = totals["detected"] / totals["events"] if totals["events"] else 0.0
    totals["false_alarms_per_24h"] = totals["false_alarms"] / totals["hours"] * 24.0 if totals["hours"] else 0.0
    totals["ppv"] = totals["detected"] / (totals["detected"] + totals["false_alarms"]) if totals["detected"] + totals["false_alarms"] else 0.0
    totals["median_lead_minutes"] = float(np.median(all_leads) / 60.0) if all_leads else 0.0
    return per_patient, totals


def _select_threshold(frame: pd.DataFrame, records: dict[str, Record]) -> tuple[float, dict[str, float]]:
    patients = frame["patient"].astype(str).unique().tolist()
    context = _event_context(frame, records)
    best_threshold = float("inf")
    best_sensitivity = -1.0
    candidates = np.unique(frame["score"].to_numpy(float))
    for threshold in np.r_[candidates[::-1], np.inf]:
        _per_patient, totals = _metric_at_threshold(
            frame, records, {p: float(threshold) for p in patients}, context
        )
        if totals["false_alarms_per_24h"] <= MAX_FALSE_ALERTS_PER_24H + 1e-12:
            sensitivity = totals["sensitivity"]
            if sensitivity > best_sensitivity + 1e-12 or (
                abs(sensitivity - best_sensitivity) <= 1e-12 and threshold > best_threshold
            ):
                best_threshold = float(threshold)
                best_sensitivity = sensitivity
    return best_threshold, {"inner_sensitivity": best_sensitivity}


def _average_precision(y: np.ndarray, score: np.ndarray) -> float:
    y = np.asarray(y, dtype=int)
    score = np.asarray(score, dtype=float)
    positives = int(y.sum())
    if positives == 0:
        return 0.0
    order = np.argsort(-score, kind="mergesort")
    ys = y[order]
    cumulative = np.cumsum(ys)
    ranks = np.arange(1, len(y) + 1)
    precision = cumulative / ranks
    return float(np.sum(precision * ys) / positives)


def _roc_auc(y: np.ndarray, score: np.ndarray) -> float | None:
    """Unweighted Mann–Whitney ROC AUC, with average ranks for tied scores."""
    y = np.asarray(y, dtype=int)
    score = np.asarray(score, dtype=float)
    positives = int(y.sum())
    negatives = int(len(y) - positives)
    if positives == 0 or negatives == 0:
        return None
    ranks = rankdata(score, method="average")
    return float((np.sum(ranks[y == 1]) - positives * (positives + 1) / 2.0) / (positives * negatives))


def _median_lead_minutes(patient_metrics: dict[str, dict[str, Any]]) -> float:
    leads = [lead for metrics in patient_metrics.values() for lead in metrics["lead_times"]]
    return float(np.median(leads) / 60.0) if leads else float("nan")


def _weighted_window_prevalence(frame: pd.DataFrame) -> float:
    weights = _patient_weights(frame)
    return float(np.average(frame["y"].to_numpy(dtype=float), weights=weights))


def _bootstrap_primary(
    patient_metrics: dict[str, dict[str, dict[str, Any]]],
    patient_scores: dict[str, dict[str, tuple[np.ndarray, np.ndarray]]] | None = None,
) -> dict[str, Any]:
    ids = sorted(patient_metrics["tlog"])
    rng = np.random.default_rng(SEED)
    metric_names = (
        "event_sensitivity", "false_alarms_per_24h", "ppv", "median_lead_minutes",
        "window_level_pr_auc_descriptive",
    )
    values = {
        model: {metric: [] for metric in metric_names}
        for model in ("base", "linear", "tlog")
    }
    delta_names = ("tlog_minus_linear", "tlog_minus_base")
    deltas = {metric: {name: [] for name in delta_names} for metric in metric_names}
    for _ in range(BOOTSTRAPS):
        sampled = rng.choice(ids, size=len(ids), replace=True).tolist()
        sampled_metrics: dict[str, dict[str, float]] = {}
        for model in ("base", "linear", "tlog"):
            rows = [patient_metrics[model][pid] for pid in sampled]
            events = sum(row["events"] for row in rows)
            detected = sum(row["detected"] for row in rows)
            false_alarms = sum(row["false_alarms"] for row in rows)
            hours = sum(row["hours"] for row in rows)
            lead_times = [lead for row in rows for lead in row["lead_times"]]
            current = {
                "event_sensitivity": detected / events if events else float("nan"),
                "false_alarms_per_24h": false_alarms / hours * 24.0 if hours else float("nan"),
                "ppv": detected / (detected + false_alarms) if detected + false_alarms else float("nan"),
                "median_lead_minutes": float(np.median(lead_times) / 60.0) if lead_times else float("nan"),
            }
            if patient_scores is not None:
                sampled_y = np.concatenate([patient_scores[model][pid][0] for pid in sampled])
                sampled_score = np.concatenate([patient_scores[model][pid][1] for pid in sampled])
                current["window_level_pr_auc_descriptive"] = _average_precision(sampled_y, sampled_score)
            sampled_metrics[model] = current
            for metric, value in current.items():
                values[model][metric].append(value)
        for metric in metric_names:
            for comparison, reference in (("tlog_minus_linear", "linear"), ("tlog_minus_base", "base")):
                target_value = sampled_metrics["tlog"].get(metric, float("nan"))
                reference_value = sampled_metrics[reference].get(metric, float("nan"))
                deltas[metric][comparison].append(target_value - reference_value)

    def interval(samples: list[float]) -> tuple[list[float], int]:
        finite = np.asarray(samples, dtype=float)
        finite = finite[np.isfinite(finite)]
        if finite.size == 0:
            return [float("nan"), float("nan")], 0
        return [float(np.quantile(finite, 0.025)), float(np.quantile(finite, 0.975))], int(finite.size)

    cis: dict[str, Any] = {
        "metrics": {}, "valid_replicates": {}, "paired_delta": {},
        "delta_event_sensitivity": {},
    }
    for model, model_values in values.items():
        cis["metrics"][model] = {}
        cis["valid_replicates"][model] = {}
        for metric, samples in model_values.items():
            ci, valid = interval(samples)
            cis["metrics"][model][metric] = ci
            cis["valid_replicates"][model][metric] = valid
    for metric, comparisons in deltas.items():
        cis["paired_delta"][metric] = {}
        for name, samples in comparisons.items():
            ci, valid = interval(samples)
            cis["paired_delta"][metric][name] = ci
            cis["valid_replicates"][f"delta_{metric}_{name}"] = valid
    cis["delta_event_sensitivity"] = cis["paired_delta"]["event_sensitivity"]
    return cis


def _run_cv(frame: pd.DataFrame, records: list[Record]) -> tuple[dict[str, Any], pd.DataFrame]:
    record_map = {r.patient: r for r in records}
    frame = frame.copy().reset_index(drop=True)
    frame["outer_fold"] = [
        _fold(str(pid), "TLOG-H2-v1|", OUTER_FOLDS) for pid in frame["patient"]
    ]
    models = ("base", "linear", "tlog")
    scored: dict[str, list[pd.DataFrame]] = {m: [] for m in models}
    thresholds_by_fold: dict[str, dict[int, float]] = {m: {} for m in models}
    inner_diagnostics: dict[str, dict[int, dict[str, float]]] = {m: {} for m in models}
    residualizer_diagnostics: dict[str, list[dict[str, Any]]] = {m: [] for m in models}

    for outer in range(OUTER_FOLDS):
        outer_train = frame[frame["outer_fold"] != outer].reset_index(drop=True)
        outer_test = frame[frame["outer_fold"] == outer].reset_index(drop=True)
        if outer_train.empty or outer_test.empty:
            raise NonEstimableError(f"Empty outer fold {outer}")
        inner_scores: dict[str, list[pd.DataFrame]] = {m: [] for m in models}
        inner_ids = {
            pid: _fold(str(pid), "TLOG-H2-INNER-v1|", INNER_FOLDS)
            for pid in outer_train["patient"].astype(str).unique()
        }
        for inner in range(INNER_FOLDS):
            inner_valid = outer_train["patient"].astype(str).map(inner_ids).to_numpy() == inner
            if not np.any(inner_valid):
                continue
            tr = outer_train.loc[~inner_valid].reset_index(drop=True)
            va = outer_train.loc[inner_valid].reset_index(drop=True)
            for model in models:
                Xtr, Xva = _design_matrices(tr, va, model)
                fit = _fit_weighted_logistic(Xtr, tr["y"].to_numpy(int), tr["patient"].to_numpy(str))
                pred = _predict_logistic(Xva, fit)
                scored_part = va[["patient", "site", "time_s", "y"]].copy()
                scored_part["score"] = pred
                inner_scores[model].append(scored_part)

        outer_record_map = {pid: record_map[pid] for pid in outer_train["patient"].astype(str).unique()}
        for model in models:
            if not inner_scores[model]:
                raise NonEstimableError(f"No inner predictions for {model}, outer fold {outer}")
            inner_oof = pd.concat(inner_scores[model], ignore_index=True)
            threshold, diagnostics = _select_threshold(inner_oof, outer_record_map)
            thresholds_by_fold[model][outer] = threshold
            inner_diagnostics[model][outer] = diagnostics
            fit_context = {"outer_fold": outer, "model": model}
            Xtr, Xte = _design_matrices(
                outer_train, outer_test, model,
                diagnostics=residualizer_diagnostics[model], context=fit_context,
            )
            fit = _fit_weighted_logistic(Xtr, outer_train["y"].to_numpy(int), outer_train["patient"].to_numpy(str))
            pred = _predict_logistic(Xte, fit)
            scored_part = outer_test[["patient", "site", "time_s", "y"]].copy()
            scored_part["score"] = pred
            scored_part["outer_fold"] = outer
            scored[model].append(scored_part)

    all_scores = {m: pd.concat(scored[m], ignore_index=True).sort_values(["patient", "time_s"]).reset_index(drop=True)
                  for m in models}
    patient_metrics: dict[str, dict[str, dict[str, Any]]] = {}
    aggregate: dict[str, Any] = {}
    score_rows = []
    for model in models:
        score_frame = all_scores[model]
        patient_thresholds = {
            pid: thresholds_by_fold[model][_fold(pid, "TLOG-H2-v1|", OUTER_FOLDS)]
            for pid in score_frame["patient"].astype(str).unique()
        }
        pm, totals = _metric_at_threshold(score_frame, record_map, patient_thresholds)
        patient_metrics[model] = pm
        totals["window_level_pr_auc_descriptive"] = _average_precision(
            score_frame["y"].to_numpy(int), score_frame["score"].to_numpy(float)
        )
        totals["patients_scored"] = int(score_frame["patient"].nunique())
        aggregate[model] = totals
        for site in ("s2", "s3"):
            sub = score_frame[score_frame["site"] == site]
            ids = set(sub["patient"].astype(str))
            pm_site = {pid: pm[pid] for pid in ids if pid in pm}
            events = sum(x["events"] for x in pm_site.values())
            detected = sum(x["detected"] for x in pm_site.values())
            fp = sum(x["false_alarms"] for x in pm_site.values())
            hours = sum(x["hours"] for x in pm_site.values())
            score_rows.append({
                "model": model, "configuration": site, "patients": len(ids),
                "evaluable_events": events, "detected_events": detected,
                "event_sensitivity": detected / events if events else 0.0,
                "false_alarms": fp, "eligible_patient_hours": hours,
                "false_alarms_per_24h": fp / hours * 24.0 if hours else 0.0,
                "ppv": detected / (detected + fp) if detected + fp else 0.0,
                "median_lead_minutes": _median_lead_minutes(pm_site),
                "window_level_pr_auc_descriptive": _average_precision(
                    sub["y"].to_numpy(int), sub["score"].to_numpy(float)
                ),
            })
        for fold in range(OUTER_FOLDS):
            sub = score_frame[score_frame["outer_fold"] == fold]
            ids = set(sub["patient"].astype(str))
            mfold = {pid: pm[pid] for pid in ids}
            events = sum(x["events"] for x in mfold.values())
            detected = sum(x["detected"] for x in mfold.values())
            fp = sum(x["false_alarms"] for x in mfold.values())
            hours = sum(x["hours"] for x in mfold.values())
            score_rows.append({
                "model": model, "configuration": f"outer_fold_{fold}", "patients": len(ids),
                "evaluable_events": events, "detected_events": detected,
                "event_sensitivity": detected / events if events else 0.0,
                "false_alarms": fp, "eligible_patient_hours": hours,
                "false_alarms_per_24h": fp / hours * 24.0 if hours else 0.0,
                "ppv": detected / (detected + fp) if detected + fp else 0.0,
                "median_lead_minutes": _median_lead_minutes(mfold),
                "window_level_pr_auc_descriptive": _average_precision(
                    sub["y"].to_numpy(int), sub["score"].to_numpy(float)
                ),
            })

    bootstrap_scores = {
        model: {
            str(pid): (
                group["y"].to_numpy(dtype=int), group["score"].to_numpy(dtype=float)
            )
            for pid, group in score_frame.groupby("patient", sort=False)
        }
        for model, score_frame in all_scores.items()
    }
    cis = _bootstrap_primary(patient_metrics, bootstrap_scores)
    delta = aggregate["tlog"]["sensitivity"] - aggregate["linear"]["sensitivity"]
    outer_fold_scoring_diagnostics: dict[str, dict[str, dict[str, float | int | None]]] = {
        model: {} for model in models
    }
    for model in models:
        score_frame = all_scores[model]
        for fold in range(OUTER_FOLDS):
            train = frame[frame["outer_fold"] != fold]
            test = score_frame[score_frame["outer_fold"] == fold]
            y_test = test["y"].to_numpy(dtype=int)
            score_test = test["score"].to_numpy(dtype=float)
            outer_fold_scoring_diagnostics[model][str(fold)] = {
                "training_patients": int(train["patient"].nunique()),
                "test_patients": int(test["patient"].nunique()),
                "train_window_prevalence": float(train["y"].mean()),
                "train_patient_weighted_prevalence": _weighted_window_prevalence(train),
                "test_window_prevalence": float(np.mean(y_test)),
                "test_patient_weighted_prevalence": _weighted_window_prevalence(test),
                "test_mean_score": float(np.mean(score_test)),
                "test_max_score": float(np.max(score_test)),
                "test_roc_auc_descriptive": _roc_auc(y_test, score_test),
                "test_pr_auc_descriptive": _average_precision(y_test, score_test),
            }

    summary = {
        "status": "ESTIMABLE_EXPLORATORY_RETROSPECTIVE",
        "primary_contrast": "TLog minus linear-scale residual event sensitivity at each model's inner-selected <=1 false alert/24 eligible hours threshold",
        "primary_delta_sensitivity": delta,
        "primary_delta_sensitivity_ci95_patient_bootstrap": cis["delta_event_sensitivity"]["tlog_minus_linear"],
        "bootstrap_ci95_event_sensitivity": {
            m: cis["metrics"][m]["event_sensitivity"] for m in models
        },
        "bootstrap_ci95_patient_metrics": cis["metrics"],
        "bootstrap_delta_event_sensitivity_ci95_patient": cis["delta_event_sensitivity"],
        "bootstrap_paired_delta_ci95_patient_metrics": cis["paired_delta"],
        "bootstrap_valid_replicates": cis["valid_replicates"],
        "metrics": aggregate,
        "thresholds_by_outer_fold": {
            m: {str(k): (None if not math.isfinite(v) else v) for k, v in values.items()}
            for m, values in thresholds_by_fold.items()
        },
        "inner_threshold_diagnostics": inner_diagnostics,
        "outer_fold_scoring_diagnostics": outer_fold_scoring_diagnostics,
        "outer_fold_residualizer_diagnostics": {
            model: fit_rows for model, fit_rows in residualizer_diagnostics.items()
            if model != "base"
        },
        "outer_fold_assignment": "int(SHA256(prefix + patient_id)[:8],16) mod 5",
        "inner_fold_assignment": "int(SHA256(prefix + patient_id)[:8],16) mod 4",
        "bootstrap_replicates": BOOTSTRAPS,
        "seed": SEED,
    }
    return summary, pd.DataFrame(score_rows)


def main() -> int:
    OUT.mkdir(parents=True, exist_ok=True)
    records, source = load_records()
    feasibility = feasibility_summary(records, source)
    if feasibility["status"] != "GO_TO_ECG_QUALITY_GATE":
        (OUT / "h2_ltstdb_timed_st_feasibility.json").write_text(
            json.dumps(feasibility, indent=2, sort_keys=True) + "\n", encoding="utf-8", newline="\n"
        )
        print("H2 stopped before features:", feasibility["stop_conditions"])
        return 0

    mono = load_monolithe_module(ROOT / "monolithe" / "Monolithe_2_17_0_Theoreme_Tlog.py")
    features, feature_counts = make_features(records, mono)
    quality_gate = feature_quality_gate(records, features)
    feasibility["ecg_feature_quality"] = {
        **feature_counts, **quality_gate,
    }
    if quality_gate["status"] != "GO_TO_MODEL_FITTING":
        feasibility["status"] = quality_gate["status"]
        (OUT / "h2_ltstdb_timed_st_feasibility.json").write_text(
            json.dumps(feasibility, indent=2, sort_keys=True) + "\n", encoding="utf-8", newline="\n"
        )
        print("H2 stopped before fitting:", quality_gate["stop_conditions"])
        return 0

    try:
        model_summary, by_config = _run_cv(features, records)
    except NonEstimableError as exc:
        feasibility["status"] = "MODEL_NON_ESTIMABLE"
        feasibility["ecg_feature_quality"] = {
            **feature_counts, **quality_gate,
        }
        model_summary = {"status": "NON_ESTIMABLE", "reason": str(exc)}
        (OUT / "h2_ltstdb_timed_st_summary.json").write_text(
            json.dumps(model_summary, indent=2, sort_keys=True) + "\n", encoding="utf-8", newline="\n"
        )
        (OUT / "h2_ltstdb_timed_st_by_configuration.csv").write_text(
            "model,configuration,patients,evaluable_events,detected_events,event_sensitivity,false_alarms,eligible_patient_hours,false_alarms_per_24h,ppv,median_lead_minutes,window_level_pr_auc_descriptive\n",
            encoding="utf-8", newline="\n",
        )
        (OUT / "h2_ltstdb_timed_st_feasibility.json").write_text(
            json.dumps(feasibility, indent=2, sort_keys=True) + "\n", encoding="utf-8", newline="\n"
        )
        print("H2 model non-estimable:", exc)
        return 0

    feasibility["status"] = "GO_MODEL_ESTIMATED"
    (OUT / "h2_ltstdb_timed_st_feasibility.json").write_text(
        json.dumps(feasibility, indent=2, sort_keys=True) + "\n", encoding="utf-8", newline="\n"
    )
    model_summary["ecg_feature_quality"] = feasibility["ecg_feature_quality"]
    model_summary["source"] = {
        "dataset": source["dataset"], "manifest_sha256": source["manifest_sha256"],
        "records_sha256": source["records_sha256"], "verified_records": source["records_selected"],
        "verified_target_files": source["input_file_count"], "wfdb_version": source["wfdb_version"],
        "scipy_version": scipy.__version__, "numpy_version": np.__version__,
    }
    (OUT / "h2_ltstdb_timed_st_summary.json").write_text(
        json.dumps(model_summary, indent=2, sort_keys=True) + "\n", encoding="utf-8", newline="\n"
    )
    by_config.to_csv(OUT / "h2_ltstdb_timed_st_by_configuration.csv", index=False, lineterminator="\n")
    print(json.dumps({"status": model_summary["status"],
                      "primary_delta_sensitivity": model_summary.get("primary_delta_sensitivity"),
                      "primary_delta_ci95": model_summary.get("primary_delta_sensitivity_ci95_patient_bootstrap")},
                     sort_keys=True))
    return 0


if __name__ == "__main__":
    raise SystemExit(main())
