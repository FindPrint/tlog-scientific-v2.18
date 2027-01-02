#!/usr/bin/env python3
# -*- coding: utf-8 -*-
"""
Contrat de données et garde-fous de reproductibilité H4 (v2.24.0).

Ce module implémente les contrôles transversaux H4 requis pour toute étude prospective (H1, H2, H3) :
  1. Vérification SHA-256 et taille exacte en octets de chaque fichier source.
  2. Vérification structurelle des matrices d'expression (nombre exact de lignes/colonnes,
     zéro troncature, zéro doublon d'identifiant, présence de 100 % des sondes/gènes requis,
     finitude numérique).
  3. Vérification des tables cliniques (unicité des patients, correspondance 1:1 patient–prélèvement,
     rejet explicite des catégories inconnues, comptabilité exhaustive des manquants).
  4. Contrôle strict de non-recouvrement (développement vs évaluation, et exclusion de toute
     cohorte historique déjà examinée).
  5. Contrôle d'accord entre deux implémentations statistiques indépendantes (égalité exacte des
     entiers/catégories + max_abs, max_rel_raw et max_rel_above_abs_tol séparés).
"""

from __future__ import annotations

import hashlib
import math
from pathlib import Path
from typing import Any, Dict, Iterable, Mapping, Sequence, Set, Tuple

import numpy as np
import pandas as pd


class DataContractError(ValueError):
    """Erreur fatale lorsqu'un contrat de données H4 est violé."""


def sha256_file(path: Path) -> str:
    h = hashlib.sha256()
    with path.open("rb") as fp:
        for chunk in iter(lambda: fp.read(1 << 20), b""):
            h.update(chunk)
    return h.hexdigest()


def verify_file_integrity(path: Path, expected_sha256: str, expected_bytes: int) -> Dict[str, Any]:
    if not path.is_file():
        raise DataContractError(f"Missing required source file: {path}")
    actual_bytes = path.stat().st_size
    if actual_bytes != expected_bytes:
        raise DataContractError(
            f"Byte-size mismatch for {path.name}: actual={actual_bytes}, expected={expected_bytes}"
        )
    actual_sha = sha256_file(path)
    if actual_sha.lower() != expected_sha256.lower():
        raise DataContractError(
            f"SHA-256 mismatch for {path.name}: actual={actual_sha}, expected={expected_sha256}"
        )
    return {"file": path.name, "bytes": actual_bytes, "sha256": actual_sha, "status": "VERIFIED"}


def verify_expression_matrix_contract(
    path: Path,
    expected_feature_rows: int,
    expected_sample_cols: int,
    required_features: Sequence[str],
    sep: str = "\t",
) -> Dict[str, Any]:
    if not path.is_file():
        raise DataContractError(f"Expression matrix not found: {path}")
    req_set = set(required_features)
    found_req: Set[str] = set()
    seen_features: Set[str] = set()
    n_rows = 0
    sep_b = sep.encode("utf-8")

    with path.open("rb") as fp:
        header_raw = fp.readline()
        if not header_raw or not header_raw.endswith(b"\n"):
            raise DataContractError(f"Truncated or empty header in {path.name}")
        header_cols = header_raw.rstrip(b"\r\n").decode("utf-8").split(sep)
        # Allow either [feature_id, s1, ..., sK] (K+1 cols) or [s1, ..., sK] (K cols with rownames)
        if len(header_cols) == expected_sample_cols + 1:
            sample_ids = header_cols[1:]
        elif len(header_cols) == expected_sample_cols:
            sample_ids = header_cols
        else:
            raise DataContractError(
                f"Sample column count mismatch in {path.name}: header has {len(header_cols)} cols, "
                f"expected {expected_sample_cols} (or {expected_sample_cols + 1} with feature header)"
            )
        if len(set(sample_ids)) != len(sample_ids):
            raise DataContractError(f"Duplicate sample column IDs detected in {path.name}")

        for line in fp:
            if not line.endswith(b"\n"):
                raise DataContractError(f"Truncated trailing line (no newline) at row {n_rows + 1} in {path.name}")
            n_tabs = line.count(sep_b)
            if n_tabs != expected_sample_cols:
                fid_preview = line.split(sep_b, 1)[0].decode("utf-8", errors="replace")
                raise DataContractError(
                    f"Malformed row '{fid_preview}' in {path.name}: found {n_tabs} separators, expected {expected_sample_cols}"
                )
            fid, _, rest = line.rstrip(b"\r\n").partition(sep_b)
            fid_str = fid.decode("utf-8")
            if fid_str in seen_features:
                raise DataContractError(f"Duplicate feature ID '{fid_str}' in {path.name}")
            seen_features.add(fid_str)
            n_rows += 1
            if fid_str in req_set:
                vals = np.fromstring(rest.decode("utf-8"), sep=sep)
                if len(vals) != expected_sample_cols or not np.isfinite(vals).all():
                    raise DataContractError(f"Non-finite or incomplete numeric values for required feature '{fid_str}'")
                found_req.add(fid_str)

    if n_rows != expected_feature_rows:
        raise DataContractError(
            f"Feature row count mismatch in {path.name}: actual={n_rows}, expected={expected_feature_rows}"
        )
    missing_req = sorted(req_set - found_req)
    if missing_req:
        raise DataContractError(f"Missing required features in {path.name}: {missing_req}")
    return {
        "file": path.name,
        "feature_rows": n_rows,
        "sample_cols": expected_sample_cols,
        "required_features_verified": len(found_req),
        "sample_ids_count": len(sample_ids),
        "status": "CONTRACT_OK",
    }


def _checked_ids(values: Iterable[Any], field: str, *, allow_empty: bool = False) -> list[str]:
    """Validate before conversion. Reject padding instead of altering an identifier."""
    if isinstance(values, (str, bytes)):
        raise DataContractError(f"Expected a collection of IDs in {field}")
    checked = []
    for raw in values:
        if not pd.api.types.is_scalar(raw) or pd.isna(raw):
            raise DataContractError(f"Missing or invalid ID in {field}")
        value = str(raw)
        if not value or value.strip() != value:
            raise DataContractError(f"Empty ID or leading/trailing whitespace in {field}")
        checked.append(value)
    if not checked and not allow_empty:
        raise DataContractError(f"Empty set of IDs in {field}")
    return checked


def verify_clinical_contract(
    df: pd.DataFrame,
    patient_id_col: str,
    sample_id_col: str,
    allowed_categories: Mapping[str, Set[Any]],
    required_numeric_cols: Sequence[str] = (),
    forbidden_overlap_ids: Iterable[str] = (),
) -> Dict[str, Any]:
    for col in (patient_id_col, sample_id_col, *allowed_categories.keys(), *required_numeric_cols):
        if col not in df.columns:
            raise DataContractError(f"Missing required clinical column: '{col}'")

    pids = _checked_ids(df[patient_id_col], patient_id_col)
    sids = _checked_ids(df[sample_id_col], sample_id_col)
    if len(set(pids)) != len(pids):
        raise DataContractError(f"Non-unique patient IDs in '{patient_id_col}'")
    if len(set(sids)) != len(sids):
        raise DataContractError(f"Non-unique sample IDs in '{sample_id_col}'")

    forb = set(_checked_ids(forbidden_overlap_ids, "forbidden", allow_empty=True))
    overlap = (set(pids) | set(sids)) & forb
    if overlap:
        raise DataContractError(f"Forbidden patient/sample overlap detected ({len(overlap)} IDs)")

    missing_summary: Dict[str, int] = {}
    for col, allowed in allowed_categories.items():
        s = df[col]
        missing_summary[col] = int(s.isna().sum())
        non_null = set(s.dropna().tolist())
        unknown = non_null - set(allowed)
        if unknown:
            raise DataContractError(f"Unknown categories in column '{col}': {sorted(map(str, unknown))}")

    for col in required_numeric_cols:
        num = pd.to_numeric(df[col], errors="coerce")
        bad_non_null = int((df[col].notna() & num.isna()).sum())
        if bad_non_null > 0:
            raise DataContractError(f"Non-numeric garbage in numeric column '{col}': {bad_non_null} rows")
        inf_cnt = int(np.isinf(num.dropna().to_numpy(dtype=float)).sum())
        if inf_cnt > 0:
            raise DataContractError(f"Infinite values in numeric column '{col}': {inf_cnt} rows")
        missing_summary[col] = int(num.isna().sum())

    return {
        "n_patients": int(len(df)),
        "one_to_one_patient_sample": True,
        "overlap_count": 0,
        "missing_counts": missing_summary,
        "status": "CLINICAL_CONTRACT_OK",
    }


def verify_disjoint_splits(dev_ids: Iterable[str], eval_ids: Iterable[str]) -> Dict[str, Any]:
    s_dev = set(_checked_ids(dev_ids, "development"))
    s_eval = set(_checked_ids(eval_ids, "evaluation"))
    shared = sorted(s_dev.intersection(s_eval))
    if shared:
        raise DataContractError(f"Development/evaluation leakage detected ({len(shared)} shared IDs)")
    return {"n_dev": len(s_dev), "n_eval": len(s_eval), "shared": 0, "status": "DISJOINT_OK"}


def verify_dual_implementation_agreement(
    primary: Mapping[str, Any],
    secondary: Mapping[str, Any],
    rel_tol: float = 1e-7,
    abs_tol: float = 1e-8,
) -> Dict[str, Any]:
    if set(primary.keys()) != set(secondary.keys()):
        raise DataContractError(f"Key mismatch between implementations: {set(primary.keys()) ^ set(secondary.keys())}")
    max_abs = 0.0
    max_rel_raw = 0.0
    max_rel_above_abs_tol = 0.0
    for k in sorted(primary.keys()):
        va, vb = primary[k], secondary[k]
        if isinstance(va, bool) or isinstance(vb, bool):
            if type(va) is not type(vb) or va != vb:
                raise DataContractError(f"Exact boolean mismatch at '{k}': {va!r} vs {vb!r}")
        elif isinstance(va, int) and isinstance(vb, int):
            if va != vb:
                raise DataContractError(f"Exact integer mismatch at '{k}': {va} vs {vb}")
        elif isinstance(va, (int, float)) and isinstance(vb, (int, float)):
            if isinstance(va, int) != isinstance(vb, int):
                raise DataContractError(f"Numeric type mismatch (int vs float) at '{k}': {va!r} vs {vb!r}")
            fa, fb = float(va), float(vb)
            if math.isnan(fa) and math.isnan(fb):
                continue
            if not (math.isfinite(fa) and math.isfinite(fb)):
                raise DataContractError(f"Non-finite mismatch at '{k}': {fa} vs {fb}")
            diff = abs(fa - fb)
            denom = max(abs(fa), abs(fb), 1e-300)
            rel = diff / denom if diff > 0.0 else 0.0
            max_abs = max(max_abs, diff)
            max_rel_raw = max(max_rel_raw, rel)
            if diff > abs_tol:
                max_rel_above_abs_tol = max(max_rel_above_abs_tol, rel)
                if rel > rel_tol:
                    raise DataContractError(
                        f"Numeric tolerance exceeded at '{k}': {fa} vs {fb} (abs={diff:.3e}, rel={rel:.3e})"
                    )
        else:
            if va != vb:
                raise DataContractError(f"Exact categorical/string mismatch at '{k}': {va!r} vs {vb!r}")
    return {
        "fields_checked": len(primary),
        "max_abs": max_abs,
        "max_rel_raw": max_rel_raw,
        "max_rel_above_abs_tol": max_rel_above_abs_tol,
        "status": "DUAL_IMPL_OK",
    }
