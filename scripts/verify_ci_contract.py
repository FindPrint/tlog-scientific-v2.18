#!/usr/bin/env python3
# -*- coding: utf-8 -*-
"""
Vérificateur strict du contrat de reproduction en CI (v2.23.0) :
  1. Vérifie 100 % des empreintes amont (`SHA256SUMS.txt`, strict octet par octet).
  2. Vérifie que `results/` contient exactement l'ensemble attendu des 26 artefacts (0 manquant, 0 supplémentaire),
     et qu'aucun chemin absolu local ne fuit dans les fichiers générés.
  3. Rapporte honnêtement le score strict octet par octet (`K/26`) contre `RESULTS_SHA256SUMS_v2.23.0.txt`.
  4. Lorsque `--ref-dir` (ou `HEAD:results` Git) est disponible, exécute une comparaison exhaustive champ par champ
     (schémas, chaînes exactes, entiers exacts, et flottants dans `rel_tol=1e-7, abs_tol=1e-8`) sur les 26 fichiers,
     en rapportant `max_abs_diff` et `max_rel_diff` et en échouant si un seul champ sort des tolérances déclarées.
"""

from __future__ import annotations

import argparse
import hashlib
import json
import math
import re
import subprocess
import sys
from pathlib import Path
from typing import Any, Dict, List, Tuple

import pandas as pd

ROOT = Path(__file__).resolve().parent.parent


def sha256_bytes(data: bytes) -> str:
    return hashlib.sha256(data).hexdigest()


def load_sums(path: Path) -> Dict[str, str]:
    mapping: Dict[str, str] = {}
    for line in path.read_text(encoding="utf-8").splitlines():
        line = line.strip()
        if not line:
            continue
        h, rel = line.split("  ", 1)
        mapping[rel] = h
    return mapping


def check_no_absolute_paths(results_dir: Path) -> List[str]:
    bad = []
    pat = re.compile(r'(["\'])(?:[A-Za-z]:\\\\|/Users/|/home/|/root/)')
    for p in sorted(results_dir.iterdir()):
        if not p.is_file():
            continue
        txt = p.read_text(encoding="utf-8", errors="replace")
        if pat.search(txt):
            bad.append(p.name)
    return bad


def _compare_values(a: Any, b: Any, path: str, rel_tol: float, abs_tol: float, stats: Dict[str, Any]) -> None:
    if isinstance(a, dict) and isinstance(b, dict):
        if set(a.keys()) != set(b.keys()):
            missing = sorted(set(b.keys()) - set(a.keys()))
            extra = sorted(set(a.keys()) - set(b.keys()))
            raise AssertionError(f"{path}: clés différentes missing={missing[:5]}, extra={extra[:5]}")
        for k in a.keys():
            _compare_values(a[k], b[k], f"{path}.{k}", rel_tol, abs_tol, stats)
        return
    if isinstance(a, list) and isinstance(b, list):
        if len(a) != len(b):
            raise AssertionError(f"{path}: longueurs de liste {len(a)} != {len(b)}")
        for idx, (va, vb) in enumerate(zip(a, b)):
            _compare_values(va, vb, f"{path}[{idx}]", rel_tol, abs_tol, stats)
        return
    if isinstance(a, bool) or isinstance(b, bool):
        if bool(a) is not bool(b) or type(a) is not type(b):
            raise AssertionError(f"{path}: booléen différent {a!r} vs {b!r}")
        return
    if isinstance(a, (int, float)) and isinstance(b, (int, float)):
        fa, fb = float(a), float(b)
        if math.isnan(fa) and math.isnan(fb):
            return
        if not (math.isfinite(fa) and math.isfinite(fb)):
            raise AssertionError(f"{path}: non-fini {fa} vs {fb}")
        diff = abs(fa - fb)
        denom = max(abs(fa), abs(fb), 1e-30)
        rel = diff / denom
        stats["max_abs"] = max(stats["max_abs"], diff)
        if diff > abs_tol and rel > rel_tol:
            raise AssertionError(f"{path}: écart hors tolérance {fa} vs {fb} (abs={diff:.3e}, rel={rel:.3e})")
        stats["max_rel"] = max(stats["max_rel"], rel if diff > abs_tol else 0.0)
        return
    if a != b:
        raise AssertionError(f"{path}: valeur différente {a!r} vs {b!r}")


def compare_artifact_pair(act_path: Path, ref_bytes: bytes, rel_tol: float = 1e-7, abs_tol: float = 1e-8) -> Tuple[float, float]:
    act_bytes = act_path.read_bytes()
    if act_bytes == ref_bytes:
        return 0.0, 0.0
    stats = {"max_abs": 0.0, "max_rel": 0.0}
    if act_path.suffix == ".json":
        obj_a = json.loads(act_bytes.decode("utf-8"))
        obj_b = json.loads(ref_bytes.decode("utf-8"))
        _compare_values(obj_a, obj_b, act_path.name, rel_tol, abs_tol, stats)
    elif act_path.suffix == ".csv":
        import io
        df_a = pd.read_csv(act_path)
        df_b = pd.read_csv(io.BytesIO(ref_bytes))
        if list(df_a.columns) != list(df_b.columns) or df_a.shape != df_b.shape:
            raise AssertionError(f"{act_path.name}: structure CSV {df_a.shape} != {df_b.shape}")
        for col in df_a.columns:
            sa, sb = df_a[col], df_b[col]
            if pd.api.types.is_numeric_dtype(sa) and pd.api.types.is_numeric_dtype(sb):
                for idx, (va, vb) in enumerate(zip(sa.tolist(), sb.tolist())):
                    _compare_values(
                        None if pd.isna(va) else float(va),
                        None if pd.isna(vb) else float(vb),
                        f"{act_path.name}:{col}[{idx}]",
                        rel_tol,
                        abs_tol,
                        stats,
                    )
            else:
                vals_a = ["" if pd.isna(v) else str(v) for v in sa.tolist()]
                vals_b = ["" if pd.isna(v) else str(v) for v in sb.tolist()]
                if vals_a != vals_b:
                    raise AssertionError(f"{act_path.name}:{col} texte différent")
    else:
        raise AssertionError(f"{act_path.name}: divergence binaire sur type non structuré")
    return float(stats["max_abs"]), float(stats["max_rel"])


def main() -> int:
    parser = argparse.ArgumentParser()
    parser.add_argument("--ref-dir", type=Path, default=None, help="Copie de référence des résultats avant suppression")
    args = parser.parse_args()

    upstream = load_sums(ROOT / "SHA256SUMS.txt")
    contract = load_sums(ROOT / "RESULTS_SHA256SUMS_v2.23.0.txt")

    # 1. Upstream strict byte check
    for rel, exp in upstream.items():
        target = ROOT / rel
        if not target.is_file():
            print(f"FAIL upstream missing: {rel}", file=sys.stderr)
            return 1
        act = sha256_bytes(target.read_bytes())
        if act != exp:
            print(f"FAIL upstream mismatch: {rel} ({act} != {exp})", file=sys.stderr)
            return 1
    print(f"Upstream SHA-256 strict : {len(upstream)}/{len(upstream)} OK.")

    # 2. Results contract completeness & zero path leak
    results_dir = ROOT / "results"
    actual_files = {p.relative_to(ROOT).as_posix(): p for p in sorted(results_dir.iterdir()) if p.is_file()}
    missing = sorted(contract.keys() - actual_files.keys())
    extra = sorted(actual_files.keys() - contract.keys())
    if missing or extra:
        print(f"FAIL contract mismatch: missing={missing}, extra={extra}", file=sys.stderr)
        return 1

    leaks = check_no_absolute_paths(results_dir)
    if leaks:
        print(f"FAIL local absolute paths leaked in results/: {leaks}", file=sys.stderr)
        return 1

    # 3. Strict byte-for-byte count vs RESULTS_SHA256SUMS_v2.23.0.txt
    exact_matches = []
    changed = []
    for rel, exp in sorted(contract.items()):
        act = sha256_bytes((ROOT / rel).read_bytes())
        if act == exp:
            exact_matches.append(rel)
        else:
            changed.append((rel, exp, act))

    print(f"Results byte-identical vs Windows reference manifest : {len(exact_matches)}/{len(contract)} OK.")
    if not changed:
        print("Results exhaustive numeric parity : 26/26 OK (byte-identical, max_abs=0.00e+00).")
        return 0

    for rel, exp, act in changed:
        print(f"  DIFF byte-level: {rel} ({act[:12]} != {exp[:12]})")

    # 4. Field-by-field numeric parity check against reference (--ref-dir or git HEAD)
    worst_abs = 0.0
    worst_rel = 0.0
    failures = []
    for rel, _, _ in changed:
        act_path = ROOT / rel
        if args.ref_dir is not None:
            ref_path = args.ref_dir / act_path.name
            if not ref_path.is_file():
                print(f"FAIL missing in --ref-dir: {ref_path}", file=sys.stderr)
                return 1
            ref_bytes = ref_path.read_bytes()
        else:
            try:
                ref_bytes = subprocess.check_output(["git", "show", f"HEAD:{rel}"], cwd=str(ROOT))
            except Exception as exc:
                print(f"FAIL strict byte mismatch et aucune référence (--ref-dir/git HEAD) pour vérifier la tolérance: {exc}", file=sys.stderr)
                return 1
        try:
            ma, mr = compare_artifact_pair(act_path, ref_bytes, rel_tol=1e-7, abs_tol=1e-8)
            worst_abs = max(worst_abs, ma)
            worst_rel = max(worst_rel, mr)
            print(f"  PARITY OK ({rel}): max_abs={ma:.3e}, max_rel={mr:.3e}")
        except AssertionError as exc:
            failures.append(str(exc))
            print(f"  PARITY DIFF ({rel}): {exc}")

    if failures:
        print(f"FAIL tolerance check ({len(failures)} file(s) outside rel<=1e-7, abs<=1e-8).", file=sys.stderr)
        return 1

    print(
        f"Results exhaustive numeric/schema parity (rel<=1e-7, abs<=1e-8) : "
        f"{len(contract)}/{len(contract)} OK (max_abs={worst_abs:.3e}, max_rel={worst_rel:.3e})."
    )
    return 0


if __name__ == "__main__":
    raise SystemExit(main())
