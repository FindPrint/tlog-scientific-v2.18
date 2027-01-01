#!/usr/bin/env python3
# -*- coding: utf-8 -*-
"""
Vérificateur strict du contrat de reproduction en CI (v2.23.1) :
  1. Vérifie 100 % des empreintes amont (`SHA256SUMS.txt`, strict octet par octet).
  2. Vérifie le répertoire cible (`results/` ou `study_b/results/` via `--manifest` / `--target-dir`) :
       - Exactement l'ensemble des fichiers attendus (0 manquant, 0 supplémentaire) ;
       - Aucun chemin absolu local fuitant dans les fichiers générés ;
       - Score exact octet par octet (`K/N`) contre le manifeste de référence.
  3. Lorsqu'une référence (`--ref-dir` ou `git show HEAD:<rel>`) est fournie, vérifie exhaustivement :
       - Égalité EXACTE sur les clés, schémas, longueurs, chaînes, catégories, identifiants, booléens et entiers ;
       - Tolérance flottante `rel <= 1e-7` ou `abs <= 1e-8` UNIQUEMENT sur les flottants ;
       - Rapporte SÉPARÉMENT `max_abs`, `max_rel_raw` (y compris lorsque `diff <= abs_tol` !) et
         `max_rel_above_abs_tol` (uniquement au-delà de `abs_tol`).
"""

from __future__ import annotations

import argparse
import hashlib
import io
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


def check_no_absolute_paths(target_dir: Path) -> List[str]:
    bad = []
    pat = re.compile(r'(["\'])(?:[A-Za-z]:\\\\|/Users/|/home/|/root/)')
    for p in sorted(target_dir.iterdir()):
        if not p.is_file():
            continue
        txt = p.read_text(encoding="utf-8", errors="replace")
        if pat.search(txt):
            bad.append(p.name)
    return bad


def _compare_values(a: Any, b: Any, path: str, rel_tol: float, abs_tol: float, stats: Dict[str, float]) -> None:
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
        if type(a) is not type(b) or a is not b:
            raise AssertionError(f"{path}: booléen différent {a!r} vs {b!r}")
        return
    if isinstance(a, int) and isinstance(b, int):
        if a != b:
            raise AssertionError(f"{path}: entier exact différent {a} != {b}")
        return
    if isinstance(a, (int, float)) and isinstance(b, (int, float)):
        if type(a) is not type(b) and (isinstance(a, int) or isinstance(b, int)):
            raise AssertionError(f"{path}: type numérique int/float différent {a!r} vs {b!r}")
        fa, fb = float(a), float(b)
        if math.isnan(fa) and math.isnan(fb):
            return
        if not (math.isfinite(fa) and math.isfinite(fb)):
            raise AssertionError(f"{path}: non-fini {fa} vs {fb}")
        diff = abs(fa - fb)
        denom = max(abs(fa), abs(fb))
        rel = 0.0 if diff == 0.0 else (diff / denom if denom > 0.0 else math.inf)
        stats["max_abs"] = max(stats["max_abs"], diff)
        stats["max_rel_raw"] = max(stats["max_rel_raw"], rel)
        if diff > abs_tol:
            stats["max_rel_above_abs_tol"] = max(stats["max_rel_above_abs_tol"], rel)
            if rel > rel_tol:
                raise AssertionError(f"{path}: écart hors tolérance {fa} vs {fb} (abs={diff:.3e}, rel={rel:.3e})")
        return
    if a != b:
        raise AssertionError(f"{path}: valeur/catégorie différente {a!r} vs {b!r}")


def compare_artifact_pair(
    act_path: Path, ref_bytes: bytes, rel_tol: float = 1e-7, abs_tol: float = 1e-8
) -> Tuple[float, float, float]:
    act_bytes = act_path.read_bytes()
    if act_bytes == ref_bytes:
        return 0.0, 0.0, 0.0
    stats = {"max_abs": 0.0, "max_rel_raw": 0.0, "max_rel_above_abs_tol": 0.0}
    if act_path.suffix == ".json":
        _compare_values(json.loads(act_bytes.decode("utf-8")), json.loads(ref_bytes.decode("utf-8")), act_path.name, rel_tol, abs_tol, stats)
    elif act_path.suffix == ".csv":
        df_a = pd.read_csv(act_path)
        df_b = pd.read_csv(io.BytesIO(ref_bytes))
        if list(df_a.columns) != list(df_b.columns) or df_a.shape != df_b.shape:
            raise AssertionError(f"{act_path.name}: structure CSV {df_a.shape} != {df_b.shape}")
        for col in df_a.columns:
            sa, sb = df_a[col], df_b[col]
            if sa.dtype != sb.dtype and (pd.api.types.is_integer_dtype(sa) != pd.api.types.is_integer_dtype(sb)):
                raise AssertionError(f"{act_path.name}:{col} dtype différent {sa.dtype} vs {sb.dtype}")
            if pd.api.types.is_integer_dtype(sa) and pd.api.types.is_integer_dtype(sb):
                for idx, (va, vb) in enumerate(zip(sa.tolist(), sb.tolist())):
                    if int(va) != int(vb):
                        raise AssertionError(f"{act_path.name}:{col}[{idx}] entier différent {va} != {vb}")
            elif pd.api.types.is_bool_dtype(sa) and pd.api.types.is_bool_dtype(sb):
                for idx, (va, vb) in enumerate(zip(sa.tolist(), sb.tolist())):
                    if bool(va) is not bool(vb):
                        raise AssertionError(f"{act_path.name}:{col}[{idx}] booléen différent {va} != {vb}")
            elif pd.api.types.is_float_dtype(sa) and pd.api.types.is_float_dtype(sb):
                for idx, (va, vb) in enumerate(zip(sa.tolist(), sb.tolist())):
                    na, nb = pd.isna(va), pd.isna(vb)
                    if na != nb:
                        raise AssertionError(f"{act_path.name}:{col}[{idx}] NaN asymétrique {va} vs {vb}")
                    if not na:
                        _compare_values(float(va), float(vb), f"{act_path.name}:{col}[{idx}]", rel_tol, abs_tol, stats)
            else:
                vals_a = ["" if pd.isna(v) else str(v) for v in sa.tolist()]
                vals_b = ["" if pd.isna(v) else str(v) for v in sb.tolist()]
                if vals_a != vals_b:
                    raise AssertionError(f"{act_path.name}:{col} texte/catégorie différent")
    else:
        raise AssertionError(f"{act_path.name}: divergence binaire sur type non structuré")
    return float(stats["max_abs"]), float(stats["max_rel_raw"]), float(stats["max_rel_above_abs_tol"])


def main() -> int:
    parser = argparse.ArgumentParser()
    parser.add_argument("--manifest", type=Path, default=ROOT / "RESULTS_SHA256SUMS_v2.23.0.txt")
    parser.add_argument("--target-dir", type=Path, default=ROOT / "results")
    parser.add_argument("--ref-dir", type=Path, default=None, help="Copie de référence avant suppression")
    parser.add_argument("--skip-upstream", action="store_true")
    parser.add_argument("--label", type=str, default="Results")
    args = parser.parse_args()

    if not args.skip_upstream:
        upstream = load_sums(ROOT / "SHA256SUMS.txt")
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

    contract = load_sums(args.manifest)
    tdir = args.target_dir.resolve()
    actual_files = {p.relative_to(ROOT).as_posix(): p for p in sorted(tdir.iterdir()) if p.is_file()}
    missing = sorted(contract.keys() - actual_files.keys())
    extra = sorted(actual_files.keys() - contract.keys())
    if missing or extra:
        print(f"FAIL contract mismatch ({args.label}): missing={missing}, extra={extra}", file=sys.stderr)
        return 1

    leaks = check_no_absolute_paths(tdir)
    if leaks:
        print(f"FAIL local absolute paths leaked in {args.label}: {leaks}", file=sys.stderr)
        return 1

    exact_matches = []
    changed = []
    for rel, exp in sorted(contract.items()):
        act = sha256_bytes((ROOT / rel).read_bytes())
        if act == exp:
            exact_matches.append(rel)
        else:
            changed.append((rel, exp, act))

    print(f"{args.label} byte-identical vs manifest : {len(exact_matches)}/{len(contract)} OK.")
    if not changed:
        print(f"{args.label} exhaustive parity : {len(contract)}/{len(contract)} OK (byte-identical, max_abs=0.000e+00, max_rel_raw=0.000e+00, max_rel_above_abs_tol=0.000e+00).")
        return 0

    for rel, exp, act in changed:
        print(f"  DIFF byte-level: {rel} ({act[:12]} != {exp[:12]})")

    worst_abs = 0.0
    worst_rel_raw = 0.0
    worst_rel_above = 0.0
    failures = []
    for rel, expected, _ in changed:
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
                print(f"FAIL strict byte mismatch et aucune référence (--ref-dir/git HEAD): {exc}", file=sys.stderr)
                return 1
        if sha256_bytes(ref_bytes) != expected:
            print(f"FAIL reference SHA-256 mismatch: {rel}", file=sys.stderr)
            return 1
        try:
            ma, mr_raw, mr_ab = compare_artifact_pair(act_path, ref_bytes, rel_tol=1e-7, abs_tol=1e-8)
            worst_abs = max(worst_abs, ma)
            worst_rel_raw = max(worst_rel_raw, mr_raw)
            worst_rel_above = max(worst_rel_above, mr_ab)
            print(f"  PARITY OK ({rel}): max_abs={ma:.3e}, max_rel_raw={mr_raw:.3e}, max_rel_above_abs_tol={mr_ab:.3e}")
        except AssertionError as exc:
            failures.append(str(exc))
            print(f"  PARITY DIFF ({rel}): {exc}")

    if failures:
        print(f"FAIL tolerance check ({len(failures)} file(s) outside strict exact/tolerance rules).", file=sys.stderr)
        return 1

    print(
        f"{args.label} exhaustive numeric/schema parity (rel<=1e-7, abs<=1e-8) : "
        f"{len(contract)}/{len(contract)} OK (max_abs={worst_abs:.3e}, max_rel_raw={worst_rel_raw:.3e}, max_rel_above_abs_tol={worst_rel_above:.3e})."
    )
    return 0


if __name__ == "__main__":
    raise SystemExit(main())
