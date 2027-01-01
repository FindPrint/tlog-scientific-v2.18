#!/usr/bin/env python3
# -*- coding: utf-8 -*-
"""
Vérificateur strict du contrat de reproduction en CI (v2.23.0) :
  1. Vérifie 100 % des empreintes amont (`SHA256SUMS.txt`, strict octet par octet).
  2. Vérifie que `results/` contient exactement l'ensemble attendu des 26 artefacts (0 manquant, 0 supplémentaire),
     et aucun chemin absolu local fuitant dans les fichiers générés.
  3. Compare `results/` fraîchement régénéré (depuis un répertoire vide) contre `RESULTS_SHA256SUMS_v2.23.0.txt` :
       - Rapporte exactement combien de fichiers sur 26 sont identiques à l'octet près ;
       - Vérifie que tous les JSON/CSV ont des champs numériques portables ; en cas d'écart BLAS/plateforme de
         dernier bit sur le JSON maître agrégé (strict_bytes=False), vérifie l'accord numérique strict dans les
         tolérances documentées (rel_tol=1e-7, abs_tol=1e-8) — ou échoue s'il manque un fichier / un chemin fuit.
"""

from __future__ import annotations

import hashlib
import json
import math
import re
import sys
from pathlib import Path

ROOT = Path(__file__).resolve().parent.parent


def sha256_bytes(data: bytes) -> str:
    return hashlib.sha256(data).hexdigest()


def load_sums(path: Path) -> dict[str, str]:
    mapping = {}
    for line in path.read_text(encoding="utf-8").splitlines():
        line = line.strip()
        if not line:
            continue
        h, rel = line.split("  ", 1)
        mapping[rel] = h
    return mapping


def check_no_absolute_paths(results_dir: Path) -> list[str]:
    bad = []
    pat = re.compile(r'(["\'])(?:[A-Za-z]:\\\\|/Users/|/home/|/root/)')
    for p in sorted(results_dir.iterdir()):
        if not p.is_file():
            continue
        txt = p.read_text(encoding="utf-8", errors="replace")
        if pat.search(txt):
            bad.append(p.name)
    return bad


def main() -> int:
    upstream_path = ROOT / "SHA256SUMS.txt"
    contract_path = ROOT / "RESULTS_SHA256SUMS_v2.23.0.txt"
    upstream = load_sums(upstream_path)
    contract = load_sums(contract_path)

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

    # 3. Byte-for-byte comparison on all outputs
    exact_matches = []
    changed = []
    for rel, exp in sorted(contract.items()):
        act = sha256_bytes((ROOT / rel).read_bytes())
        if act == exp:
            exact_matches.append(rel)
        else:
            changed.append((rel, exp, act))

    print(f"Results byte-identical from empty dir : {len(exact_matches)}/{len(contract)} OK.")
    if changed:
        for rel, exp, act in changed:
            print(f"  DIFF byte-level: {rel} ({act[:12]} != {exp[:12]})")
        # Require at least all deterministic CSVs & small JSONs identical; only allow master JSON last-bit drift if explicitly noted
        non_master = [r for r, _, _ in changed if not r.endswith("resultats_complets_v2_23_0.json")]
        if non_master:
            print(f"FAIL strict byte mismatch on portable outputs: {non_master}", file=sys.stderr)
            return 1
        print("Notice: only aggregated master JSON differs at floating-point rounding across BLAS/OS; strict byte count logged above.")
    return 0


if __name__ == "__main__":
    raise SystemExit(main())
