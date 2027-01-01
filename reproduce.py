#!/usr/bin/env python3
# -*- coding: utf-8 -*-
"""
Point d'entrée unique de reproduction complète et vérification d'intégrité (v2.23.0 — Révision scientifique & Étape B) :
  python reproduce.py

Exécute dans l'ordre :
  1. Pipeline déterministe complet (`src/run_all.py`) — Volets 0, A1–A5d, B, C et C2.
  2. Suite de tests automatisés (`tests/test_invariance_and_pipeline.py`).
  3. Vérification cryptographique complète `SHA256SUMS.txt` (multi-plateforme, zéro tolérance).
"""

from __future__ import annotations

import os

for _k, _v in (
    ("OPENBLAS_NUM_THREADS", "1"),
    ("MKL_NUM_THREADS", "1"),
    ("OMP_NUM_THREADS", "1"),
    ("NUMEXPR_NUM_THREADS", "1"),
    ("PYTHONUTF8", "1"),
):
    os.environ.setdefault(_k, _v)

import hashlib
import subprocess
import sys
from pathlib import Path

ROOT = Path(__file__).resolve().parent


def verify_sha256sums(sums_path: Path) -> int:
    if not sums_path.exists():
        print(f"FAIL: {sums_path} introuvable.", file=sys.stderr)
        return 1
    lines = [l.strip() for l in sums_path.read_text(encoding="utf-8").splitlines() if l.strip()]
    checked = 0
    for line in lines:
        expected, rel_path = line.split("  ", 1)
        target = ROOT / rel_path
        if not target.exists():
            print(f"FAIL: Fichier manquant : {rel_path}", file=sys.stderr)
            return 1
        h = hashlib.sha256()
        with target.open("rb") as f:
            for chunk in iter(lambda: f.read(65536), b""):
                h.update(chunk)
        actual = h.hexdigest()
        if actual != expected:
            print(f"FAIL: Écart SHA-256 sur {rel_path}\n  attendu : {expected}\n  obtenu  : {actual}", file=sys.stderr)
            return 1
        checked += 1
    print(f"SHA-256 OK : {checked}/{checked} fichiers vérifiés bit-à-bit.")
    return 0


def main() -> int:
    print("=== 1/3 Exécution du pipeline complet (Volets 0, A1–A5, B, C, C2) ===")
    subprocess.check_call([sys.executable, str(ROOT / "src" / "run_all.py")])

    print("\n=== 2/3 Exécution de la suite de tests automatisés ===")
    subprocess.check_call([sys.executable, "-m", "unittest", "discover", "-s", str(ROOT / "tests"), "-v"])

    print("\n=== 3/3 Vérification cryptographique SHA256SUMS.txt ===")
    rc = verify_sha256sums(ROOT / "SHA256SUMS.txt")
    if rc != 0:
        return rc

    print("\nReproductibilité complète et intégrité cryptographique vérifiées avec succès.")
    return 0


if __name__ == "__main__":
    raise SystemExit(main())
