#!/usr/bin/env python3
# -*- coding: utf-8 -*-
"""Point d'entrée unique de reproduction complète : `python3 reproduce.py`."""

import subprocess
import sys
from pathlib import Path

ROOT = Path(__file__).resolve().parent

def main():
    print("=== 1/2 Exécution du pipeline complet (Volet A réel + synthétique, Volet B invariant) ===")
    subprocess.check_call([sys.executable, str(ROOT / "src" / "run_all.py")])
    print("\n=== 2/2 Exécution de la suite de tests automatisés ===")
    subprocess.check_call([sys.executable, "-m", "unittest", "discover", "-s", str(ROOT / "tests"), "-v"])
    print("\nReproductibilité vérifiée avec succès (100 % des tests passés).")

if __name__ == "__main__":
    main()
