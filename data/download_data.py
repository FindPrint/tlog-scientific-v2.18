#!/usr/bin/env python3
# -*- coding: utf-8 -*-
"""
Script de téléchargement reproductible des données publiques PhysioNet BIDMC v1.0.0
(ODC-By 1.0, DOI: 10.13026/C2208R) + instructions pour GEO (GSE71989, GSE75741).
"""

import json
import urllib.request
from pathlib import Path
import pandas as pd

ROOT = Path(__file__).resolve().parent.parent
OUT_BIDMC = ROOT / "data" / "raw_physionet_bidmc"
OUT_BIDMC.mkdir(parents=True, exist_ok=True)
BASE_URL = "https://physionet.org/files/bidmc/1.0.0/bidmc_csv"
UA = "Mozilla/5.0 (compatible; Tlog-Scientific-Repro/2.19)"


def download_file(url: str, dest: Path) -> None:
    req = urllib.request.Request(url, headers={"User-Agent": UA})
    with urllib.request.urlopen(req, timeout=30) as resp:
        dest.write_bytes(resp.read())


def main():
    print("Téléchargement des fichiers Numerics/Fix BIDMC 01..12...")
    for i in range(1, 13):
        sid = f"{i:02d}"
        for suffix in ["Numerics.csv", "Fix.txt"]:
            dest = OUT_BIDMC / f"bidmc_{sid}_{suffix}"
            if not dest.exists():
                download_file(f"{BASE_URL}/bidmc_{sid}_{suffix}", dest)
                print("  OK:", dest.name)

    print("Pour les signaux 125 Hz (sous-échantillonnés à 12,5 Hz), voir data/DATA_MANIFEST.json.")
    print("Pour les données omiques GEO (GSE71989 PDAC, GSE75741 MDA-MB-231) :")
    print("  - https://www.ncbi.nlm.nih.gov/geo/query/acc.cgi?acc=GSE71989")
    print("  - https://www.ncbi.nlm.nih.gov/geo/query/acc.cgi?acc=GSE75741")


if __name__ == "__main__":
    main()
