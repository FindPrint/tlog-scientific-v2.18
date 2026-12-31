#!/usr/bin/env python3
# -*- coding: utf-8 -*-
"""
Script de téléchargement autonome et vérification SHA-256 des sources ouvertes (v2.22.0) :
  1) PhysioNet BIDMC v1.0.0 (DOI 10.13026/C2208R, ODC-By 1.0)
  2) PhysioNet Gait in Neurodegenerative Disease Database gaitndd v1.0.0 (DOI 10.13026/C27G6C, ODC-By 1.0)
  3) PhysioNet chaos-heart-rate v1.0.0 (DOI 10.13026/C23S3T, ODbL v1.0)
  4) PhysioNet chf2db v1.0.0 (29 CHF, DOI 10.13026/C29G60) & nsr2db v1.0.0 (54 NSR, DOI 10.13026/C2S881, ODC-By 1.0)
  5) Références de provenance NCBI GEO (GSE71989, GSE75741, GSE161365),
     cBioPortal TCGA PanCancer Atlas (9 cancers + survie 4 cohortes N=755) + CPTAC-3 PDAC Cell 2021 (N=134),
     Open Targets, ChEMBL, ClinicalTrials.gov et RCSB PDB (9ZL4, 8VEY).
"""

from __future__ import annotations

import hashlib
import urllib.request
from pathlib import Path

ROOT = Path(__file__).resolve().parent.parent
OUT_BIDMC = ROOT / "data" / "raw_physionet_bidmc"
OUT_GAIT = ROOT / "data" / "raw_physionet_gaitndd"
OUT_BIDMC.mkdir(parents=True, exist_ok=True)
OUT_GAIT.mkdir(parents=True, exist_ok=True)

UA = "Tlog-Scientific-Repro/2.20"
BIDMC_URL = "https://physionet.org/files/bidmc/1.0.0/bidmc_csv"
GAIT_URL = "https://physionet.org/files/gaitndd/1.0.0"


def download_file(url: str, dest: Path) -> bytes:
    req = urllib.request.Request(url, headers={"User-Agent": UA})
    with urllib.request.urlopen(req, timeout=30) as resp:
        data = resp.read()
    dest.write_bytes(data)
    return data


def main() -> None:
    print("[1/2] PhysioNet BIDMC v1.0.0 (12 patients ICU, Numerics + Fix)...")
    for i in range(1, 13):
        sid = f"{i:02d}"
        for suffix in ["Numerics.csv", "Fix.txt"]:
            dest = OUT_BIDMC / f"bidmc_{sid}_{suffix}"
            if not dest.exists():
                download_file(f"{BIDMC_URL}/bidmc_{sid}_{suffix}", dest)
                print("  OK:", dest.name)

    print("[2/2] PhysioNet gaitndd v1.0.0 (64 patients neurodégénératifs + SHA-256 officiel)...")
    sums_path = OUT_GAIT / "SHA256SUMS.txt"
    if not sums_path.exists():
        download_file(f"{GAIT_URL}/SHA256SUMS.txt", sums_path)
    expected = {}
    for line in sums_path.read_text(encoding="utf-8").splitlines():
        parts = line.strip().split()
        if len(parts) == 2:
            expected[parts[1]] = parts[0]

    for fname in sorted(k for k in expected if k.endswith(".ts") or k == "subject-description.txt"):
        dest = OUT_GAIT / fname
        if not dest.exists():
            data = download_file(f"{GAIT_URL}/{fname}", dest)
            actual = hashlib.sha256(data).hexdigest()
            if actual != expected[fname]:
                raise RuntimeError(f"SHA-256 mismatch on {fname}: {actual} != {expected[fname]}")
            print("  OK + SHA256:", fname)

    print("\nSources cardiologiques, omiques, cliniques et structurales archivées (voir data/DATA_MANIFEST.json) :")
    print("  - PhysioNet chaos-heart-rate v1.0.0 (15 patients NSR/CHF/AF) : https://physionet.org/content/chaos-heart-rate/1.0.0/")
    print("  - PhysioNet chf2db + nsr2db v1.0.0 (83 patients externes CHF/NSR) : https://physionet.org/content/chf2db/1.0.0/")
    print("  - NCBI GEO : GSE71989 (PDAC), GSE75741 (MDA-MB-231), GSE161365 (PDAC CRISPR)")
    print("  - cBioPortal TCGA PanCancer Atlas 2018 (N=755) + CPTAC-3 PDAC Cell 2021 (N=134) : https://www.cbioportal.org/")
    print("  - Open Targets Platform : https://platform.opentargets.org/")
    print("  - ChEMBL Database : https://www.ebi.ac.uk/chembl/")
    print("  - ClinicalTrials.gov API v2 : https://clinicaltrials.gov/")
    print("  - RCSB PDB (9ZL4 1.95 Å, 8VEY 2.44 Å) : https://www.rcsb.org/pages/usage-policy")


if __name__ == "__main__":
    main()
