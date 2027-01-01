#!/usr/bin/env python3
# -*- coding: utf-8 -*-
"""
Téléchargeur et vérificateur SHA-256 indépendant des sources publiques de l'Étape B (v2.23.1).

Aucune donnée patient individuelle n'est stockée dans Git : ce script télécharge (ou vérifie en cache local
`inputs_stage_b/`) exactement les fichiers publics requis par B1 et B2 auprès de leurs fournisseurs officiels,
puis contrôle chaque empreinte SHA-256 avant toute exécution :
  - BioStudies / ArrayExpress E-MTAB-6134 (`SDRF`, `ProcessedExpression.tsv`) + NCBI `GPL13667`
  - PhysioNet `ltstdb v1.0.0` (`SHA256SUMS.txt`, `RECORDS`, 80 × `.hea`/`.atr`/`.cnt`)
  - PhysioNet `autonomic-aging-cardiovascular v1.0.0` (`SHA256SUMS.txt`, `subject-info.csv`,
    15+15 femmes `Sex==1` [sélection originale v2.23.0] ET 15+15 hommes `Sex==0` [erratum v2.23.1]).
"""

from __future__ import annotations

import csv
import hashlib
import os
import time
import urllib.request
from concurrent.futures import ThreadPoolExecutor
from pathlib import Path
from typing import Dict, List, Tuple

ROOT = Path(__file__).resolve().parent.parent
CACHE = Path(os.getenv("TLOG_STAGE_B_CACHE", str(ROOT / "inputs_stage_b"))).resolve()
UA = {"User-Agent": "Mozilla/5.0 Tlog-Scientific/2.23.1"}

EMTAB_SPECS: List[Tuple[str, str, str, int]] = [
    (
        "E-MTAB-6134.sdrf.txt",
        "https://ftp.ebi.ac.uk/biostudies/fire/E-MTAB-/134/E-MTAB-6134/Files/E-MTAB-6134.sdrf.txt",
        "30a06b50018329f7b9522932bc8f972bae370f180c0bdabffc99bbfbf39f4200",
        235079,
    ),
    (
        "GPL13667_platform.txt",
        "https://www.ncbi.nlm.nih.gov/geo/query/acc.cgi?acc=GPL13667&targ=self&form=text&view=data",
        "dcdc398a6fffcb5b427ee595237e9a3cfe771aad3107406c14cf6bf71614ff24",
        160946001,
    ),
    (
        "ProcessedExpression.tsv",
        "https://ftp.ebi.ac.uk/biostudies/fire/E-MTAB-/134/E-MTAB-6134/Files/ProcessedExpression.tsv",
        "5f241ced40d474649fd660fcdc080714f88fbd2a62ffd33e97a5a93536cd048e",
        258465074,
    ),
]

LTSTDB_BASE = "https://physionet.org/files/ltstdb/1.0.0"
LTSTDB_SUMS_SHA = "88b8c6d17451d758defb3355526430d607f0eeccf7fc9bb7dc992cde212c220e"

AA_BASE = "https://physionet.org/files/autonomic-aging-cardiovascular/1.0.0"
AA_SUMS_SHA = "e28d7b0dec258039a7ffebebe91189c2e2f0b6197add0b97b63428ef48ba85ca"


def sha256_file(path: Path) -> str:
    h = hashlib.sha256()
    with path.open("rb") as f:
        for chunk in iter(lambda: f.read(1 << 20), b""):
            h.update(chunk)
    return h.hexdigest()


def download_verified(job: Tuple[str, Path, str | None]) -> str:
    url, dest, expected = job
    if dest.exists() and dest.stat().st_size > 0:
        act = sha256_file(dest)
        if expected is None or act == expected:
            return dest.name
    dest.parent.mkdir(parents=True, exist_ok=True)
    tmp = dest.with_suffix(dest.suffix + ".part")
    expected_len: int | None = None
    for attempt in range(25):
        try:
            cur = tmp.stat().st_size if tmp.exists() else 0
            headers = dict(UA)
            if cur > 0:
                headers["Range"] = f"bytes={cur}-"
            req = urllib.request.Request(url, headers=headers)
            with urllib.request.urlopen(req, timeout=180) as resp:
                status = getattr(resp, "status", 200)
                if cur > 0 and status == 206:
                    cr = resp.headers.get("Content-Range", "")
                    if "/" in cr and cr.rsplit("/", 1)[1].isdigit():
                        expected_len = int(cr.rsplit("/", 1)[1])
                    mode = "ab"
                else:
                    cl_hdr = resp.headers.get("Content-Length")
                    if cl_hdr is not None and cl_hdr.isdigit():
                        expected_len = int(cl_hdr)
                    cur = 0
                    mode = "wb"
                with tmp.open(mode) as out:
                    while True:
                        chunk = resp.read(1 << 19)
                        if not chunk:
                            break
                        out.write(chunk)
                        cur += len(chunk)
            if expected_len is not None and cur < expected_len:
                raise RuntimeError(f"Partial transfer for {dest.name}: {cur}/{expected_len} bytes")
            if expected_len is not None and cur > expected_len:
                tmp.unlink(missing_ok=True)
                raise RuntimeError(f"Oversized transfer for {dest.name}: {cur}>{expected_len} bytes")
            act = sha256_file(tmp)
            if expected is not None and act != expected:
                tmp.unlink(missing_ok=True)
                raise RuntimeError(f"SHA-256 mismatch for {dest.name}: {act} != {expected}")
            tmp.replace(dest)
            return dest.name
        except Exception:
            if attempt == 24:
                raise
            time.sleep(min(5.0, 0.5 * (attempt + 1)))
    raise RuntimeError("Unreachable")


def parse_sums(path: Path) -> Dict[str, str]:
    out: Dict[str, str] = {}
    for line in path.read_text(encoding="utf-8").splitlines():
        parts = line.strip().split()
        if len(parts) == 2:
            out[parts[1]] = parts[0]
    return out


def main() -> int:
    # 1. E-MTAB-6134 + GPL13667
    em_dir = CACHE / "emtab6134"
    for fname, url, exp_sha, exp_bytes in EMTAB_SPECS:
        dest = em_dir / fname
        download_verified((url, dest, exp_sha))
        if dest.stat().st_size != exp_bytes:
            raise RuntimeError(f"Size mismatch for {fname}: {dest.stat().st_size} != {exp_bytes}")
    print(f"E-MTAB-6134 / GPL13667 verified: {len(EMTAB_SPECS)}/{len(EMTAB_SPECS)}")

    # 2. PhysioNet ltstdb v1.0.0 (SHA256SUMS, RECORDS, 80 x {.hea, .atr, .cnt})
    lt_dir = CACHE / "physionet_stage_b" / "ltstdb"
    download_verified((f"{LTSTDB_BASE}/SHA256SUMS.txt", lt_dir / "SHA256SUMS.txt", LTSTDB_SUMS_SHA))
    lt_sums = parse_sums(lt_dir / "SHA256SUMS.txt")
    download_verified((f"{LTSTDB_BASE}/RECORDS", lt_dir / "RECORDS", lt_sums["RECORDS"]))
    uniq_recs = []
    seen = set()
    for r in (lt_dir / "RECORDS").read_text(encoding="utf-8").splitlines():
        p = r[:5]
        if p not in seen:
            seen.add(p)
            uniq_recs.append(r)
    if len(uniq_recs) != 80:
        raise RuntimeError(f"Expected 80 unique ltstdb patients, got {len(uniq_recs)}")
    lt_jobs = [
        (f"{LTSTDB_BASE}/{r}{ext}", lt_dir / f"{r}{ext}", lt_sums[f"{r}{ext}"])
        for r in uniq_recs
        for ext in (".hea", ".atr", ".cnt")
    ]
    with ThreadPoolExecutor(4) as pool:
        list(pool.map(download_verified, lt_jobs))
    print(f"PhysioNet ltstdb verified: {len(lt_jobs)} data/label files + 2 metadata files")

    # 3. PhysioNet autonomic-aging-cardiovascular v1.0.0 (women Sex==1 AND men Sex==0)
    aa_dir = CACHE / "physionet_stage_b" / "aa"
    download_verified((f"{AA_BASE}/SHA256SUMS.txt", aa_dir / "SHA256SUMS.txt", AA_SUMS_SHA))
    aa_sums = parse_sums(aa_dir / "SHA256SUMS.txt")
    download_verified((f"{AA_BASE}/subject-info.csv", aa_dir / "subject-info.csv", aa_sums["subject-info.csv"]))
    with (aa_dir / "subject-info.csv").open(encoding="utf-8-sig") as fp:
        rows = list(csv.DictReader(fp))
    aa_jobs = []
    for sex_code in (1, 0):  # 1 = women (original v2.23.0 selection), 0 = men (erratum v2.23.1)
        for dev in (0, 1):
            elig = [
                f"{int(r['ID']):04d}"
                for r in rows
                if r["Age_group"] == "2"
                and r["Length"] == "15"
                and r["Sex"] == str(sex_code)
                and r["Device"] == str(dev)
                and r["BMI"]
                and 21.0 <= float(r["BMI"]) <= 27.0
            ]
            if len(elig) < 15:
                raise RuntimeError(f"Insufficient subjects for sex={sex_code}, device={dev}: {len(elig)}")
            for sid in elig[:15]:
                for ext in (".hea", ".dat"):
                    aa_jobs.append((f"{AA_BASE}/{sid}{ext}", aa_dir / f"{sid}{ext}", aa_sums[f"{sid}{ext}"]))
    with ThreadPoolExecutor(4) as pool:
        list(pool.map(download_verified, aa_jobs))
    print(f"PhysioNet autonomic-aging verified: {len(aa_jobs)} waveform/header files (women + men) + 2 metadata files")
    return 0


if __name__ == "__main__":
    raise SystemExit(main())
