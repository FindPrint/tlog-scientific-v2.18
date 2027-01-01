"""Offline integrity checks for TLog v2.22.0. The reference file is never regenerated."""
from __future__ import annotations

import argparse
import hashlib
import json
import math
import re
import sys
import zipfile
from pathlib import Path


OUT = Path(__file__).resolve().parent
ROOT = OUT.parents[1]
SUMS = "SHA256SUMS.txt"
DATA = "data/DATA_MANIFEST.json"
CONTRACT = "RESULTS.sha256"
RELEASE = "tlog-scientific-v2.22.0-verified.zip"
PAPER = "LIVRE_BLANC_TLOG_v2.22.0.md"
ANCHOR = "results/volet0_monolithe_ancres_cli_bidmc01_pleth.json"
MASTER = "results/resultats_complets_v2_22_0.json"
COMMIT = "10e9d601cba6875623afbab882cc72b6d914ca79"
SUMS_SHA = "399dd00595a162488e3a59c0fe895e9f7c903aa3ba11468359edc0aa85c7209f"
CONTRACT_SHA = "cdda67483ccd8279aa95a4c48722b67d449c945acd90fa94bd4417599012c574"
RELEASE_SHA = "dca0aa40ce5155a2d382fd690151ba61893b0b6375609504d9f9822529dd3941"


def digest(data):
    return hashlib.sha256(data).hexdigest()


def save(name, obj):
    (OUT / name).write_bytes((json.dumps(obj, ensure_ascii=False, indent=2) + "\n").encode())


def require(condition, message):
    if not condition:
        raise ValueError(message)


def manifest(path, expected_sha, count):
    blob = path.read_bytes()
    require(digest(blob) == expected_sha, f"Unexpected reference content in {path.name}")
    lines = blob.decode("utf-8").splitlines()
    mapping = {row[66:]: row[:64] for row in lines}
    require(len(lines) == len(mapping) == count, f"Invalid reference count in {path.name}")
    return mapping


def fingerprint(root, names):
    return {name: digest((root / name).read_bytes()) for name in names if (root / name).is_file()}


def result_names(root):
    return {p.relative_to(root).as_posix() for p in (root / "results").rglob("*") if p.is_file()}


def compare(expected, actual):
    changed = {name: actual[name] for name in sorted(expected.keys() & actual.keys())
               if expected[name] != actual[name]}
    return dict(expected=len(expected), identical=len(expected.keys() & actual.keys()) - len(changed),
                missing=sorted(expected.keys() - actual.keys()), extra=sorted(actual.keys() - expected.keys()),
                changed_sha256=changed, exact=expected == actual)


def numerically_equal(expected, actual):
    if isinstance(expected, dict):
        return isinstance(actual, dict) and expected.keys() == actual.keys() and all(
            numerically_equal(expected[k], actual[k]) for k in expected
        )
    if isinstance(expected, list):
        return isinstance(actual, list) and len(expected) == len(actual) and all(
            numerically_equal(a, b) for a, b in zip(expected, actual)
        )
    if expected == actual:
        return True
    if isinstance(expected, (int, float)) and not isinstance(expected, bool) and \
            isinstance(actual, (int, float)) and not isinstance(actual, bool):
        return math.isclose(float(expected), float(actual), rel_tol=1e-7, abs_tol=1e-8)
    return False


def verify_root():
    original = manifest(ROOT / SUMS, SUMS_SHA, 274)
    outputs = manifest(OUT / CONTRACT, CONTRACT_SHA, 26)
    require(all(n.startswith("results/") for n in outputs), "Unexpected reference paths")
    check = compare(original, fingerprint(ROOT, original))
    independent = compare(outputs, fingerprint(ROOT, result_names(ROOT)))
    require(check["exact"], "Upstream files differ: " + json.dumps(check))
    require(independent["exact"], "Archived results differ: " + json.dumps(independent))
    doc = json.loads((ROOT / DATA).read_bytes())
    entries = [record for source in doc["sources"] for record in source["files"]]
    require(len(entries) == len({r["path"] for r in entries}) == 242, "Bad data inventory")
    for r in entries + [doc["monolithe_reference"]]:
        name = r["path"]
        require(original.get(name) == r["sha256"] and (ROOT / name).stat().st_size == r["bytes"],
                f"Data size or hash mismatch for {name}")
    require(not any(p.startswith("results/") for p in original), "Unexpected result coverage")
    all_files = {**original, SUMS: SUMS_SHA, **outputs}
    report = {
        "version": doc["manifest_version"], "commit_reference": COMMIT,
        "upstream_manifest": {"sha256": SUMS_SHA, **check, "results_covered": 0},
        "data_manifest": {"sha256": original[DATA], "entries_with_matching_hash_and_size": len(entries),
                          "all_entries_also_in_upstream_manifest": True, "monolith_verified_separately": True,
                          "source_group_counts": {s["name"]: len(s["files"]) for s in doc["sources"]}},
        "independent_results_contract": {"sha256": CONTRACT_SHA, **independent},
        "referenced_upstream_files_including_manifest_itself": len(all_files),
        "known_nonportable_metadata": {"file": ANCHOR, "json_pointer": "/source"},
    }
    save("summary.json", report)
    print("Upstream 274/274, data 242/242, archived results 26/26. Upstream covers 0 results.")
    return all_files, outputs


def redacted_anchor(blob):
    """Replace only the serialized top-level source path, preserving every other byte."""
    value = json.loads(blob)["source"]
    normalized = value.replace("\\", "/")
    require(re.match(r"^(?:[A-Za-z]:)?/", normalized) and
            normalized.endswith("/results/_tmp_bidmc01_pleth_clean.csv"), "Unexpected anchor source")
    field = b'  "source": ' + json.dumps(value, ensure_ascii=False).encode("utf-8")
    require(blob.count(field) == 1, "Unexpected source field layout")
    return blob.replace(field, b'  "source": "<redacted>/_tmp_bidmc01_pleth_clean.csv"')


def compare_run(run, outputs):
    actual = fingerprint(run, result_names(run))
    check = compare(outputs, actual)
    changed = set(check["changed_sha256"])
    check["source_path_relocation"] = False
    check["numeric_tolerance_files"] = []
    check["replay_policy_passed"] = False
    if not check["missing"] and not check["extra"]:
        path_ok = ANCHOR not in changed
        if ANCHOR in changed:
            archived = redacted_anchor((ROOT / ANCHOR).read_bytes())
            try:
                rerun = redacted_anchor((run / ANCHOR).read_bytes())
            except (ValueError, TypeError, KeyError, AttributeError):
                return check
            path_ok = archived == rerun
            if path_ok:
                check.update(source_path_relocation=True, changed_json_pointer="/source",
                             shared_redacted_sha256=digest(archived))
        allowed = changed - ({ANCHOR} if ANCHOR in changed and path_ok else set())
        if allowed == {MASTER} and numerically_equal(
            json.loads((ROOT / MASTER).read_bytes()), json.loads((run / MASTER).read_bytes())
        ):
            check["numeric_tolerance_files"] = [MASTER]
        elif not allowed:
            check["numeric_tolerance_files"] = []
        else:
            return check
        check["replay_policy_passed"] = path_ok
    return check


def zip_inventory(path, expected, prefix):
    with zipfile.ZipFile(path) as z:
        files = [f for f in z.infolist() if not f.is_dir()]
        require(len(files) == len({f.filename for f in files}) and
                all(f.filename.startswith(prefix) for f in files), "Unexpected ZIP layout")
        # Read by member, never extract paths. zipfile checks member CRC on read.
        contents = {f.filename.removeprefix(prefix): digest(z.read(f)) for f in files}
        commit = z.comment.decode("ascii")
    summary = compare(expected, contents)
    require(summary["exact"] and commit == COMMIT, f"Inconsistent archive {path.name}")
    return dict(file=path.name, sha256=digest(path.read_bytes()), bytes=path.stat().st_size,
                commit_in_zip_comment=commit, all_member_crc_checked=True,
                results_matching=sum(p.startswith("results/") for p in contents), **summary)


def evidence(folder, expected, outputs):
    z = zip_inventory(folder / RELEASE, expected, "tlog-scientific-v2.22.0/")
    sidecar = (folder / (RELEASE + ".sha256")).read_text(encoding="utf-8").split()
    require(sidecar == [RELEASE_SHA, RELEASE] and z["sha256"] == RELEASE_SHA, "Release checksum mismatch")
    assets = {name: expected[name] for name in (SUMS, PAPER)}
    attached = compare(assets, fingerprint(folder, assets))
    require(attached["exact"], "Release manifest or white paper mismatch")
    report = {"release_zip": z, "sidecar_matches_pinned_digest": True,
              "standalone_assets_sha256": assets}
    if (folder / "source.zip").is_file():
        report["source_zip"] = zip_inventory(folder / "source.zip", expected, "")
    inputs = {name: h for name, h in expected.items() if name not in outputs}
    run = folder / "run"
    check = compare(inputs, fingerprint(run, inputs))
    require(check["exact"], "Rerun upstream contents differ: " + json.dumps(check))
    report["rerun_upstream_including_manifest"] = check
    report["rerun_results"] = compare_run(run, outputs)
    save("release.json", report)
    return report["rerun_results"]


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    mode = parser.add_mutually_exclusive_group()
    mode.add_argument("--evidence", type=Path, help="Folder containing release assets and run/")
    mode.add_argument("--compare-run", type=Path, help="Separate project root containing regenerated results/")
    parser.add_argument("--report", type=Path, help="Write the comparison JSON to this path")
    parser.add_argument("--allow-source-path", action="store_true",
                        help="Accept only relocation of the known temporary path in a separate run")
    args = parser.parse_args()
    expected, outputs = verify_root()
    if args.evidence:
        check = evidence(args.evidence, expected, outputs)
    elif args.compare_run:
        check = compare_run(args.compare_run, outputs)
    else:
        return 0
    print(json.dumps(check, indent=2))
    if args.report:
        args.report.write_text(json.dumps(check, ensure_ascii=False, indent=2) + "\n", encoding="utf-8")
    if not check["exact"] and args.allow_source_path and check["replay_policy_passed"]:
        print("Strict byte comparison FAILED. Only the documented anchor path relocation and/or master JSON floating-point round-off passed the replay policy.")
        return 0
    return 0 if check["exact"] else 1


if __name__ == "__main__":
    try:
        sys.exit(main())
    except (OSError, KeyError, ValueError, zipfile.BadZipFile) as exc:
        print(f"Verification failed: {exc}", file=sys.stderr)
        sys.exit(1)
