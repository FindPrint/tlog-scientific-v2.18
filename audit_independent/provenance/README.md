# Offline release audit · v2.22.0

**The released files match the archived checkout. Fresh-run byte matching depends on the output location.** The archived comparison in [release.json](release.json) has 25 of 26 outputs byte-identical; the remaining JSON embeds an absolute local path at `/source`. A more recent replay from a different path has 24 of 26 outputs byte-identical. Its anchor has the same path relocation and the master JSON has seven last-bit floating-point differences, each within relative 1e-7 / absolute 1e-8. [latest_full_replay.json](latest_full_replay.json) records the latest strict result separately from the allowed replay policy.

| Check | Observed coverage |
|---|---|
| [Upstream manifest](../../SHA256SUMS.txt) | 274 of 274 pass, including zero files under `results/` |
| [Data inventory](../../data/DATA_MANIFEST.json) | All 242 source entries match sizes and digests. These are included in the 274. The monolith is checked separately. |
| [Independent output contract](RESULTS.sha256) | All 26 archived outputs match this additional reference |
| Original source ZIP and verified release ZIP | All 301 files in each match the checkout, including the root manifest |
| Archived evidence rerun | 275 unchanged inputs including the root manifest, 25 byte-identical results and one path difference |
| Latest full replay | 24 byte-identical results, one anchor path relocation and one master JSON within numerical tolerance; no missing or extra results |

The [release](https://github.com/FindPrint/tlog-scientific-v2.18/releases/tag/v2.22.0) ZIP has 4,037,499 bytes. Its checksum sidecar, standalone white paper and standalone upstream manifest match. The ZIP comments contain commit `10e9d601cba6875623afbab882cc72b6d914ca79`. These are consistency checks. They establish neither authorship nor validity of the scientific conclusions.

## Run from an unchanged checkout with the audit folder added

The standard-library verifier makes no network calls. It writes [summary.json](summary.json) after verifying the original references. It never regenerates the pinned [output checksums](RESULTS.sha256). Run the original pipeline in a separate copy because it overwrites its results. The following examples assume that copy is in `../run`.

```bash
python audit_independent/provenance/verify.py
python audit_independent/provenance/verify.py --compare-run ../run
python audit_independent/provenance/verify.py --compare-run ../run --allow-source-path --report audit_independent/provenance/latest_full_replay.json
```

Strict checks return a nonzero status on changed, extra or missing outputs. The optional replay policy accepts only (a) a relocation of the serialized top-level `source` path in `volet0_monolithe_ancres_cli_bidmc01_pleth.json`, preserving the same temporary filename, and (b) last-bit differences in the master JSON if every parsed value agrees within relative 1e-7 / absolute 1e-8. It reports both deviations and leaves the strict byte check failed. The archived files always undergo strict checks.

For a complete offline recheck, put the four release assets in one evidence directory alongside a `run/` project copy and optionally a `source.zip` produced by `git archive --format=zip 10e9d601cba6875623afbab882cc72b6d914ca79` without a prefix. Replace `../evidence` below with that directory. A strict output mismatch returns status 1 after recording the comparison in `release.json`.

```bash
python audit_independent/provenance/verify.py --evidence ../evidence
```

For the next release, make the top-level `source` field portable in [the monolith bridge](../../src/tlog_monolithe_bridge.py) before writing the anchor JSON. Generate results into an empty output directory and verify every expected file against a reviewed, versioned contract in CI. Preserve the present release for comparison.
