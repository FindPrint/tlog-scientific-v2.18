# GitHub scope and release review

The full computation and source review concern [FindPrint/tlog-scientific-v2.18](https://github.com/FindPrint/tlog-scientific-v2.18/tree/10e9d601cba6875623afbab882cc72b6d914ca79). The scientific release is v2.22.0 despite the repository name. Main and the [tag](https://github.com/FindPrint/tlog-scientific-v2.18/releases/tag/v2.22.0) pointed to the same commit during review. The [Actions run](https://github.com/FindPrint/tlog-scientific-v2.18/actions/runs/53038495009) completed successfully including the pipeline, pytest and SHA step. An Actions success verifies the workflow as written. There is no result file under the original checksum list. The new independent output list fills this gap for the archived snapshot.

The historical [archive at 081cea8](https://github.com/FindPrint/theoreme-tlog-archive/tree/081cea8bef562e988782c4854aeb471bd650396b) is the reference for mathematical notes and monolith bytes. Do not replace the monolith or recompute its internal seal to hide the failed check. Trace the difference back to a signed source and issue a separate, documented revision.

## Related public work

We reviewed the public repository map and the relevant README files. Earlier pipelines and every historical experiment in the account were not rerun.

| Repository | Interpretation |
|---|---|
| [tlogNext-cancer-pdac](https://github.com/FindPrint/tlogNext-cancer-pdac) | The older v6.2 project has its own hypotheses, source populations, null models and prior CPTAC analyses. Carry forward the negative results and identify any reuse of patient sources. |
| [tlogNext-pdac-phase2](https://github.com/FindPrint/tlogNext-pdac-phase2) | Already uses GSE62452 and GSE71729 for another question. Neither is a pristine project-level holdout. |
| [pdac-systems-evidence-preclinical](https://github.com/FindPrint/pdac-systems-evidence-preclinical) | Useful precedent for maintaining a separation between observational, simulated and experimental evidence. A repository blueprint cannot establish clinical efficacy. |
| [pancreatic-cancer-open-data-reproducibility](https://github.com/FindPrint/pancreatic-cancer-open-data-reproducibility) and [tlogNext-pipeline-actions](https://github.com/FindPrint/tlogNext-pipeline-actions) | Their README files point back to the consolidated project. Do not count mirrors as independent replications. |

## Release recommendations

1. Keep v2.22.0 immutable. Add a dated correction at the top of the next README and white paper. State the exact cohort rule and compare the same endpoints with and without filtering. Put French and English abstracts next to the evidence tables.
2. Keep the code, data snapshots and output checksums separate. In CI, start with an empty output directory, verify complete expected filenames, then hash portable artifacts. Use numerical tolerances only when explicitly documented. Record operating system and dependency versions.
3. Publish acquisition queries and transformations for every snapshot, especially selection and normalization for C2. The original downloader cannot recreate the full release from the primary sources. Keep patient-level files out of public additions and review third-party redistribution terms. The release contains a local absolute path. Strip it from new artifacts.
4. Link each claim to its dataset, test family, figure, confidence interval and falsifying observation. Do not label successful execution, geometric proximity, a hard-coded classification or a nonsignificant comparison as proof of clinical benefit. Compute BH from unrounded values and report the selection process.
5. Put version-specific citation metadata and source licenses beside the reproducibility instructions. The presence of Zenodo metadata alone does not verify that a DOI was issued. This audit did not create a DOI, commit, pull request or public release.
