# TLog 2.22.0 · Independent computational audit

**The original pooled pancreatic survival estimate can be reproduced. Its strength is sensitive to specimen selection.** INHBA is higher in tumor tissue across three processed GEO series. No convincing gain in individual survival prediction was demonstrated after clinical adjustment. No treatment effect is identified. This is a retrospective computational review of public research datasets, not an independent clinical trial, prospective registration or external peer review.

| Research question | Finding | Check the evidence |
|---|---|---|
| Does the release match its source? | 301/301 files match the checkout. The release manifest spans 274 files, excluding all 26 outputs. Across two fresh runs, one changes the anchor's absolute path and one also has seven master JSON floats within declared tolerance. | [Provenance](provenance/README.md) |
| What does TLog itself prove? | A regularity assumption is needed in theorem 1. The flow has no patient trajectory test. A native seal check fails. | [Mathematics, signal and source audit](foundations/REVIEW.md) |
| Is INHBA higher in tumor tissue? | Higher in 49 of 60 paired arrays in GSE62452. Direction agrees across three series. | [Tissue analysis](tissue/README.md) |
| Are the released survival statistics correct? | An independent implementation matches 140 rounded fields. Four TCGA tables and CPTAC total 889 records with 485 deaths. | [Survival methods and transfer](survival/README.md) |
| What happens when histology is checked? | HR 1.233 becomes 1.176 (0.979–1.412) with the published TCGA classification and ductal CPTAC cases. Four additional GEO series do not establish prognosis. | [Clinical and GEO extension](pancreas/README.md) |
| Does adding monolith features improve heart or gait discrimination? | No consistent incremental gain. The original discovery acquisition grid separates cases from controls. | [Cardiac, gait and control audit](cardio/README.md) |
| Is the registry claim supported? | No study matching the joint intervention text screen in 1,260 broadly active interventional records as of the snapshot. | [Search strategy and registry results](registry/README.md) |

The main scientific contribution of this audit is a set of checks for **tissue composition, comparator choice and model transfer**. Keep inference tied to the comparison. Neither differential expression, hazard ratios, crystal structures nor registry searches provide a causal treatment contrast. Existing work on [stromal activin A](https://pmc.ncbi.nlm.nih.gov/articles/PMC8042028/) and [a first-in-human MTAP-selected trial](https://pubmed.ncbi.nlm.nih.gov/39293516/) also precludes describing these themes as new discoveries of this repository.

## Reproducibility

Use the parent bundle's instructions or run the following from the study directory in a Python 3.11 environment. The external inputs are supplied separately from the code, in the sibling inputs directory.

```bash
python -m pip install -r audit_independent/requirements-audit.txt
python -B audit_independent/replay.py --full
```

The driver checks the released files, runs the original nine stages and tests in a fresh temporary copy, reports the strict byte comparison, and applies the documented policy for the anchor path and last-bit master JSON values. It then recreates 21 audit outputs in a separate copy. Without --full the driver omits the upstream recomputation. Use --verify-only for integrity checks. The default comparison reports exact byte matches first and permits numeric differences up to relative 1e-7 or absolute 1e-8 for audit tables only. Run from the original package without editing references. The signed-off claim of any future publication must be reviewed by its authors.

## Further work

[Decision criteria for a new study](NEXT_STUDY.md) and [GitHub review](GITHUB.md) distinguish completed work from recommendations. The name “independent” refers to reimplementation and comparisons against the archived work. Reuse of historical data limits independence of the evidence.
