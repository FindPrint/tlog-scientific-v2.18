# INHBA in pancreatic tissue across three GEO studies

**Mean INHBA expression was higher in tumor tissue in all three datasets.** The reported +6.259 in GSE71989 reproduces for one specific probe. The estimated magnitude depends heavily on probe choice, comparator tissue and processing.

| GEO study | Tumor samples | Comparator samples | Mean difference within study |
|---|---:|---|---:|
| [GSE71989](https://www.ncbi.nlm.nih.gov/geo/query/acc.cgi?acc=GSE71989) | 13 PDAC | 8 normal pancreas | +5.647 |
| [GSE62452](https://www.ncbi.nlm.nih.gov/geo/query/acc.cgi?acc=GSE62452) | 69 tumors | 61 adjacent non-tumor | +1.375 |
| [GSE71729](https://www.ncbi.nlm.nih.gov/geo/query/acc.cgi?acc=GSE71729) | 145 primary tumors | 46 labeled Pancreas_Normal | +1.958 |

The analysis takes the median across eligible INHBA features within each sample and subtracts the comparator mean from the tumor mean. The inputs are the submitters’ **processed expression matrices**. The first two studies used RMA and the third reported processed log2 Cy5 signals. Values are in each matrix's native units. We compared directions without pooling magnitudes or reporting fold changes.

- **Probe sensitivity.** In GSE71989, the sample-level metadata identify one chronic pancreatitis specimen despite a series summary listing 14 cancers. We excluded it. The three exact INHBA probes gave +0.372 for 204926_at, +4.447 for 210511_s_at and +6.259 for 227140_at. The largest value appears in the release. Vendor-sourced normal RNA may introduce a procurement effect.
- **Within-person comparison.** The [GSE62452 pairing key](https://ftp.ncbi.nlm.nih.gov/geo/series/GSE62nnn/GSE62452/suppl/GSE62452_paired_sample_information.xlsx) links 60 complete pairs and leaves 10 arrays without a pairing code. Tumor expression was higher in **49 of 60 pairs**. The mean paired difference was **+1.407** with a 95% percentile bootstrap interval of **[+1.033, +1.786]**, assuming independent pairs. The median paired difference was +1.188. We resampled 60 whole pairs with replacement 20,000 times using seed 71829. The interval omits study selection, processing and measurement uncertainty. The GSE62452 metadata report reuse of the first 90 arrays from GSE28735.
- **Tissue selection.** GSE71729 uses only channel 2 pancreas samples labeled Primary or Normal. The excluded 166 arrays comprise 61 metastases, 17 cell lines and 88 normal samples from other sites. The designation Pancreas_Normal does not establish a healthy donor population.

The full-sample descriptions count arrays. We report an interval only for the explicitly linked pairs. The observation concerns bulk tissue, where stromal and cellular composition may contribute. It cannot establish cell of origin, diagnostic performance, prognosis, causal involvement or treatment response.

## Offline reproduction

Place the six files listed in [sources.csv](sources.csv) together using the indicated local filenames. The manifest gives the original NCBI URLs and SHA-256 fingerprints. From the repository root run the following with Python and NumPy, replacing the directory argument with the folder containing those files.

```sh
python -B audit_independent/tissue/audit_inhba.py --data /path/to/geo
```

The [script](audit_inhba.py) verifies the frozen file hashes, feature mapping, sample column order, group counts and pair assignments. It selects exact gene symbols, accepting repeated identical annotations on GPL6244 and excluding the distinct antisense gene INHBA-AS1. GSE71729 already contains a single gene-level row. The [aggregate results](tissue_contrasts.csv) distinguish differences of group medians from the median of paired differences.
