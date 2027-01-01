# Pancreatic cancer trial registry audit

**No active interventional study meeting the specified text screen was identified.** This is a dated search result with a defined vocabulary. It cannot establish worldwide absence, therapeutic novelty or benefit.

We checked the v2.22.0 claim about activin-related interventions appearing alongside PRMT5 or KRAS/RAS interventions. We reviewed the public ClinicalTrials.gov API v2.0.5 on 31 December 2026 at 21:48–21:49 UTC. The registry reported the same data timestamp before and after retrieval, `2026-12-29T10:00:05`. [Counts and exact search terms](counts.json) and the [study-level public NCT index](nct_index.json) make the search auditable.

## Scope and coverage

All searches used the condition expression `pancreatic cancer OR pancreatic adenocarcinoma OR PDAC OR pancreatic neoplasm`. The search includes broader pancreatic and basket studies. A match does not establish histological confirmation of ductal adenocarcinoma or actual enrollment of a pancreatic cohort.

| Query | Status filter | Records | Page sizes |
|---|---|---:|---|
| Activin, receptors and related terms | All | 5 | 5 |
| MTAP, methylthioadenosine or MAT2A | All | 18 | 18 |
| PRMT5 and selected aliases | All | 15 | 15 |
| KRAS/RAS and selected aliases | All | 223 | 100, 100, 23 |
| No target text filter | Broadly active | 1,633 | 500, 500, 500, 133 |

All ten pages were retrieved through the last page token. Page totals and unique NCT IDs within each query matched the advertised counts. Across the four focused queries, 242 distinct studies were returned, 139 of them active under our definition. The union of all five searches contained 1,736 distinct NCT IDs. Counts overlap and must not be added.

“Broadly active” includes recruiting (951), active but no longer recruiting (349), not yet recruiting (296) and enrolling by invitation (37). This definition includes studies that have not opened enrollment. Of the 1,633 records, 1,260 were interventional and every one had an intervention entry.

## Intersection and manual checks

The [script](search.py) scans all intervention names, alternative names and linked arm labels, without limiting the number of interventions per study. It uppercases text and removes punctuation and spaces. Its broad substring screens use the terms in [counts.json](counts.json). Related terms serve as retrieval aids only. They are not assertions of pharmacological equivalence. MTAP was used as context and cannot establish the presence of a PRMT5 intervention. The script flags a possible intersection at study level if activin terms and either PRMT5 or RAS terms appear. Any future intersection requires checking co-administration within the same arm, eligibility and the type of intervention.

No activin intervention text flag occurred among the 1,260 active interventional records. The focused activin query had no NCT identifier in common with the other three focused queries. Manual review of the five activin search hits in the retrieved fields found the following.

| Record | Registry status | Intervention field review |
|---|---|---|
| [NCT01433263](https://clinicaltrials.gov/study/NCT01433263) | Completed | BYM338 and placebo entries. The condition field lists cachexia. |
| [NCT02262455](https://clinicaltrials.gov/study/NCT02262455) | Completed | STM 434 identified. The conditions include solid tumors. |
| [NCT03042442](https://clinicaltrials.gov/study/NCT03042442) | Completed | Observational biomarker, sample and follow-up entries. |
| [NCT06069297](https://clinicaltrials.gov/study/NCT06069297) | Active, not recruiting | Multimodal prehabilitation. |
| [NCT07883161](https://clinicaltrials.gov/study/NCT07883161) | Not yet recruiting | Nutritional mixture and dietary counseling. |

Only two of the five had an activin-related text flag in the intervention fields. Both had completed. The search can miss unlisted aliases, undisclosed codes, basket trials without indexed pancreatic terms, interventions described solely in narrative fields and registrations outside ClinicalTrials.gov. Registry status can lag actual trial conduct. No efficacy or safety endpoint was analyzed.

## Reproduce the dated analysis

From the scientific repository, pass the directory containing `manifest.json`, `activin.json`, `mtap.json`, `prmt5.json`, `ras.json` and `all_active.json`. Change the path to match the local cache location. Python 3.11 and the standard library suffice for offline replay.

~~~sh
python -B audit_independent/registry/search.py --cache ../inputs/registry
~~~

The cache contains selected public protocol fields and request provenance. No contact fields or participant-level records were requested. The command recreates `counts.json` and `nct_index.json`. The public index contains only registry IDs, status, design, intervention counts and text flags. The original snapshot is separate from these derived files.

For a live refresh use a separate copy of this audit and a new empty cache directory. A refresh requires the ClinicalTrials.gov skill client from the life-sciences-databases plugin 0.1.5, its bundled source-contract helper and Python Requests. The client path points to its script inside that installed package.

~~~sh
python -B audit_independent/registry/search.py --cache NEW_DIRECTORY --client PATH/clinicaltrials_client.py
~~~

Researchers without the client can submit the five `params` objects in [counts.json](counts.json) to the [public API](https://clinicaltrials.gov/api/v2/studies), follow each nextPageToken to exhaustion, and compare the resulting records and retrieval dates. A fresh search measures a later registry state and can yield different counts. Review flagged studies again before interpreting any new results.
