"""Audit a dated, field-limited ClinicalTrials.gov extract. Offline analysis uses the standard library."""
import argparse
import json
import re
import subprocess
import sys
import tempfile
import time
from collections import Counter
from pathlib import Path

HERE = Path(__file__).resolve().parent
CONDITION = "pancreatic cancer OR pancreatic adenocarcinoma OR PDAC OR pancreatic neoplasm"
TERMS = {
    "activin": "Activin OR INHBA OR ActRIIB OR ActRII OR ACVR2B OR ACVR2A OR bimagrumab OR BYM338 OR STM434 OR \"STM 434\" OR garetosmab OR REGN2477 OR sotatercept OR luspatercept OR ACE031 OR ACE011 OR ACE536 OR follistatin",
    "mtap": "MTAP OR methylthioadenosine OR MAT2A",
    "prmt5": "PRMT5 OR \"PRMT 5\" OR navlimetostat OR MRTX1719 OR BMS986504 OR \"BMS-986504\" OR AMG193 OR \"AMG 193\" OR vopimetostat OR TNG462 OR TNG908 OR TNG456 OR AZD3470",
    "ras": "KRAS OR \"K-RAS\" OR \"RAS(ON)\" OR daraxonrasib OR RMC6236 OR \"RMC-6236\" OR zoldonrasib OR RMC9805 OR \"RMC-9805\" OR sotorasib OR adagrasib OR MRTX1133",
}
FIELDS = "NCTId,OverallStatus,StudyType,Condition,InterventionName,InterventionOtherName,InterventionArmGroupLabel"
PARAMS = {name: {"query.cond": CONDITION, "query.term": term, "fields": FIELDS,
                 "countTotal": "true", "pageSize": 100}
          for name, term in TERMS.items()}
ACTIVE = {"RECRUITING", "NOT_YET_RECRUITING", "ENROLLING_BY_INVITATION", "ACTIVE_NOT_RECRUITING"}
PARAMS["all_active"] = {"query.cond": CONDITION, "filter.overallStatus": ",".join(sorted(ACTIVE)),
                        "fields": FIELDS, "countTotal": "true", "pageSize": 500}


def save(path, obj):
    path.write_bytes((json.dumps(obj, indent=2, sort_keys=True, ensure_ascii=False) + "\n").encode("utf-8"))


def call(client, payload):
    for attempt in range(3):
        p = subprocess.run([sys.executable, str(client)], input=json.dumps(payload).encode(),
                           capture_output=True, check=False)
        info = json.loads(p.stdout)
        if info.get("ok"):
            return info
        time.sleep(1 + attempt)
    raise RuntimeError(info["error"])


def fetch(client, folder):
    if folder.exists() and any(folder.iterdir()):
        raise ValueError("Use an empty directory for a new registry snapshot")
    folder.mkdir(parents=True, exist_ok=True)
    def version():
        return call(client, {"action": "request", "path": "/version"})["summary"]
    v = version()
    meta = {"version": v, "searches": {}}
    for group, params in PARAMS.items():
        with tempfile.TemporaryDirectory() as temp:
            result = call(client, {"action": "studies", "params": params,
                                   "save_raw": True, "raw_output_path": str(Path(temp)/"page.json"),
                                   "max_items": 1000, "max_depth": 4, "max_pages": 100, "timeout_sec": 60})
            if result["next_page_token"]:
                raise RuntimeError("Pagination incomplete")
            paths = result.get("raw_page_paths") or [result["raw_output_path"]]
            pages = [json.loads(Path(p).read_bytes()) for p in paths]
            studies = [s["protocolSection"] for page in pages for s in page["studies"]]
            if not len(studies) == result["record_count_available"] == pages[0]["totalCount"]:
                raise RuntimeError("Total count mismatch")
            meta["searches"][group] = {
                "params": params, "page_sizes": [len(p["studies"]) for p in pages],
                "total": len(studies), "next_page": bool(pages[-1].get("nextPageToken")),
                "sources": result.get("sources", []), "checked_sources": result.get("checked_sources", [])}
            save(folder / (group + ".json"), studies)
            print(group, len(studies), flush=True)
    if version() != v:
        raise RuntimeError("Registry version changed during retrieval")
    save(folder / "manifest.json", meta)

# Inclusive text screens only. Flags include diagnostics, biomarkers and unrelated modalities.
LABELS = {key: [re.sub("[^A-Z0-9]", "", word.upper()) for word in term.split(" OR ")]
          for key, term in TERMS.items()}
LABELS["prmt5"].extend(["ANVUMETOSTAT"])
LABELS["ras"].extend(["ELIRONRASIB", "RMC6291", "MRTX849", "AMG510"])


def analyze(folder):
    meta = json.loads((folder / "manifest.json").read_bytes())
    rows, index, sets = {}, {}, {}
    for name, params in PARAMS.items():
        record = meta["searches"][name]
        data = json.loads((folder / (name + ".json")).read_bytes())
        if (record["params"] != params or record["total"] != len(data)
                or sum(record["page_sizes"]) != len(data) or record["next_page"]):
            raise ValueError(f"Query metadata mismatch for {name}")
        sets[name] = set()
        for d in data:
            nct = d["identificationModule"]["nctId"]
            if not re.fullmatch(r"NCT[0-9]{8}", nct):
                raise ValueError("Bad study ID")
            if nct in rows and rows[nct] != d:
                raise ValueError("Registry disagreement between pages or searches")
            rows[nct] = d
            sets[name].add(nct)
        if len(sets[name]) != len(data):
            raise ValueError("Duplicate NCT ID within a query")
    for nct, row in sorted(rows.items()):
        interventions = row.get("armsInterventionsModule", {}).get("interventions", [])
        status = row["statusModule"].get("overallStatus")
        kind = row.get("designModule", {}).get("studyType")
        labels = []
        for i in interventions:
            labels.extend([i.get("name", ""), *i.get("otherNames", []), *i.get("armGroupLabels", [])])
        tokens = [re.sub("[^A-Z0-9]", "", text.upper()) for text in labels]
        marks = sorted(k for k, terms in LABELS.items() if any(
            term in text for term in terms for text in tokens))
        index[nct] = {"query": sorted(name for name, ids in sets.items() if nct in ids),
                      "overall_status": status, "study_type": kind,
                      "number_of_interventions": len(interventions), "text_flags": marks}
    focused = set.union(*(sets[name] for name in TERMS))
    active = {n for n, v in index.items() if v["overall_status"] in ACTIVE}
    if active != sets["all_active"]:
        raise ValueError("Broad active set and active query records disagree")
    inter = {n for n in active if index[n]["study_type"] == "INTERVENTIONAL"}
    hit = {n for n in index if "activin" in index[n]["text_flags"]}
    joint = {n for n in hit if set(index[n]["text_flags"]) & {"prmt5", "ras"}}
    result = {"version": meta["version"], "queries": {
        name: {k: v for k, v in info.items() if k != "sources"} |
        {"retrieved_at": (info.get("sources") or info.get("checked_sources"))[0]["retrieved_at"]}
        for name, info in meta["searches"].items()},
        "active_statuses": sorted(ACTIVE), "normalized_text_terms": LABELS,
        "all_unique": len(index), "focused_unique": len(focused),
        "focused_active": len(focused & active), "active_all_types": len(active),
        "active_interventional": len(inter),
        "active_interventional_missing_interventions": sum(
            index[n]["number_of_interventions"] == 0 for n in inter),
        "active_status_counts": dict(Counter(index[n]["overall_status"] for n in active)),
        "activin_query_ids": sorted(sets["activin"]),
        "activin_query_with_other_focused_query": sorted(
            sets["activin"] & (sets["prmt5"] | sets["ras"] | sets["mtap"])),
        "activin_text_flags": sorted(hit), "active_interventional_activin_flags": sorted(hit & inter),
        "activin_and_prmt5_or_ras_flags": sorted(joint),
        "active_interventional_joint_ids_for_manual_review": sorted(joint & inter)}
    save(HERE / "counts.json", result)
    save(HERE / "nct_index.json", index)
    print(json.dumps({k: v for k, v in result.items() if k not in ("queries", "normalized_text_terms")}))


if __name__ == "__main__":
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--cache", type=Path, required=True)
    parser.add_argument("--client", type=Path, help="Fetch a new snapshot with clinicaltrials_client.py")
    args = parser.parse_args()
    if args.client:
        fetch(args.client, args.cache)
    analyze(args.cache)
