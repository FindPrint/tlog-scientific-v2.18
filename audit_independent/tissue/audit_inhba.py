"""Reconstruct INHBA tissue contrasts from processed GEO matrices and a pairing key."""
import argparse
import csv
import gzip
import hashlib
from pathlib import Path
import xml.etree.ElementTree as ET
from zipfile import ZipFile

import numpy as np

HERE = Path(__file__).resolve().parent
PAIR_FILE = "GSE62452_paired_sample_information.xlsx"
SERIES = {
    "GSE71989": ("GPL570", "!Sample_characteristics_ch1", "tissue subtype: PDAC",
                 "tissue subtype: normal pancreatic tissue", (13, 8, 1), "normal pancreas"),
    "GSE62452": ("GPL6244", "!Sample_characteristics_ch1", "tissue: Pancreatic tumor",
                 "tissue: adjacent pancreatic non-tumor", (69, 61, 0), "adjacent non-tumor"),
    "GSE71729": ("GPL20769", "!Sample_source_name_ch2", "Pancreas_Primary",
                 "Pancreas_Normal", (145, 46, 166), "Pancreas_Normal"),
}


def check(condition, message):
    if not condition:
        raise ValueError(message)


def probes(data, platform):
    if platform == "GPL20769":
        return {"INHBA"}
    hits = set()
    with gzip.open(data / (platform + ".annot.gz"), "rt", errors="replace", encoding="utf8") as f:
        for line in f:
            if line.startswith("!platform_table_begin"):
                break
        symbol = next(f).split("\t").index("Gene symbol")
        for line in f:
            fields = line.split("\t", 4)
            if len(fields) > symbol and set(fields[symbol].split("///")) == {"INHBA"}:
                hits.add(fields[0])
    return hits


def matrix(data, series):
    platform, field, case, ref, counts, _ = SERIES[series]
    targets = probes(data, platform)
    features, labels, ids = {}, None, []
    with gzip.open(data / (series + ".gz"), "rt", encoding="utf8", errors="replace") as f:
        for line in f:
            if line.startswith("!series_matrix_table_begin"):
                break
            row = next(csv.reader([line], delimiter="\t"))
            if not row:
                continue
            if row[0] == "!Sample_geo_accession":
                ids = row[1:]
            if row[0] == "!Sample_platform_id":
                check(set(row[1:]) == {platform}, "Platform mismatch")
            if row[0] == field and case in row and ref in row:
                check(labels is None, "Ambiguous tissue field")
                labels = np.array(row[1:])
        header = next(csv.reader([next(f)], delimiter="\t"))
        check(header[1:] == ids and len(set(ids)) == len(ids) == len(labels), "Column mapping")
        for line in f:
            key, _, rest = line.partition("\t")
            key = key.strip('"')
            if key in targets:
                check(key not in features, "Duplicate probe ID")
                features[key] = np.array(rest.rstrip().split("\t"), float)
    check(targets and set(features) == targets, "Missing INHBA probe")
    t, n = labels == case, labels == ref
    check((t.sum(), n.sum(), (~(t | n)).sum()) == counts, "Unexpected group sizes")
    check(all(len(v) == len(ids) and np.isfinite(v).all() for v in features.values()), "Invalid value")
    if series == "GSE71989":
        check(labels[~(t | n)].tolist() == ["tissue subtype: CP"], "Review exclusion")
    return ids, t, n, features


def pairs(data, ids, tumor, x):
    # Read only the first sheet of the fixed, hash-checked GEO sample key.
    with ZipFile(data / PAIR_FILE) as z:
        shared = ["".join(t.text or "" for t in node.findall(".//{*}t"))
                  for node in ET.fromstring(z.read("xl/sharedStrings.xml"))]
        rows = ET.fromstring(z.read("xl/worksheets/sheet1.xml")).findall(".//{*}row")
    groups, seen = {}, set()
    for row in rows[1:]:
        r = {c.get("r")[0]: shared[int(c.findtext("{*}v"))] if c.get("t") == "s"
             else c.findtext("{*}v") for c in row}
        i = ids.index(r["A"])
        check(i not in seen and r["C"] == ("T" if tumor[i] else "N"), "Pair key disagreement")
        seen.add(i)
        if r.get("D"):
            g = groups.setdefault(r["D"], {})
            check(r["C"] not in g, "Repeated tissue for pair")
            g[r["C"]] = x[i]
    check(len(seen) == 130 and len(groups) == 60 and
          all(set(g) == {"T", "N"} for g in groups.values()), "Pair count")
    return np.array([[v["T"], v["N"]] for v in groups.values()]).T


def summary(series, method, target, a, b, paired=False):
    _, _, _, _, counts, description = SERIES[series]
    out = dict(series=series, method=method, feature=target, comparator=description,
               n_tumor=len(a), n_reference=len(b), excluded=sum(counts)-len(a)-len(b),
               mean_tumor=a.mean(), mean_reference=b.mean(), mean_difference=a.mean()-b.mean(),
               difference_of_medians=np.median(a)-np.median(b),
               median_paired_difference="", pairs_higher="", paired_mean_low95="", paired_mean_high95="")
    if paired:
        d = a - b
        draws = np.random.default_rng(71829).choice(d, size=(20000, len(d))).mean(axis=1)
        lo, hi = np.quantile(draws, [0.025, 0.975])
        out.update(median_paired_difference=np.median(d), pairs_higher=int((d > 0).sum()),
                   paired_mean_low95=lo, paired_mean_high95=hi)
    return {k: round(float(v), 8) if isinstance(v, (float, np.floating)) else v for k, v in out.items()}


def main():
    parser = argparse.ArgumentParser()
    parser.add_argument("--data", type=Path, required=True, help="Directory of six frozen GEO files")
    data = parser.parse_args().data
    with (HERE / "sources.csv").open(encoding="utf8") as f:
        for row in csv.DictReader(f):
            check(hashlib.sha256((data / row["file"]).read_bytes()).hexdigest() == row["sha256"],
                  "Source byte mismatch for " + row["file"])
    output = []
    for series in SERIES:
        ids, t, n, features = matrix(data, series)
        x = np.median(list(features.values()), axis=0)
        target = "|".join(sorted(features))
        output.append(summary(series, "sample_median", target, x[t], x[n]))
        if series == "GSE71989":
            for probe, v in features.items():
                output.append(summary(series, "single_probe", probe, v[t], v[n]))
            v = features["227140_at"]
            check(round(v[t].mean()-v[n].mean(), 4) == 6.2587, "Release contrast changed")
        if series == "GSE62452":
            a, b = pairs(data, ids, t, x)
            output.append(summary(series, "complete_pairs", target, a, b, paired=True))
    with (HERE / "tissue_contrasts.csv").open("w", encoding="utf8", newline="") as f:
        writer = csv.DictWriter(f, fieldnames=output[0].keys(), lineterminator="\n")
        writer.writeheader()
        writer.writerows(output)
    print("Verified six GEO files and wrote", len(output), "aggregate contrasts.")


if __name__ == "__main__":
    main()
