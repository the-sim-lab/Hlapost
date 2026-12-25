#!/usr/bin/env python3
"""STEP 3: evaluation manifest for the large frozen holdout. One run per individual, chosen by a rule fixed
before any result is seen: the lowest run accession among that individual's holdout runs. Adds ENA FASTQ
locations / sizes / md5 and whether extracted HLA reads already exist (data/hla_reads/)."""
import csv
import time
import urllib.request
from collections import defaultdict
from pathlib import Path

ROOT = Path("/data/lab/data/research/bulk_graph_benchmark")
OUT = ROOT / "results/frozen_large"
aud = [r for r in csv.DictReader(open(OUT / "cohort_audit.tsv"), delimiter="\t") if r["split"] == "holdout"]
cat = {r["run_accession"]: r for r in csv.DictReader(open(ROOT / "truth/sample_catalog.tsv"), delimiter="\t")}
by_ind = defaultdict(list)
for r in aud:
    by_ind[r["individual_id"]].append(r)
pick = [min(v, key=lambda r: r["run_id"]) for v in by_ind.values()]
pick.sort(key=lambda r: r["individual_id"])


def get(url):
    for i in range(10):
        try:
            return urllib.request.urlopen(url, timeout=60).read().decode()
        except Exception as e:  # ENA portal returns sporadic HTTP 500s
            time.sleep(5 * (i + 1))
    raise SystemExit(f"ENA failed: {url}")


cols = ["sample_id", "dataset_accession", "run_accession", "read_length", "population", "HLA-A_truth", "HLA-B_truth",
        "HLA-C_truth", "fastq_ftp", "fastq_bytes", "fastq_md5", "read_count"]
rows, tot, have = [], 0, 0
for r in pick:
    c = dict(cat[r["run_id"]])
    lines = get(f"https://www.ebi.ac.uk/ena/portal/api/filereport?accession={c['run_accession']}&result=read_run"
                "&fields=fastq_ftp,fastq_bytes,fastq_md5,read_count&format=tsv").strip().split("\n")
    d = dict(zip(lines[0].split("\t"), lines[1].split("\t"))) if len(lines) > 1 else {}
    for k in ("fastq_ftp", "fastq_bytes", "fastq_md5", "read_count"):
        c[k] = d.get(k, "")
    ok = len(c["fastq_ftp"].split(";")) == 2
    c["_status"] = "ok" if ok else "NO_PAIRED_FASTQ_ON_ENA"
    if ok:
        tot += sum(int(x) for x in c["fastq_bytes"].split(";"))
    have += (ROOT / f"data/hla_reads/{c['sample_id']}_R2.hla.fastq.gz").exists()
    rows.append(c)
good = [c for c in rows if c["_status"] == "ok"]
with open(ROOT / "truth/large_holdout_samples.tsv", "w") as fh:
    fh.write("\t".join(cols) + "\n")
    for c in good:
        fh.write("\t".join(c[k] for k in cols) + "\n")
with open(OUT / "holdout_manifest.tsv", "w") as fh:
    fh.write("individual_id\tsample_id\trun_id\tread_length\tn_holdout_runs\tchosen_rule\tena_status\tfastq_GB\textracted_reads_exist\n")
    for c in rows:
        ind = c["sample_id"].split(":")[-1]
        gb = sum(int(x) for x in c["fastq_bytes"].split(";")) / 1e9 if c["_status"] == "ok" else 0
        exists = (ROOT / "data/hla_reads" / f"{c['sample_id']}_R2.hla.fastq.gz").exists()
        fh.write(f"{ind}\t{c['sample_id']}\t{c['run_accession']}\t{c['read_length']}\t{len(by_ind[ind])}\tlowest run accession\t"
                 f"{c['_status']}\t{gb:.2f}\t{exists}\n")
print(f"individuals: {len(pick)}; with paired FASTQ on ENA: {len(good)}; missing: {[c['sample_id'] for c in rows if c['_status'] != 'ok']}")
print(f"extracted HLA reads already present: {have}")
print(f"total FASTQ to download: {tot / 1e12:.2f} TB (median per run {sorted(sum(int(x) for x in c['fastq_bytes'].split(';')) for c in good)[len(good)//2] / 1e9:.1f} GB)")
