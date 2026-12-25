#!/usr/bin/env python3
"""MAGE (PRJNA851328, Taylor et al. 2024; 2x150bp poly-A LCL RNA-seq) = independent external cohort.
Individuals already used anywhere (GEUVADIS ERP001942, E-MTAB-197 / ERP000101: truth/mage/used_ids.txt)
are excluded. One run per individual (lowest run accession). Truth:
  primary   truth/mage_sbt_samples.tsv   lab PCR-SBT, exons 2+3 (Gourraud et al. 2014, 20140702_hla_diversity.txt);
            each allele is an ambiguity string -> all its alleles are accepted alternatives
  secondary truth/mage_exome_samples.tsv  exome-derived calls (Abi-Rached et al. 2018), individuals
            with complete calls for A/B/C, not ambiguous-marked
Columns as truth/large_holdout_samples.tsv."""
import csv
from pathlib import Path

D = Path(__file__).resolve().parents[2] / "truth"
M = D / "mage"
used = set(open(M / "used_ids.txt").read().split())
md5 = {r["run_accession"]: r["fastq_md5"] for r in csv.DictReader(open(M / "mage_md5.tsv"), delimiter="\t")}
runs = {}
for r in csv.DictReader(open(M / "mage_runs.tsv"), delimiter="\t"):
    s = r["sample_alias"]
    if s in used or r["library_layout"] != "PAIRED" or len(r["fastq_ftp"].split(";")) != 2:
        continue
    if s not in runs or r["run_accession"] < runs[s]["run_accession"]:
        runs[s] = r
COLS = ["sample_id", "dataset_accession", "run_accession", "read_length", "population", "HLA-A_truth",
        "HLA-B_truth", "HLA-C_truth", "fastq_ftp", "fastq_bytes", "fastq_md5", "read_count"]


def row(s, truth):
    r = runs[s]
    pop = r["sample_title"].split(",")[1]
    rl = int(r["base_count"]) // int(r["read_count"]) // 2
    return [s, "PRJNA851328", r["run_accession"], str(rl), pop, truth["A"], truth["B"], truth["C"],
            r["fastq_ftp"], r["fastq_bytes"], md5[r["run_accession"]], r["read_count"]]


def write(name, rows):
    with open(D / name, "w") as fh:
        w = csv.writer(fh, delimiter="\t", lineterminator="\n")
        w.writerow(COLS)
        w.writerows(sorted(rows, key=lambda x: x[0]))
    print(name, len(rows))


# primary: PCR-SBT
sbt = []
rd = csv.reader(open(M / "20140702_hla_diversity.txt"), delimiter=" ")
hdr = next(rd)
seen = set()
for f in rd:
    d = dict(zip(hdr, f))
    s = d["id"]
    if s not in runs or s in seen:
        continue
    seen.add(s)
    t = {}
    for l in "ABC":
        haps = [d[l], d[l + ".1"]]
        if any(not h or h == "NA" for h in haps):
            break
        t[l] = "; ".join("/".join(f"{l}*{a}" for a in h.split("/")) for h in haps)
    else:
        sbt.append(row(s, t))
write("mage_sbt_samples.tsv", sbt)

# secondary: exome calls, complete and unambiguous only
ex = []
for d in csv.DictReader(open(M / "20181129_HLA_types_full_1000_Genomes_Project_panel.txt"), delimiter="\t"):
    s = d.get("Sample ID") or d.get("Sample") or list(d.values())[1]
    if s not in runs:
        continue
    t = {}
    for l in "ABC":
        haps = [d.get(f"HLA-{l} 1"), d.get(f"HLA-{l} 2")]
        if any(h is None or not h.strip() or "None" in h or "*" in h or "/" in h for h in haps):
            break
        t[l] = "; ".join(f"{l}*{h.strip()}" for h in haps)
    else:
        ex.append(row(s, t))
write("mage_exome_samples.tsv", ex)
