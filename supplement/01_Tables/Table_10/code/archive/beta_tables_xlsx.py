#!/usr/bin/env python3
"""Collect every beta (allelic-fraction) result table into one Excel workbook, one sheet per table.
Usage: beta_tables_xlsx.py <HLA_beta_allele_fraction dir>"""
import sys
from pathlib import Path

import pandas as pd

H = Path(sys.argv[1])
SHEETS = [
    ("sim_by_depth", "simulation_1440/beta_sim_table1_by_depth.csv", "Simulation, per depth: error, error / binomial floor, bias, 95% coverage, detection and false-positive rates"),
    ("sim_by_depth_and_beta", "simulation_1440/beta_sim_by_depth_and_beta.csv", "Simulation, per depth x true beta"),
    ("sim_summary_full", "simulation_1440/summary_by_depth_beta.tsv", "Simulation, per depth x true beta: bias, MAE (hlapost and naive), coverage, CI width, called-heterozygous fraction"),
    ("sim_tool_comparison", "simulation_1440/beta_tool_comparison.csv", "Simulation: MAE of hlapost vs naive counting vs arcasHLA quant"),
    ("sim_error_thresholds", "simulation_1440/beta_error_within_threshold.csv", "Simulation: share of mixtures with |error| below thresholds"),
    ("ccle_zygosity", "ccle_dna_validation/ccle_zygosity_agreement.csv", "CCLE: hlapost zygosity call vs DNA copy-number state"),
    ("ccle_beta_vs_dna", "ccle_dna_validation/ccle_beta_vs_dna.csv", "CCLE: RNA beta by DNA minor-allele copy fraction"),
    ("ccle_gold_LOH", "ccle_dna_validation/ccle_gold_standard_loh.csv", "CCLE: 3 gold-standard HLA-LOH lines (DASH)"),
    ("ccle_het_loci", "ccle_dna_validation/ccle_het_loci_beta.csv", "CCLE: 178 heterozygous loci, beta with 95% CrI"),
    ("ccle_all_loci", "ccle_dna_validation/ccle_locus_table.tsv", "CCLE: all 279 loci"),
    ("case_patient1_beta", "case_study/case_patient1_GSE118056_beta.csv", "Merkel patient 1 (GSE118056): beta per cell group x locus, incl. 50-2000-cell subsamples"),
    ("case_patient2_beta", "case_study/case_patient2_GSE117988_beta.csv", "Merkel patient 2 (GSE117988): beta per cell group x locus"),
    ("case_patient1_arcasHLA", "case_study/case_patient1_arcasHLA_quant_alleles.csv", "Merkel patient 1: arcasHLA quant allele fractions"),
]
out = H / "beta_all_tables.xlsx"
with pd.ExcelWriter(out) as xw:
    pd.DataFrame([(s, d, f) for s, f, d in SHEETS], columns=["sheet", "content", "source file"]).to_excel(xw, sheet_name="README", index=False)
    for sheet, f, _ in SHEETS:
        p = H / f
        df = pd.read_csv(p, sep="\t" if p.suffix == ".tsv" else ",", encoding="utf-8-sig")
        df.to_excel(xw, sheet_name=sheet, index=False)
        ws = xw.sheets[sheet]
        for i, col in enumerate(df.columns, 1):
            width = min(45, max(10, len(str(col)) + 2, int(df[col].astype(str).str.len().quantile(0.9)) + 2 if len(df) else 10))
            ws.column_dimensions[ws.cell(1, i).column_letter].width = width
        ws.freeze_panes = "A2"
print(out)
