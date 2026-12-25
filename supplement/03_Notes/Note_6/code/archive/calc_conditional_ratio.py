import csv
import json
from pathlib import Path
import numpy as np

d = Path(__file__).resolve().parent
tumour = json.loads((d / "conditional_tumor_cell.json").read_text())
immune = json.loads((d / "conditional_tumor_sample_immune.json").read_text())
expr = Path("/data/archive/HLA/HLA_transfer_20261023/1_code_results_docs/sc_benchmark/results/MCC/figures/per_allele_expression.tsv")
total = {}
for row in csv.DictReader(expr.open(), delimiter="\t"):
    key = row["group"], row["locus"]
    total[key] = total.get(key, 0) + float(row["umi"])

for locus in "ABC":
    a, b = tumour[locus]["beta"], immune[locus]["beta"]
    ma, mb = np.array(a["posterior_mass"]), np.array(b["posterior_mass"])
    wa, wb = np.array(a["posterior_grid"]), np.array(b["posterior_grid"])
    raw_umi_ratio = total["tumour cells", locus] / total["tumour-infiltrating immune", locus]
    for i in (0, 1):
        weights = np.outer(ma, mb).ravel()
        ratios = (raw_umi_ratio * (wa[:, None] / wb[None, :] if i == 0 else 
                                   (1 - wa[:, None]) / (1 - wb[None, :]))).ravel()
        order = np.argsort(ratios)
        cum_weights = np.cumsum(weights[order])
        low, med, high = [ratios[order][np.searchsorted(cum_weights, q)] for q in (0.025, 0.5, 0.975)]
        orig_ratio = raw_umi_ratio * (a["beta_median"] / b["beta_median"] if i == 0 else 
                                     (1-a["beta_median"]) / (1-b["beta_median"]))
        print(a["allele_a" if i == 0 else "allele_b"], *(round(100*v, 5) for v in (orig_ratio, low, med, high)))
