# HLApost supplementary analyses

Run these commands from the [repository root](../README.md) in the analysis environment.

```bash
python supplement/verify.py
python supplement/reproduce.py --out results/paper
```

Use a new output directory. Add `--no-plots` to omit Figures S1–S4. The portable runner recomputes tables, checks the seven notes and regenerates the figures from the bundled observations. It compares table cells to [Supplement.tex](06_Supplement/Supplement.tex) after computing them. Rendering can vary with fonts and package versions.

The [index](INDEX.tsv) follows [the paper supplement](06_Supplement/Supplement.pdf). See [validation](VALIDATION.md), [input sources](data_sources.tsv) and the [source guide](SOURCE_GUIDE.md). Folders called `code/archive` preserve historical study scripts. They require external inputs, cluster settings or tool dependencies and are excluded from the portable run. The maintained genotype and expression programs live in the parent directory.

## Analysis index


| Item | Analysis | Selected results or source |
|---|---|---|
| [Supplementary Table 1](01_Tables/Table_01/README.md) | Bulk typing across 13 callers | [Table_01.tsv](01_Tables/Table_01/results/Table_01.tsv) |
| [Supplementary Table 2](01_Tables/Table_02/README.md) | MAGE calls at posterior ≥0.99 | [Table_02.tsv](01_Tables/Table_02/results/Table_02.tsv) |
| [Supplementary Table 3](01_Tables/Table_03/README.md) | MAGE posterior calibration | [Table_03.tsv](01_Tables/Table_03/results/Table_03.tsv) |
| [Supplementary Table 4](01_Tables/Table_04/README.md) | Population frequency versus uniform priors | [Table_04A.tsv](01_Tables/Table_04/results/Table_04A.tsv) · [Table_04B.tsv](01_Tables/Table_04/results/Table_04B.tsv) |
| [Supplementary Table 5](01_Tables/Table_05/README.md) | Overlap between cohorts | [Table_05.tsv](01_Tables/Table_05/results/Table_05.tsv) |
| [Supplementary Table 6](01_Tables/Table_06/README.md) | Fixed donors and overlap exclusions | [Table_06.tsv](01_Tables/Table_06/results/Table_06.tsv) |
| [Supplementary Table 7](01_Tables/Table_07/README.md) | Run completion by protocol | [Table_07.tsv](01_Tables/Table_07/results/Table_07.tsv) |
| [Supplementary Table 8](01_Tables/Table_08/README.md) | Run completion by cohort | [Table_08.tsv](01_Tables/Table_08/results/Table_08.tsv) |
| [Supplementary Table 9](01_Tables/Table_09/README.md) | Matched runtime ratios | [Table_09.tsv](01_Tables/Table_09/results/Table_09.tsv) |
| [Supplementary Table 10](01_Tables/Table_10/README.md) | Known-genotype RNA fractions and depletion | [Table_10A.tsv](01_Tables/Table_10/results/Table_10A.tsv) · [Table_10B.tsv](01_Tables/Table_10/results/Table_10B.tsv) |
| [Supplementary Table 11](01_Tables/Table_11/README.md) | Inferred genotypes and interval coverage | [Table_11.tsv](01_Tables/Table_11/results/Table_11.tsv) |
| [Supplementary Figure S1](02_Figures/Figure_S1/README.md) | Exon coverage by cohort | [Exons.pdf](02_Figures/Figure_S1/results/Exons.pdf) · [exon_summary.csv](02_Figures/Figure_S1/results/exon_summary.csv) |
| [Supplementary Figure S2](02_Figures/Figure_S2/README.md) | Default call rates and accuracy | [Default_calls.pdf](02_Figures/Figure_S2/results/Default_calls.pdf) · [native.csv](02_Figures/Figure_S2/results/native.csv) |
| [Supplementary Figure S3](02_Figures/Figure_S3/README.md) | Retained calls versus conditional accuracy | [Thresholds.pdf](02_Figures/Figure_S3/results/Thresholds.pdf) · [thresholds.csv](02_Figures/Figure_S3/results/thresholds.csv) |
| [Supplementary Figure S4](02_Figures/Figure_S4/README.md) | Bulk callers by depth | [Bulk_baselines.pdf](02_Figures/Figure_S4/results/Bulk_baselines.pdf) · [native_by_cohort.csv](02_Figures/Figure_S4/results/native_by_cohort.csv) |
| [Supplementary Note 1](03_Notes/Note_1/README.md) | Benchmark scoring and bulk comparisons | [bulk-paired-statistics.tsv](03_Notes/Note_1/results/bulk-paired-statistics.tsv) · [bulk-accuracy-by-seed.tsv](03_Notes/Note_1/results/bulk-accuracy-by-seed.tsv) |
| [Supplementary Note 2](03_Notes/Note_2/README.md) | Calibration and frequency prior | [MAGE_totals.tsv](03_Notes/Note_2/results/MAGE_totals.tsv) · [mage-population-results.tsv](03_Notes/Note_2/results/mage-population-results.tsv) |
| [Supplementary Note 3](03_Notes/Note_3/README.md) | Cell eligibility and donor overlap | [cell_retention.tsv](03_Notes/Note_3/results/cell_retention.tsv) · [utr_comparison.tsv](03_Notes/Note_3/results/utr_comparison.tsv) |
| [Supplementary Note 4](03_Notes/Note_4/README.md) | Wall time and completion | [completion_all_depths.tsv](03_Notes/Note_4/results/completion_all_depths.tsv) · [failure-reasons.tsv](03_Notes/Note_4/results/failure-reasons.tsv) |
| [Supplementary Note 5](03_Notes/Note_5/README.md) | Mixture sensitivity and CCLE validation | [bootstrap.tsv](03_Notes/Note_5/results/bootstrap.tsv) · [ccle_folded_summary.tsv](03_Notes/Note_5/results/ccle_folded_summary.tsv) |
| [Supplementary Note 6](03_Notes/Note_6/README.md) | Merkel cell carcinoma case study | [conditional_abundance.tsv](03_Notes/Note_6/results/conditional_abundance.tsv) · [depletion.tsv](03_Notes/Note_6/results/depletion.tsv) · [chr6_summary.tsv](03_Notes/Note_6/results/chr6_summary.tsv) |
| [Supplementary Note 7](03_Notes/Note_7/README.md) | GSE111912 development-library check | [GSE111912_HLA_comparison.tsv](03_Notes/Note_7/results/GSE111912_HLA_comparison.tsv) · [HLA_match_summary.tsv](03_Notes/Note_7/results/HLA_match_summary.tsv) |
| [Supplementary Algorithm S1](04_Algorithms/Algorithm_S1/README.md) | Genotype inference | [pseudocode.tex](04_Algorithms/Algorithm_S1/pseudocode.tex) · [hlapost.py](../hlapost.py) |
| [Supplementary Algorithm S2](04_Algorithms/Algorithm_S2/README.md) | Allelic RNA fraction inference | [pseudocode.tex](04_Algorithms/Algorithm_S2/pseudocode.tex) · [hlapost_beta.py](../hlapost_beta.py) |
