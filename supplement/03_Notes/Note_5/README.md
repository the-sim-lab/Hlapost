# Supplementary Note 5 — Mixture sensitivity and CCLE validation

Bootstrap source pairs for MAE differences and threshold calls, and cell lines for the CCLE correlation. The MAE deltas use fractions. Multiply by 100 for percentage points. Other sensitivity and source-selection diagnostics are stored as archived outputs.

## Primary files

- [results/bootstrap.tsv](results/bootstrap.tsv)
- [results/ccle_folded_summary.tsv](results/ccle_folded_summary.tsv)

The [root runner](../../reproduce.py) executes [this module](code/reproduce.py) with the shared definitions in [study.py](../../05_Shared/study.py). Run it from the package root.

The [input directory](input/) contains the local inputs.

## Related material

- [01_Tables/Table_10](../../01_Tables/Table_10/)
- [01_Tables/Table_11](../../01_Tables/Table_11/)

The [historical scripts](code/archive/) use the archive layouts described in [SOURCE_GUIDE.md](../../SOURCE_GUIDE.md).
