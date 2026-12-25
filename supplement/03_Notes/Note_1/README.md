# Supplementary Note 1 — Benchmark scoring and bulk comparisons

Recompute paired contrasts with 2,000 donor bootstrap replicates, signed-rank tests and Holm adjustment. Use bulk_by_read_length.csv for the completed MAGE contrast. The archived comparison retained 194 matched full-depth donors.

## Primary files

- [results/bulk-paired-statistics.tsv](results/bulk-paired-statistics.tsv)
- [results/bulk-accuracy-by-seed.tsv](results/bulk-accuracy-by-seed.tsv)

The [root runner](../../reproduce.py) executes [this module](code/reproduce.py) with the shared definitions in [study.py](../../05_Shared/study.py). Run it from the package root.

## Related material

- [05_Shared](../../05_Shared/)
- [01_Tables/Table_01](../../01_Tables/Table_01/)

The [historical scripts](code/archive/) use the archive layouts described in [SOURCE_GUIDE.md](../../SOURCE_GUIDE.md).
