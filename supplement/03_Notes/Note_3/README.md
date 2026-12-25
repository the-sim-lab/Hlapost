# Supplementary Note 3 — Cell eligibility and donor overlap

Verify donor eligibility and summarize cell retention. The UTR comparison uses two archived extraction summaries. See code/archive/sc_benchmark/scripts for library preprocessing, cell subsampling and caller execution.

## Primary files

- [results/cell_retention.tsv](results/cell_retention.tsv)
- [results/utr_comparison.tsv](results/utr_comparison.tsv)

The [root runner](../../reproduce.py) executes [this module](code/reproduce.py) with the shared definitions in [study.py](../../05_Shared/study.py). Run it from the package root.

## Related material

- [05_Shared](../../05_Shared/)
- [01_Tables/Table_05](../../01_Tables/Table_05/)
- [01_Tables/Table_06](../../01_Tables/Table_06/)

The [historical scripts](code/archive/) use the archive layouts described in [SOURCE_GUIDE.md](../../SOURCE_GUIDE.md).
