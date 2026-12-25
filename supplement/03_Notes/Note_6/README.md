# Supplementary Note 6 — Merkel cell carcinoma case study

Recalculate six conditional abundance ratios from UMI totals and posterior grids, subsample depletion, site direction tests and unphased chromosome 6 RNA counts. Cell-overlap counts are archived. Site identifiers and genomic positions are omitted.

## Primary files

- [results/conditional_abundance.tsv](results/conditional_abundance.tsv)
- [results/depletion.tsv](results/depletion.tsv)
- [results/chr6_summary.tsv](results/chr6_summary.tsv)

The [root runner](../../reproduce.py) executes [this module](code/reproduce.py) with the shared definitions in [study.py](../../05_Shared/study.py). Run it from the package root.

The [input directory](input/) contains the local inputs.

## Related material

- [04_Algorithms/Algorithm_S2](../../04_Algorithms/Algorithm_S2/)

The [historical scripts](code/archive/) use the archive layouts described in [SOURCE_GUIDE.md](../../SOURCE_GUIDE.md).
