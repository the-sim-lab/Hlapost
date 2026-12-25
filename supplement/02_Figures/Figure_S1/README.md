# Supplementary Figure S1 — Exon coverage by cohort

Recalculate exon summaries and render the figure from six masked coverage tables. ALL rows give input denominators. Exon 2 or 3 counts an overlapping read once. The original coverage driver requires BWA and the IPD-IMGT/HLA 3.46.0 hla.dat annotation.

## Primary files

- [results/Exons.pdf](results/Exons.pdf)
- [results/exon_summary.csv](results/exon_summary.csv)

The [root runner](../../reproduce.py) executes [this module](code/reproduce.py) with the shared definitions in [study.py](../../05_Shared/study.py). Run it from the package root.

The [input directory](input/) contains the local inputs.

## Related material

- [05_Shared](../../05_Shared/)

The [historical scripts](code/archive/) use the archive layouts described in [SOURCE_GUIDE.md](../../SOURCE_GUIDE.md).
