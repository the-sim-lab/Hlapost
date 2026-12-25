# Supplementary Figure S3 — Retained calls versus conditional accuracy

Sweep each method-specific support value while keeping tied scores together. The default operating point includes six full-depth MAGE OptiType calls lacking objective scores. Those six remain in the denominator but cannot enter a ranked curve. All_depths.pdf contains additional panels.

## Primary files

- [results/Thresholds.pdf](results/Thresholds.pdf)
- [results/thresholds.csv](results/thresholds.csv)

The [root runner](../../reproduce.py) executes [this module](code/reproduce.py) with the shared definitions in [study.py](../../05_Shared/study.py). Run it from the package root.

## Related material

- [05_Shared](../../05_Shared/)
- [02_Figures/Figure_S2](../../02_Figures/Figure_S2/)

The [historical scripts](code/archive/) use the archive layouts described in [SOURCE_GUIDE.md](../../SOURCE_GUIDE.md).
