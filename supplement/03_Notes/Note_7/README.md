# Supplementary Note 7 — GSE111912 development-library check

Recount shared copies at HLA-A, B and C for both callers and both public libraries. These libraries were used only during development. This is an HLA concordance check. It does not establish identity genome-wide or amend GEO.

## Primary files

- [results/GSE111912_HLA_comparison.tsv](results/GSE111912_HLA_comparison.tsv)
- [results/HLA_match_summary.tsv](results/HLA_match_summary.tsv)

The [root runner](../../reproduce.py) executes [this module](code/reproduce.py) with the shared definitions in [study.py](../../05_Shared/study.py). Run it from the package root.

The [historical scripts](code/archive/) use the archive layouts described in [SOURCE_GUIDE.md](../../SOURCE_GUIDE.md).
