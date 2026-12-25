# Validation and expected results

## Inference and preprocessing

After installation, run the [bulk and 10x examples](../README.md#run-a-new-sample) from the repository root. They use synthetic FASTQ files and the [bundled references](../references/README.md). The [workflow guide](../docs/workflows.md) includes the commands for downsampling, scoring and plotting.

| Check | Expected result with the bundled examples |
|---|---|
| Synthetic bulk | 24 of 25 pairs retained, three locus calls, HLA-A fixed-pair median 0.92518 |
| Synthetic 10x | 48 reads retained from 52 input pairs, 10 barcodes, one duplicate UMI, one read outside the barcode set |
| Standalone commands | Genotyping and expression JSON agree with the bulk workflow after excluding runtime |
| Downsampling | 5 eligible cells in the cDNA subset and 10 pairs in the paired subset |
| Benchmark | 60 scored loci across 20 archived caller outputs and a rendered example PDF |

The demo values check software operation. They are independent of the reported cohort metrics. An additional local regression compared the installed programs to earlier independent CLI runs on 25 processed inputs across the six benchmark cohorts. All 75 locus calls matched. The real FASTQs are external to this repository. This comparison tests the packaging against prior local runs and does not establish exact agreement with every historical cluster run.

## Supplementary evidence

Run `python supplement/verify.py` to check the file hashes, then run `python supplement/reproduce.py --out results/paper` to regenerate the analyses in a new or empty directory.

- The table modules recompute 127 displayed rows in 13 panels and compare them against the TeX source after normalizing presentation.
- The figure modules regenerate S1–S4 from their inputs. Checks include 24 exon summaries, 100 protocol summaries, 196 cohort summaries, 24,998 threshold rows and 57 endpoints. S3 also produces a separate all-depths plot.
- Notes 1–4 check paired contrasts and seeds, 8,820 MAGE loci, the prior file, 354 single-cell cohort records, UTR comparisons, 120 timing groups and failure summaries.
- Note 5 recomputes bootstraps and folded fractions. Note 6 checks conditional abundance, subsampling, site direction and regional counts. Note 7 recounts 24 HLA comparisons. It is a locus-level concordance analysis.
- Table and plot checks use numerical data. Last-digit rounding, font metrics, image dimensions and PDF metadata can vary by environment. The portable analysis does not rerun the original full-cohort alignments, comparator software, HPC timings, or the external historical drivers.

The integrated environment uses Python 3.10, NumPy 1.26.4, pandas 2.0.3, SciPy 1.10.1, Matplotlib 3.7.2 and BWA 0.7.17. See the [Python package versions](../docs/verified-environment.txt). The original stand-alone supplement was prepared with Python 3.8 and NumPy 1.24.4. The caller retains its original NumPy pin.
