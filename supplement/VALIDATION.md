# What the release checks cover

Run `python tests/check_release.py --out results/check` in the repository root after installation. The command runs the installed tools from a separate working directory and uses a clean reference cache. The test inputs are small and require no donor FASTQ download.

## Inference and preprocessing

The checksums in [paper.sha256](../tests/paper.sha256) identify the original five caller files, the three original reference-building and preprocessing scripts, the frequency table, G-group mapping and upstream license. The test also checks the uncompressed nucleotide FASTA. The Python entry points supply the reference directory before importing the original caller modules. The additional sample workflow uses the existing raw-read pairing checks. No new pairing check was added to the original caller.

| Check | Expected result with the bundled examples |
|---|---|
| Synthetic bulk | 24 of 25 pairs retained, three locus calls, HLA-A fixed-pair median 0.92518 |
| Synthetic 10x | 48 reads retained from 52 input pairs, 10 barcodes, one duplicate UMI, one read outside the barcode set |
| Standalone commands | Genotyping and expression JSON agree with the bulk workflow after excluding runtime |
| Downsampling | 5 eligible cells in the cDNA subset and 10 pairs in the paired subset |
| Benchmark | 60 scored loci across 20 archived caller outputs and a rendered example PDF |

The demo values check software operation. They are independent of the reported cohort metrics. An additional local regression compared the installed programs to earlier independent CLI runs on 25 processed inputs across the six benchmark cohorts. All 75 locus calls matched. The real FASTQs are external to this repository. This comparison tests the packaging against prior local runs and does not establish exact agreement with every historical cluster run.

## Supplementary evidence

- The table modules recompute 127 displayed rows in 13 panels and compare them against the TeX source after normalizing presentation.
- The figure modules regenerate S1–S4 from their inputs. Checks include 24 exon summaries, 100 protocol summaries, 196 cohort summaries, 24,998 threshold rows and 57 endpoints. S3 also produces a separate all-depths plot.
- Notes 1–4 check paired contrasts and seeds, 8,820 MAGE loci, the prior file, 354 single-cell cohort records, UTR comparisons, 120 timing groups and failure summaries.
- Note 5 recomputes bootstraps and folded fractions. Note 6 checks conditional abundance, subsampling, site direction and regional counts. Note 7 recounts 24 HLA comparisons. It is a locus-level concordance analysis.
- Table and plot checks use numerical data. Last-digit rounding, font metrics, image dimensions and PDF metadata can vary by environment. The portable analysis does not rerun the original full-cohort alignments, comparator software, HPC timings, or the external historical drivers.

The integrated environment uses Python 3.10, NumPy 1.26.4, pandas 2.0.3, SciPy 1.10.1, Matplotlib 3.7.2 and BWA 0.7.17. See the [Python package versions](../docs/verified-environment.txt). The original stand-alone supplement was prepared with Python 3.8 and NumPy 1.24.4. The caller retains its original NumPy pin.
