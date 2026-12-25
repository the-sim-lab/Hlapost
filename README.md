# HLApost

HLApost infers HLA-A, HLA-B and HLA-C genotypes from bulk or donor-pooled single-cell RNA-seq. Given a genotype, it estimates each allele's share of the RNA at its locus and reports credible intervals.

**HLApost — Robust HLA Genotyping from Limited RNA-seq Evidence**

[Reproduce the supplement](supplement/README.md) · [Run new samples](docs/workflows.md) · [Reference data](references/README.md) · [Validation](supplement/VALIDATION.md)

## Install from this repository

Use Linux or macOS with Python 3.10. The raw FASTQ and coverage workflows use BWA-MEM 0.7.17. Inference from enriched reads and reproduction of the numerical supplement do not need BWA.

```bash
conda env create -f environment.yml
conda activate hlapost
python -m pip install .
```

If Python 3.10 and BWA are already available, another option is to use a virtual environment.

```bash
python3.10 -m venv .venv
source .venv/bin/activate
python -m pip install ".[paper]"
```

Run commands from the project root. The wheel includes the caller, sample workflows, and reference data. Keep the checkout for the study inputs, test scripts and analysis code. The first call verifies and unpacks the bundled FASTA into the user cache. No reference download is needed.

## Check the installation and reproduce the study supplement

```bash
python tests/check_release.py --out results/check
```

Choose a new output folder. This checks the paper code and file hashes, runs synthetic bulk and 10x samples through BWA and HLApost, tests both subsampling workflows, scores example predictions, generates a PDF, and runs the supplementary analyses. Add `--demo-only` to skip the paper analyses.

To regenerate only the supplementary results from the bundled records, run the following two commands.

```bash
python supplement/verify.py
python supplement/reproduce.py --out results/paper
```

| Location | Contents |
|---|---|
| [Tables 1–11](supplement/01_Tables/) | 13 panels including 4A/B and 10A/B, compared to all 127 printed rows |
| [Figures S1–S4](supplement/02_Figures/) | Exon coverage, call rates and conditional accuracy, support curves, bulk comparisons |
| [Notes 1–7](supplement/03_Notes/) | Numerical checks and supporting records, including the development-library HLA comparison |
| [Algorithms S1–S2](supplement/04_Algorithms/) | Pseudocode and links to the inference programs |
| [Supplementary document](supplement/06_Supplement/Supplement.pdf) | PDF, TeX source and final figures |
| [Study inputs and provenance](supplement/SOURCE_GUIDE.md) | Units, sample definitions, cohort accessions, historical drivers and external dependencies |

The portable analysis starts with archived locus scores, run records, coverage counts and other derived evidence. Repeating all alignments, external callers, timing runs and read-level experiments requires the corresponding datasets and software. Each `code/archive/` directory preserves the relevant study scripts. These scripts have separate input, path and compute requirements. See [data sources](supplement/data_sources.tsv) and [study data](https://doi.org/10.5281/zenodo.24122537).

## Run a new sample

For paired bulk RNA-seq, supply mates from one sample. For 10x data, select one library and one donor or cell population. R1 contains the barcode and UMI, and R2 contains cDNA.

```bash
hlapost-sample bulk --r1 examples/bulk_R1.fq.gz --r2 examples/bulk_R2.fq.gz \
  --genotype 'A*02:01,A*01:01' --out results/bulk

hlapost-sample 10x --r1 examples/10x_R1.fq.gz --r2 examples/10x_R2.fq.gz \
  --barcodes examples/barcodes.tsv --umi-length 10 --out results/tenx
```

Start with `locus_results.tsv`, `coverage.tsv` and `extraction.json`. The examples use synthetic reads to exercise the software. The fixed pair in the first example illustrates conditional expression analysis. For independent genotyping, omit `--genotype`. Use independently established cell-to-donor assignments for multiplexed data.

For previously extracted HLA reads, the original two inference programs are available as installed commands.

```bash
hlapost --r1 results/bulk/hla_R1.fq.gz --r2 results/bulk/hla_R2.fq.gz \
  --out results/bulk_call.json
hlapost-beta --r1 results/bulk/hla_R1.fq.gz --r2 results/bulk/hla_R2.fq.gz \
  --genotype 'A*02:01,A*01:01' --out results/bulk_fraction.json
```

**Paper version.** The five root inference modules retain their original contents. The original paired-input commands read mates by position and stop at the shorter file. Supply synchronized R1/R2 files with matching IDs, order and counts. The separate raw-read workflow already checks counts and IDs. See [version notes and original commands](docs/workflows.md#paper-code) and the [paper checksums](tests/paper.sha256).
