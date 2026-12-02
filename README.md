# hlapost

hlapost uses RNA-seq to **type HLA-A, HLA-B and HLA-C** and **estimate how much each allele contributes to expression** at heterozygous loci. Both workflows run on CPU.

| Workflow | Command | Output |
| --- | --- | --- |
| [HLA genotyping](#2-infer-hla-genotypes) | `python -m hlapost` | Two-field HLA-A/B/C genotype calls, posteriors and alternative genotypes |
| [Allelic expression fractions](#3-estimate-allelic-expression-fractions) | `python -m hlapost_beta` | Bayesian estimates of each allele's share of expression, credible intervals and read support |

For paired-end bulk RNA-seq, both workflows can start from the same HLA-enriched FASTQ pair.

## Setup

Run the commands below from the repository root. Inference was checked with Python 3.10.9 and NumPy 1.26.4. Starting with raw FASTQs also requires Bash, BWA on `PATH`, and gzip.

```bash
python3.10 -m venv .venv
source .venv/bin/activate
python3 -m pip install -r requirements.txt
```

The reference files for both workflows are included in `references/`. See the [reference sources and checksums](references/README.md) for attribution and verification. To use an external reference directory for inference, set `HLAPOST_REFERENCE_DIR` to its absolute path.

## 1. Extract HLA read pairs

Skip this step if you already have paired HLA-enriched FASTQs. For raw reads, prepare the extraction panel and build its index once.

```bash
python3 references/build_reference.py --input references/hla_nuc.fasta --out-dir references
cat references/candidates_A.fasta references/candidates_B.fasta references/candidates_C.fasta \
  > references/candidates_ABC.fasta
bwa index references/candidates_ABC.fasta
```

Run extraction with two synchronized gzip FASTQs. Replace the example input paths with your own.

```bash
bash preprocessing/extract_hla_reads.sh sample sample_R1.fastq.gz sample_R2.fastq.gz
```

This writes `sample_R1.hla.fastq.gz` and `sample_R2.hla.fastq.gz` under `results/hla_reads/`, along with compressed SAM and extraction logs. Optional positional arguments after R2 set the extraction FASTA, output directory, and BWA thread count, in that order. The default thread count is 8. The processed reads used in the paper are available on [https://zenodo.org/records/24706201](https://zenodo.org/records/24706201).

## 2. Infer HLA genotypes

```bash
mkdir -p results
python3 -m hlapost \
  --r1 results/hla_reads/sample_R1.hla.fastq.gz \
  --r2 results/hla_reads/sample_R2.hla.fastq.gz \
  --out results/sample.json
```

The caller accepts plain or gzip FASTQs and pairs records by position. Use complete R1 and R2 files with matching order and record counts. By default, hlapost adds up to 10 rare candidates per locus. Use `--rare-k` to change that limit.

The JSON reports the number of input and assigned read pairs, first-pass calls, rare candidate expansion, and per-locus results under `A`, `B` and `C`. Each called locus includes the genotype, posterior, and alternative candidates. A locus without a call is `null`.

## 3. Estimate allelic expression fractions

Use the same HLA-enriched FASTQs to estimate the fraction of expression attributable to each allele at a heterozygous HLA-A/B/C locus.

```bash
mkdir -p results
python3 -m hlapost_beta \
  --r1 results/hla_reads/sample_R1.hla.fastq.gz \
  --r2 results/hla_reads/sample_R2.hla.fastq.gz \
  --out results/sample_beta.json
```

The expression command can infer the allele pair from the RNA reads. If you already know the genotype, supply it with `--genotype 'A*02:01,A*24:02;B*07:02,B*08:01'`. Separate the two alleles at each locus with a comma and different loci with a semicolon. A supplied pair controls the expression estimate for that locus, while `call` still reports the genotype inferred from RNA. For single-end HLA cDNA reads, pass the FASTQ in `--r1` and use `--single` in place of `--r2`.

| JSON field | Interpretation |
| --- | --- |
| `call`, `call_allele` | G-group representative call and allele-level call inferred by the expression workflow |
| `beta.allele_a`, `beta.allele_b` | Ordered allele pair used for the expression estimate |
| `beta.beta_median`, `beta.beta_mean` | Posterior median and mean expression fraction of `allele_a`. The corresponding fraction for `allele_b` is `1 − β`. |
| `beta.ci95`, `beta.ci50` | 95% and 50% Bayesian credible intervals for β |
| `beta.p_beta_below_0p2_or_above_0p8` | Posterior probability of β below 0.2 or above 0.8 |
| `beta.informative_reads`, `beta.reads_prefer_a`, `beta.reads_prefer_b` | Counts of read observations that match one allele better than the other |

For example, a median β of 0.7 corresponds to about 70% expression from `allele_a` and 30% from `allele_b`. Loci with no call are `null`. A called locus has a `beta` object when the allele pair used for estimation is heterozygous and both alleles are available in the reference.

## Optional depth experiments

```bash
python3 preprocessing/make_downsamples.py --sample sample \
  --reads-dir results/hla_reads --levels 1000 500 --seeds 1 2
```

The script writes matched subsamples under `results/downsample/reads/sample/`. It skips depths greater than or equal to the available pair count. Each sample, depth and seed fixes the selected read indices.

## Code layout

| File | Role |
| --- | --- |
| `hlapost.py`, `hlapost_core.py` | HLA genotyping entry point, allele indexing and posterior scoring |
| `hlapost_beta.py` | Allelic expression entry point and β posterior calculation |
| `hlapost_beta_genotyping.py` | Builds the reference index and scores G-group genotypes for the expression workflow |
| `hlapost_beta_evidence.py` | Collects read evidence and expands rare allele candidates for the expression workflow |
| `references/build_reference.py`, `preprocessing/extract_hla_reads.sh` | BWA extraction panel construction and paired HLA read extraction |
| `preprocessing/make_downsamples.py` | Optional matched-pair downsampling |
