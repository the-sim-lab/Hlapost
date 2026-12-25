# HLApost workflows

## Paper code

The root programs are the paper release of the public-facing CLI. The repository also includes the original analysis snapshots under [Algorithm S1](../supplement/04_Algorithms/Algorithm_S1/) and [Algorithm S2](../supplement/04_Algorithms/Algorithm_S2/). The historical cohort drivers can have different names, flags and directory layouts. The installed commands resolve packaged references before importing the original modules.

| Entry point | Implementation |
|---|---|
| `hlapost` | [Paired genotyping](../hlapost.py) and [common scoring](../hlapost_core.py) |
| `hlapost-beta` | [Expression estimation](../hlapost_beta.py), [genotyping](../hlapost_beta_genotyping.py) and [evidence](../hlapost_beta_evidence.py) |
| `hlapost-reads` | [Read extraction and inference](../hlapost_workflows/run_reads.py) |
| `hlapost-sample` | [One-sample report](../hlapost_workflows/run_sample.py), including [exon coverage](../hlapost_workflows/exon_coverage.py) |
| `hlapost-cells` | [Sample cells from one enriched FASTQ](../hlapost_workflows/subsample_cells.py) |
| `hlapost-benchmark` and `hlapost-plot` | [Score existing calls](../hlapost_workflows/benchmark.py) and [plot results](../hlapost_workflows/plot_results.py) |

To run the original Python modules directly, run these commands in the checkout after installation and the examples in the [README](../README.md). The export points the unchanged scripts at the unpacked reference files. Installed CLI commands perform this step internally. Set `XDG_CACHE_HOME` to a writable folder to relocate the cache. An explicit `HLAPOST_REFERENCE_DIR` takes precedence and must contain all three uncompressed [reference inputs](../references/README.md).

```bash
export HLAPOST_REFERENCE_DIR="$(python -m hlapost_workflows.resources)"
python -m hlapost --r1 results/bulk/hla_R1.fq.gz --r2 results/bulk/hla_R2.fq.gz \
  --out results/paired.json
HLAPOST_IMPUTE_PARTIAL=1 HLAPOST_GLEVEL=1 python -m hlapost_beta \
  --r1 results/tenx/hla_cdna.fq.gz --single --out results/cdna.json
```

Use synchronized plain or gzip FASTQs. The legacy paired commands use positional pairing with Python `zip`. They do not check read names or reject extra records on one mate. This release preserves their behavior, rare-candidate ranking and sampling settings. For loci with more than 3,000 distinct sequences or pairs, the default rare screen samples up to 3,000 distinct observations with count weights and seed 0. The expanded candidate set is then scored using all assigned evidence. Tied rare candidates near the inclusion threshold can change across execution environments. The dependency pins describe the tested environment for this package.

## Raw FASTQ and expression

Use a new output directory per sample. `hlapost-reads` supports the same extraction arguments as `hlapost-sample` and additionally accepts `--extract-only` to stop before inference. Extraction builds a BWA index on first use. Specify `--cache-dir` to share that index across sample directories.

- For bulk input, read pairs are retained if either mate maps. The workflow writes `hla_R1.fq.gz` and `hla_R2.fq.gz`, followed by `genotype.json` and `expression.json` when inference is enabled.
- The 10x workflow uses one 16-base barcode per line with an optional GEM suffix. The next 10 or 12 bases of R1 are the UMI. Select the correct length with `--umi-length`. R2 is the cDNA. The workflow filters by exact barcode and retains one HLA read per barcode–UMI combination. It writes `hla_cdna.fq.gz` and `genotype_expression.json`. The original GSE120221 analysis used corrected BAM CB/UB tags. The historical drivers and donor-assignment requirements are described in the [source guide](../supplement/SOURCE_GUIDE.md).
- `locus_results.tsv` gives the RNA-derived call and pair posterior. The expression fraction refers to `fraction_allele` in the ordered expression pair. A median of 0.7 gives an estimated share of 70% for the first allele and 30% for the second. `ci95_low` and `ci95_high` are the 95% credible limits. Empty fields indicate an unavailable estimate. Inspect the JSON for `beta_error` or an uncalled locus.
- `--genotype 'A*02:01,A*24:02;B*07:02,B*08:01'` fixes the ordered pairs used for expression. A supplied rare allele can enter the expression workflow's candidate list. Evaluate independent genotype accuracy in a separate run without a supplied genotype.
- `coverage.tsv` reports the fraction of primary HLA-A/B/C alignments overlapping exon 2 or 3 by at least one base. Each mapped read counts once, and bulk mates are separate reads. E1–E8 give length-normalized depth per 1,000 mapped reads. The coverage panel is distinct from the inference reference. Regional overlap alone does not establish allele specificity.

## Subsampling and scoring

Use the README outputs for these examples. The two small FASTQ pairs are synthetic. The scoring fixtures contain derived predictions and reference genotypes from the archived benchmark, independent of those FASTQs.

```bash
hlapost-cells --reads results/tenx/hla_cdna.fq.gz --cells 5 --seed 1 \
  --out results/five.fq.gz
HLAPOST_IMPUTE_PARTIAL=1 HLAPOST_GLEVEL=1 hlapost-beta --single \
  --r1 results/five.fq.gz --out results/five.json

hlapost-coverage --sample group1 --reads results/tenx/hla_cdna.fq.gz \
  --out results/group1.tsv
hlapost-benchmark --manifest examples/scoring/runs.tsv \
  --truth examples/scoring/truth.tsv --out results/benchmark
hlapost-plot --coverage results/group1.tsv results/bulk/coverage.tsv \
  --benchmark results/benchmark --out results/summary.pdf
```

The [run manifest](../examples/scoring/runs.tsv) contains one JSON path per sample, input, replicate and caller. Paths are relative to the manifest. Each JSON defines A, B and C. Use `null` for an evaluated no-call and repeat both copies for a homozygote. The [reference table](../examples/scoring/truth.tsv) supplies two allele fields and accepts slash-separated alternatives. Use a unique sample key across cohorts. Optional ranks use `posterior` for HLApost and `support` for comparators. The scoring program consumes existing predictions. It does not install or run third-party callers.

## Original paired extraction and downsampling

These historical commands are an alternative to the raw-read workflow. They write intermediates under `results/`. Requested depths at or above the available count are skipped.

```bash
REF="$(python -m hlapost_workflows.resources)"
python references/build_reference.py --input "$REF/hla_nuc.fasta" --out-dir results/index
cat results/index/candidates_A.fasta results/index/candidates_B.fasta \
  results/index/candidates_C.fasta > results/index/candidates_ABC.fasta
bwa index results/index/candidates_ABC.fasta
bash preprocessing/extract_hla_reads.sh toy examples/bulk_R1.fq.gz \
  examples/bulk_R2.fq.gz results/index/candidates_ABC.fasta results/hla_reads 1
python preprocessing/make_downsamples.py --sample toy --reads-dir results/hla_reads \
  --levels 10 --seeds 1 2
```
