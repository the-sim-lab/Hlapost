# Data and code guide

## Portable analysis

Run `python supplement/reproduce.py` at the root. It dispatches the per-item modules in numerical order. These modules share [study.py](05_Shared/study.py) and [plot_helpers.py](05_Shared/plot_helpers.py). The files in `results/` include both recomputed views and archived analyses. Each item README describes which outputs are rebuilt.

| Input | Unit and interpretation |
|---|---|
| [Scored loci](05_Shared/input/scored_loci.tsv) | 136,890 locus records. Use cohort + donor + condition + locus + tool as the key. Matches are 0, 1 or 2 G-group allele copies. A zero call flag contributes zero matches. |
| [Eligibility](01_Tables/Table_05/input/eligibility.tsv) | 354 single-cell cohort records. The last five fields flag known overlap with other cohorts. A reduced cell set requires more eligible cells than requested. |
| [Timing](01_Tables/Table_07/input/runs.tsv) | 29,961 run records across the three main callers. Exit 0 indicates success. Elapsed times are in seconds. Failed runs have blank durations. |
| [Prior pilot](01_Tables/Table_04/input/bulk_prior.tsv) and [single-cell prior analysis](01_Tables/Table_04/input/sc_prior.tsv) | 78 bulk and 9,126 single-cell comparisons of the same candidate set under two priors. Changed calls and exact G-group correctness measure different outcomes. |
| [Mixtures](01_Tables/Table_10/input/mixtures.tsv) | 30 source pairs × 2 replicates × 6 fractions × 4 depths. Target is nominal. Expected is adjusted for design. Low/high use given genotypes. Inferred endpoints are provided for correctly recovered genotypes. Observed is available only for the targeted 60-mixture diagnostic. Missing values are unassessed. |
| [Coverage](02_Figures/Figure_S1/input/) | Per-cohort exon counts and the coverage panel definition. The sample field uses cohort-local codes. ALL rows contain input counts. Normalized depth uses the number of mapped reads. |
| [CCLE](03_Notes/Note_5/input/) | 279 DNA/RNA status records and 178 heterozygous loci for the folded-fraction comparison. Line identifiers in the folded series preserve clustering. |
| [Case inputs](03_Notes/Note_6/input/) | Group-averaged expression, reduced posterior grids and position-masked site counts. The chromosome 6 table retains tumor reference and alternate read counts by region. |
| [Library comparison](03_Notes/Note_7/results/GSE111912_HLA_comparison.tsv) | Two development libraries × two callers × two published references × three loci. Only the HLA comparison described in Note 7 is included. |

Donor aliases are local to cohorts. Always retain the cohort when joining. Do not interpret the 817 cohort records as 817 unique individuals. Cross-cohort exclusions use explicit flags. Public accessions and the specific reference comparisons in Notes 2 and 7 are retained. The package excludes donor lookup keys, routine per-donor genotype pairs, FASTQ, BAM, VCF, cell barcodes and full expression matrices. It includes the public reference sequences used by the caller.

A depth of zero in figure data denotes full input. Conditions prefixed with n measure HLA read pairs. Those prefixed with c measure cells. The suffixes s1 and s2 identify independent subsamples. The internal Minervina label corresponds to PRJNA744851. The ranking score is the genotype posterior for HLApost, the run-level objective for OptiType or the locus read support for arcasHLA. These scores use different scales.

## Original workflows and dependencies

Historical drivers appear under `code/archive/`. These are source snapshots for audit and reuse. They include separate extraction, scheduling, scoring, sensitivity and plotting stages. Some expect working files produced in earlier steps. Machine-specific paths and scheduler identifiers have been generalized. The runner never invokes a download, a job submission or an installer.

| Source stage | Location and external inputs |
|---|---|
| Single-cell preprocessing | [Note 3](03_Notes/Note_3/code/archive/sc_benchmark/scripts/). g120_bam_fetch.sh reads corrected CB/UB tags. g120_subsets.py, gse205796_subsets.py, trinity_subsets.py and minervina_subsets.py handle the four cohorts. Obtain study-specific barcode lists, Seurat metadata and published assignments separately. |
| Bulk extraction and caller comparisons | [Note 1](03_Notes/Note_1/code/archive/) contains GEUVADIS and MAGE drivers. [Table 1](01_Tables/Table_01/code/archive/additional_bulk_callers/) includes ten sets of environment descriptions, wrappers and parsers. Configure cluster paths, third-party licenses, executable versions and reference indexes locally. See [caller commands](01_Tables/Table_01/results/caller-commands.txt). |
| Coverage, priors and support | [Figure workflow](05_Shared/code/archive/figure_workflow/) includes the historical shared scripts. Create raw, figures and tables directories alongside code in the original project layout. The original stages use fixed.py, postcheck.py, support.py, coverage.py, metrics.py, plots.py and all_depths.py. They rely on the external study tree, BWA-MEM 0.7.17, the IPD-IMGT/HLA 3.46.0 hla.dat file, stored calls and extracted reads. |
| Timing | [Table 7](01_Tables/Table_07/code/archive/) contains run-status extraction and final bulk refresh. The original workflow uses task logs and timing files. Earlier bulk results used fewer matched runs than the final series. |
| Simulation | [Table 10](01_Tables/Table_10/code/archive/) contains mixture generation, inference and comparison with arcasHLA-quant. [Table 11](01_Tables/Table_11/code/archive/) contains separate given-genotype and inferred-genotype checks. [Note 5](03_Notes/Note_5/code/archive/) contains robustness and CCLE analyses. |
| Case study | [Note 6](03_Notes/Note_6/code/archive/) includes cell grouping, subsampling, conditional abundance and RNA-site analyses. Full reanalysis requires the public case data and external alignment files. |
| Original archive extraction | [Input builders](05_Shared/code/archive/release_inputs/) show how derived records were selected, re-keyed and reduced for distribution. They use the original archive layout, including work/audit_* and outputs/Advisor_tests/raw. These builders are outside the portable runner. |

The placeholders /data/archive, /data/project and /data/lab refer to the original study archive, benchmark project and HPC project respectively. Review path variables in each historical entry point before running it on an independent workspace. Historical scripts may write intermediate files, manage scratch data or submit jobs. The identifiers in archive subfolders distinguish the snapshots used for different analyses.

For inference use [the project root](../README.md). Each algorithm links directly to the maintained implementation. Each pseudocode file is a fragment of the supplementary source. The [reference note](../references/README.md) supplies source revisions, attribution and checksums. Retain the upstream licensing and attribution notices. The ten baseline implementations and their databases are separate dependencies.
