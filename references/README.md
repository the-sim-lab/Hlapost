# Reference files

The release includes the input files for HLA genotyping and allelic expression inference. Generate the BWA extraction panel locally if starting from raw FASTQs.

| File | Purpose | Expected MD5 |
| --- | --- | --- |
| `hla_nuc.fasta` | IPD-IMGT/HLA 3.46.0 coding sequences used for genotyping and extraction panel construction | `dc3a457c7b346971802733e8d472e339` |
| `hla_freq.tsv` | arcasHLA allele frequencies used for candidate selection and genotype priors | `e8abc1f02dd958aed057436029151081` |
| `hla_nom_g.txt` | IPD-IMGT/HLA 3.46.0 G-group mapping used by the expression workflow | `46c032388ed1c3b4142a6fc230c555a4` |
| `candidates_ABC.fasta` | A/B/C extraction panel generated locally with the commands in the [workflow guide](../docs/workflows.md#original-paired-extraction-and-downsampling) | `57546bc45d4ce7022c1d5bd92419533a` |

## Sources and attribution

- `hla_nuc.fasta` and `hla_nom_g.txt` are unmodified copies from IPD-IMGT/HLA 3.46.0, commit `8d77b3dd93959663d58ae5b626289d0746edd0e7`. The database applies its Creative Commons Attribution-NoDerivs terms. [Source FASTA](https://raw.githubusercontent.com/ANHIG/IMGTHLA/8d77b3dd93959663d58ae5b626289d0746edd0e7/hla_nuc.fasta) · [G-group mapping](https://raw.githubusercontent.com/ANHIG/IMGTHLA/8d77b3dd93959663d58ae5b626289d0746edd0e7/wmda/hla_nom_g.txt) · [Release licence](https://github.com/ANHIG/IMGTHLA/blob/8d77b3dd93959663d58ae5b626289d0746edd0e7/LICENCE.md)
- `hla_freq.tsv` is an unmodified copy from RabadanLab/arcasHLA. [Source table](https://raw.githubusercontent.com/RabadanLab/arcasHLA/9ef7f9d385d41e76e62defd0663f799c97c8ff50/dat/info/hla_freq.tsv) · [arcasHLA licence](arcasHLA-LICENSE.txt)

IPD-IMGT/HLA database citations requested by the 3.46.0 licence:

- Robinson J, Barker DJ, Georgiou X, Cooper MA, Flicek P, Marsh SGE. IPD-IMGT/HLA Database. *Nucleic Acids Research*. 2020;48:D948–D955.
- Robinson J, Malik A, Parham P, Bodmer JG, Marsh SGE. IMGT/HLA — a sequence database for the human major histocompatibility complex. *Tissue Antigens*. 2000;55:280–287.

The FASTA is stored in a ZIP for distribution. The original uncompressed file and the two accompanying text files are checked against SHA-256 digests when the default cache is prepared. To verify the MD5 values above on Linux or macOS, run the following command at the repository root.

```bash
python - <<'PYTHON'
import hashlib
from hlapost_workflows.resources import reference_dir

folder = reference_dir()
for name in ["hla_nuc.fasta", "hla_freq.tsv", "hla_nom_g.txt"]:
    print(hashlib.md5((folder / name).read_bytes()).hexdigest(), name)
PYTHON
```
