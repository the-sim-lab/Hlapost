import functools
import importlib.util
from pathlib import Path
import sys

archive = Path("/data/archive/HLA/HLA_transfer_20261023")
docs = archive / "1_code_results_docs"
sc = docs / "sc_benchmark"
refs = archive / "4_reference_db" / "arcashla" / "dat"
bulk = docs / "bulk_graph_benchmark"
beta_src = Path("/data/archive/HLA_beta_allele_fraction/scripts/hlapost_beta.py")
out = Path(__file__).resolve().parent
sys.path.insert(0, str(sc / "frozen_v11"))
import hlapost_v7 as H

H.B.CAND_FASTA = bulk / "references" / "candidates_ABC.fasta"
H.B.IMGT_NUC = refs / "IMGTHLA" / "hla_nuc.fasta"
H.B.FREQ_TSV = refs / "info" / "hla_freq.tsv"
H.B.NOM_G = refs / "IMGTHLA" / "wmda" / "hla_nom_g.txt"
orig_read_fastq = H.B.read_fastq_seqs
make_ref = H.B.build_reference
make_rare = H.build_rare

H.B.build_reference = functools.lru_cache(maxsize=1)(make_ref)
@functools.lru_cache(maxsize=1)
def cached_rare():
    return make_rare(H.B.build_reference())

def reuse_base_rare(reference):
    assert reference is H.B.build_reference()
    return cached_rare()

H.build_rare = reuse_base_rare
spec = importlib.util.spec_from_file_location("supplied_hlapost_beta", beta_src)
beta = importlib.util.module_from_spec(spec)
spec.loader.exec_module(beta)
sizes = [int(v) for v in sys.argv[1:]]
for size in sizes:
    for seed in range(1, 6):
        name = f"tumor_cell_c{size}_s{seed}"
        sys.argv = [str(beta_src), "--r1", str(sc / "results/MCC/reads" / (name + ".fq.gz")),
                    "--single", "--out", str(out / f"fresh_{name}.json"),
                    "--genotype", "A*02:01,A*03:01;B*35:01,B*44:02;C*04:01,C*05:01"]
        H.B.read_fastq_seqs = orig_read_fastq
        print(name, flush=True)
        beta.main()
