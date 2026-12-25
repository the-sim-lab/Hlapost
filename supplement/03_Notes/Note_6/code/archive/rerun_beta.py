from pathlib import Path
import runpy
import sys

archive = Path("/data/archive/HLA/HLA_transfer_20261023")
docs = archive / "1_code_results_docs"
sc = docs / "sc_benchmark"
refs = archive / "4_reference_db" / "arcashla" / "dat"
bulk = docs / "bulk_graph_benchmark"
beta_src = Path("/data/archive/HLA_beta_allele_fraction/scripts/hlapost_beta.py")
sys.path.insert(0, str(sc / "frozen_v11"))
import hlapost_v7 as H

H.B.CAND_FASTA = bulk / "references" / "candidates_ABC.fasta"
H.B.IMGT_NUC = refs / "IMGTHLA" / "hla_nuc.fasta"
H.B.FREQ_TSV = refs / "info" / "hla_freq.tsv"
H.B.NOM_G = refs / "IMGTHLA" / "wmda" / "hla_nom_g.txt"
name, out = sys.argv[1:3]
sys.argv = [str(beta_src), "--r1", str(sc / "results/MCC/reads" / (name + ".fq.gz")), "--single", "--out", out]
if name != "PBMC_immune":
    sys.argv.extend(["--genotype", "A*02:01,A*03:01;B*35:01,B*44:02;C*04:01,C*05:01"])
runpy.run_path(str(beta_src), run_name="__main__")
