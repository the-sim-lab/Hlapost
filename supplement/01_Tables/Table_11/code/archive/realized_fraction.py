from collections import Counter,defaultdict
from pathlib import Path
import csv,gzip,json,sys
ROOT=Path('/data/archive/HLA/HLA_transfer_20261023')
BULK=ROOT/'1_code_results_docs/bulk_graph_benchmark'
ARCH=Path('/data/archive/HLA_beta_allele_fraction/simulation_1440')
BASE=ROOT/'2_processed_intermediate/bulk_graph_benchmark/hla_reads'
sys.dont_write_bytecode=True
sys.path.insert(0,str(BULK/'scripts'))
import hlapost_v7 as H
B=H.B
B.CAND_FASTA=BULK/'references/candidates_ABC.fasta'
DB=ROOT/'4_reference_db/arcashla/dat'
B.IMGT_NUC=DB/'IMGTHLA/hla_nuc.fasta'
B.FREQ_TSV=DB/'info/hla_freq.tsv'
B.NOM_G=DB/'IMGTHLA/wmda/hla_nom_g.txt'
def first_prefix(p):
    with gzip.open(p,'rt') as f:
        return f.readline().split('.')[0].lstrip('@')
def readfq(p):
    with gzip.open(p,'rt') as f:
        while header:=f.readline():
            seq=f.readline().strip()
            f.readline()
            f.readline()
            yield header.split('.')[0].lstrip('@'),seq
ref=B.build_reference()
output={}
for r in csv.DictReader((ARCH/'mixture_manifest.tsv').open(),delimiter='\t'):
    loc=r['locus']
    if loc in output or not (r['depth']=='20000' and r['seed']=='1' and float(r['beta_target'])==.02): continue
    mix,cond=r['mix'],r['cond']
    path=BULK/'results/beta_sim/reads'/mix
    r1,r2=(path/f'{cond}_R{i}.fq.gz' for i in (1,2))
    mapping={first_prefix(BASE/f"{r[k]}_R1.hla.fastq.gz"):k for k in ('X','Y')}
    assert len(mapping)==2
    _,obs,total,assigned=H.collect_evidence_keep(str(r1),str(r2),ref)
    sources=defaultdict(Counter)
    whole=Counter()
    for (ps,s),(pt,t) in zip(readfq(r1),readfq(r2)):
        assert ps==pt and ps in mapping
        sources[(s,t)][mapping[ps]]+=1
        whole[mapping[ps]]+=1
    assert whole=={'X':int(r['n_from_X']),'Y':int(r['n_from_Y'])}
    units=Counter()
    for key,(n,*_) in obs[loc].items():
        assert sum(sources[key].values())==n
        units.update(sources[key])
    data=dict(expected=float(r['beta_true']),actual=units['X']/sum(units.values()),
              X=units['X'],Y=units['Y'],target_locus=loc)
    output[loc]=data
    print(data,flush=True)
Path('work/audit_sim/realized_fraction.json').write_text(json.dumps(output,indent=2))
