from collections import Counter,defaultdict
from pathlib import Path
import csv,gzip,json,multiprocessing as mp,sys
import numpy as np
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

def first_prefix(path):
    with gzip.open(path,'rt') as f:
        return f.readline().split('.')[0].lstrip('@')

def readfq(path):
    with gzip.open(path,'rt') as f:
        while header:=f.readline():
            seq=f.readline().strip()
            f.readline(); f.readline()
            yield header.split('.')[0].lstrip('@'),seq

R=None
def run(r):
    loc,mix,cond=(r[k] for k in ('locus','mix','cond'))
    path=BULK/'results/beta_sim/reads'/mix
    r1,r2=(path/f'{cond}_R{i}.fq.gz' for i in (1,2))
    mapping={first_prefix(BASE/f"{r[k]}_R1.hla.fastq.gz"):k for k in ('X','Y')}
    assert len(mapping)==2
    _,obs,total,assigned=H.collect_evidence_keep(str(r1),str(r2),R)
    assert total==20000
    info=json.loads((ARCH/'hlapost_runs'/mix/cond/'given.json').read_text())
    assert assigned==info['n_assigned']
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
    rec=info[loc]['beta']
    assert rec['allele_a']==r['allele_a']
    lo,hi=rec['ci95']
    return dict(locus=loc,mix=mix,cond=cond,expected=float(r['beta_true']),
                observed=units['X']/sum(units.values()),estimate=rec['beta_median'],
                low=lo,high=hi,assigned_X=units['X'],assigned_Y=units['Y'])

if __name__=='__main__':
    R=B.build_reference()
    with (ARCH/'mixture_manifest.tsv').open() as f:
        rows=[r for r in csv.DictReader(f,delimiter='\t') if r['depth']=='20000' and float(r['beta_target'])==.02]
    assert len(rows)==60
    dst=Path('work/audit_sim/realized_extreme.json')
    all=[]
    with mp.get_context('fork').Pool(5) as pool:
        for out in pool.imap_unordered(run,rows):
            all.append(out)
            dst.write_text(json.dumps(all,indent=2))
            if len(all)%10==0:
                print(f'Completed {len(all)}/60',flush=True)
    expected=[a['low']<=a['expected']<=a['high'] for a in all]
    realized=[a['low']<=a['observed']<=a['high'] for a in all]
    print('Expected/realized coverage',sum(expected),sum(realized),'of',len(all))
    print('Shift percentiles',np.percentile([(a['observed']-a['expected'])*100 for a in all],[0,25,50,75,100]))
