from collections import defaultdict
import csv,json,os,sys,time
from pathlib import Path

import numpy as np

ROOT=Path('/data/archive/HLA/HLA_transfer_20261023')
BULK=ROOT/'1_code_results_docs/bulk_graph_benchmark'
ARCH=Path('/data/archive/HLA_beta_allele_fraction/simulation_1440')
sys.dont_write_bytecode=True
sys.path.insert(0,str(BULK/'scripts'))
import hlapost_beta as Q
H=Q.H
B=H.B
B.CAND_FASTA=BULK/'references/candidates_ABC.fasta'
DB=ROOT/'4_reference_db/arcashla/dat'
B.IMGT_NUC=DB/'IMGTHLA/hla_nuc.fasta'
B.FREQ_TSV=DB/'info/hla_freq.tsv'
B.NOM_G=DB/'IMGTHLA/wmda/hla_nom_g.txt'
base=csv.DictReader((ARCH/'mixture_manifest.tsv').open(),delimiter='\t')
selected={}
pairs=defaultdict(list)
for r in base:
    loc,key=r['locus'],r['mix']
    if key not in pairs[loc] and len(pairs[loc])<2:
        pairs[loc].append(key)
    if key in pairs[loc] and r['depth']=='20000' and r['seed']=='1' and float(r['beta_target']) in (.02,.20,.50):
        selected[(loc,key,float(r['beta_target']))]=r

reference=B.build_reference()
rare=H.build_rare(reference)
default_error,default_background=B.SEQ_ERR,B.EPS
results=[]
for (loc,mix,bt),r in selected.items():
    started=time.perf_counter()
    pair=[r['allele_a'],r['allele_b']]
    cond=r['cond']
    path=BULK/'results/beta_sim/reads'/mix
    path1=path/f'{cond}_R1.fq.gz'; path2=path/f'{cond}_R2.fq.gz'
    patterns,reads,n_pairs,n_assigned=H.collect_evidence_keep(str(path1),str(path2),reference)
    init=B.genotype_locus(loc,patterns[loc],reference)
    picked,_=H.retrieve(loc,reads[loc],init['call'],reference,rare,10)
    retrieved=[a for a,_ in picked]
    for a in pair:
        if a not in reference['names'] and a not in retrieved:
            assert a in rare[loc]['names']
            retrieved.append(a)
    R=reference
    pats=patterns[loc]
    if retrieved:
        R=H.extend_reference(reference,rare,{loc:retrieved})
        M=np.vstack([rare[loc]['ref'][rare[loc]['names'].index(nm)][None,:] for nm in retrieved])
        pats=defaultdict(int)
        for count,pat,aligns,max_mm in reads[loc].values():
            d=H.mm_at(M,aligns)
            pats[pat+np.where(d<=max_mm,d,-1).astype(np.int8).tobytes()]+=count
    obj=json.loads((ARCH/'hlapost_runs'/mix/cond/'given.json').read_text())
    archive=obj[loc]['beta']
    record={'locus':loc,'mix':mix,'target':bt,'archive':[archive['beta_median'],*archive['ci95']],
            'reference_fraction':float(r['beta_true']),'n_pairs':n_pairs,'n_assigned':n_assigned,
            'n_assigned_archive':obj['n_assigned']}
    for key,n,seq_error,bg in [('base',400,default_error,default_background),
                               ('grid1600',1600,default_error,default_background),
                               ('eta01',400,default_error,.01),('eta04',400,default_error,.04),
                               ('epsilon005',400,.005,default_background),
                               ('epsilon02',400,.02,default_background)]:
        Q.GRID=np.linspace(.0025,.9975,n)
        B.SEQ_ERR,B.EPS=seq_error,bg
        try:
            value=Q.beta_posterior(loc,pats,R,pair)
            record[key]=[value['beta_median'],*value['ci95']]
        finally:
            B.SEQ_ERR,B.EPS=default_error,default_background
    results.append(record)
    Path('work/audit_sim/grid_check.json').write_text(json.dumps(results,indent=2))
    equal=np.allclose(record['base'],record['archive'],rtol=0,atol=1e-12)
    print(loc,bt,f'archive={equal}',n_assigned,obj['n_assigned'],f'{time.perf_counter()-started:.1f}s',flush=True)
assert len(results)==18
