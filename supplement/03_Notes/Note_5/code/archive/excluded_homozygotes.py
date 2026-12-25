from collections import defaultdict
from pathlib import Path
import csv,gzip,json,random,sys,zlib
import numpy as np
ROOT=Path('/data/archive/HLA/HLA_transfer_20261023')
BULK=ROOT/'1_code_results_docs/bulk_graph_benchmark'
ARCH=Path('/data/archive/HLA_beta_allele_fraction/simulation_1440')
READS=ROOT/'2_processed_intermediate/bulk_graph_benchmark/hla_reads'
WORK=Path('work/audit_sim/extra_reads')
WORK.mkdir(exist_ok=True)
sys.dont_write_bytecode=True
sys.path.insert(0,str(BULK/'scripts'))
import hlapost_beta as Q
H=Q.H; B=H.B
B.CAND_FASTA=BULK/'references/candidates_ABC.fasta'
DB=ROOT/'4_reference_db/arcashla/dat'
B.IMGT_NUC=DB/'IMGTHLA/hla_nuc.fasta'; B.FREQ_TSV=DB/'info/hla_freq.tsv'; B.NOM_G=DB/'IMGTHLA/wmda/hla_nom_g.txt'

def full(sample):
    return json.loads((BULK/'results/frozen_large/runs'/sample/'full/hlapost/result.json').read_text())

def read_stream(sample,mate):
    with gzip.open(READS/f'{sample}_R{mate}.hla.fastq.gz','rb') as f:
        while head:=f.readline():
            yield b''.join((head,f.readline(),f.readline(),f.readline()))

def snapshot(R,rare,loc,pattern,read,extra):
    if not extra: return R,pattern
    R2=H.extend_reference(R,rare,{loc:extra})
    M=np.vstack([rare[loc]['ref'][rare[loc]['names'].index(nm)][None,:] for nm in extra])
    p2=defaultdict(int)
    for n,pat,aligns,max_mm in read.values():
        d=H.mm_at(M,aligns)
        p2[pat+np.where(d<=max_mm,d,-1).astype(np.int8).tobytes()]+=n
    return R2,p2

R=B.build_reference()
rare=H.build_rare(R)
with (BULK/'truth/large_holdout_samples.tsv').open() as f: eligibility=list(csv.DictReader(f,delimiter='\t'))
check=[('B','NA12058'),('C','HG00242'),('C','NA12058')]
chosen=[]
for loc,s in check:
    r=next(r for r in eligibility if r['sample_id']==s)
    hap=r[f'HLA-{loc}_truth'].split(';')
    assert len(hap)==2 and hap[0].strip()==hap[1].strip() and '/' not in hap[0]
    a=':'.join(hap[0].strip().split(':')[:2])
    old=full(s)
    assert old[loc]['call']!=[a,a]
    rx=old[loc]['n_reads']/old['n_pairs']
    with (ARCH/'mixture_manifest.tsv').open() as f:
        for m in csv.DictReader(f,delimiter='\t'):
            if m['locus']!=loc: continue
            y,b=m['X'],m['allele_a']
            if y==s or B.g_of(a)==B.g_of(b): continue
            if a not in R['names'] and a not in rare[loc]['names']: continue
            res=full(y); ry=res[loc]['n_reads']/res['n_pairs']
            chosen.append((loc,s,a,y,b,rx,ry)); break
assert len(chosen)==3, chosen
rows=[]
for loc,x,a,y,b,rx,ry in chosen:
    X=list(zip(read_stream(x,1),read_stream(x,2)))
    Y=list(zip(read_stream(y,1),read_stream(y,2)))
    for N in (200,1000):
        for target in (.02,.5):
            nx=max(1,round((target*ry/(target*ry+(1-target)*rx))*N))
            ny=N-nx
            ref=nx*rx/(nx*rx+ny*ry)
            rng=random.Random(zlib.crc32(f'{x}|{y}|{loc}|{N}|{target}|1'.encode()))
            subset=rng.sample(X,nx)+rng.sample(Y,ny)
            rng.shuffle(subset)
            fq1,fq2=(WORK/f'{i}.fq.gz' for i in (1,2))
            for i,path in enumerate((fq1,fq2)):
                with gzip.open(path,'wb') as g:
                    for pair in subset:g.write(pair[i])
            p,r,npairs,_=H.collect_evidence_keep(str(fq1),str(fq2),R)
            assert npairs==N
            first=B.genotype_locus(loc,p[loc],R)
            picked,_=H.retrieve(loc,r[loc],first['call'],R,rare,10)
            extra=[name for name,_ in picked]
            R_called,p_called=snapshot(R,rare,loc,p[loc],r[loc],extra)
            called=B.genotype_locus(loc,p_called,R_called)
            for al in (a,b):
                if al not in R['names'] and al not in extra:
                    extra.append(al)
            R_known,p_known=snapshot(R,rare,loc,p[loc],r[loc],extra)
            est=Q.beta_posterior(loc,p_known,R_known,[a,b])
            cover=est['ci95'][0]<=ref<=est['ci95'][1]
            eq=sorted(called.get('call_allele',called['call']))==sorted([a,b])
            row=dict(locus=loc,condition=N,target=target,expected=ref,known_beta=est['beta_median'],
                    covered=cover,exact_de_novo=eq,called_het=len(set(called.get('call_allele',called['call'])))==2)
            rows.append(row)
            print(row,flush=True)
Path('work/audit_sim/excluded_homozygotes.json').write_text(json.dumps(rows,indent=2))
