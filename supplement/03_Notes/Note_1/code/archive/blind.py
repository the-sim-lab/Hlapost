"""Read only processed FASTQ. Write anonymized input and run the unmodified CLI."""
import sys, gzip, csv, subprocess,os,itertools,json,hashlib,concurrent.futures
from pathlib import Path
base=Path(__file__).resolve().parent
w=base/'check'
data=Path('outputs/Advisor_tests/raw').resolve()
sheets=['GSE120221','GSE205796','GSE324622','Minervina','GEUVADIS','MAGE']
def fastq(f):
    for name in f:
        s=name[1:].split(b'|')[0].decode()
        seq,p,q=f.readline(),f.readline(),f.readline()
        assert p.strip()==b'+' and len(seq)==len(q)
        yield s,seq,q
def write(fn,records):
    with gzip.open(w/fn,'wb') as out:
        for i,(_,seq,q) in enumerate(records,1):
            out.write(('@x%07i\n'%i).encode()+seq+b'+\n'+q)
def run(t):
    d,s,alias,n,bulk=t
    env={k:os.environ[k] for k in ['PATH','HOME','TMPDIR'] if k in os.environ}
    env.update(PYTHONDONTWRITEBYTECODE='1',HLAPOST_REFERENCE_DIR=str(w/'hlapost/references'),OPENBLAS_NUM_THREADS='1',MKL_NUM_THREADS='1',OMP_NUM_THREADS='1',VECLIB_MAXIMUM_THREADS='1')
    if not bulk:env.update(HLAPOST_IMPUTE_PARTIAL='1',HLAPOST_GLEVEL='1')
    cmd=[sys.executable,'hlapost/hlapost.py' if bulk else 'hlapost/hlapost_beta.py','--r1',alias+'.fq.gz']+(['--r2',alias+'b.fq.gz'] if bulk else ['--single'])+['--out',alias+'.json']
    with open(base/(alias+'.log'),'w') as h:
        subprocess.run(cmd,cwd=w,env=env,stdout=h,stderr=h,check=True)
    v=json.loads((w/(alias+'.json')).read_text())
    assert v['n_pairs']==n
    print(d,s,alias,n,v['n_assigned'],[v[l]['call'] if v[l] else None for l in 'ABC'],flush=True)
if __name__=='__main__':
    tasks=[]
    with open(base/'input_manifest.tsv','w') as mf:
        print('cohort','sample','alias','input_count','paired',sep='\t',file=mf)
        for i,d in enumerate(sheets):
            bulk=i>=4
            with gzip.open(data/(d+'.fq.gz'),'rb') as f:
                for j,(s,g) in enumerate(itertools.groupby(fastq(f),lambda r:r[0])):
                    if j>=4 and (d!='Minervina' or s!='MIN_R29'):
                        if d!='Minervina':break
                        continue
                    rec=list(g)
                    a='X%02i'%len(tasks)
                    if bulk:assert len(rec)==2000
                    n=1000 if bulk else len(rec)
                    write(a+'.fq.gz',rec[:n])
                    if bulk:write(a+'b.fq.gz',rec[n:])
                    tasks.append((d,s,a,n,int(bulk)))
                    print(*tasks[-1],sep='\t',file=mf)
    with concurrent.futures.ThreadPoolExecutor(3) as pool:
        list(pool.map(run,sorted(tasks,key=lambda t:-t[3])))
