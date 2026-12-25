"""Shared units and checks. The TeX file is consulted only after computing each table."""
import csv, math, re, os, sys
from pathlib import Path
from collections import Counter, defaultdict
import numpy as np
import pandas as pd
ROOT=Path(__file__).resolve().parents[1]
OUT=Path(os.environ['HLAPOST_RESULTS_OUT'])
def T(i):return ROOT/'01_Tables'/('Table_%02d'%i)
def N(i):return ROOT/'03_Notes'/('Note_%d'%i)
def F(i):return ROOT/'02_Figures'/('Figure_S%d'%i)
def load(f):return pd.read_csv(f,sep='\t')
def save(file,cols,rows):
    path=OUT/file
    path.parent.mkdir(exist_ok=True,parents=True)
    with path.open('w',newline='',encoding='utf8') as f:
        w=csv.writer(f,delimiter='\t',lineterminator='\n')
        w.writerow(cols.split() if isinstance(cols,str) else cols)
        w.writerows(rows)
def protocol(ds):
    return 'Bulk' if ds in ['GEUVADIS','MAGE'] else '5prime' if ds=='Minervina' else '3prime'
def depth(s):
    return 0 if s in ['all_umi','full'] else int(s.split('_')[0][1:])
def addcols(d):
    d['depth']=d.condition.map(depth)
    d['protocol']=d.cohort.map(protocol)
    return d
scores=addcols(load(ROOT/'05_Shared/input/scored_loci.tsv'))
assert len(scores)==136890 and not scores.duplicated(['cohort','donor','condition','locus','tool']).any()
assert not scores.loc[scores.called==0,'matches'].any()
tools=['hlapost','optitype','arcashla']
bulkdepths=[0,20000,5000,2000,1000,500,200,100]
celldepths=[0,200,100,50,20,10]
mage=scores[(scores.cohort=='MAGE')&(scores.tool=='hlapost')].copy()
runs=addcols(load(T(7)/'input/runs.tsv'))
assert len(runs)==29961 and runs.loc[runs.exit==0,'elapsed_s'].gt(0).all()
mix=load(T(10)/'input/mixtures.tsv')
assert len(mix)==1440 and mix.groupby(['depth','target']).size().eq(60).all()
def display(d):return f'{d:,}' if d else 'Full'
def norm(v):
    v=str(v).replace('−','-').replace('---','—').replace('\\%','%').replace('\\,',',')
    v=v.replace(r'\ensuremath{{}^{\prime}}','′').replace(r'$^{\prime}$','′')
    v=re.sub(r'\\(?:textbf|emph|textit|reviewchange)\{([^{}]*)\}',r'\1',v)
    return re.sub(r'\s+','',v).replace(',','').replace('−','-').strip()
checks=[]
def table(i,cols,rows,part=0):
    suffix=('AB'[part] if i in (4,10) else '')
    name='Table_%02d%s'%(i,suffix)
    save('01_Tables/Table_%02d/%s.tsv'%(i,name),cols,rows)
    text=(ROOT/'06_Supplement/Supplement.tex').read_text(encoding='utf-8')
    text=text.split(r'\supheading{table:'+str(i)+'}')[1].split(r'\supheading{')[0]
    block=text.split(r'\supmidrule')[part+1].split(r'\supbottomrule')[0]
    ref=[[norm(v) for v in l.split(r'\\')[0].split('&')] for l in block.splitlines() if '&' in l]
    assert len(rows)==len(ref),(name,len(rows),len(ref))
    if name=='Table_04B':
        for j in range(1,len(ref)):
            if not ref[j][0]:ref[j][0]=ref[j-1][0]
    diffs=[]
    for lineno,(r,e) in enumerate(zip(rows,ref),1):
        now=[norm(x) for x in r]
        if now!=e:diffs.append((lineno,now,e))
    assert not diffs,(name,'(row, recomputed, printed)',diffs[:5])
    checks.append(name)
    print('  '+name+': '+str(len(rows))+' rows checked')
