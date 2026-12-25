"""Independent rescore of saved calls and comparison with fresh results. Run only after the caller, from project root."""
import sys, csv,json, collections as co, itertools, re,os,math,statistics,hashlib
from pathlib import Path
from functools import lru_cache
base=Path(__file__).resolve().parent
w=base/'check'
out=base/'evidence'
out.mkdir(exist_ok=True)
raw=Path('outputs/Advisor_tests/raw')
bk=Path(os.environ.get('BK',Path('/data/project')/'HLA_tool_benchmark_portable_20261108'))/'analysis/existing_predictions'
def read(path):
    with open(path) as f:yield from csv.DictReader(f,delimiter='\t')
def save(name,head,rows):
    with open(out/(name+'.tsv'),'w') as f:
        wri=csv.writer(f,delimiter='\t',lineterminator='\n')
        wri.writerow(head.split());wri.writerows(rows)
def two(al):return ':'.join(al.strip().split(':')[:2])
groups=co.defaultdict(set)
for line in (w/'hlapost/references/hla_nom_g.txt').read_text().splitlines():
    if line.startswith('#') or not line.strip():continue
    pre,als,g=line.split(';')
    for item in als.split('/'):
        a=two(pre+item)
        groups[a].add(pre+g if g else a)
truth={}
for r in read('outputs/HLApost_ground_truth/HLApost_benchmark_truth.tsv'):
    for l in 'ABC':
        k=(r['cohort'],r['sample_or_group'],l)
        assert k not in truth
        truth[k]=r['HLA-'+l+'_truth']
assert len(truth)==2451
@lru_cache(None)
def matches(a,copy):
    for alt in copy.split('/'):
        b=two(alt)
        if b.endswith(':xx'):b=b[:-3]
        if b==a or (':' not in b and a.startswith(b+':')) or not groups[a].isdisjoint(groups[b]):return 1
    return 0
def parse(c):return tuple(sorted(two(z) for z in c.split(' + '))) if c and c!='NO_CALL' else ()
def score(pred,ref):
    if not pred:return 0
    if len(pred)==1:pred=pred*2
    assert len(pred)==2 and ref.count(';')==1,(pred,ref)
    return max(sum(matches(a,b) for a,b in zip(order,ref.split(';'))) for order in itertools.permutations(pred))
def records():
    for r in read(raw/'fixed.tsv'):
        assert r['reproduced']=='1'
        yield r['dataset'],r['sample'],r['condition'],'hlapost',r['locus'],r['freq'],r['score'],r['original_posterior'],None
        yield r['dataset'],r['sample'],r['condition'],'uniform_fixed_panel',r['locus'],r['flat'],r['score_flat'],r['posterior_flat'],None
    sc=Path('/data/archive/HLA/HLA_transfer_20261023/1_code_results_docs/sc_benchmark/results')
    for d,src in [('GSE205796','sc_scores_GSE205796.tsv'),('GSE120221','gse120221_test/scores.tsv'),('GSE324622','gse324622_test/scores.tsv'),('Minervina','minervina_test/scores.tsv')]:
        for r in read(sc/src):
            if r['tool'] not in ('optitype','arcashla') or (d=='GSE120221' and r['individual']=='Q'):continue
            yield d,r['sample'],r['condition'],r['tool'],r['locus'],r['call'],r['score_g'],'',None
    for cohort,tag in [('MAGE','mage196'),('GEUVADIS','geuvadis267')]:
        for r in read(bk/(tag+'_predictions_all.tsv')):
            yield cohort,r['sample'],r['cond'],r['tool'],r['locus'],r['call'],r['score'],r['posterior'],r['truth']
agg=co.defaultdict(lambda:co.defaultdict(dict))
mismatches=[];details={};truthdiff=0
for d,s,c,t,l,call,old,po,origref in records():
    ref=truth[d,s,l]
    if origref is not None and origref!=ref:truthdiff+=1
    pred=parse(call);new=score(pred,ref)
    assay='bulk' if d in ('MAGE','GEUVADIS') else ('5prime' if d=='Minervina' else '3prime')
    depth=0 if c in ['all_umi','full'] else int(c[1:].split('_')[0])
    book=agg[assay,t,depth][d,s]
    assert (c,l) not in book
    book[c,l]=(new,int(old),bool(pred))
    if new!=int(old):mismatches.append((d,s,c,t,l,call,old,new))
    if t=='hlapost':details[d,s,c,l]=(pred,float(po) if po else None,new)
sums=[]
for (assay,t,depth),ds in sorted(agg.items()):
    vals=[]
    for key,x in ds.items():
        assert len(x)==(6 if depth else 3) and all(set(l for cond,l in x if cond==c)==set('ABC') for c,locus in x)
        vals.append(sum(v[0] for v in x.values())/(2*len(x)))
    row=list(itertools.chain.from_iterable(z.values() for z in ds.values()))
    accuracy=100*statistics.mean(vals)
    sums.append((assay,t,depth or 'all',len(ds),len(row),sum(not v[2] for v in row),sum(v[0] for v in row),len(row)*2,round(accuracy,6),round(50*statistics.mean(v[1] for v in row),6),sum(v[0]!=v[1] for v in row)))
save('scores','assay method depth donors loci no_call correct copies recalculated_pct archived_pct different_locus_scores',sums)
save('score_differences','cohort sample condition method locus call archived recomputed',mismatches)
print('rescored',sum(row[4] for row in sums),'score mismatches',len(mismatches),'truth string changes',truthdiff,'HLApost rows',len(details))
print(*[r for r in sums if r[1]=='hlapost'],sep='\n')
print('examples',mismatches[:2])
def check(manifest,report):
    matrix=[]
    for r in read(base/manifest):
        d,s,a,n,b=r.values()
        fn=w/(a+'.json')
        if not fn.exists():continue
        res=json.load(open(fn))
        assert res['n_pairs']==int(n)
        for l in 'ABC':
            ref=truth[d,s,l]
            after=tuple(sorted(res[l]['call'])) if res[l] else ()
            p=res[l]['posterior'] if res[l] else None
            before,prob,old=details[d,s,'n1000_s1' if b=='1' else 'all_umi',l]
            change=abs(p-prob) if prob is not None and p is not None else (0 if p==prob else -1)
            matrix.append((d,s,a,n,res['n_assigned'],l,'/'.join(after),'/'.join(before),int(after==before),p,prob,change,score(after,ref),old))
    save(report,'cohort sample alias n_input n_assigned locus fresh archived match posterior old_posterior abs_diff fresh_correct archived_correct',matrix)
    for d in sorted(set(z[0] for z in matrix)):
        m=[z for z in matrix if z[0]==d]
        print(report,d,'match',sum(z[8] for z in m),'/',len(m),'maxPostDiff',max(z[11] for z in m),'old/new',sum(z[13] for z in m),sum(z[12] for z in m))
    print('call differences', [z for z in matrix if not z[8]][:3])
check('input_manifest.tsv','blind25')
if (base/'all_manifest.tsv').exists() and sum(1 for t in read(base/'all_manifest.tsv'))==817:check('all_manifest.tsv','expanded')
