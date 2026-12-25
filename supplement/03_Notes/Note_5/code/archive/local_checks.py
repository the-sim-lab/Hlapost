from collections import Counter,defaultdict
import csv,json
from pathlib import Path
import numpy as np

root=Path('/data/archive')
base=Path('/data/project/HLA_tool_benchmark_portable_20261108/analysis/existing_predictions')
deposit=root/'HLApost_data_deposit_v1'
simulation=root/'HLA_beta_allele_fraction/simulation_1440'
rng=np.random.default_rng(20261122)
draws=2000
depths=('full','20000','5000','2000','1000','500','200','100')
def rows(p, sep=','):
    with p.open() as f:
        return list(csv.DictReader(f,delimiter=sep))

mage=defaultdict(list)
for x in rows(base/'mage196_predictions_all.tsv','\t'):
    if x['tool'].lower()=='hlapost':
        mage[x['cond'].split('_')[0].removeprefix('n')].append((float(x['posterior'] or 'nan'),int(x['score'])==2))
cal={}
for dep, records in mage.items():
    highs=[ok for post,ok in records if post>=.99]
    bins=[]
    for lo,hi in zip((0,.5,.7,.9,.95,.99),(.5,.7,.9,.95,.99,1.00001)):
        bucket=[(p,ok) for p,ok in records if lo<=p<hi]
        if bucket:
            bins.append((lo,min(1,hi),len(bucket),float(np.mean([p for p,_ in bucket])),float(np.mean([ok for _,ok in bucket]))))
    cal[dep]={'total':len(records),'kept':len(highs),'errors':len(highs)-sum(highs),'bins':bins}
assert set(cal)==set(depths) and sum(z['kept'] for z in cal.values())==8150
assert sum(z['total'] for z in cal.values())==8820

mix=defaultdict(lambda:defaultdict(list))
boundary=defaultdict(lambda:defaultdict(list))
for row in rows(simulation/'per_mixture_with_arcas.tsv','\t'):
    dep=row['depth']
    if row['err_h'] and row['err_a']:
        mix[dep][row['mix']].append(float(row['err_h'])-float(row['err_a']))
    if float(row['beta_target'])==0.2:
        boundary[dep][row['mix']].append(float(row['hi'])<.2)
def boot_clusters(mapping):
    arrays=list(map(np.asarray,mapping.values()))
    assert len(arrays)==30
    count=np.array([a.size for a in arrays])
    totals=np.array([a.sum() for a in arrays])
    selected=rng.integers(0,len(arrays),size=(draws,len(arrays)))
    sample=totals[selected].sum(axis=1)/count[selected].sum(axis=1)
    return [float(totals.sum()/count.sum()),*(float(q) for q in np.percentile(sample,[2.5,97.5]))]

ccle_rows=rows(root/'HLA_beta_allele_fraction/ccle_dna_validation/ccle_het_loci_beta.csv')
clusters=defaultdict(list)
for item in ccle_rows:
    clusters[item['line']].append((float(item['dna_minor_frac']),float(item['beta_minor'])))
vs=[np.asarray(x) for x in clusters.values()]
assert sum(len(r) for r in vs)==178
def ranks(x):
    order=np.argsort(x,kind='stable')
    sorted_x=x[order]
    _,starts,cnt=np.unique(sorted_x,return_index=True,return_counts=True)
    out=np.empty(len(x))
    out[order]=np.repeat(starts+(cnt-1)/2,cnt)
    return out
rs=[]
for sample in rng.integers(0,len(vs),size=(draws,len(vs))):
    ab=np.concatenate([vs[j] for j in sample])
    rs.append(np.corrcoef(ranks(ab[:,0]),ranks(ab[:,1]))[0,1])
assert np.isfinite(rs).all()
rho=float(np.corrcoef(ranks(np.concatenate(vs)[:,0]),ranks(np.concatenate(vs)[:,1]))[0,1])
out={'calibration':cal,'mae':{k:boot_clusters(v) for k,v in mix.items()},
     'boundary':{k:boot_clusters(v) for k,v in boundary.items()},
     'ccle':[rho,*(float(q) for q in np.percentile(rs,[2.5,97.5]))],
     'runtime':rows(deposit/'benchmark/runtime_memory.csv'),
     'expanded':rows(deposit/'benchmark/expanded_tools/summary_accuracy_wide.csv')}
Path('work/local_checks.json').write_text(json.dumps(out))
print('CCLE cluster results:', out['ccle'], 'MAE:',out['mae'],'Boundary:',out['boundary'])
