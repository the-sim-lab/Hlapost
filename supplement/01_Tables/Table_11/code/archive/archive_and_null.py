import csv,json,math
from collections import Counter,defaultdict
from pathlib import Path
import numpy as np

A=Path('/data/archive/HLA_beta_allele_fraction')
sim=A/'simulation_1440'
M=list(csv.DictReader((sim/'mixture_manifest.tsv').open(),delimiter='\t'))
assert len(M)==1440
gfile=Path('/data/archive/HLA/HLA_transfer_20261023/4_reference_db/arcashla/dat/IMGTHLA/wmda/hla_nom_g.txt')
g=defaultdict(set)
for line in gfile.read_text().splitlines():
    if not line or line[0]=='#': continue
    locus,names,group=line.split(';')
    if group:
        for name in names.split('/'):
            g[locus+':'.join(name.split(':')[:2])].add(locus+group)
def group_match(a,b):
    return a==b or bool(g[a]&g[b])
summ=defaultdict(Counter)
archives={}
joint=defaultdict(lambda:defaultdict(list))
ge=defaultdict(list)
for row in M:
    depth, target, loc = int(row['depth']),float(row['beta_target']),row['locus']
    p=sim/'hlapost_runs'/row['mix']/row['cond']
    truth=(row['allele_a'],row['allele_b'])
    q=float(row['beta_true'])
    bin=summ[depth,target]
    bin['total']+=1
    y=json.loads((p/'called.json').read_text())
    z=json.loads((p/'given.json').read_text())
    assert int(row['depth'])==y['n_pairs']==z['n_pairs']
    gr=z[loc]['beta']
    cr=y.get(loc)
    assert tuple(z[loc]['genotype_given'])==truth
    bm=gr['beta_median']
    low,high=gr['ci95']
    bin['given_cover']+=low<=q<=high
    bin['given_depleted']+=high<.2
    ge[depth,target].append([bm-q, high-low])
    co=(cr.get('call_allele') or cr['call']) if cr else []
    bin['returned']+=len(co)==2
    bin['called_heterozygous']+=len(set(co))==2
    exact=sorted(co)==sorted(truth)
    group_ok=len(co)==2 and (all(group_match(a,b) for a,b in zip(co,truth)) or all(group_match(a,b) for a,b in zip(reversed(co),truth)))
    bin['exact']+=exact
    bin['g_match']+=group_ok
    if cr and cr.get('beta'):
        bin['quantifiable']+=1
        cb=cr['beta']
        if exact:
            assert {cb['allele_a'],cb['allele_b']}==set(truth)
            v=cb['beta_median']
            lo,hi=cb['ci95']
            if cb['allele_a']!=truth[0]:
                v,lo,hi=1-v,1-hi,1-lo
            bin['exact_with_beta']+=1
            bin['exact_with_beta_cover']+=lo<=q<=hi
            bin['exact_depleted']+=hi<.2
            joint[depth]['absolute_error'].append(abs(v-q))
    archives[row['mix'],row['cond']]=co

h=pdiff={}
for group,c in sorted(summ.items()):
    depth,b=group
    z=np.array(ge[group])
    assert c['total']==60
    h[f'{depth}:{b}']={**c,'given_bias':float(z[:,0].mean()),'median_interval_width':float(np.median(z[:,1]))}
for b in [0.02,0.05,0.5]:
    for dep in [200,1000,5000,20000]:
        print(dep,b,h[f'{dep}:{b}'])
print('Archived end-to-end re-count total',sum(v['total'] for v in summ.values()),'valid paired .json files',2*len(archives))

ccle=A/'ccle_dna_validation'
select=list(csv.DictReader((ccle/'truth_depmap/ccle_selected_runs.tsv').open(),delimiter='\t'))
tiers=Counter(r['tier'] for r in select)
assert len(select)==93
print('CCLE cohort tiers',tiers)
all_rows=list(csv.DictReader((ccle/'ccle_het_loci_beta.csv').open()))
bal=[x for x in all_rows if float(x['dna_minor_frac'])==.5]
observed=np.array([float(r['beta_minor']) for r in bal])
counts=np.array([int(r['informative_reads']) for r in bal])
assert len(bal)==89 and np.all(counts>0)
random=np.random.default_rng(20261122)
samples=random.binomial(counts,.5,size=(10000,len(counts)))/counts
meds=np.median(np.minimum(samples,1-samples),axis=1)
info={'loci':len(bal),'median_n':float(np.median(counts)),'observed_median':float(np.median(observed)),
      'null_median':float(np.median(meds)),'null_quantiles':np.quantile(meds,[.025,.975]).tolist(),
      'simulations_at_or_below_observed':int(np.sum(meds<=np.median(observed)))}
print('Balanced CCLE sampling diagnostic',info)
Path('work/audit_sim/archive_audit.json').write_text(json.dumps({'by_depth_beta':h,'ccle_null':info,'tiers':tiers},indent=2))
