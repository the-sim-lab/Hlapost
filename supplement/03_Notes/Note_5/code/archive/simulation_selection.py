from pathlib import Path
from collections import Counter,defaultdict
import csv,json
root=Path('/data/archive/HLA/HLA_transfer_20261023/1_code_results_docs/bulk_graph_benchmark')
base=root/'results/frozen_large/runs'
manifest=Path('/data/archive/HLA_beta_allele_fraction/simulation_1440/mixture_manifest.tsv')
stats=defaultdict(Counter)
pair_set=defaultdict(set)
for row in csv.DictReader(manifest.open(),delimiter='\t'):
    k = row['locus']
    pair_set[k].add((row['X'],row['Y']))
good=defaultdict(dict)
excluded=defaultdict(list)
for row in csv.DictReader((root/'truth/large_holdout_samples.tsv').open(),delimiter='\t'):
    tag=row['sample_id']
    p=base/tag/'full/hlapost/result.json'
    vals=json.loads(p.read_text()) if p.exists() else None
    for l in 'ABC':
        two=[set(z.strip().split('/')) for z in row[f'HLA-{l}_truth'].split(';')]
        if len(two)!=2: raise ValueError((tag,l))
        stats[l]['sample_loci']+=1
        if not (two[0]&two[1]): continue
        stats[l]['reference_possible_homozygotes']+=1
        if len(two[0])==len(two[1])==1: stats[l]['unambiguous_reference_homozygotes']+=1
        if not vals or not vals.get(l):
            stats[l]['not_called']+=1
            excluded[l].append((tag,'no_call'))
        else:
            r=vals[l]
            c=r['call']
            if len(c)==2 and c[0]==c[1] and c[0] in (two[0]&two[1]):
                stats[l]['passed_qc']+=1
                good[l][tag]=c[0]
            else:
                why='heterozygote' if len(set(c))>1 else 'different_homozygote'
                stats[l][why]+=1
                excluded[l].append((tag,why))
for l,s in stats.items():
    assert s['reference_possible_homozygotes']==s['passed_qc']+s['not_called']+s['heterozygote']+s['different_homozygote']
    stats[l]['original_pairs']=len(pair_set[l])
    stats[l]['source_donor_records']=len({d for p in pair_set[l] for d in p})
    stats[l]['sources_reproduced_qc']=sum(d in good[l] for p in pair_set[l] for d in p)
    stats[l]['remaining_qc_passed']=sum(d not in {q for p in pair_set[l] for q in p} for d in good[l])
print('source filter:',{l:dict(s) for l,s in stats.items()})
print('unique donors in simulation',len({d for s in pair_set.values() for p in s for d in p}))
Path('work/audit_sim/source_selection.json').write_text(json.dumps(stats,indent=2))
