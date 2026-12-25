import csv,re,json,io
from pathlib import Path
from collections import Counter
D=Path(__file__).resolve().parent
S=Path("/data/archive/HLA/HLA_transfer_20261023/1_code_results_docs/sc_benchmark")
fp=Path('/data/archive/HLA_MAGE/truth/20181129_HLA_types_full_1000_Genomes_Project_panel.txt')
def rows(path):
    with path.open(encoding='utf-8-sig') as f:
        return list(csv.DictReader(f, delimiter='\t'))
def norm(d):
    return {l:tuple(sorted(d[l])) for l in 'ABC'}
ref={r['Sample ID']:norm({l:[l+'*'+r['HLA-'+l+' '+str(j)] for j in [1,2]] for l in 'ABC'}) for r in rows(fp) if r['Sample ID'] in ('NA12891','NA12878')}
assert len(ref)==2
runs={r['run_accession']:r['sample_alias'] for r in rows(S/'truth/PRJNA438523_ena.tsv') if r['run_accession'] in ('SRR6844906','SRR6844907')}
assert list(sorted(runs.items()))==[('SRR6844906','GSM3044891'),('SRR6844907','GSM3044892')]
same=[]
record=[]
for k,(run,gsm) in enumerate(sorted(runs.items()),1):
    lib=S/'results'/('NA12891_rep'+str(k))
    data=next(r for r in csv.DictReader([s for s in (lib/'subsets.tsv').read_text().splitlines() if not s.startswith('#')],delimiter='\t') if r['condition']=='all_umi')
    calls=lib/'runs'/'all_umi'
    frozen=json.loads((calls/'hlapost_f11/result.json').read_bytes())
    dev=json.loads((calls/'hlapost/result.json').read_bytes())
    opt=rows(next((calls/'optitype').glob('*/*_result.tsv')))[0]
    hla=norm({l:frozen[l]['call'] for l in 'ABC'})
    assert hla==norm({l:dev[l]['call'] for l in 'ABC'})
    other=norm({l:[opt[l+'1'],opt[l+'2']] for l in 'ABC'})
    assert hla==other
    assert int(data['hla_reads'])==int(frozen['n_pairs'])
    same.append(hla)
    print(gsm,run,data,hla,other)
    for tool,values in [('HLApost',hla),('OptiType',other)]:
        for ind in ['NA12878','NA12891']:
            hits=[]
            for l in 'ABC':
                m=sum((Counter(values[l])&Counter(ref[ind][l])).values())
                hits.append(m)
                record.append([gsm,run,data['cells'],data['hla_reads'],tool,'HLA-'+l,'/'.join(values[l]),ind,'/'.join(ref[ind][l]),m,2])
            assert hits==([2,2,2] if ind=='NA12878' else [1,1,1])
            print(tool,ind,hits,sum(hits))
assert same[0]==same[1]==ref['NA12878']
assert [(record[j][2],record[j][3]) for j in [0,12]]==[('1567','32363'),('6303','180388')]
with (D/'GSE111912_HLA_comparison.tsv').open('w') as f:
    t=csv.writer(f,delimiter='\t',lineterminator='\n')
    t.writerow(['geo_sample','run','cells','umi_deduplicated_hla_reads','method','locus','inferred_pair_two_field','reference_id','reference_pair_two_field','matched_allele_copies','allele_copies'])
    t.writerows(record)
