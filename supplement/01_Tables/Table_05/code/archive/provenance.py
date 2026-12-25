import csv
from collections import Counter
import gzip
from itertools import combinations
from pathlib import Path
import re
import statistics

vol = Path('/data/archive')
transfer = vol / 'HLA/HLA_transfer_20261023'
archive = transfer / '1_code_results_docs'
sc = archive / 'sc_benchmark'
bulk = archive / 'bulk_graph_benchmark'
mage = vol / 'HLA_MAGE'
out = Path(__file__).parent

def read(path):
    with path.open() as handle:
        return list(csv.DictReader(handle, delimiter='\t'))

def compressed_csv(path):
    with gzip.open(path, 'rt', encoding='utf-8-sig', newline='') as handle:
        return list(csv.DictReader(handle))

def write(name, rows):
    with (out / name).open('w',newline='') as handle:
        writer = csv.DictWriter(handle,fieldnames=list(rows[0]),delimiter='\t')
        writer.writeheader()
        writer.writerows(rows)

tools = {
    'GSE205796': ('sc_scores_GSE205796.tsv','test/gse205796_truth.tsv','hlapost_imp'),
    'GSE120221': ('gse120221_test/scores.tsv','test/gse120221/sc_truth.tsv','hlapost_f11'),
    'GSE324622': ('gse324622_test/scores.tsv','test/gse324622/sc_truth.tsv','hlapost_f11'),
    'Minervina': ('minervina_test/scores.tsv','test/minervina_truth.tsv','hlapost_imp'),
}
source_counts = {}
subjects = {}
retention = []
meta205 = compressed_csv(sc / 'truth/test/GSE205796_Uninfected_SeuratMetadata.csv.gz')
meta324 = compressed_csv(sc / 'truth/test/gse324622/GSE324622_scHH_Trinity_Uninfected_SeuratMetadata.csv.gz')
counts = {
    'GSE205796': Counter(d['LCL'] for d in {r['BARCODE']:r for r in meta205}.values()),
    'GSE324622': Counter(d['BEST'] for d in {
        (r['sample'], r['BARCODE_NEW'].split('_',1)[1].rsplit('-',1)[0]):r for r in meta324
        if r['BARCODE_NEW']}.values()),
    'Minervina': Counter(d['participant'] for d in {(r['reaction'],r['cell_barcode']):r
                                                    for r in read(sc / 'truth/test/minervina/cell_assignments.tsv')
                                                    if r['reaction'] in {'Reaction1','Reaction2','Reaction3'}}.values()),
}
counts['GSE120221'] = Counter()
libraries = {}
for row in read(sc / 'truth/test/gse120221/runs.tsv'):
    if row['truth_available'] == 'yes' and (row['donor_label'] not in libraries or row['sample_label'] in {'C1','S1'}):
        libraries[row['donor_label']] = row
for individual, row in libraries.items():
    path = transfer / '2_processed_intermediate/sc_benchmark/g120' / f"{row['sample_label']}.cells.txt"
    counts['GSE120221'][individual] = len(set(path.read_text().split()))

for dataset,(score_file,truth_file,tool) in tools.items():
    scores = [r for r in read(sc / 'results' / score_file)
              if r['tool'] == tool and (dataset != 'GSE120221' or r['individual'] != 'Q')]
    donors = {r['individual']:r for r in scores if r['condition']=='all_umi' and r['locus']=='A'}
    subjects[dataset] = set(donors)
    truth = {r['individual']:r for r in read(sc / 'truth' / truth_file)}
    assert all(any(truth[id]['HLA-'+locus+'_truth'] for locus in 'ABC') for id in donors)
    source_counts[dataset] = Counter(truth[id]['truth_source'].split(' (FIN)')[0] for id in donors)
    print(dataset, 'truth rows', len(truth), 'analyzed', len(donors), 'source:',dict(source_counts[dataset]))
    print(dataset, 'provided counts restricted to evaluated donor set',sum(counts[dataset][id] for id in donors),
                   'HLA-positive',sum(int(r['cells']) for r in donors.values()))
    for individual,row in donors.items():
        provided, retained = counts[dataset][individual], int(row['cells'])
        assert provided >= retained
        retention.append(dict(dataset=dataset,individual=individual,provided=provided,hla_positive=retained))
        if dataset == 'GSE120221':
            lib = libraries[individual]['sample_label']
            title = (sc / 'results' / row['sample'] / 'subsets.tsv').read_text().splitlines()[0]
            assert f'(library {lib}): {retained} of {provided} cells' in title

catalog = read(bulk / 'results/frozen_large/cohort_audit.tsv')
holdout = read(bulk / 'results/frozen_large/holdout_manifest.tsv')
subjects['Bulk development'] = {row['individual_id'] for row in catalog if row['split']=='development'}
subjects['Bulk test-C'] = {row['individual_id'] for row in catalog if row['split']=='test-C'}
subjects['GEUVADIS'] = {row['individual_id'] for row in holdout}
subjects['MAGE'] = {row['sample_id'] for row in read(mage / 'accession_list/MAGE_196_used_runs.tsv')}
subjects['SC development'] = {row['individual'] for row in read(sc / 'truth/sc_dev_truth.tsv')}
truth_mage = read(mage / 'truth/truth_mage_tagged.tsv')
assert subjects['MAGE'] == {row['sample_id'].removeprefix('MAGE_') for row in truth_mage}
by_run = {row['run_accession']:row for row in read(bulk / 'truth/sample_catalog.tsv')}
print('GEUVADIS truth typing:',Counter(by_run[r['run_id']]['typing_method'] for r in holdout))
for d, cohort in subjects.items():
    print(d, len(cohort))
recognized = {d: ids for d, ids in subjects.items() if d not in {'GSE120221','Minervina'}}
overlaps = []
for a,b in combinations(recognized,2):
    common = recognized[a] & recognized[b]
    print(a,b,len(common))
    overlaps.append(dict(cohort_a=a,cohort_b=b,shared_n=len(common),shared_ids=','.join(sorted(common))))
    assert all(re.fullmatch(r'(?:NA|HG)\d+',id) for id in common)
write('barcode_retention.tsv', retention)
write('donor_overlap.tsv', overlaps)
print('Retention median and range of individual-level fractions:')
for dataset in tools:
    frac = [r['hla_positive']/r['provided'] for r in retention if r['dataset']==dataset]
    print(dataset, statistics.median(frac), min(frac), max(frac))
print('Non-donor labels in GSE205796 metadata:',Counter({k:v for k,v in counts['GSE205796'].items() if not re.fullmatch(r'(?:NA|HG)\d+',k or '')}))
print('Non-donor labels in GSE324622 metadata:',Counter({k:v for k,v in counts['GSE324622'].items() if not re.fullmatch(r'(?:NA|HG)\d+',k or '')}))
frozen_scores = read(sc / 'results/dev_v11/scores.tsv')
variants = {'CDS/frozen': 'hlapost_imp', 'Expanded/locus-only': 'hlapost_v10', 'Expanded/locus-only+MEMBERS': 'hlapost_v10m'}
small = re.compile(r'^c(?:20|50|100|200|500)_s[12]_umi$')
for variant, tool in variants.items():
    rows = [r for r in frozen_scores if r['tool']==tool and small.fullmatch(r['condition'])]
    assert len(rows)==120
    print(variant, 'mean G accuracy=',statistics.mean(int(x['score_g'])/2 for x in rows))
