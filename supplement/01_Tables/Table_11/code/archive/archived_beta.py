"""Summarize de novo calls stored alongside known-genotype beta estimates."""
from concurrent.futures import ThreadPoolExecutor
import csv
import json
from collections import Counter, defaultdict
from pathlib import Path

root = Path('/data/archive/HLA_beta_allele_fraction/simulation_1440')
with (root/'per_mixture.tsv').open() as source:
    records = list(csv.DictReader(source, delimiter='\t'))

with (root/'mixture_manifest.tsv').open() as source:
    manifest = list(csv.DictReader(source, delimiter='\t'))
keys = ('mix', 'locus', 'depth', 'beta_target', 'seed')
index = {tuple(row[x] for x in keys):row for row in manifest}
assert len(index) == len(records)

def verify_json(row):
    source = index[tuple(row[x] for x in keys)]
    result = json.loads((root/'hlapost_runs'/row['mix']/source['cond']/'called.json').read_text())[row['locus']]
    heterozygous = len(set(result['call_allele'])) == 2
    exact = sorted(result['call_allele']) == sorted([source['allele_a'], source['allele_b']])
    assert str(heterozygous) == row['called_het'] and str(exact) == row['called_correct_pair']
    return row

counts = defaultdict(Counter)
with ThreadPoolExecutor(max_workers=8) as pool:
    verified = list(pool.map(verify_json, records))
for row in verified:
    bucket = counts[int(row['depth']), float(row['beta_target'])]
    bucket['mixtures'] += 1
    bucket['correct_pair'] += row['called_correct_pair'] == 'True'
    bucket['heterozygous_call'] += row['called_het'] == 'True'
    bucket['homozygous_call'] += row['called_het'] == 'False'
    bucket['unclassified'] += row['called_het'] not in ('True', 'False')
    assert row['called_correct_pair'] != 'True' or row['called_het'] == 'True'
assert len(records) == 1440
assert len({row['mix'] for row in records}) == 30
assert len(counts) == 24 and all(c['mixtures'] == 60 for c in counts.values())
out = Path(__file__).resolve().parent / 'beta_archive_calls.tsv'
fields = ['depth', 'target_fraction','mixtures', 'correct_pair','heterozygous_call','homozygous_call','unclassified']
with out.open('w') as f:
    writer = csv.DictWriter(f, fieldnames=fields, delimiter='\t')
    writer.writeheader()
    for (depth, fraction), c in sorted(counts.items()):
        writer.writerow(dict(depth=depth, target_fraction=fraction, **{field:c[field] for field in fields[2:]}))
print(out.read_text())
