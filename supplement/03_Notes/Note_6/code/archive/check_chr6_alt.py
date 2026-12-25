from pathlib import Path
from collections import defaultdict
import csv
import statistics
import sys

d = Path('/data/archive/HLA/HLA_transfer_20261023/1_code_results_docs/sc_benchmark/results/MCC')
report = d / 'chr6_lohtest_T'
vcf = Path('work/audit_case/chr6_pbmc_vcf.tsv')
raw = Path(sys.argv[1]) if len(sys.argv) > 1 else report / 'ad_pbmc_tumour.tsv'
pbmc_het_pos = {int(l.split()[1]) for l in (d/'chr6_lohtest/het_sites.txt').read_text().splitlines()}
pbmc_ref_alt = {int(f[0]): f[1:3] for l in vcf.read_text().splitlines() if (f := l.split('\t')) and int(f[0]) in pbmc_het_pos}
archived = {int(x['pos']): x for x in csv.DictReader((report/'snv_table.tsv').open(), delimiter='\t')}
shift = defaultdict(list)
strict = defaultdict(list)
excluded = set()
mismatched_alt_positions = set()
newly_qualified_positions = set()
missing = set()
for line in raw.read_text().splitlines():
    position, ref, alts, pbmc_counts, tumor_counts = line.strip().split('\t')[:5]
    pos = int(position)
    expected_ref, expected_alt = pbmc_ref_alt[pos]
    if ref != expected_ref:
        missing.add(pos)
        continue
    alts = alts.split(',')
    p_counts = [int(v) for v in pbmc_counts.split(',')]
    t_counts = [int(v) for v in tumor_counts.split(',')]
    a_ref = p_counts[0]; t_ref = t_counts[0]
    if expected_alt not in alts:
        missing.add(pos)
        continue
    j = alts.index(expected_alt) + 1
    if j != 1:
        mismatched_alt_positions.add(pos)
    p_alt, t_alt = p_counts[j], t_counts[j]
    p_total, t_total = a_ref + p_alt, t_ref + t_alt
    if p_total < 20 or t_total < 10:
        if pos in archived: excluded.add(pos)
        continue
    if pos not in archived:
        newly_qualified_positions.add(pos)
        continue
    ann = archived[pos]
    p_frac, t_frac = p_alt / p_total, t_alt / t_total
    stats = min(p_frac, 1 - p_frac), min(t_frac, 1 - t_frac), (t_frac <= 0.1 or t_frac >= 0.9)
    regs = [ann['region']]
    if ann['gene'] in {'HLA-A', 'HLA-B', 'HLA-C'}:
        regs.append(ann['gene'])
    for category in regs:
        shift[category].append(stats)
        if len(alts) == 2: strict[category].append(stats)
print('Raw', len(pbmc_het_pos), 'PBMC sites, missing primary ALT', len(missing), 'multi-allelic reordering', len(mismatched_alt_positions),
      'previously used now excluded', len((missing & archived.keys()) | excluded),
      'new sites now depth eligible with unavailable annotation', len(newly_qualified_positions))
for name, result in list(shift.items()) + [(key + ' biallelic', val) for key, val in strict.items()]:
    p_, t_, mono = map(list, zip(*result))
    print(name, len(p_), statistics.median(p_), statistics.median(t_), sum(mono))
