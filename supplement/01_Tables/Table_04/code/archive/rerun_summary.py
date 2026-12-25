"""Score the paired v6 sensitivity runs without changing the archived scoring rule."""
from collections import Counter, defaultdict
import csv
from pathlib import Path

from calibration import tsv
from rare_recall import parse_truth, pairing
from rerun import AUDIT, core, MAGE

SUPERPOP_CODES = {
    'AFR': ('ACB', 'ASW', 'ESN', 'GWD', 'LWK', 'MSL', 'YRI'),
    'AMR': ('CLM', 'MXL', 'PEL', 'PUR'),
    'EAS': ('CDX', 'CHB', 'CHS', 'JPT', 'KHV'),
    'EUR': ('CEU', 'FIN', 'GBR', 'IBS', 'TSI'),
    'SAS': ('BEB', 'GIH', 'ITU', 'PJL', 'STU'),
}
PANEL = {code: group for group, codes in SUPERPOP_CODES.items() for code in codes}

def _write(name, rows):
    with (AUDIT/name).open('w') as out:
        w=csv.DictWriter(out, fieldnames=list(rows[0]), delimiter='\t')
        w.writeheader()
        w.writerows(rows)
    print((AUDIT/name).read_text())

def beta():
    rows = tsv(AUDIT/'beta_rerun.tsv')
    result = defaultdict(Counter)
    for row in rows:
        alleles = sorted([row['allele_a'],row['allele_b']])
        c = result[int(row['depth']),float(row['beta_target'])]
        c['mixtures'] += 1
        for variant in ('base','wider'):
            call = row[variant].split(' + ') if row[variant] else []
            c[f'{variant}_correct'] += sorted(call) == alleles
            c[f'{variant}_hom'] += bool(call) and len(set(call)) == 1
            c[f'{variant}_no_call'] += not call
        c['changed'] += row['base'] != row['wider']
    fields = ('mixtures','base_correct','base_hom','base_no_call','wider_correct','wider_hom','wider_no_call','changed')
    _write('beta_rerun_summary.tsv', [dict(depth=d,target_fraction=f,**{key:c[key] for key in fields})
                                     for (d,f),c in sorted(result.items())])

def mage():
    source = {r['sample_id']:r for r in tsv(MAGE/'truth/truth_mage_tagged.tsv')}
    reference = core.build_reference()
    common = {locus:[name for name, gene in zip(reference['names'],reference['genes']) if locus==gene]
              for locus in core.LOCI}
    from rare_recall import match
    rows = tsv(AUDIT/'mage_rerun.tsv')
    result = defaultdict(Counter)
    for row in rows:
        stored = source[row['sample_id']]
        locus = row['locus']
        haps = parse_truth(stored[f'HLA-{locus}_truth'])
        grp = PANEL[stored['population']]
        for resolution in ['g','two_field']:
            outside = tuple(not any(match(a, hap, resolution) for a in common[locus]) for hap in haps)
            rarity = 'has_outside_common' if any(outside) else 'all_in_common'
            base = row['base'].split(' + ') if row['base'] else []
            flat = row['flat'].split(' + ') if row['flat'] else []
            assert row['base'] == row['archived']
            sb, rb = pairing(base, haps, outside, resolution)
            sf, rf = pairing(flat, haps, outside, resolution)
            for subgroup in ('all',grp,rarity):
                c = result[row['cond'],resolution,subgroup]
                c['loci'] += 1
                c['changed'] += sorted(base) != sorted(flat)
                c['base_copies'] += sb
                c['flat_copies'] += sf
                c['base_locus'] += sb == 2
                c['flat_locus'] += sf == 2
                c['outside_copies'] += sum(outside)
                c['base_outside_copies'] += rb
                c['flat_outside_copies'] += rf
    fields = ('loci','changed','base_copies','flat_copies','base_locus','flat_locus','outside_copies',
              'base_outside_copies','flat_outside_copies')
    _write('mage_prior_rerun_summary.tsv', [dict(condition=cond,resolution=res,subgroup=group,
                                               **{key:c[key] for key in fields})
                                           for (cond,res,group),c in sorted(result.items())])

if __name__ == '__main__':
    beta()
    mage()
