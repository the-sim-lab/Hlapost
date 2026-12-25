"""Run HLApost on one donor/library and write per-locus calls, RNA fractions and exon coverage."""
import argparse
import csv
import json
from pathlib import Path
import subprocess
import sys



def main():
    p = argparse.ArgumentParser(description=__doc__)
    p.add_argument('mode', choices=('10x','bulk'))
    p.add_argument('--r1', required=True, type=Path)
    p.add_argument('--r2', required=True, type=Path)
    p.add_argument('--out', required=True, type=Path)
    p.add_argument('--sample', help='Sample label (default: output directory name)')
    p.add_argument('--barcodes', type=Path)
    p.add_argument('--umi-length', type=int, choices=(10,12))
    p.add_argument('--threads', type=int, default=4)
    p.add_argument('--cache-dir', type=Path)
    p.add_argument('--genotype', help='Optional fixed genotype for expression')
    a = p.parse_args()
    sample = a.sample or a.out.resolve().name
    cmd = [sys.executable, '-m', 'hlapost_workflows.run_reads', a.mode, '--out', a.out, '--r1', a.r1,
           '--r2', a.r2, '--threads', str(a.threads)]
    for opt, val in [('--barcodes',a.barcodes),('--umi-length',a.umi_length),
                     ('--cache-dir',a.cache_dir),('--genotype',a.genotype)]:
        if val is not None:
            cmd.extend([opt, str(val)])
    subprocess.run(cmd, check=True)
    if a.mode == 'bulk':
        reads = [a.out/'hla_R1.fq.gz', a.out/'hla_R2.fq.gz']
        genotypes = json.loads((a.out/'genotype.json').read_text())
        expr = json.loads((a.out/'expression.json').read_text())
    else:
        reads = [a.out/'hla_cdna.fq.gz']
        expr = genotypes = json.loads((a.out/'genotype_expression.json').read_text())
    with (a.out/'locus_results.tsv').open('w', newline='') as f:
        w = csv.writer(f, delimiter='\t')
        w.writerow(['sample','locus','call_1','call_2','pair_posterior','fraction_allele',
                    'other_allele','rna_fraction_median','ci95_low','ci95_high','informative_reads'])
        for locus in ('A','B','C'):
            gt, er = (genotypes.get(locus) or {}), (expr.get(locus) or {})
            call = gt.get('call') or [None,None]
            beta = er.get('beta') or {}
            w.writerow([sample,locus,*call,gt.get('posterior'),beta.get('allele_a'),beta.get('allele_b'),
                        beta.get('beta_median'), *beta.get('ci95',[None,None]),beta.get('informative_reads')])
    subprocess.run([sys.executable, '-m', 'hlapost_workflows.exon_coverage','--sample',sample,'--reads',*reads,
                    '--threads',str(a.threads),'--out',a.out/'coverage.tsv'],check=True)


if __name__ == '__main__':
    main()
