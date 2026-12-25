"""Plot coverage and/or benchmark TSVs as a single multipage PDF."""
import argparse
import csv
from pathlib import Path
import math
import matplotlib
matplotlib.use('Agg')
import matplotlib.pyplot as plt
from matplotlib.backends.backend_pdf import PdfPages


def read(path):
    with path.open() as f:
        return list(csv.DictReader(f, delimiter='\t'))


def value(row, key):
    return float(row[key]) if row[key] else math.nan


def depth(x):
    return math.inf if x == 'full' else int(x)


def emit(pdf, fig):
    fig.tight_layout()
    pdf.savefig(fig, bbox_inches='tight')
    plt.close(fig)


def coverage(pdf, files):
    data = [r for path in files for r in read(path) if r['locus'] == 'ALL']
    if not data:
        raise ValueError('Coverage TSVs must contain ALL rows.')
    fig, (a,b) = plt.subplots(2, 1, figsize=(7.4, 4.4 + 0.36 * len(data)))
    labels = [r['sample'] for r in data]
    a.barh(range(len(data)), [value(r, 'exon23_pct') for r in data], color='#287f85')
    a.set(yticks=range(len(data)), yticklabels=labels, xlim=(0,100),
          xlabel='Mapped reads overlapping exon 2 or 3 (%)')
    a.invert_yaxis()
    mat = [[value(r, f'E{i}_depth_per_1000') for i in range(1,9)] for r in data]
    im = b.imshow(mat, aspect='auto', cmap='Blues', vmin=0)
    b.set(xticks=range(8), xticklabels=range(1,9), xlabel='Exon',
          yticks=range(len(data)), yticklabels=labels)
    b.set_title('Mean exon depth per 1,000 mapped reads')
    fig.colorbar(im, ax=b)
    emit(pdf, fig)


def benchmarks(pdf, folder):
    native = read(folder / 'default_calls.tsv')
    curves = read(folder / 'retention.tsv')
    cohorts = read(folder / 'by_cohort.tsv')
    for pr in sorted({r['protocol'] for r in native}):
        current = [r for r in native if r['protocol'] == pr]
        levels = sorted({r['input'] for r in current}, key=depth)
        methods = sorted({r['tool'] for r in current})
        fig, axes = plt.subplots(1, 2, figsize=(8.5, 3.7), sharey=True)
        for name in methods:
            lookup = {r['input']:r for r in current if r['tool'] == name}
            for ax, field, title in zip(axes, ['call_pct','accuracy_among_calls_pct'],
                                        ['Locus call rate (%)','Allele accuracy among calls (%)']):
                ax.plot(range(len(levels)), [value(lookup[k], field) if k in lookup else math.nan for k in levels],
                        '.-', label=name)
                ax.set(xticks=range(len(levels)), xticklabels=levels, ylim=(-3,103), title=title,
                       xlabel='HLA read pairs' if pr == 'bulk' else 'Cells per donor')
        axes[0].legend()
        fig.suptitle(pr)
        emit(pdf, fig)
        for level in levels:
            fig, ax = plt.subplots(figsize=(5.4,4))
            for i, name in enumerate(methods):
                pts = [r for r in curves if (r['protocol'],r['input'],r['tool']) == (pr,level,name)]
                ds = [r for r in current if r['tool'] == name and r['input'] == level]
                color = f'C{i%10}'
                ax.plot([value(r,'call_pct') for r in pts], [value(r,'accuracy_among_calls_pct') for r in pts],
                        '.-', color=color, label=name, markersize=3)
                if ds and int(ds[0]['called']):
                    ax.scatter(value(ds[0],'call_pct'),value(ds[0],'accuracy_among_calls_pct'),
                               marker='o', facecolor='none', edgecolor=color, s=65)
            ax.set(xlim=(-3,103), ylim=(-3,103), xlabel='Retained calls / evaluated loci (%)',
                   ylabel='Allele accuracy among retained calls (%)', title=f'{pr}, input = {level}')
            ax.legend(title='Open ring = unfiltered')
            emit(pdf,fig)
    bulk = [r for r in cohorts if r['protocol'] == 'bulk']
    for name in sorted({r['tool'] for r in bulk}):
        fig, ax = plt.subplots(figsize=(5.4,4))
        for ds in sorted({r['cohort'] for r in bulk if r['tool'] == name}):
            pts = sorted([r for r in bulk if (r['cohort'],r['tool']) == (ds,name)], key=lambda r:depth(r['input']))
            ax.plot([value(r,'call_pct') for r in pts], [value(r,'accuracy_among_calls_pct') for r in pts],
                    '.-', label=ds)
            labels = {}
            for r in pts:
                y = value(r,'accuracy_among_calls_pct') if int(r['called']) else -7
                labels.setdefault((value(r,'call_pct'), y), []).append(r['input'])
            for (x,y), inputs in labels.items():
                ax.annotate(', '.join(inputs), (x,y), fontsize=7, xytext=(3,3),
                            textcoords='offset points', ha='right' if x > 85 else 'left')
        ax.set(xlim=(-4,108),ylim=(-10,108),xlabel='Default locus call rate (%)',
               ylabel='Allele accuracy among calls (%)', title=f'Bulk input series · {name}')
        ax.legend()
        emit(pdf,fig)


def main():
    p = argparse.ArgumentParser(description=__doc__)
    p.add_argument('--coverage', type=Path, nargs='+')
    p.add_argument('--benchmark', type=Path)
    p.add_argument('--out', type=Path, required=True)
    a = p.parse_args()
    if not a.coverage and not a.benchmark:
        p.error('Provide --coverage and/or --benchmark.')
    a.out.parent.mkdir(parents=True, exist_ok=True)
    with PdfPages(a.out) as pdf:
        if a.coverage:
            coverage(pdf, a.coverage)
        if a.benchmark:
            benchmarks(pdf, a.benchmark)


if __name__ == '__main__':
    main()
