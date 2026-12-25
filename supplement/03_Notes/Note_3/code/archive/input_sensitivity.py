import csv
from collections import Counter
import gzip
from pathlib import Path

vol = Path('/data/archive')
root = vol / 'HLA/HLA_transfer_20261023/1_code_results_docs/sc_benchmark'
reads = vol / 'HLA_reads_by_type/sc/10x3p_v3.1_150bp/GSE205796_LCL48pool'
metadata = root / 'truth/test/GSE205796_Uninfected_SeuratMetadata.csv.gz'
suffix_to_barcodes = {}
with gzip.open(metadata, 'rt', encoding='utf-8-sig') as fh:
    for row in csv.DictReader(fh):
        barcode, suffix = row['BARCODE'].split('-')
        suffix_to_barcodes.setdefault(suffix,{})[barcode.encode()] = row['LCL']
manifest = {r['sample']:int(r['n_reads']) for r in csv.DictReader((reads.parents[2] / 'reads_manifest_all.csv').open())}
state = {}
counts = []
for name in ('GSE205796_U1', 'GSE205796_U2'):
    for variant in ('CDS', 'CDS+3′ UTR'):
        if variant == 'CDS':
            identifier = name
            fastq = reads / f'{identifier}.hla.fastq.gz'
        else:
            identifier = f'{name}_utr3'
            fastq = reads / 'with_3UTR_reference' / f'{identifier}.hla.fastq.gz'
        per_barcode_umi = {}
        nrecords = 0
        with gzip.open(fastq,'rb') as handle:
            for header in handle:
                nrecords += 1
                _,barcode,umi = header.rstrip().rsplit(b'_',2)
                if any(barcode in group for group in suffix_to_barcodes.values()):
                    per_barcode_umi.setdefault(barcode,set()).add(umi)
                handle.readline()
                handle.readline()
                handle.readline()
        suffix = max(suffix_to_barcodes, key=lambda k: len(set(suffix_to_barcodes[k]) & per_barcode_umi.keys()))
        if variant == 'CDS':
            state[name] = suffix
        else:
            assert state[name] == suffix
        tagged = set(suffix_to_barcodes[suffix]) & per_barcode_umi.keys()
        counts.append(dict(library=name, reference=variant, extracted_read_count=nrecords,
                           author_labelled_barcodes=len(suffix_to_barcodes[suffix]),
                           HLA_positive_labelled_barcodes=len(tagged),
                           barcode_umi_keys=sum(len(per_barcode_umi[b]) for b in tagged)))
        print(counts[-1],flush=True)
        assert nrecords == manifest[identifier]
assert len(set(state.values())) == 2
with Path(__file__).with_name('input_sensitivity.tsv').open('w') as handle:
    output = csv.DictWriter(handle,fieldnames=list(counts[0]),delimiter='\t')
    output.writeheader()
    output.writerows(counts)
