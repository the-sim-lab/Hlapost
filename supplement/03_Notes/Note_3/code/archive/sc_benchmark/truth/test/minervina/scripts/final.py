import csv, collections, statistics
B='/data/lab/data/research/sc_benchmark/truth/test/minervina/'
lines=open(B+'raw/supplementary/MOESM4_ESM.tsv').read().split('\n')
i=lines.index('### SHEET meta_table'); rows=list(csv.reader(lines[i+1:],delimiter='\t'))
hdr=rows[0]; rows=[dict(zip(hdr,r)) for r in rows[1:] if r and r[0]]
I=['A_Allele1','A_Allele2','B_Allele1','B_Allele2','C_Allele1','C_Allele2']
II=[h for h in hdr if h.endswith(('_Allele1','_Allele2')) and h not in I]
by=collections.OrderedDict()
for r in rows:
    k=tuple(r[h] for h in I+II)
    by.setdefault(r['donor'],set()).add(k)
for d,s in by.items():
    if len(s)>1: print('INCONSISTENT',d,s)
# cells
cells=list(csv.DictReader(open(B+'cell_assignments_all.tsv'),delimiter='\t'))
asg=[c for c in cells if c['status']=='assigned']
with open(B+'cell_assignments.tsv','w') as o:
    o.write('reaction\tcell_barcode\tparticipant\tsample\tsample_category\tcell_type\tassign_method\n')
    for c in asg: o.write('\t'.join([c['reaction'],c['cell_barcode'],c['participant'],c['sample'],c['sample_category'],c['cell_type'],c['assign_method']])+'\n')
pc=collections.Counter(c['participant'] for c in asg)
pr=collections.defaultdict(set)
for c in asg: pr[c['participant']].add(c['reaction'])
with open(B+'hla_typing.tsv','w') as o:
    o.write('participant\tHLA-A_1\tHLA-A_2\tHLA-B_1\tHLA-B_2\tHLA-C_1\tHLA-C_2\n')
    for d,s in sorted(by.items()):
        k=sorted(s)[0]; o.write(d+'\t'+'\t'.join(k[:6])+'\n')
with open(B+'hla_typing_classII.tsv','w') as o:
    o.write('participant\t'+'\t'.join(II)+'\n')
    for d,s in sorted(by.items()):
        k=sorted(s)[0]; o.write(d+'\t'+'\t'.join(k[6:])+'\n')
with open(B+'participant_summary.tsv','w') as o:
    o.write('participant\thla_typed\tn_cells_assigned\tn_cells_CD8\treactions\tresolution_A\n')
    cd8=collections.Counter(c['participant'] for c in asg if c['cell_type']=='CD8_T')
    for d in sorted(set(by)|set(pc)):
        k=sorted(by[d])[0] if d in by else None
        res='4-field' if k and k[0].count(':')>=3 else ('2-field' if k else '')
        o.write('\t'.join(map(str,[d,d in by,pc.get(d,0),cd8.get(d,0),','.join(sorted(pr.get(d,[]))),res]))+'\n')
typed=[d for d in by if pc.get(d,0)>0]
v=[pc[d] for d in typed]
print('typed donors',len(by),'with cells',len(typed),'median',statistics.median(v),'range',min(v),max(v),'total assigned',len(asg))
print('not typed but cells:',[d for d in pc if d not in by]); print('typed no cells:',[d for d in by if d not in pc])
print(sorted(pc.items(),key=lambda x:x[1]))
