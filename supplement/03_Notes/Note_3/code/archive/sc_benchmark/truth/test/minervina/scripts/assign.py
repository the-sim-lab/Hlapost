import sys, gzip, csv, collections
B='/data/lab/data/research/sc_benchmark/truth/test/minervina/'
Z=B+'raw/zenodo/libs_aggregate_rev/filtered_feature_bc_matrix/'
G=B+'raw/github/'
bcs=[l.strip() for l in gzip.open(Z+'barcodes.tsv.gz','rt')]
feats=[l.rstrip('\n').split('\t') for l in gzip.open(Z+'features.tsv.gz','rt')]
ab={i+1:f[1] for i,f in enumerate(feats) if f[2]=='Antibody Capture'}
cnt=collections.defaultdict(dict)
with gzip.open(Z+'matrix.mtx.gz','rt') as f:
    for l in f:
        if l[0]=='%': continue
        break
    for l in f:
        r,c,v=l.split()
        r=int(r)
        if r in ab: cnt[int(c)-1][ab[r]]=int(v)
hashes=['FB_hash%d'%i for i in range(1,11)]
dexcols=['FB_dex%d'%i for i in list(range(1,17))+list(range(31,40))]  # paper drops FB_dex17
# legends
leg=collections.defaultdict(list)
for r in csv.DictReader(open(G+'donor_barcode_legend.txt'),delimiter='\t'):
    leg[(int(r['Batch']),int(r['Hash']))].append((r['new_name'],r['new_category'],r['HLA']))
dexleg={}
for r in csv.DictReader(open(G+'meta_revision.tsv'),delimiter='\t'):
    dexleg[(int(r['batch']),int(r['hash']),int(r['dex']))]=(r['donor'],r['sample_category'],r['dex_id'])
step1={}
for r in csv.DictReader(open(G+'10x_aggr_step1.csv')):
    step1[r['']]=r['cluster']
cd8=set(r[''] for r in csv.DictReader(open(G+'cd8_only_genes.csv')))
c1814=set(l.strip() for l in open(G+'barcodes_1814.tsv') if l.strip())
paper={}
for r in csv.DictReader(open(G+'cd8_only_dextr_rev_clean.tsv'),delimiter='\t'):
    paper[r['barcode']]=(r['donor_clone'],r['sample_category_clone'])
REACT={1:'Reaction1',2:'Reaction2',3:'Reaction3',4:'Reaction4',5:'Reaction5',6:'Reaction6'}
out=open(B+'cell_assignments_all.tsv','w')
hdr=['reaction','batch','cell_barcode','aggr_barcode','participant','sample_category','sample','hash','hash_frac','hash_total','assign_method','status','cell_type','gex_step1_cluster','paper_donor','paper_sample_category']
out.write('\t'.join(hdr)+'\n')
stat=collections.Counter()
for j,bc in enumerate(bcs):
    seq,suf=bc.split('-'); batch=int(suf)
    c=cnt.get(j,{})
    h={k:c.get(k,0) for k in hashes}
    if batch==1: h['FB_hash7']=c.get('FB_CD3',0)
    tot=sum(h.values())
    hash=None; frac=0
    if tot>0:
        best=max(h,key=h.get); frac=h[best]/tot
        if frac>0.5: hash=int(best.replace('FB_hash',''))
    part=cat=''; method=''; status=''
    if hash is None:
        status='no_hash_call'
    else:
        cands=leg.get((batch,hash),[])
        if len(cands)==1:
            part,cat,_=cands[0]; method='hashtag_unique'; status='assigned'
        elif len(cands)>1:
            d={k:c.get(k,0) for k in dexcols}; dt=sum(d.values())
            sel=[k for k in dexcols if dt>0 and d[k]/dt>0.3]
            mx=max(d.values()) if d else 0
            donors=set()
            for k in sel:
                x=dexleg.get((batch,hash,int(k.replace('FB_dex',''))))
                if x: donors.add((x[0],x[1]))
            if mx>=4 and len(donors)==1:
                part,cat=donors.pop(); method='hashtag_shared+dextramer'; status='assigned'
            else:
                status='ambiguous_shared_hashtag'; part='|'.join(x[0] for x in cands); cat='|'.join(x[1] for x in cands); method='hashtag_shared'
        else:
            status='hash_not_in_legend'
    if part=='1814' or bc in c1814:
        status='carrier_1814'
    cl=step1.get(bc,'')
    if bc in cd8: ct='CD8_T'
    elif cl in ('11','12','13','14'): ct='B_or_myeloid(step1_cl11-14)'
    elif cl!='': ct='T_nonCD8(step1)'
    else: ct='not_in_step1_QC'
    tp=(part+'_'+cat) if status=='assigned' else ''
    pd=paper.get(bc,('',''))
    stat[status]+=1
    out.write('\t'.join(map(str,[REACT[batch],batch,seq,bc,part,cat,tp,hash if hash else '',round(frac,3),tot,method,status,ct,cl,pd[0],pd[1]]))+'\n')
out.close()
print(stat)
