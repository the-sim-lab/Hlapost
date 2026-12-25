from collect import *
m=sc/'MCC'
c=defaultdict(dict)
for r in rd(m/'pileup/site_counts.tsv'):
 c[r['contig'][0],r['pos']][r['group']]=[int(r['count_alleleA']),int(r['count_alleleB'])]
data=sorted([[k[0],*v['PBMC_immune'],*v['tumor_sample_immune'],*v['tumor_cell']] for k,v in c.items() if len(v)==3])
for l in 'ABC':
 f=[t*(a+b)<a*(t+u) for gene,a,b,x,y,t,u in data if gene==l and min(a+b,x+y,t+u)>=10]
 print(l,len(f),sum(f))
wr('site_counts_masked.tsv','locus blood_1 blood_2 infiltrate_1 infiltrate_2 tumor_1 tumor_2',data)
v=[]
for r in rd(m/'chr6_lohtest_T/snv_table.tsv'):
 if r['gene'] in ('HLA-A','HLA-B','HLA-C'):k=r['gene']
 elif r['region'].startswith('non-HLA genes within'):k='nearby non-HLA'
 else:continue
 v.append([k,int(r['tum_ref']),int(r['tum_alt'])])
wr('chr6_counts_masked.tsv','region tumor_ref_count tumor_alt_count',sorted(v))
