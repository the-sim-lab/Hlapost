from collect import *
from functools import lru_cache
from itertools import chain
def prior():
 scope=(Path('work/audit_prior/rare_recall.py')).read_text()
 G=defaultdict(set)
 for line in (T/'HLA_MAGE/scripts/hla_nom_g.txt').read_text().splitlines():
  if line.startswith('#'):continue
  l,als,g=line.split(';')
  for a in als.split('/'):
   two=l+':'.join(a.split(':')[:2]);G[two].add(l+g if g else two)
 env=dict(GOUPS=G,lru_cache=lru_cache)
 exec(scope[scope.index('@lru_cache'):scope.index('def run():')],env)
 truth={r['sample_id']:r for r in rd(T/'HLA_MAGE/truth/truth_mage_tagged.tsv')}
 rows=list(rd('work/audit_prior/mage_rerun.tsv'));ds=sorted({r['sample_id'] for r in rows});out=[]
 for r in rows:
  d=r['sample_id'];loc=r['locus'];haps=env['parse_truth'](truth[d]['HLA-'+loc+'_truth']);vals=[r[c].split(' + ') for c in ('base','flat')]
  out.append(['P%02d'%(ds.index(d)+1),r['cond'],loc,int(sorted(vals[0])!=sorted(vals[1])),*[env['pairing'](v,haps,[False,False],'g')[0] for v in vals]])
 wr('bulk_prior.tsv','donor condition locus changed freq_matches uniform_matches',out)
def other():
 M=sc/'MCC'
 d=defaultdict(list)
 for r in rd(M/'chr6_lohtest_T/snv_table.tsv'):
  if r['gene'] in ('HLA-A','HLA-B','HLA-C'):k=r['gene']
  elif r['region'].startswith('non-HLA genes within'):k='nearby non-HLA'
  else:continue
  d[k].append(int(r['tum_alt'])/(int(r['tum_alt'])+int(r['tum_ref'])))
 wr('chr6_summary.tsv','region eligible_sites extreme_sites',[[k,len(x),sum(v<=0.1 or v>=0.9 for v in x)] for k,x in sorted(d.items())])
 ov=[]
 for l in Path('work/audit_case/audit_case.log').read_text().splitlines():
  if l.startswith('subsets and overlaps'):
   fields=l.split();ov.append([fields[3],fields[4],*json.loads(l[l.index('['):])])
 wr('subsample_overlap.tsv','cells union s12 s13 s14 s15 s23 s24 s25 s34 s35 s45',ov)
 for f in ('conditional_tumor_cell','conditional_tumor_sample_immune'):
  src=json.load(open('work/audit_case/'+f+'.json'))
  (W/(f+'.json')).write_text(json.dumps({l:{'beta':{k:src[l]['beta'][k] for k in ('allele_a','allele_b','posterior_grid','posterior_mass','beta_median')}} for l in 'ABC'})+'\n')
 C=T/'HLA_beta_allele_fraction/ccle_dna_validation'
 x=list(rd(C/'ccle_locus_table.tsv'));cols='tier locus dna_total dna_minor dna_minor_frac het beta_minor inf'
 wr('ccle_loci.tsv',cols,sorted([[r[k] for k in cols.split()] for r in x]))
 a=list(csv.DictReader(open(C/'ccle_het_loci_beta.csv')));keep=list(dict.fromkeys(r['line'] for r in a))
 wr('ccle_folded.tsv','line_id locus dna_minor_frac beta_minor informative_reads', [['L%03d'%(keep.index(r['line'])+1),*[r[k] for k in ('locus','dna_minor_frac','beta_minor','informative_reads')]] for r in a])
prior();other()
