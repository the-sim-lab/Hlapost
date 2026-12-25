from study import *
x=load(N(7)/'results/GSE111912_HLA_comparison.tsv')
matches=lambda a,b:sum((Counter(a.split('/'))&Counter(b.split('/'))).values())
x['recomputed']=[matches(a,b) for a,b in zip(x.inferred_pair_two_field,x.reference_pair_two_field)]
assert (x.recomputed==x.matched_allele_copies).all()
r=x.groupby(['geo_sample','run','method','reference_id']).recomputed.sum().reset_index()
assert len(r)==8 and (r.recomputed==np.where(r.reference_id=='NA12878',6,3)).all()
save('03_Notes/Note_7/HLA_match_summary.tsv','library run method reference copies_matching_out_of_6',r.values)
