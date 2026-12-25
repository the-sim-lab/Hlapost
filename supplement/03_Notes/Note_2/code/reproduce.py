from study import *
import hashlib
path=ROOT.parent/'references/hla_freq.tsv'
digest=hashlib.sha256(path.read_bytes()).hexdigest()
assert digest in (N(2)/'results/frequency-table.txt').read_text()
high=mage[mage.support>=.99]
pop=load(N(2)/'results/mage-population-results.tsv')
assert len(mage)==pop.locus_records.sum()==8820 and len(high)==pop['loci_at_posterior_ge_0.99'].sum()==8150
assert high.matches.ne(2).sum()==pop.incorrect_within_threshold.sum()
save('03_Notes/Note_2/MAGE_totals.tsv','loci high_posterior high_incorrect accuracy_pct frequency_file_SHA256',[[len(mage),len(high),high.matches.ne(2).sum(),100*high.matches.eq(2).mean(),digest]])
