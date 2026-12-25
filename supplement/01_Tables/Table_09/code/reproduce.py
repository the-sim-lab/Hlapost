from study import *
rows=[]
for pr in ['Bulk','3prime','5prime']:
    for d in (0,100 if pr=='Bulk' else 10):
        x=runs[(runs.protocol==pr)&(runs.depth==d)&(runs.exit==0)]
        wide=x.pivot(index=['cohort','donor','condition'],columns='tool',values='elapsed_s')[tools].dropna()
        ratios=(wide.optitype/wide.hlapost).groupby(level=[0,1]).median()
        lo,med,hi=np.percentile(ratios,[25,50,75])
        label=('100 read pairs' if d else 'Full depth') if pr=='Bulk' else ('10 cells' if d else 'All cells')
        rows.append(['Bulk' if pr=='Bulk' else '10x '+pr[0]+'′',label,len(wide),len(ratios),f'{med:.2f} [{lo:.2f}, {hi:.2f}]'])
table(9,'protocol input matched_runs donors median_ratio_IQR',rows)
