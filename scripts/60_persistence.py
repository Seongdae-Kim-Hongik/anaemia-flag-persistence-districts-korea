# Step 6: descriptive persistence: rank correlation of window SIRs (sum cases / sum E_std), consecutive-year SIR correlation, retention of the top 10% of districts, and yearly national rate and dispersion. Output: results/persistence_*.csv
import pandas as pd,numpy as np,os
O=os.path.dirname(os.path.dirname(os.path.abspath(__file__)));os.makedirs(f'{O}/results',exist_ok=True);p=pd.read_csv(f'{O}/panel/panel_full_3206.csv',dtype={'sigungu_cd':str})
p=p[p.excluded==0]
W={'W1 2011-15':(2011,2015),'W2 2016-19':(2016,2019),'W3 2020-24':(2020,2024)}
S=pd.DataFrame({k:p[p.year.between(*v)].groupby('sigungu_cd').apply(lambda g:g.cases.sum()/g.E_std.sum()) for k,v in W.items()})
print('Window SIR distribution\n',S.describe().round(3));rc=S.corr('spearman');print('Spearman\n',rc.round(3));rc.to_csv(f'{O}/results/persistence_window_rank_correlation.csv',encoding='utf-8-sig')
top=S.apply(lambda c:c>=c.quantile(.9));print('Top 10% retained in W1&W2&W3',int(top.all(1).sum()),'/',int(top.iloc[:,0].sum()),' W1&W3',int((top.iloc[:,0]&top.iloc[:,2]).sum()))
p['sir']=p.cases/p.E_std;w=p.pivot(index='sigungu_cd',columns='year',values='sir')
ya=[(y,round(w[y].corr(w[y+1],method='spearman'),3)) for y in range(2011,2024)];print('Consecutive-year Spearman',ya)
pd.DataFrame(ya,columns=['year','rho_next']).to_csv(f'{O}/results/persistence_consecutive_years.csv',index=False)
S.to_csv(f'{O}/results/window_SIR.csv',encoding='utf-8-sig')
n=p.assign(ratio=p.cases/p.exam_m.add(p.exam_f)).groupby('year').apply(lambda g:pd.Series(dict(cases=g.cases.sum(),exam=(g.exam_m+g.exam_f).sum(),sir_sd=g.sir.std(),sir_p90_p10=g.sir.quantile(.9)/g.sir.quantile(.1))));n['rate_pct']=100*n.cases/n.exam;print(n.round(3));n.to_csv(f'{O}/results/national_rate_and_dispersion_by_year.csv',encoding='utf-8-sig')
