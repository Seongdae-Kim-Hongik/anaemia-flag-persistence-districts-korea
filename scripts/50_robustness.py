# Step 5: collect the model-wise coefficients of the 9 kit summaries and judge robustness against the denominators fixed before fitting (robust_denominator = 1). Output: results/robustness.csv
import pandas as pd,glob,os
O=os.path.dirname(os.path.dirname(os.path.abspath(__file__)));os.makedirs(f'{O}/results',exist_ok=True)
C=pd.concat([pd.read_csv(f) for f in glob.glob(f'{O}/runs/*/summary/model_coefficients.csv')])
M=pd.read_csv(f'{O}/spec/model_list.csv');D=pd.read_csv(f'{O}/spec/robustness_denominators.csv')
main=C[C.id=='M00_main'].set_index('variable')
R=[]
for _,d in D.iterrows():
    v='z_'+d.variable;s=1 if main.loc[v,'mean']>0 else -1
    ids=M[(M.robust_denominator==1)&M.hypothesis.fillna('').str.split('|').map(lambda h:d.variable in h)].model_id
    q=C[C.id.isin(ids)&(C.variable==v)]
    same=((q.credible==1)&(q['mean']*s>0)).sum();opp=((q.credible==1)&(q['mean']*s<0)).sum()
    R.append(dict(variable=d.variable,main_irr=round(main.loc[v,'irr'],4),lo=round(main.loc[v,'irr_lo'],4),hi=round(main.loc[v,'irr_hi'],4),main_cred=int(main.loc[v,'credible']),n_den=d.n_denominator,n_found=len(q),same_cred=int(same),opp_cred=int(opp),need=d.min_pass_integer,robust=int(main.loc[v,'credible']==1 and same>=d.min_pass_integer and opp==0)))
R=pd.DataFrame(R);R.to_csv(f'{O}/results/robustness.csv',index=False,encoding='utf-8-sig');print(R.to_string(index=False))
nc=C[C.id.str.startswith('N7')];print(nc[nc.variable.str.contains('NC|traffic|hit|fire')][['id','variable','irr','irr_lo','irr_hi','credible']].to_string(index=False))
