# Step 2: build the 2011–2024 panel (3,206 cells, 3,200 fitted) from the v2 covariates and check empty cells, interpolated cells and VIF. The outcome is not used for VIF or variable selection.
import os,hashlib,numpy as np,pandas as pd
H=os.path.dirname(os.path.dirname(os.path.abspath(__file__)));O=H;h=lambda p:hashlib.sha256(open(p,'rb').read()).hexdigest()
os.makedirs(f'{O}/panel',exist_ok=True)
CV,CF=f'{H}/data/covariates/covariates_v2.csv',f'{H}/data/covariates/covariates_v2_cell_status.csv'
assert h(CV).startswith('adec47ba64bace12') and h(CF).startswith('40e2de1b5d6d4c4d')
F=['urban_population_share','physicians_per_1000','sex_ratio','fiscal_autonomy','pop80_share']
HY=['walking_rate','moderate_pa_rate','public_sport_fac_per100k','village_sport_fac_per100k','obesity_rate','smoking_rate','high_risk_drinking','university_graduate_share','general_recipient_rate','screening_uptake']
X=['clinics_per100k','living_alone_elderly']
AUX=['traffic_culture_index','hit_and_run_rate','fires_per_10000','university_level_share_incl_enrolled','university_graduate_share_each','university_graduate_share_fixed2015','village_sport_relocated','total_recipient_rate_2013_2024']
c=pd.read_csv(CV,encoding='utf-8-sig',dtype={'sigungu_cd':str});b=pd.read_csv(f'{O}/checks/10_outcome_offset_E_229x14.csv',encoding='utf-8-sig',dtype={'sigungu_cd':str})
p=b[['sigungu_cd','key','fbd_region','year','cases','offset','cases_m','cases_f','exam_m','exam_f','E_std','E_std_15_19','E_crude']].merge(c[['sigungu_cd','key','year','population','excluded']+F+HY+X+AUX],on=['sigungu_cd','year'],how='outer',validate='one_to_one',indicator=True,suffixes=('','_c'))
assert len(p)==3206 and (p._merge=='both').all() and (p.key==p.key_c).all();p=p.drop(columns=['_merge','key_c']).sort_values(['sigungu_cd','year'])
def vif(d,v):
    z=d[v].to_numpy(float);assert np.isfinite(z).all();return pd.Series(np.diag(np.linalg.inv(np.corrcoef(z,rowvar=False))),v)
d=p[p.excluded==0];assert len(d)==3200;print('fitted cells',len(d),'excluded cells',p[p.excluded==1][['key','year']].values.tolist())
print('empty cells',d[F+HY+X+AUX].isna().sum()[lambda s:s>0].to_dict());res=[]
for nm,v in(('forced+hypothesis',F+HY),('forced+hypothesis+clinics',F+HY+['clinics_per100k']),('forced+hypothesis-education',[i for i in F+HY if i!='university_graduate_share'])):
    q=vif(d,v).sort_values(ascending=False).round(3);print(nm,q.to_dict());res+=[dict(set=nm,variable=k,vif=float(w)) for k,w in q.items()]
dd=d.dropna(subset=['living_alone_elderly']);q=vif(dd,F+HY+['living_alone_elderly']).sort_values(ascending=False).round(3);print('forced+hypothesis+living-alone elderly',len(dd),q.to_dict());res+=[dict(set='forced+hypothesis+living-alone elderly',variable=k,vif=float(w)) for k,w in q.items()]
r=d[F+HY+X].corr(method='spearman');t=r.where(np.triu(np.ones(r.shape),1).astype(bool)).stack();print('rank correlation |r|>0.7',t[t.abs()>.7].round(2).to_dict())
p.to_csv(f'{O}/panel/panel_full_3206.csv',index=False,encoding='utf-8-sig',float_format='%.17g');pd.DataFrame(res).to_csv(f'{O}/checks/20_VIF.csv',index=False,encoding='utf-8-sig')
f=pd.read_csv(CF,encoding='utf-8-sig',dtype={'sigungu_cd':str}).merge(p[['sigungu_cd','year','excluded']],on=['sigungu_cd','year']);f=f[(f.excluded==0)&f.variable.isin(F+HY+X+AUX)]
k=f.groupby(['variable','flag']).size().rename('cells').reset_index();k['main']=k.variable.isin(F+HY);k.to_csv(f'{O}/checks/20_cell_status.csv',index=False,encoding='utf-8-sig')
m=k[~k.flag.str.startswith('관측')&~k.flag.str.startswith('합')];print('\nCells other than observed or summed\n',m.to_string(index=False))
print('variables without cell-status records',set(F+HY+X)-set(f.variable))
