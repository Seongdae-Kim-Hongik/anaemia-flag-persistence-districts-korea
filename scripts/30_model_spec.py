# Step 3: fix the model list, the robustness denominators and the standardisation values, and build the fitting-kit folders (panel, models.csv, config.json). Outcome values and fitted results are not used (VIF uses covariates only).
import os,json,shutil,hashlib,numpy as np,pandas as pd
O=os.path.dirname(os.path.dirname(os.path.abspath(__file__)));KIT=O;RUN=f'{O}/runs';os.makedirs(RUN);os.makedirs(f'{O}/spec',exist_ok=True)
F=['urban_population_share','physicians_per_1000','sex_ratio','fiscal_autonomy','pop80_share']
HY=['walking_rate','moderate_pa_rate','public_sport_fac_per100k','village_sport_fac_per100k','obesity_rate','smoking_rate','high_risk_drinking','university_graduate_share','general_recipient_rate','screening_uptake']
EDU,VIL,PUB,REC='university_graduate_share','village_sport_fac_per100k','public_sport_fac_per100k','general_recipient_rate'
p=pd.read_csv(f'{O}/panel/panel_full_3206.csv',encoding='utf-8-sig',dtype={'sigungu_cd':str})
fl=pd.read_csv(f'{O}/data/covariates/covariates_v2_cell_status.csv',encoding='utf-8-sig',dtype={'sigungu_cd':str})
vi=fl[(fl.variable==VIL)&fl.flag.str.startswith('보간')].assign(vil_interp=1)[['sigungu_cd','year','vil_interp']]
p=p.merge(vi,on=['sigungu_cd','year'],how='left',validate='one_to_one');p['vil_interp']=p.vil_interp.fillna(0).astype(int)
for v in(PUB,VIL):p['log1p_'+v]=np.log1p(p[v])
# Mark cells outside 1.5 times their own median (fixed at the data check before any model was fitted): uses cases/examinees only, no model results
r=p.cases/p.offset;med=r.groupby(p.sigungu_cd).transform('median');p['gate_out']=((r>1.5*med)|(r<med/1.5)).astype(int)
p['fit']=(p.excluded==0).astype(int);d=p[p.fit==1]
ALLV=F+HY+['clinics_per100k','traffic_culture_index','hit_and_run_rate','fires_per_10000','university_level_share_incl_enrolled','university_graduate_share_each','university_graduate_share_fixed2015','village_sport_relocated','total_recipient_rate_2013_2024','log1p_'+PUB,'log1p_'+VIL]
SC=pd.DataFrame([dict(variable=v,n=int(d[v].notna().sum()),mean=d[v].mean(),sd=d[v].std(ddof=1)) for v in ALLV]).set_index('variable');SC.to_csv(f'{O}/spec/standardisation_mean_sd.csv',encoding='utf-8-sig',float_format='%.17g')
for v in ALLV:p['z_'+v]=(p[v]-SC.loc[v,'mean'])/SC.loc[v,'sd']
p['off_bb']=np.log(p.E_std/p.offset)-np.log1p(-p.E_std/p.offset)
def rows(f,cov):
    k=(p.fit==1)&p[cov].notna().all(axis=1)
    for t in [] if f=='all' else f.split('&'):
        if t.startswith('drop_year:'):k&=~p.year.isin([int(x) for x in t[10:].split(',')])
        elif t.startswith('keep_year:'):a,b=map(int,t[10:].split('-'));k&=p.year.between(a,b)
        elif t=='drop_jeju':k&=~p.key.isin(['제주도|제주시','제주도|서귀포시'])
        elif t=='drop_village_interp':k&=p.vil_interp==0
        elif t=='drop_gongju2011':k&=~((p.key=='충청남도|공주시')&(p.year==2011))
        elif t=='drop_gate_out':k&=p.gate_out==0
        else:raise ValueError(t)
    return k
M=[]
def add(id,grp,role,hyp=HY,fam='nbinomial',E='E_std',flt='all',struct='typeI',den=0,extra=(),cmp=0,note=''):
    cov=F+list(hyp)+list(extra);k=rows(f'{flt}',cov);dd=p[k];z=dd[cov].to_numpy(float);V=np.diag(np.linalg.inv(np.corrcoef(z,rowvar=False)));j=int(V.argmax())
    yrs=sorted(dd.year.unique());cont=yrs==list(range(yrs[0],yrs[-1]+1))
    folder='K_main' if (yrs[0]==2011 and yrs[-1]==2024) else f'S_{id}'
    M.append(dict(order=len(M)+1,model_id=id,group=grp,role=role,comparison_likelihood=cmp,on_failure='record_and_continue' if cmp else 'stop_and_report',family=fam,E_col=E,row_filter=flt,n_rows=int(k.sum()),n_areas=dd.sigungu_cd.nunique(),year_min=yrs[0],year_max=yrs[-1],rowset_sha16=hashlib.sha256('\n'.join(sorted(dd.sigungu_cd+'|'+dd.year.astype(str))).encode()).hexdigest()[:16],n_cov=len(cov),forced='|'.join(F),hypothesis='|'.join(hyp),extra='|'.join(extra),struct=struct,robust_denominator=den,max_vif=round(float(V[j]),3),max_vif_var=cov[j],kit_folder=folder,note=note))
    globals().setdefault('KR',{})[id]=k.astype(int)
wo=lambda *x:[v for v in HY if v not in x];R=lambda a,b:[b if v==a else v for v in HY]
add('M00_main','main','main',note='Main model: negative binomial, BYM2 + year RW1 + year iid + area-by-year iid (type I). The area-by-year iid is included before fitting because of short-lived outlying cells found when the data were checked')
add('L01_poisson','likelihood','likelihood',fam='poisson',cmp=1,note='likelihood comparison')
add('L02_betabinomial','likelihood','likelihood',fam='betabinomial',cmp=1,note='likelihood comparison; odds ratio, so not pooled with IRRs')
add('S10_no_dy','structure','alternative',struct='main',den=1,note='no area-by-year iid (default structure of the series)')
for t,s in(('II','KH2'),('III','KH3'),('IV','KH4')):add(f'S1{["II","III","IV"].index(t)+1}_KH_{t}','structure','alternative',struct=s,den=1)
add('S14_area_iid','structure','alternative',struct='iid',den=1,note='no spatial term, area iid')
add('S15_nospatial','structure','sensitivity',struct='nospatial',note='no area effect; repeated measures ignored, so outside the denominator')
add('S16_prior','prior','alternative',struct='pcA',den=1,note='different prior (kit pcA, no area-by-year iid)')
add('E01_E_crude','expected','alternative',E='E_crude',den=1,note='E without sex-age standardisation')
for y in range(2011,2025):add(f'Y{y}_drop','period','alternative',flt=f'drop_year:{y}',den=1,note={2015:'public sports facilities interpolated year',2018:'moderate physical activity interpolated year',2019:'obesity interpolated year'}.get(y,'one year excluded'))
add('D20_drop2013_2016','period','alternative',flt='drop_year:2013,2014,2015,2016',den=1,note='years with clustered outlying cells excluded (decided at the data check)')
add('D21_drop2020_2021','period','alternative',flt='drop_year:2020,2021',den=1,note='years of reduced screening during COVID-19')
add('D22_drop_gate_out','data','alternative',flt='drop_gate_out',den=1,note='102 cells outside 1.5 times their own median excluded')
add('D23_2016_2024','period','sensitivity',flt='keep_year:2016-2024',note='2016–2024')
for i,(a,b) in enumerate(((2011,2015),(2016,2019),(2020,2024))):add(f'W{i+1}_{a}_{b}','window','window',flt=f'keep_year:{a}-{b}',note='period window')
add('D24_drop_jeju','data','alternative',flt='drop_jeju',den=1,note='two cities whose fiscal autonomy is a province value excluded')
add('D25_drop_village_interp','data','alternative',flt='drop_village_interp',den=1)
add('D26_drop_gongju2011','data','alternative',flt='drop_gongju2011',den=1)
add('C30_edu_level','education','alternative',hyp=R(EDU,'university_level_share_incl_enrolled'),den=1,note='not counted in the education denominator')
add('C31_edu_each','education','alternative',hyp=R(EDU,'university_graduate_share_each'),den=1,note='same as above')
add('C32_edu_fixed2015','education','alternative',hyp=R(EDU,'university_graduate_share_fixed2015'),den=1,note='same as above')
add('C33_2015_2020','education','sensitivity',flt='keep_year:2015-2020',note='window without carried-forward education values')
add('C34_village_relocated','definition','alternative',hyp=R(VIL,'village_sport_relocated'),den=1,note='not counted in the village sports facilities denominator')
add('C35_total_recipient','definition','alternative',hyp=R(REC,'total_recipient_rate_2013_2024'),den=1,note='2013–2024 rows only; not counted in the general recipient rate denominator')
add('C36_log_facilities','definition','alternative',hyp=['log1p_'+v if v in(PUB,VIL) else v for v in HY],den=1,note='not counted in the denominators of the two facility variables')
add('C37_add_clinics','covariate','alternative',extra=['clinics_per100k'],den=1)
for k,v in enumerate(HY):add(f'O{40+k}_wo_{v}','leave_one_covariate','alternative',hyp=wo(v),den=1)
for k,v in enumerate(HY):add(f'O{50+k}_single_{v}','single','sensitivity',hyp=[v])
add('O60_forced_only','single','reference',hyp=[])
for k,v in enumerate(('traffic_culture_index','hit_and_run_rate','fires_per_10000')):add(f'N7{k}_NC_{v}','negative_control','negative_control',extra=[v])
m=pd.DataFrame(M);assert m.model_id.is_unique and m.loc[0,'max_vif']<=10
over=m.max_vif>10;print('VIF>10',m[over][['model_id','max_vif','max_vif_var']].values.tolist());m.loc[over,'robust_denominator']=0;m.loc[over&(m.role=='alternative'),'role']='sensitivity'
m['_']=m[['family','E_col','rowset_sha16','hypothesis','extra','struct']].astype(str).agg('#'.join,axis=1);assert not m._.duplicated().any(),m[m._.duplicated(keep=False)].model_id.tolist();m=m.drop(columns='_')
m.to_csv(f'{O}/spec/model_list.csv',index=False,encoding='utf-8-sig')
dn=m[m.robust_denominator==1];T=[]
for v in HY:
    q=dn[dn.hypothesis.str.split('|').map(lambda s:v in s)];n=len(q);T.append(dict(variable=v,n_denominator=n,min_pass_integer=-(-4*n//5)))
pd.DataFrame(T).to_csv(f'{O}/spec/robustness_denominators.csv',index=False,encoding='utf-8-sig')
# Kit folders
KRL={'main':'main','likelihood':'likelihood comparison','alternative':'alternative','sensitivity':'sensitivity','window':'sensitivity','reference':'sensitivity','negative_control':'negative control'}
MCOL="id,batch,group,role,family,y,ecol,ntcol,offcol,vars,struct,graph,rows,cpo,need_waic,timeout,note".split(',')
for fo,q in m.groupby('kit_folder',sort=False):
    single=fo.startswith('S_');y0,y1=(int(q.year_min.iloc[0]),int(q.year_max.iloc[0])) if single else (2011,2024)
    dd=p[p.year.between(y0,y1)].copy();R_=[];fl={};use=set()
    base=KR[q.model_id.iloc[0]] if single else p.fit
    dd['fit']=base.loc[dd.index].astype(int)
    for mm in q.itertuples():
        cov=[x for c in(mm.hypothesis,mm.forced,mm.extra) for x in c.split('|') if x];vs=['z_'+x for x in cov];use|=set(vs);k=KR[mm.model_id].loc[dd.index]
        rn='fit' if (k==dd.fit).all() else 'r_'+mm.model_id
        if rn!='fit':fl[rn]=k
        bb=mm.family=='betabinomial';mn=(mm.model_id=='M00_main') or single
        R_.append(dict(id=mm.model_id,batch=mm.group,group='',role='main' if single else KRL[mm.role],family=mm.family,y='cases',ecol='' if bb else mm.E_col,ntcol='offset' if bb else '',offcol='off_bb' if bb else '',vars=';'.join(vs),struct=mm.struct,graph='g593',rows=rn,cpo=int(mn),need_waic=int(mn or mm.comparison_likelihood==1),timeout=3600 if mm.comparison_likelihood else 0,note='real_role='+mm.role))
    for c,k in fl.items():dd[c]=k
    for c in('cases','offset'):dd[c]=dd[c].astype('Int64')
    dd['area']=dd.sigungu_cd.map(pd.read_csv(f'{KIT}/area_map_229.csv',encoding='utf-8-sig',dtype={'sigungu_cd':str}).set_index('sigungu_cd').area)
    P=f'{RUN}/{fo}';os.makedirs(f'{P}/frozen');cols=['sigungu_cd','area','year','cases','offset','E_std','E_crude','off_bb','fit']+sorted(fl)+sorted(use)
    dd.sort_values(['year','area'])[cols].to_csv(f'{P}/panel.csv',index=False,encoding='utf-8',float_format='%.17g');pd.DataFrame(R_)[MCOL].to_csv(f'{P}/models.csv',index=False,encoding='utf-8')
    for f in('area_map_229.csv','graph_593.graph'):shutil.copyfile(f'{KIT}/{f}',f'{P}/{f}')
    mm=q.iloc[0];z=lambda s:['z_'+x for x in s.split('|') if x];S='../../'
    json.dump(dict(project='anaemia-flag-persistence-districts-korea',mock=False,panel='panel.csv',models='models.csv',area_map='area_map_229.csv',graphs={'g593':'graph_593.graph'},n_area=229,year_start=y0,n_time=y1-y0+1,base_rows='fit',base_n_rows=int(dd.fit.sum()),main_id=R_[0]['id'],hyp_vars=z(mm.hypothesis),control_vars=z(mm.forced),group_denominators={},criteria=dict(credible_same_min=[4,5],same_direction_min=[4,5]),
      extra_files=[S+x for x in('spec/model_list.csv','spec/robustness_denominators.csv','spec/standardisation_mean_sd.csv','scripts/30_model_spec.py')]),open(f'{P}/config.json','w',encoding='utf-8'),ensure_ascii=False,indent=1)
    print(fo,len(R_),y0,y1,int(dd.fit.sum()))
print('total',len(m),m.groupby('role').size().to_dict(),'denominator models',len(dn));print(pd.DataFrame(T).to_string(index=False))
print(m[['model_id','n_rows','year_min','year_max','max_vif','max_vif_var','robust_denominator','kit_folder']].to_string(index=False))
