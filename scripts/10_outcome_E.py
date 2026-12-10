# Step 1: cases, denominator and expected counts (E) by district-year from the NHIS source tables, checked against the official tables. Outcome = DT_35007_N103 anaemia flag (C3 = 00307), denominator = DT_35007_N098 total (C3 = 001). No model fitting.
# The region-linking functions that an earlier shared script supplied are written out below (N, K, SH, CITY, OLD, region); the rest of this script is unchanged.
import os,re,json,glob,sqlite3,unicodedata as u,numpy as np,pandas as pd
ROOT=os.path.dirname(os.path.dirname(os.path.abspath(__file__)));H=ROOT+'/data';OUT=ROOT;os.makedirs(OUT+'/checks',exist_ok=True)
N=lambda s:re.sub(r'\s','',u.normalize('NFC',str(s)))
K=pd.read_csv(f'{H}/districts/district_codes_229.csv',dtype=str);K['key']=K.key.map(N);cd=K.set_index('key').sigungu_cd.to_dict()
SH={'서울':'서울시','부산':'부산시','대구':'대구시','인천':'인천시','광주':'광주시','대전':'대전시','울산':'울산시','경기':'경기도','강원':'강원도','충북':'충청북도','충남':'충청남도','전북':'전라북도','전남':'전라남도','경북':'경상북도','경남':'경상남도','제주':'제주도','세종':'세종시'}
CITY=['고양시','성남시','수원시','안산시','안양시','용인시','부천시','청주시','천안시','전주시','포항시','창원시','화성시']
OLD={'경기도|여주군':'경기도|여주시','충청남도|당진군':'충청남도|당진시','인천시|남구':'인천시|미추홀구','경상북도|군위군':'대구시|군위군','충청북도|청원군':'충청북도|청주시','충청남도|연기군':'세종시|세종시'}
def region(d):
    hd={c[10]:n for c,n in d[['C1','n']].drop_duplicates().values if len(c)==12 and n in SH};nat=d[(d.C1.str.len()==12)&(d.n.isin(['계','전국','합계']))].groupby('year').v.first();o=[]
    for c,n in d[['C1','n']].drop_duplicates().values:
        if n=='세종':o.append((c,n,'29010','시군구'));continue
        if len(c)==12 or n in('계','전국','합계'):continue
        sd='경기도' if n in('여주시','여주군') else SH.get(hd.get(c[10].upper()) if len(c)>10 else None);hit=None
        if sd:
            for x in CITY:
                if n.startswith(x) and n!=x and n.endswith('구'):hit=(cd.get(f'{sd}|{x}'),'일반구');break
            else:hit=(cd.get(OLD.get(f'{sd}|{n}',f'{sd}|{n}')),'청원' if n=='청원군' else '시군구')
        o.append((c,n,*(hit or (None,'시도 모름'))))
    m=pd.DataFrame(o,columns='C1 n t role'.split()).drop_duplicates(['C1','n']);return d.merge(m,on=['C1','n']),nat
R=H+'/nhis';SX=['남자','여자'];Y=list(range(2011,2025))
def raw(t,sex,c3=None,itm=None):
    d=pd.read_csv(f'{R}/{t}.csv',dtype=str);d=d[d.C2_NM.str.strip()==sex]
    if c3:d=d[d.C3==c3]
    if itm:d=d[d.ITM_NM==itm]
    d=d.assign(year=d.PRD_DE.astype(int),n=d.C1_NM.map(N),v=pd.to_numeric(d.DT.str.replace(',',''),errors='coerce'),dash=d.DT.eq('-'))
    assert not d.duplicated(['C1','year']).any();return d[['C1','n','year','v','dash']]
def agg(d,lab):
    x,nat=region(d);un=x[x.t.isna()&(x.C1.str.len()!=12)];print(f'{lab}: not linked',un[['C1','n']].drop_duplicates().values.tolist()[:6],'| empty values',int(x.v.isna().sum()),"| '-'",int(x.dash.sum()),'| source zero',int((x.v==0).sum()),[(a,b) for a,b in x[x.v==0][['n','year']].values.tolist()][:6])
    x=x[x.t.notna()];a=x[x.v.notna()]
    r=a.groupby(['t','year']).role.agg(set);both=[i for i,s in r.items() if '일반구' in s and '시군구' in s]
    sub=a[pd.MultiIndex.from_frame(a[['t','year']]).isin(both)];bad=0
    for k,q in sub.groupby(['t','year']):
        p=q[q.role=='시군구'].v.sum();s=q[q.role=='일반구'].v.sum();bad+=int(abs(p-s)>0)
    print(f'   city rows + ward rows overlap {len(both)} cells, cells where the two sums differ {bad}')
    a=a[~(pd.MultiIndex.from_frame(a[['t','year']]).isin(both)&(a.role=='일반구'))]
    gg=a.groupby(['t','year']).agg(v=('v','sum'),code=('C1',lambda s:'+'.join(sorted(s))))
    tot=gg.v.groupby('year').sum();dd=(tot-nat.reindex(tot.index));print('   years compared with national',int(dd.notna().sum()),'| years that differ',{int(i):float(v) for i,v in dd[dd.abs()>0].items()},'| cells',len(gg));return gg,nat
out={}
for lab,t,c3,itm in(('flag','DT_35007_N103','00307',None),('exam','DT_35007_N098','001',None)):
    for s in['합계']+SX:out[lab,s]=agg(raw(t,s,c3,itm),f'{lab}-{s}')
d103=pd.read_csv(f'{R}/DT_35007_N103.csv',dtype=str,usecols=['C3','C3_NM']);print('N103 00307 =',d103[d103.C3=='00307'].C3_NM.unique())
for lab in('flag','exam'):
    a=out[lab,'합계'][0].v;b=out[lab,'남자'][0].v.add(out[lab,'여자'][0].v);z=pd.concat([a,b],axis=1);print(lab,'total != male+female',int((z.iloc[:,0]!=z.iloc[:,1]).sum()))
z1=agg(raw('DT_35007_N001_1','합계',None,'수검인원'),'N001_1 exam')[0].v;zz=pd.concat([out['exam','합계'][0].v,z1],axis=1,keys=['a','b']).dropna();print('N098 total vs N001_1 examinees (2018–24): compared',len(zz),'differ',int((zz.a!=zz.b).sum()),'max relative difference',float(((zz.a-zz.b).abs()/zz.b).max()))
B=K[['sigungu_cd','key','fbd_region']].merge(pd.DataFrame({'year':Y}),how='cross').set_index(['sigungu_cd','year'])
B['cases']=out['flag','합계'][0].v;B['offset']=out['exam','합계'][0].v;B['case_code']=out['flag','합계'][0].code;B['exam_code']=out['exam','합계'][0].code
for s,e in zip(SX,('m','f')):B[f'cases_{e}']=out['flag',s][0].v;B[f'exam_{e}']=out['exam',s][0].v
print('cells where the code set differs between numerator and denominator',int((B.case_code!=B.exam_code).sum()),'| empty cells (flag/exam)',int(B.cases.isna().sum()),int(B.offset.isna().sum()),B[B.cases.isna()|B.offset.isna()].reset_index()[['key','year']].values.tolist())
print('flag>exam',int((B.cases>B.offset).sum()),'| 0',B[(B.cases==0)|(B.offset==0)].reset_index()[['key','year','cases','offset']].values.tolist())
for k in('경상남도|창원시','충청북도|청주시','세종시|세종시','제주도|제주시','제주도|서귀포시','경기도|부천시','대구시|군위군'):
    q=B[B.key==k].reset_index();print(k,[(int(r.year),int(r.cases) if r.cases==r.cases else None,int(r.offset) if r.offset==r.offset else None,len(str(r.case_code).split('+'))) for r in q.itertuples()])
# National sex x age tables
BK=['0-19']+[f'{i}-{i+4}' for i in range(20,85,5)]+['85+']
def nat(f,m):
    d=pd.read_csv(f,dtype={'grp_code':str});d=d[m(d)&d.sex.isin(SX)&d.year.isin(Y)].copy();d['band']=d.age.map(lambda a:{'19세이하':'0-19','85세이상':'85+'}.get(N(a),N(a).replace('세','').replace('~','-') if '~' in N(a) else None))
    x=d[d.band.notna()];assert not x.duplicated(['year','sex','band']).any();p=x.pivot(index=['year','sex'],columns='band',values='value').reindex(columns=BK);t=d[d.age.map(N)=='계'].set_index(['year','sex']).value.reindex(p.index)
    mi=p.isna();print('national table empty cells',int(mi.sum().sum()),[(i,c) for i in p.index for c in BK if mi.loc[i,c]][:8],'| max |age sum - total|',float((p.fillna(0).sum(axis=1)-t).abs().max()),'| difference in rows with empty cells',float((p[mi.any(axis=1)].sum(axis=1)-t[mi.any(axis=1)]).abs().max()) if mi.any().any() else 0);return p.fillna(0)
EX=nat(f'{R}/DT_35007_N099_national_long.csv',lambda d:d.grp.eq('계'));CA=nat(f'{R}/DT_35007_N104_national_long.csv',lambda d:d.grp_code.eq('00307'))
for lab,T,e in(('flag',CA,'cases'),('exam',EX,'exam')):
    for s,k in zip(SX,('m','f')):
        x=T.xs(s,level='sex').sum(axis=1)-B[f'{e}_{k}'].groupby('year').sum();print(f'national sex-age table - district sum {lab} {s}',{int(i):float(v) for i,v in x[x.abs()>0].items()})
print('national flag/examinee by year (%)',{y:round(100*CA.loc[y].values.sum()/EX.loc[y].values.sum(),3) for y in Y})
(CA/EX*100).round(3).to_csv(f'{OUT}/checks/10_national_sex_age_flag_rate.csv',encoding='utf-8-sig')
# E: 2 sexes x 16 age bands. The 0-19 population rule is the existing E definition for this outcome (all of 0-19), unchanged
POP=pd.read_csv(f'{H}/population/sex_age_population_229x14.csv',dtype={'t':str});POP['0-19']=POP[['0-4','5-9','10-14','15-19']].sum(axis=1,min_count=4)
def E(pop019='0-19'):
    Q=POP.copy();Q['0-19']=Q[pop019];Q=Q.set_index(['t','year','sex'])[BK];NP=Q.groupby(['year','sex']).sum();e=0;byx={}
    for s,k in zip(SX,('m','f')):
        q=Q.xs(s,level='sex').reindex(B.index);yy=q.index.get_level_values('year');x=q.to_numpy()*(EX/NP).xs(s,level='sex').loc[yy].to_numpy();x*=(B[f'exam_{k}'].to_numpy()/x.sum(1))[:,None];v=(x*(CA/EX).xs(s,level='sex').loc[yy].to_numpy()).sum(1);e=e+v
    e=pd.Series(e,index=B.index);ok=B.cases.notna()&e.notna();c=B.cases.where(ok);e=e.where(ok);return e*c.groupby('year').transform('sum')/e.groupby('year').transform('sum')
B['E_std']=E();B['E_std_15_19']=E('15-19');ok=B.E_std.notna()
B['E_crude']=(B.offset*B.cases.where(ok).groupby('year').transform('sum')/B.offset.where(ok).groupby('year').transform('sum')).where(ok)
print('E empty cells',B[~ok].reset_index()[['key','year']].values.tolist(),'| max over years of |sum E - sum cases|',float((B.E_std.groupby('year').sum()-B.cases.where(ok).groupby('year').sum()).abs().max()),'| max relative difference of E under the 15–19 population rule',float(((B.E_std_15_19-B.E_std).abs()/B.E_std).max()))
# Cross-check against an earlier panel build (input files, not results)
fr={N(a):b for a,b in zip(K.fbd_region,K.sigungu_cd)}

fr={N(a):b for a,b in zip(K.fbd_region,K.sigungu_cd)}
c=sqlite3.connect('file:'+H+'/legacy/reference_screening.sqlite'+'?mode=ro',uri=True)
q=pd.read_sql('select fbd_region,year,"chk__질환의심_빈혈증" v from region_year where year between 2011 and 2024',c);q['sigungu_cd']=q.fbd_region.map(N).map(fr);z=q.set_index(['sigungu_cd','year']).join(B.cases);m=z.v.notna()&z.cases.notna();print('reference DB case-count comparison',int(m.sum()),'differ',int((z.v[m]!=z.cases[m]).sum()),'empty only in the DB',int((z.v.isna()&z.cases.notna()).sum()),z[m&(z.v!=z.cases)].reset_index()[['fbd_region','year','v','cases']].head(10).values.tolist())
print('flags per 1,000 examinees by year, range',(1000*B.cases/B.offset).groupby('year').agg(['min','median','max']).round(2).to_dict('index'))
r=(B.cases/B.offset);med=r.groupby('sigungu_cd').transform('median');o=B[(r>1.5*med)|(r<med/1.5)].reset_index();print('cells outside 1.5 times the own median',len(o),o[['key','year','cases','offset']].head(20).values.tolist())
ch=B.offset.groupby('sigungu_cd').pct_change();print('examinee change over 35% from the previous year',B[ch.abs()>0.35].reset_index()[['key','year','offset']].values.tolist())
B.reset_index().to_csv(f'{OUT}/checks/10_outcome_offset_E_229x14.csv',index=False,encoding='utf-8-sig')
