# Step 1b (documentation check): from local text conversions of the National Health Screening implementation standards, extract the haemoglobin row and anaemia wording of every version, verbatim. Read-only.
import os,re,glob,csv
S=os.path.dirname(os.path.dirname(os.path.abspath(__file__)))+'/data/criteria'
rows={r['admRulSeq']:r for r in csv.DictReader(open(f'{S}/criteria_versions.csv',encoding='utf-8-sig'))}
for f in sorted(glob.glob(f'{S}/conv/*_rows.txt')):
    t=open(f,encoding='utf-8',errors='replace').read();k=re.search(r'(2[012]\d{11})',os.path.basename(f))[1]
    r=rows.get(k);yr=r['적용검진연도'] if r else '?'
    hb=[m for m in re.findall(r'[^\n]{0,20}혈색소[^\n]{0,160}',t)]
    print('##',os.path.basename(f),'|',yr);[print('   ',x.strip()) for x in hb[:3]]
    an=re.findall(r'[^\n]{0,60}빈혈[^\n]{0,120}',t);print('   anaemia mentions',len(an));[print('    >',x.strip()[:180]) for x in an[:4]]
print('\nVersion table columns:',list(next(iter(rows.values())).keys()))
for k,r in rows.items():print(k,r.get('적용검진연도'),r.get('시행일',''),r.get('발령일',''))
