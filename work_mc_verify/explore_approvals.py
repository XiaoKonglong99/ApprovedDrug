import csv, zipfile, json, re, unicodedata
from collections import defaultdict

def norm(s):
    s=unicodedata.normalize('NFKD',str(s)); s=''.join(c for c in s if not unicodedata.combining(c))
    s=s.lower(); s=re.sub(r'\([^)]*\)',' ',s); s=re.sub(r'[^a-z0-9]+',' ',s)
    return ' '.join(s.split())
SALTS={'hydrochloride','hcl','sodium','potassium','calcium','magnesium','sulfate','sulphate','phosphate','acetate','citrate','tartrate','maleate','fumarate','succinate','mesylate','mesilate','besylate','besilate','tosylate','nitrate','bromide','chloride','iodide','hydrate','monohydrate','dihydrate','trihydrate','anhydrous','base','salt'}
def strip_salt(n):
    t=norm(n).split()
    while len(t)>1 and t[-1] in SALTS: t.pop()
    return ' '.join(t)

rows=list(csv.DictReader(open('[TOP]ApprovedDrug_CT_2026Nov_MC_only.csv', encoding='utf-8-sig')))
with zipfile.ZipFile('data/raw/openfda_drugsfda.json.zip') as z: d=json.loads(z.read(z.namelist()[0]))
fda=defaultdict(list)
for a in d['results']:
    dates=[s['submission_status_date'] for s in a.get('submissions',[]) if s.get('submission_type')=='ORIG' and s.get('submission_status')=='AP' and s.get('submission_status_date')]
    apdate=min(dates) if dates else None
    for p in a.get('products',[]):
        for ing in p.get('active_ingredients',[]):
            if ing.get('name'):
                fda[strip_salt(ing['name'])].append((apdate,a['application_number'],p.get('brand_name'),p.get('marketing_status')))
fda={k:v for k,v in fda.items()}

ema=defaultdict(list)
for r in csv.DictReader(open('data/ema_medicines.csv', encoding='utf-8-sig')):
    for col in ['inn','active_substance']:
        n=r[col]
        if not n: continue
        for part in re.split(r'[;/,]',n):
            part=part.strip()
            if part: ema[strip_salt(part)].append(r)

print('FDA rows')
for r in rows:
    n=r['Name']; cur=r['FDA']; hit=fda.get(strip_salt(n))
    if cur[0].isdigit() or cur=='Approved':
        print(f"{n:45s} cur={cur:8s} -> {sorted(set((x[0] or '')[:4] for x in hit))[:5] if hit else 'NO'}")
print('\nEMA rows')
for r in rows:
    n=r['Name']; cur=r['EMA']; hit=ema.get(strip_salt(n))
    if cur[0].isdigit() or cur=='Approved':
        print(f"{n:45s} cur={cur:8s} -> {sorted(set((x['ma_date'] or '')[-4:] for x in hit))[:5] if hit else 'NO'}")
