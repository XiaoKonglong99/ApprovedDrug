import csv, zipfile, json, re, unicodedata
from collections import defaultdict

def norm(s):
    s=unicodedata.normalize('NFKD',str(s)); s=''.join(c for c in s if not unicodedata.combining(c))
    s=s.lower(); s=re.sub(r'\([^)]*\)',' ',s); s=re.sub(r'[^a-z0-9]+',' ',s)
    return ' '.join(s.split())
SALTS={'hydrochloride','hcl','sodium','potassium','calcium','magnesium','sulfate','sulphate','phosphate','acetate','citrate','tartrate','maleate','fumarate','succinate','mesylate','mesilate','besylate','besilate','tosylate','nitrate','bromide','chloride','iodide','hydrate','monohydrate','dihydrate','trihydrate','anhydrous','base','salt','sterile','injection','tablets','capsules','oral','solution'}
def strip_salt(n):
    t=norm(n).split()
    while len(t)>1 and t[-1] in SALTS: t.pop()
    return ' '.join(t)

rows=list(csv.DictReader(open('[TOP]ApprovedDrug_CT_2026Nov_MC_only.csv', encoding='utf-8-sig')))
with zipfile.ZipFile('data/raw/openfda_drugsfda.json.zip') as z:
    d=json.loads(z.read(z.namelist()[0]).decode('utf-8'))
apps=d['results']
print('apps',len(apps))
idx=defaultdict(list); brand=defaultdict(list)
for a in apps:
    dates=[s['submission_status_date'] for s in a.get('submissions',[]) if s.get('submission_type')=='ORIG' and s.get('submission_status')=='AP' and s.get('submission_status_date')]
    apdate=min(dates) if dates else None
    for p in a.get('products',[]):
        for ing in p.get('active_ingredients',[]):
            n=ing.get('name')
            if n:
                idx[strip_salt(n)].append((a['application_number'],apdate,p.get('brand_name'),p.get('marketing_status')))
        if p.get('brand_name'): brand[norm(p['brand_name'])].append((a['application_number'],apdate,p.get('brand_name')))
print('ing keys',len(idx))
hits=0
for r in rows:
    n=r['Name']
    keys=[strip_salt(n)]
    # remove dosage/form words / code punctuation normalized already
    got=[]
    for k in keys: got+=idx.get(k,[])
    if got: hits+=1
print('fda exact ingredient hit',hits,'of',len(rows))
for n in ['Azithromycin','Tacrolimus','Vancomycin','Teicoplanin','Fidaxomicin','Sirolimus','Everolimus','Colistin','Polymyxin B','Daptomycin','Caspofungin','Micafungin','Anidulafungin']:
    print(n, idx.get(strip_salt(n),[])[:2])
