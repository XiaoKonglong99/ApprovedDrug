import csv, gzip, json, re, unicodedata
from collections import defaultdict

def norm(s):
    s=unicodedata.normalize('NFKD',str(s))
    s=''.join(c for c in s if not unicodedata.combining(c))
    s=s.lower()
    s=re.sub(r'\([^)]*\)',' ',s)
    s=re.sub(r'[^a-z0-9]+',' ',s)
    return ' '.join(s.split())

rows=list(csv.DictReader(open('[TOP]ApprovedDrug_CT_2026Nov_MC_only.csv', encoding='utf-8-sig')))
det={r['Name']:r for r in csv.DictReader(open('results/final_small_molecule_drugs_detailed_Claude.csv', encoding='utf-8-sig'))}
res={r['Name']:r for r in csv.DictReader(open('pipeline/macrocycle_rescue/mc_rescue_rows_Claude.csv', encoding='utf-8-sig'))}
cur={r['Name']:r for r in csv.DictReader(open('pipeline/macrocycle_rescue/mc_curated_Claude.csv', encoding='utf-8-sig')) if r['Name']}

def aliases(n):
    out=set()
    def add(a):
        a=str(a).strip()
        if a and len(norm(a))>=3: out.add(norm(a))
    add(n)
    if n in det:
        for a in det[n].get('Names_in_sources','').split(';'): add(a)
    if n in res:
        for a in res[n].get('Match_names','').split(';'): add(a)
    if n in cur:
        for a in cur[n].get('Synonyms','').split(';'): add(a)
    return out

with gzip.open('data/raw/ctgov_studies.json.gz','rt') as f: studies=json.load(f)
print('studies',len(studies))
iv=defaultdict(set)
for s in studies:
    for typ,name,others in s['iv']:
        if typ not in {'DRUG','BIOLOGICAL','COMBINATION_PRODUCT','DIETARY_SUPPLEMENT'}: continue
        for nm in [name]+list(others):
            if nm: iv[norm(nm)].add(s['nct'])
print('iv keys',len(iv))
by_nct={s['nct']:s for s in studies}
PHASE_SCORE={'EARLY_PHASE1':0.5,'PHASE1':1,'PHASE2':2,'PHASE3':3,'PHASE4':4}
REGION={'United States':'FDA','Puerto Rico':'FDA','China':'NMPA','Japan':'PMDA'}
EEA="""Austria Belgium Bulgaria Croatia Cyprus Czechia Czech Republic Denmark Estonia Finland France Germany Greece Hungary Iceland Ireland Italy Latvia Liechtenstein Lithuania Luxembourg Malta Netherlands Norway Poland Portugal Romania Slovakia Slovenia Spain Sweden""".split()
REGION.update({c:'EMA' for c in EEA})
def tphase(ph):
    sc=sorted(PHASE_SCORE[p] for p in ph if p in PHASE_SCORE)
    if not sc: return None
    if len(sc)==2: return (sc[0]+sc[1])/2 if sc[1]-sc[0]==1 else sc[-1]
    return sc[-1]
def label(x):
    return {0.5:'Stage 0/1',1.5:'Stage 1/2',2.5:'Stage 2/3'}.get(x, f'Stage {int(x)}')

agree=0; diff=[]; nohit=[]
for r in rows:
    n=r['Name']; al=aliases(n); ncts=set()
    for a in al: ncts |= iv.get(a,set())
    best={}
    for nct in ncts:
        s=by_nct[nct]
        if s['status']=='WITHDRAWN': continue
        ph=tphase(s['phases'])
        if ph is None: continue
        regs={REGION[c] for c in s['countries'] if c in REGION}
        for reg in regs:
            if ph>best.get(reg,(0,None))[0]: best[reg]=(ph,nct)
    if not ncts: nohit.append(n)
    for reg in ['FDA','EMA','EU_National','NMPA','PMDA','ANVISA']:
        curval=r[reg]
        if curval.startswith('Stage'):
            regkey='EMA' if reg=='EU_National' else reg
            if regkey=='ANVISA': continue
            b=best.get(regkey)
            got=label(b[0]) if b else 'NA'
            if got==curval: agree+=1
            else: diff.append((n,reg,curval,got,b[1] if b else ''))
print('agree stage cells',agree,'diff',len(diff),'rows no nct',len(nohit))
for d in diff[:40]: print(d)
