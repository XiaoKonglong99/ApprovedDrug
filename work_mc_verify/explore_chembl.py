import csv, gzip, json, re, unicodedata
from collections import defaultdict
from rdkit import Chem
from rdkit.Chem import Descriptors, inchi

def norm(s):
    s=unicodedata.normalize('NFKD',str(s)); s=''.join(c for c in s if not unicodedata.combining(c))
    s=s.lower(); s=re.sub(r'\([^)]*\)',' ',s); s=re.sub(r'[^a-z0-9]+',' ',s)
    return ' '.join(s.split())

rows=list(csv.DictReader(open('[TOP]ApprovedDrug_CT_2026Nov_MC_only.csv', encoding='utf-8-sig')))
det={r['Name']:r for r in csv.DictReader(open('results/final_small_molecule_drugs_detailed_Claude.csv', encoding='utf-8-sig'))}
res={r['Name']:r for r in csv.DictReader(open('pipeline/macrocycle_rescue/mc_rescue_rows_Claude.csv', encoding='utf-8-sig'))}
cur={r['Name']:r for r in csv.DictReader(open('pipeline/macrocycle_rescue/mc_curated_Claude.csv', encoding='utf-8-sig')) if r['Name']}
with gzip.open('data/raw/chembl_molecules.json.gz','rt') as f: mols=json.load(f)
with gzip.open('data/raw/chembl_trial_links.json.gz','rt') as f: links=json.load(f)
byik={}; byname=defaultdict(set)
for m in mols:
    if m.get('inchikey'): byik.setdefault(m['inchikey'],[]).append(m)
    for n in [m.get('name')]+list(m.get('syn') or []):
        if n: byname[norm(n)].add(m['id'])
byname={k:v for k,v in byname.items()}
def getaliases(n):
    out=set()
    def add(a):
        a=str(a).strip()
        if a: out.add(norm(a))
    add(n)
    if n in det:
        for a in det[n].get('Names_in_sources','').split(';'): add(a)
    if n in res:
        for a in res[n].get('Match_names','').split(';'): add(a)
    if n in cur:
        for a in cur[n].get('Synonyms','').split(';'): add(a)
    return out
hit={}; how={}
for r in rows:
    n=r['Name']; cid=None
    m=Chem.MolFromSmiles(r['SMILES'])
    if m:
        try: ik=inchi.MolToInchiKey(m)
        except: ik=None
        if ik and ik in byik:
            cid=byik[ik][0]['id']; how[n]='inchikey'
    if not cid:
        cands=set()
        for a in getaliases(n):
            cands |= byname.get(a,set())
        if len(cands)==1:
            cid=next(iter(cands)); how[n]='name'
        elif len(cands)>1:
            # prefer exact pref name
            pref=set()
            for a in getaliases(n):
                for c in cands:
                    pass
            # choose one with closest MW
            mw=Descriptors.MolWt(m) if m else None
            if mw:
                best=sorted(cands,key=lambda c: abs(float(next(x['mw'] for x in mols if x['id']==c) or 0)-mw))[0]
                cid=best; how[n]='name-mw'
    if cid: hit[n]=cid
print('chembl hit',len(hit))
print('with links',sum(1 for c in hit.values() if c in links))
print('no hit',len(rows)-len(hit))
print([r['Name'] for r in rows if r['Name'] not in hit][:50])
json.dump({'hit':hit,'how':how}, open('work_mc_verify/cache/chembl_match.json','w'), indent=1)
