import csv, gzip, json, re, unicodedata
from collections import defaultdict
from pathlib import Path
from rdkit import Chem
from rdkit.Chem import Descriptors, inchi

ROOT = Path(__file__).resolve().parent.parent
CUR = ROOT / '[TOP]ApprovedDrug_CT_2026Nov_MC_only.csv'
CACHE = Path(__file__).resolve().parent / 'cache'
CACHE.mkdir(exist_ok=True)

SALT_WORDS = {
    'hydrochloride','hcl','dihydrochloride','sodium','disodium','potassium','dipotassium',
    'calcium','magnesium','sulfate','sulphate','hemisulfate','phosphate','diphosphate',
    'acetate','dihydrochloride','citrate','tartrate','bitartrate','maleate','fumarate',
    'succinate','mesylate','mesilate','besylate','besilate','tosylate','nitrate','bromide',
    'chloride','iodide','hydrate','monohydrate','dihydrate','trihydrate','anhydrous',
    'base','salt','sesquihydrate','hemihydrate','pentahydrate',
}
FORM_WORDS = {
    'injection','injectable','tablets','tablet','capsules','capsule','oral','solution',
    'suspension','powder','granules','cream','ointment','gel','drops','sterile','liposomal',
    'inhalation','nasal','spray','patch','suppository','emulsion','concentrate','infusion',
}

def deacc(s):
    s = unicodedata.normalize('NFKD', str(s))
    return ''.join(c for c in s if not unicodedata.combining(c))

def norm(s):
    s = deacc(s).lower()
    s = re.sub(r'\([^)]*\)', ' ', s)
    s = re.sub(r'[^a-z0-9]+', ' ', s)
    return ' '.join(s.split())

def core(s):
    """Normalised, salt/form words stripped."""
    t = norm(s).split()
    while len(t) > 1 and t[-1] in SALT_WORDS | FORM_WORDS:
        t.pop()
    # leading salt forms e.g. 'hydrochloride de x'
    if len(t) > 2 and t[0] in SALT_WORDS and t[1] == 'de':
        t = t[2:]
    return ' '.join(t)

def names_match(a, b):
    return norm(a) == norm(b) or core(a) == core(b)

def load_rows():
    return list(csv.DictReader(open(CUR, encoding='utf-8-sig')))

def load_detailed():
    return {r['Name']: r for r in csv.DictReader(open(ROOT/'results/final_small_molecule_drugs_detailed_Claude.csv', encoding='utf-8-sig'))}

def load_rescue():
    return {r['Name']: r for r in csv.DictReader(open(ROOT/'pipeline/macrocycle_rescue/mc_rescue_rows_Claude.csv', encoding='utf-8-sig'))}

def load_curated():
    return {r['Name']: r for r in csv.DictReader(open(ROOT/'pipeline/macrocycle_rescue/mc_curated_Claude.csv', encoding='utf-8-sig')) if r.get('Name')}

def load_chembl():
    with gzip.open(ROOT/'data/raw/chembl_molecules.json.gz', 'rt') as f:
        return json.load(f)

def load_trial_links():
    with gzip.open(ROOT/'data/raw/chembl_trial_links.json.gz', 'rt') as f:
        return json.load(f)

def load_ctgov():
    with gzip.open(ROOT/'data/raw/ctgov_studies.json.gz', 'rt') as f:
        return json.load(f)

def load_dc_synonyms():
    d = defaultdict(set)
    rows = list(csv.DictReader(open(ROOT/'data/dc_synonyms.csv', encoding='utf-8-sig')))
    for r in rows:
        d[r['id']].add(r['name'])
        d[r['id']].add(r['preferred_name'])
        d[r['id']].add(r['struct_name'])
    return rows, d

def build_aliases():
    """Return {row name: {'aliases':[(alias,source)], 'chembl':id|None, 'dc':id|None,
    'preferred':str|None, 'mol':RDKit mol|None}}"""
    rows = load_rows()
    det = load_detailed(); res = load_rescue(); cur = load_curated()
    chembl = load_chembl()
    byik = defaultdict(list); byname = defaultdict(set)
    for m in chembl:
        if m.get('inchikey'):
            byik[m['inchikey']].append(m)
        for n in [m.get('name')] + list(m.get('syn') or []):
            if n:
                byname[norm(n)].add(m['id'])
    dc_rows, dc_names = load_dc_synonyms()
    dc_by_name = defaultdict(set)
    for r in dc_rows:
        for n in (r['name'], r['preferred_name'], r['struct_name']):
            if n:
                dc_by_name[norm(n)].add(r['id'])
    dc_all = defaultdict(set)
    for r in dc_rows:
        for n in (r['name'], r['preferred_name'], r['struct_name']):
            if n:
                dc_all[r['id']].add(n)

    out = {}
    for r in rows:
        n = r['Name']
        aliases = []
        def add(a, src):
            a = str(a).strip()
            if not a or len(a) < 2:
                return
            if norm(a) in {norm(x[0]) for x in aliases}:
                return
            aliases.append((a, src))
        add(n, 'table_name')
        if n in det:
            for a in det[n].get('Names_in_sources', '').split(';'):
                add(a, 'round1-3')
        if n in res:
            for a in res[n].get('Match_names', '').split(';'):
                add(a, 'mc_rescue')
        if n in cur:
            for a in cur[n].get('Synonyms', '').split(';'):
                add(a, 'mc_curated')
        mol = Chem.MolFromSmiles(r['SMILES']) if r.get('SMILES') else None
        chembl_id = None
        if mol:
            try:
                ik = inchi.MolToInchiKey(mol)
            except Exception:
                ik = None
            if ik and byik.get(ik):
                chembl_id = byik[ik][0]['id']
                for s in byik[ik][0].get('syn') or []:
                    add(s, 'chembl')
        if not chembl_id:
            cands = set()
            for a, _ in aliases:
                cands |= byname.get(norm(a), set())
            if len(cands) == 1:
                chembl_id = next(iter(cands))
                m = next((x for x in chembl if x['id'] == chembl_id), None)
                if m:
                    for s in [m.get('name')] + list(m.get('syn') or []):
                        if s: add(s, 'chembl')
        dc_ids = set()
        for a, _ in aliases:
            dc_ids |= dc_by_name.get(norm(a), set())
        dc_id = next(iter(dc_ids)) if len(dc_ids) == 1 else None
        if dc_id:
            for s in dc_all[dc_id]:
                add(s, 'drugcentral')
        preferred = None
        # prefer ChEMBL/DC preferred name if it is a clean single INN
        if dc_id:
            pref = [x['preferred_name'] for x in dc_rows if x['id'] == dc_id and x['preferred_name']]
            if pref: preferred = pref[0]
        if not preferred and chembl_id:
            m = next((x for x in chembl if x['id'] == chembl_id), None)
            if m: preferred = m.get('name')
        out[n] = {
            'aliases': aliases, 'chembl': chembl_id, 'dc': dc_id,
            'preferred': preferred, 'mol': mol,
        }
    return out

if __name__ == '__main__':
    a = build_aliases()
    print('rows', len(a))
    print('chembl', sum(1 for x in a.values() if x['chembl']))
    print('dc', sum(1 for x in a.values() if x['dc']))
    print('aliases avg', sum(len(x['aliases']) for x in a.values())/len(a))
