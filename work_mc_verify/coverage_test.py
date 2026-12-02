import csv, re
from collections import defaultdict
import lib
A=lib.build_aliases(); rows=lib.load_rows()

def match_index(index, aliases, keyfn=lambda x:x):
    hits=set()
    for a,_ in aliases:
        for k in {lib.norm(a), lib.core(a)}:
            hits |= index.get(k,set())
    return hits

# EU national rows
eu=list(csv.DictReader(open(lib.ROOT/'pipeline/eu_national/eu_national_rows_Claude.csv', encoding='utf-8-sig')))
euidx=defaultdict(set)
for i,r in enumerate(eu):
    for k in {lib.norm(r['Name']), lib.core(r['Name'])}: euidx[k].add(i)
print('EU rows',len(eu))
hit=sum(1 for n,x in A.items() if match_index(euidx,x['aliases']))
print('EU match rows',hit)

# ANVISA ingredients by English name
an=list(csv.DictReader(open(lib.ROOT/'pipeline/anvisa/anvisa_ingredients_Claude.csv', encoding='utf-8-sig')))
anidx=defaultdict(set)
for i,r in enumerate(an):
    if r['name']:
        anidx[lib.core(r['name'])].add(i)
print('ANVISA ing',len(an))
hit=sum(1 for n,x in A.items() if match_index(anidx,x['aliases']))
print('ANVISA match rows',hit)

# NMPA candidates
nm=list(csv.DictReader(open(lib.ROOT/'data/nmpa_candidates.csv', encoding='utf-8-sig')))
nmidx=defaultdict(set)
for i,r in enumerate(nm):
    for k in {lib.norm(r['key2']), lib.norm(r['en_raw']), lib.core(r['en_raw'])}:
        nmidx[k].add(i)
hit=sum(1 for n,x in A.items() if match_index(nmidx,x['aliases']))
print('NMPA match rows',hit)
