"""Step 1: collect per-molecule evidence for the 281 MC rows.

Sources: Drugs@FDA (openFDA dump), EMA EPAR list, France ANSM BDPM, Spain AEMPS CIMA,
EMA Article 57 (via eu_national_rows), NMPA domestic + imported product databases,
KEGG Japan (br08301 JP product list, br08318 new approvals), ANVISA open data, DrugCentral,
and ClinicalTrials.gov API v2 (live, Dec 2026).

One checkpoint per molecule: out/evidence/NNN_<name>.json. Already-written molecules are skipped.
Usage: python verify_local.py [--only NAME] [--limit N]
"""
import csv, glob, gzip, json, re, sys, time, zipfile, html, urllib.parse, urllib.request
from collections import defaultdict
from datetime import datetime, timezone
from pathlib import Path
from zoneinfo import ZoneInfo

import lib

HERE = Path(__file__).resolve().parent
ROOT = lib.ROOT
OUT = HERE / 'out' / 'evidence'; OUT.mkdir(parents=True, exist_ok=True)
CTCACHE = HERE / 'cache' / 'ctgov'; CTCACHE.mkdir(parents=True, exist_ok=True)
MEMO = HERE / 'memory.md'

norm, core = lib.norm, lib.core
EXTRA_FORM = {'for', 'dispersible', 'enteric', 'coated', 'sustained', 'release', 'extended', 'eye', 'ear',
              'dry', 'syrup', 'lyophilized', 'film', 'kit', 'preparation', 'ophthalmic', 'topical', 'vaginal',
              'and', 'chewable', 'delayed', 'soft', 'hard', 'fine', 'tablet', 'lozenges', 'lotion', 'liniment'}

EU_EEA = {'Austria', 'Belgium', 'Bulgaria', 'Croatia', 'Cyprus', 'Czechia', 'Czech Republic', 'Denmark', 'Estonia',
          'Finland', 'France', 'Germany', 'Greece', 'Hungary', 'Ireland', 'Italy', 'Latvia', 'Lithuania',
          'Luxembourg', 'Malta', 'Netherlands', 'Poland', 'Portugal', 'Romania', 'Slovakia', 'Slovenia', 'Spain',
          'Sweden', 'Iceland', 'Liechtenstein', 'Norway'}
REGION_COUNTRIES = {'FDA': {'United States'}, 'EMA': EU_EEA, 'NMPA': {'China'}, 'PMDA': {'Japan'},
                    'ANVISA': {'Brazil'}}
PHASE_RANK = {'EARLY_PHASE1': (0.5, 'Stage 0/1'), 'PHASE1': (1, 'Stage 1'), 'PHASE1|PHASE2': (1.5, 'Stage 1/2'),
              'PHASE2': (2, 'Stage 2'), 'PHASE2|PHASE3': (2.5, 'Stage 2/3'), 'PHASE3': (3, 'Stage 3'),
              'PHASE4': (4, 'Stage 4')}


def safe(n):
    return re.sub(r'[^A-Za-z0-9]+', '_', n)[:50]


def tokens_prefix(alias_core, text):
    """alias tokens are a prefix of the product-name tokens (after norm)."""
    a = alias_core.split(); t = norm(text).split()
    return len(a) > 0 and t[:len(a)] == a


# ---------------------------------------------------------------- indices
def idx_fda():
    with zipfile.ZipFile(ROOT / 'data/raw/openfda_drugsfda.json.zip') as z:
        d = json.loads(z.read(z.namelist()[0]))
    idx = defaultdict(list)
    for a in d['results']:
        subs = a.get('submissions', [])
        dates = [s['submission_status_date'] for s in subs
                 if s.get('submission_type') == 'ORIG' and s.get('submission_status') == 'AP'
                 and s.get('submission_status_date')]
        ap = min(dates) if dates else None
        for p in a.get('products', []):
            for ing in p.get('active_ingredients', []):
                if ing.get('name'):
                    rec = {'appl': a['application_number'], 'brand': p.get('brand_name'), 'ap': ap,
                           'status': p.get('marketing_status'), 'ingredient': ing['name']}
                    for k in {norm(ing['name']), core(ing['name'])}:
                        idx[k].append(rec)
    return idx


def idx_ema():
    idx = defaultdict(list)
    for r in csv.DictReader(open(ROOT / 'data/ema_medicines.csv', encoding='utf-8-sig')):
        if r['category'] != 'Human':
            continue
        for col in ('inn', 'active_substance'):
            for part in re.split(r',|/|\+|;| and ', r[col] or ''):
                if part.strip():
                    for k in {norm(part), core(part)}:
                        idx[k].append({'name': r['name'], 'no': r['ema_no'], 'status': r['status'],
                                       'ec_date': r['ec_date'], 'ma_date': r['ma_date'], 'url': r['url'],
                                       'opinion': r['opinion_status']})
    return idx


def idx_eu():
    rows = {r['Name']: r for r in csv.DictReader(open(ROOT / 'pipeline/eu_national/eu_national_rows_Claude.csv',
                                                       encoding='utf-8-sig'))}
    byname = defaultdict(list)
    for n, r in rows.items():
        byname[norm(n)].append(r); byname[core(n)].append(r)
    # France
    bd = {}
    for line in open(ROOT / 'pipeline/eu_national/raw/CIS_bdpm.txt', encoding='latin1'):
        f = line.rstrip('\n').split('\t')
        if len(f) > 7:
            bd[f[0]] = {'cis': f[0], 'name': f[1].strip(), 'status': f[4], 'proc': f[5], 'comm': f[6], 'date': f[7]}
    fr = defaultdict(list)
    for line in open(ROOT / 'pipeline/eu_national/raw/CIS_COMPO_bdpm.txt', encoding='latin1'):
        f = line.rstrip('\n').split('\t')
        if len(f) > 3 and f[0] in bd:
            sub = f[3]
            for k in {norm(sub), core(sub)}:
                fr[k].append(bd[f[0]])
    # Spain
    es = defaultdict(list)
    for r in json.load(gzip.open(ROOT / 'pipeline/eu_national/raw/cima_es.json.gz')):
        aut = (r.get('estado') or {}).get('aut'); vtm = (r.get('vtm') or {}).get('nombre')
        if aut is None or not vtm:
            continue
        y = datetime.fromtimestamp(aut / 1000, tz=ZoneInfo('Europe/Madrid')).strftime('%Y-%m-%d')  # CIMA stores local midnight
        for p in re.split(r'\s\+\s|,\s| y ', vtm):
            for k in {norm(p), core(p)}:
                es[k].append({'nreg': r['nregistro'], 'name': r['nombre'], 'aut': y, 'ema': r.get('ema'),
                              'comerc': r.get('comerc')})
    # fr/es ingredient name -> ChEMBL id (to bridge French/Spanish names)
    ing2cid = defaultdict(set); cid2ing = defaultdict(set)
    for r in csv.DictReader(open(ROOT / 'pipeline/eu_national/eu_national_ingredients_Claude.csv', encoding='utf-8-sig')):
        if r['cid']:
            cid2ing[r['cid']].add((r['ingredient'], r['src']))
    return byname, fr, es, cid2ing


def idx_nmpa():
    dom = defaultdict(list); imp = defaultdict(list); zh_dom = []; zh_imp = []
    z = zipfile.ZipFile(ROOT / 'data/nmpa/%E5%9B%BD%E4%BA%A7%E8%8D%AF%E5%93%81.json.zip')
    for n in z.namelist():
        for r in json.loads(z.read(n)):
            rec = {'no': r.get('批准文号'), 'zh': r.get('产品名称'), 'en': r.get('英文名称'), 'date': r.get('批准日期'),
                   'maker': r.get('生产单位'), 'type': 'domestic'}
            if rec['en']:
                dom[norm(rec['en']).split(' ')[0]].append(rec)
            zh_dom.append(rec)
    for r in json.load(open(ROOT / 'data/nmpa/%E8%BF%9B%E5%8F%A3%E8%8D%AF%E5%93%81.json')):
        rec = {'no': r.get('注册证号'), 'zh': r.get('产品名称（中文）'), 'en': r.get('产品名称（英文）'),
               'brand': r.get('商品名（英文）') or r.get('商品名（中文）'), 'date': r.get('发证日期'),
               'maker': r.get('公司名称（英文）'), 'country': r.get('国家/地区（中文）'), 'type': 'imported',
               'form': r.get('剂型（中文）')}
        if rec['en']:
            imp[norm(rec['en']).split(' ')[0]].append(rec)
        zh_imp.append(rec)
    cand = defaultdict(set)
    for r in csv.DictReader(open(ROOT / 'data/nmpa_candidates.csv', encoding='utf-8-sig')):
        for k in (r['key2'], r['en_raw']):
            if k and r['zh']:
                cand[core(k)].add(r['zh'])
    for r in csv.DictReader(open(ROOT / 'pipeline/nmpa_fix/nmpa_rescued_Claude.csv', encoding='utf-8-sig')):
        for zh in r['zh'].split(';'):
            if zh.strip():
                cand[core(r['Name'])].add(zh.strip())
    innov = {core(r['INN']): r for r in csv.DictReader(open(ROOT / 'pipeline/nmpa_fix/china_innovative_verified_Claude.csv',
                                                            encoding='utf-8-sig'))}
    return dom, imp, zh_dom + zh_imp, cand, innov


def idx_kegg():
    jp = defaultdict(list)
    for line in open(ROOT / 'data/raw/kegg_br08301.txt', encoding='utf-8'):
        m = re.match(r'^E\s+(D\d{5})\s+(.*)$', line.rstrip())
        if m:
            name = re.sub(r'\s*\([^)]*\)\s*$', '', m.group(2))
            for k in {norm(name), core(name)}:
                jp[k].append({'kegg': m.group(1), 'name': m.group(2)})
    newjp = defaultdict(list)
    h = open(ROOT / 'data/raw/kegg_br08318.html', encoding='utf-8').read()
    for tr in re.findall(r'<tr>(.*?)</tr>', h, re.S):
        tds = [html.unescape(re.sub(r'<[^>]+>', '', t)).strip() for t in re.findall(r'<td[^>]*>(.*?)</td>', tr, re.S)]
        if len(tds) >= 5 and re.match(r'\d{4}/', tds[0]):
            name = re.sub(r'\s*\([^)]*\)\s*$', '', tds[3])
            for k in {norm(name), core(name)}:
                newjp[k].append({'date': tds[0], 'kegg': tds[1], 'name': tds[3], 'brand': tds[4]})
    return jp, newjp


def idx_anvisa():
    ing = list(csv.DictReader(open(ROOT / 'pipeline/anvisa/anvisa_ingredients_Claude.csv', encoding='utf-8-sig')))
    en2pt = defaultdict(set); cid2pt = defaultdict(set)
    for r in ing:
        if r['name']:
            en2pt[core(r['name'])].add(r['ingredient'])
        if r['cid']:
            cid2pt[r['cid']].add(r['ingredient'])
    prod = defaultdict(list)
    for r in csv.DictReader(open(ROOT / 'pipeline/anvisa/raw/medicamentos.csv', encoding='latin1'), delimiter=';'):
        for p in re.split(r',|\s\+\s|;', r['PRINCIPIO_ATIVO'] or ''):
            p = p.strip().lower()
            if p:
                prod[p].append({'reg': r['NUMERO_REGISTRO_PRODUTO'], 'name': r['NOME_PRODUTO'],
                                'date': r['DATA_FINALIZACAO_PROCESSO'], 'status': r['SITUACAO_REGISTRO'],
                                'cat': r['CATEGORIA_REGULATORIA'], 'holder': r['EMPRESA_DETENTORA_REGISTRO'][:60]})
    return en2pt, cid2pt, prod


def idx_dc():
    d = defaultdict(list)
    for r in csv.DictReader(open(ROOT / 'data/dc_approvals.csv', encoding='utf-8-sig')):
        d[norm(r['name'])].append({k: r[k] for k in ('id', 'name', 'fda_date', 'ema_date', 'pmda_date', 'cfda_date')})
    return d


# ---------------------------------------------------------------- ClinicalTrials.gov
def ct_query(terms):
    key = safe('_'.join(terms))[:120]
    cf = CTCACHE / f'{key}.json'
    if cf.exists():
        return json.loads(cf.read_text())
    q = ' OR '.join(f'"{t}"' for t in terms)
    fields = 'NCTId,Phase,OverallStatus,LocationCountry,InterventionName,InterventionOtherName,StartDate,BriefTitle'
    studies, token = [], None
    for _ in range(10):
        params = {'query.intr': q, 'fields': fields, 'pageSize': 1000}
        if token:
            params['pageToken'] = token
        url = 'https://clinicaltrials.gov/api/v2/studies?' + urllib.parse.urlencode(params)
        for attempt in range(4):
            try:
                with urllib.request.urlopen(urllib.request.Request(url, headers={'User-Agent': 'mc-verify/1.0'}),
                                            timeout=60) as resp:
                    d = json.loads(resp.read())
                break
            except Exception as e:
                if attempt == 3:
                    raise
                time.sleep(3 * (attempt + 1))
        for s in d.get('studies', []):
            ps = s.get('protocolSection', {})
            ints = ps.get('armsInterventionsModule', {}).get('interventions', [])
            studies.append({
                'nct': ps.get('identificationModule', {}).get('nctId'),
                'title': ps.get('identificationModule', {}).get('briefTitle', '')[:120],
                'phase': '|'.join(ps.get('designModule', {}).get('phases', []) or []),
                'status': ps.get('statusModule', {}).get('overallStatus'),
                'start': ps.get('statusModule', {}).get('startDateStruct', {}).get('date'),
                'countries': sorted({l.get('country') for l in ps.get('contactsLocationsModule', {}).get('locations', [])
                                     if l.get('country')}),
                'interventions': [i.get('name', '') for i in ints] + sum((i.get('otherNames', []) or [] for i in ints), []),
            })
        token = d.get('nextPageToken')
        if not token:
            break
        time.sleep(0.3)
    cf.write_text(json.dumps(studies))
    return studies


GENERIC_ALIASES = {'placebo', 'vitamin b12', 'b12', 'oxytocin injection', 'contrast', 'cyclodextrin'}


def trial_aliases(aliases):
    out = []
    for a, src in aliases:
        n = norm(a)
        if len(n) < 4 or n.isdigit() or n in GENERIC_ALIASES or ',' in a:
            continue
        if any(ch in a for ch in '()[]"'):
            continue
        out.append(a.strip())
    # keep table name first, then unique, cap to keep the query reasonable
    seen, res = set(), []
    for a in out:
        if norm(a) not in seen:
            seen.add(norm(a)); res.append(a)
    return res[:25]


def trial_evidence(aliases):
    terms = trial_aliases(aliases)
    if not terms:
        return {'terms': [], 'n_raw': 0, 'regions': {}}
    studies = ct_query(terms)
    keys = [norm(t) for t in terms]
    kept = []
    for s in studies:
        blob = ' ' + norm(' '.join(s['interventions']) + ' ' + s['title']) + ' '
        if any(f' {k} ' in blob for k in keys):
            kept.append(s)
    regions = {}
    for reg, cs in REGION_COUNTRIES.items():
        best, hits = None, []
        for s in kept:
            if s['status'] == 'WITHDRAWN' or s['phase'] not in PHASE_RANK:
                continue
            if not (set(s['countries']) & cs):
                continue
            r = PHASE_RANK[s['phase']][0]
            hits.append((r, s))
            if best is None or r > best:
                best = r
        if best is not None:
            top = [s for r, s in hits if r == best]
            top.sort(key=lambda s: (s['status'] not in ('RECRUITING', 'ACTIVE_NOT_RECRUITING', 'COMPLETED'),
                                    s.get('start') or ''), reverse=False)
            label = [v[1] for k, v in PHASE_RANK.items() if v[0] == best][0]
            regions[reg] = {'stage': label, 'n_trials': len(hits),
                            'top': [{'nct': s['nct'], 'phase': s['phase'], 'status': s['status'], 'start': s['start']}
                                    for s in top[:4]]}
    return {'terms': terms, 'n_raw': len(studies), 'n_kept': len(kept), 'regions': regions}


# ---------------------------------------------------------------- per-molecule
def collect(row, A, I):
    name = row['Name']
    info = A[name]
    aliases = list(info['aliases'])
    if ':' in name and 'component' in name:
        parent = name.split(' component')[0].strip()
        aliases.append((parent, 'parent_product'))
    cur = I['curated'].get(name)
    if cur and cur.get('Component_of'):
        aliases.append((cur['Component_of'], 'parent_product'))
    cores = sorted({core(a) for a, _ in aliases if len(core(a)) >= 4})
    ev = {'name': name, 'chembl': info['chembl'], 'dc': info['dc'], 'preferred': info['preferred'],
          'aliases': aliases, 'current': {k: row[k] for k in ('FDA', 'EMA', 'EU_National', 'NMPA', 'PMDA', 'ANVISA')}}

    def gather(idx):
        res, seen = [], set()
        for c in cores:
            for rec in idx.get(c, []):
                k = json.dumps(rec, sort_keys=True)
                if k not in seen:
                    seen.add(k); rec = dict(rec); rec['matched'] = c; res.append(rec)
        return res

    ev['fda'] = gather(I['fda'])
    ev['ema'] = gather(I['ema'])
    byname, fr, es, cid2ing = I['eu']
    ev['eu_rows'] = [{k: r[k] for k in ('Name', 'EU_National', 'FR_year', 'ES_year', 'A57_countries')} for r in gather(byname)]
    frk = list(cores); esk = list(cores)
    for ing, src in cid2ing.get(info['chembl'] or '-', set()):
        (frk if src == 'FR' else esk).append(core(ing)); frk.append(core(ing)); esk.append(core(ing))
    ev['fr'] = [dict(r, matched=k) for k in set(frk) for r in fr.get(k, [])][:60]
    ev['es'] = [dict(r, matched=k) for k in set(esk) for r in es.get(k, [])][:60]

    dom, imp, allzh, cand, innov = I['nmpa']
    nm = []
    for c in cores:
        first = c.split(' ')[0]
        for rec in dom.get(first, []) + imp.get(first, []):
            if tokens_prefix(c, rec['en']):
                nm.append(dict(rec, matched=c))
    zhs = set()
    for c in cores:
        zhs |= cand.get(c, set())
    for a, _ in aliases:
        if re.search(r'[一-鿿]', a):
            zhs.add(a)
    zhs = {re.sub(r'(片|胶囊|注射液|颗粒|干混悬剂|分散片|肠溶片|缓释片|注射用|滴眼液|软膏|眼膏|乳膏|凝胶|栓|口服溶液|糖浆|散|丸)$', '', z).replace('注射用', '') for z in zhs}
    zhs = {z for z in zhs if len(z) >= 2}
    if zhs:
        seen = {r['no'] for r in nm}
        for rec in allzh:
            zn = (rec['zh'] or '').replace('注射用', '')
            if rec['no'] not in seen and any(zn.startswith(z) for z in zhs):
                nm.append(dict(rec, matched='zh')); seen.add(rec['no'])
    ev['nmpa'] = sorted(nm, key=lambda r: r.get('date') or '9999')[:80]
    ev['nmpa_n'] = len(nm)
    ev['nmpa_zh'] = sorted(zhs)
    ev['nmpa_innov'] = [innov[c] for c in cores if c in innov]

    jp, newjp = I['kegg']
    ev['kegg_jp'] = gather(jp)
    ev['kegg_new_jp'] = gather(newjp)

    en2pt, cid2pt, prod = I['anvisa']
    pts = set()
    for c in cores:
        pts |= en2pt.get(c, set())
    pts |= cid2pt.get(info['chembl'] or '-', set())
    an = []
    for p in pts:
        for rec in prod.get(p.lower(), []):
            an.append(dict(rec, ingredient=p))
    ev['anvisa'] = sorted(an, key=lambda r: (r['date'][-4:] if r.get('date') else '9999'))[:60]
    ev['anvisa_n'] = len(an)

    ev['dc'] = gather(I['dc'])
    ev['trials'] = trial_evidence(aliases)
    return ev


def update_memo(done, total, last, nxt):
    t = MEMO.read_text()
    block = (f"<!-- PROGRESS -->\n- 步驟 1（verify_local.py 收集證據）：{done}/{total} 個分子完成"
             f"（最後一個：{last}；下一個：{nxt}）。更新時間 {datetime.now():%Y-%m-%d %H:%M}\n"
             + ("- 步驟 1 完成。下一步：跑 `decide.py` 比對並產生複查清單。\n" if done == total else
                "- 下一步：重跑 `python verify_local.py` 繼續（自動跳過已完成的分子）。\n")
             + "<!-- /PROGRESS -->")
    t = re.sub(r'<!-- PROGRESS -->.*?<!-- /PROGRESS -->', block, t, flags=re.S)
    MEMO.write_text(t)


def main():
    only = sys.argv[sys.argv.index('--only') + 1] if '--only' in sys.argv else None
    limit = int(sys.argv[sys.argv.index('--limit') + 1]) if '--limit' in sys.argv else None
    rows = lib.load_rows()
    print('building aliases + indices ...', flush=True)
    A = lib.build_aliases()
    I = {'fda': idx_fda(), 'ema': idx_ema(), 'eu': idx_eu(), 'nmpa': idx_nmpa(), 'kegg': idx_kegg(),
         'anvisa': idx_anvisa(), 'dc': idx_dc(), 'curated': lib.load_curated()}
    print('indices ready', flush=True)
    n = 0
    for i, row in enumerate(rows, 1):
        f = OUT / f'{i:03d}_{safe(row["Name"])}.json'
        if only and row['Name'] != only:
            continue
        if f.exists() and not only:
            continue
        ev = collect(row, A, I)
        ev['row'] = i
        f.write_text(json.dumps(ev, ensure_ascii=False, indent=1))
        n += 1
        done = len(list(OUT.glob('*.json')))
        nxt = rows[i]['Name'] if i < len(rows) else '-'
        update_memo(done, len(rows), row['Name'], nxt)
        tr = ev['trials']
        print(f'{i:03d} {row["Name"][:40]:40s} fda={len(ev["fda"])} ema={len(ev["ema"])} fr={len(ev["fr"])} '
              f'es={len(ev["es"])} nmpa={ev["nmpa_n"]} jp={len(ev["kegg_jp"])} br={ev["anvisa_n"]} '
              f'ct={tr.get("n_kept", 0)}/{tr["n_raw"]} {",".join(f"{k}:{v["stage"]}" for k, v in tr["regions"].items())}',
              flush=True)
        if limit and n >= limit:
            break


if __name__ == '__main__':
    main()
