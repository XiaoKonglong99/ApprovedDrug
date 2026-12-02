"""Step 2: compare the evidence in out/evidence/ with the current cells.

For every molecule x regulator it writes a proposed value, a source string and a status:
  agree      evidence supports the current cell (source attached)
  update     trial evidence shows a higher stage than the current cell (auto-applied)
  web        approval-level question that needs an online check (missing document, year mismatch,
             possible missed approval) -> goes to out/flags.csv for step 3
  keep       current cell kept; evidence partial (e.g. trial stage not reproduced) - noted
Writes out/decisions.json and out/flags.csv.
"""
import csv, gzip, json, re
from collections import defaultdict
from pathlib import Path

import lib

HERE = Path(__file__).resolve().parent
EV = HERE / 'out' / 'evidence'
REGS = ['FDA', 'EMA', 'EU_National', 'NMPA', 'PMDA', 'ANVISA']
TRIAL_REGION = {'FDA': 'FDA', 'EMA': 'EMA', 'EU_National': 'EMA', 'NMPA': 'NMPA', 'PMDA': 'PMDA', 'ANVISA': 'ANVISA'}
REGION_COUNTRIES = {'FDA': {'United States'}, 'EMA': None, 'NMPA': {'China'}, 'PMDA': {'Japan'}, 'ANVISA': {'Brazil'}}
from verify_local import EU_EEA, PHASE_RANK  # noqa: E402
REGION_COUNTRIES['EMA'] = EU_EEA


def kind(v):
    if re.fullmatch(r'\d{4}', v or ''):
        return 'year'
    if v == 'Approved':
        return 'approved'
    if (v or '').startswith('Stage'):
        return 'stage'
    return 'na'


def stage_rank(v):
    m = re.match(r'Stage (\d)(?:/(\d))?', v or '')
    if not m:
        return 0
    a = int(m.group(1)); b = m.group(2)
    if a == 0:
        return 0.5
    return a + 0.5 if b else float(a)


def label(rank):
    return [v[1] for v in PHASE_RANK.values() if v[0] == rank][0]


def ddmmyyyy(s):
    m = re.match(r'(\d{2})/(\d{2})/(\d{4})', s or '')
    return f'{m.group(3)}-{m.group(2)}-{m.group(1)}' if m else None


# ---- local snapshot trials via ChEMBL trial links (adds EU-CTR-registered studies mirrored on CT.gov)
def load_chembl_trials(needed):
    links = json.load(gzip.open(lib.ROOT / 'data/raw/chembl_trial_links.json.gz', 'rt'))
    want = {}
    for cid in needed:
        for n in links.get(cid, []):
            want.setdefault(n, set()).add(cid)
    out = defaultdict(list)
    for s in json.load(gzip.open(lib.ROOT / 'data/raw/ctgov_studies.json.gz', 'rt')):
        if s['nct'] in want:
            ph = '|'.join(s.get('phases') or [])
            for cid in want[s['nct']]:
                out[cid].append({'nct': s['nct'], 'phase': ph, 'status': s.get('status'), 'countries': s.get('countries', [])})
    return out


def snapshot_stage(studies, reg):
    cs = REGION_COUNTRIES[reg]
    best, top = None, []
    for s in studies:
        if s['status'] == 'WITHDRAWN' or s['phase'] not in PHASE_RANK or not (set(s['countries']) & cs):
            continue
        r = PHASE_RANK[s['phase']][0]
        if best is None or r > best:
            best, top = r, [s]
        elif r == best:
            top.append(s)
    return (best, top) if best else (None, [])


# ---- approval evidence per regulator -> (year|None, approved_bool, source_str, detail)
def fda_app(e):
    recs = [r for r in e['fda'] if r.get('appl')]
    dc = [d['fda_date'] for d in e['dc'] if d.get('fda_date')]
    if not recs and not dc:
        return None
    dated = sorted([r for r in recs if r.get('ap')], key=lambda r: r['ap'])
    year = dated[0]['ap'][:4] if dated else (dc[0][:4] if dc else None)
    apps = []
    for r in dated + [r for r in recs if not r.get('ap')]:
        if r['appl'] not in [a['appl'] for a in apps]:
            apps.append(r)
    parts = []
    for r in apps[:3]:
        d = r.get('ap'); d = f'{d[:4]}-{d[4:6]}-{d[6:]}' if d else 'date n/a'
        parts.append(f"{r['appl']} {r.get('brand') or ''} ({r.get('status') or ''}; ORIG AP {d})".replace('  ', ' '))
    src = 'Drugs@FDA: ' + '; '.join(parts)
    if len(apps) > 3:
        src += f'; +{len(apps) - 3} more applications'
    if dc and (not dated or dc[0][:4] != year):
        src += f'; DrugCentral FDA {dc[0]}'
    disc = all((r.get('status') or '').startswith('Discontinued') for r in recs) if recs else False
    return {'year': year, 'src': src, 'discontinued': disc,
            'ingredients': sorted({r['ingredient'] for r in recs})}


def ema_app(e):
    recs = [r for r in e['ema'] if r.get('ma_date')]
    if not recs:
        other = [r for r in e['ema']]
        if other:
            return {'year': None, 'pending': True,
                    'src': 'EMA: ' + '; '.join(f"{r['name']} {r['no']} ({r['status']}{', ' + r['opinion'] if r['opinion'] else ''}) {r['url']}" for r in other[:2])}
        return None
    recs.sort(key=lambda r: ddmmyyyy(r['ma_date']) or '9')
    r = recs[0]
    src = f"EMA EPAR {r['no']} {r['name']} (MA {ddmmyyyy(r['ma_date'])}, {r['status']}) {r['url']}"
    if len(recs) > 1:
        src += f'; +{len(recs) - 1} more EPAR(s): ' + ', '.join(x['name'] for x in recs[1:4])
    return {'year': ddmmyyyy(r['ma_date'])[:4], 'src': src}


def eu_app(e):
    fr = [r for r in e['fr'] if 'centralis' not in (r.get('proc') or '').lower()]
    es = [r for r in e['es'] if not r.get('ema')]
    rows = e['eu_rows']
    a57 = rows[0]['A57_countries'] if rows else ''
    if not fr and not es and not a57:
        return None
    parts, years = [], []
    if fr:
        fr.sort(key=lambda r: ddmmyyyy(r['date']) or '9')
        r = fr[0]; d = ddmmyyyy(r['date'])
        years.append(d[:4] if d else None)
        parts.append(f"ANSM BDPM CIS {r['cis']} {r['name'][:60]} (AMM {d}, {r['status']}); {len(fr)} FR product(s)")
    if es:
        es.sort(key=lambda r: r['aut'])
        r = es[0]
        years.append(r['aut'][:4])
        parts.append(f"AEMPS CIMA nº {r['nreg']} {r['name'][:60]} (aut. {r['aut']}); {len(es)} ES product(s)")
    if a57:
        c = [x.strip() for x in a57.split(';') if x.strip()]
        parts.append(f"EMA Art.57 database: authorised in {len(c)} country(ies): {', '.join(c[:6])}{'…' if len(c) > 6 else ''}")
    years = [y for y in years if y]
    return {'year': min(years) if years else None, 'src': '; '.join(parts), 'a57_only': not fr and not es}


def nmpa_app(e):
    recs = e['nmpa']
    innov = e.get('nmpa_innov') or []
    if not recs and not innov:
        return None
    parts = []
    if recs:
        dom = [r for r in recs if r['type'] == 'domestic']
        imp = [r for r in recs if r['type'] == 'imported']
        for r in (dom[:2] + imp[:2]):
            parts.append(f"{r['no']} {r['zh']} ({r.get('date') or ''}{', ' + (r.get('maker') or '')[:30] if r.get('maker') else ''})")
        src = f"NMPA 药品数据库 ({e['nmpa_n']} record(s)): " + '; '.join(parts)
    else:
        src = ''
    yr = None
    if innov:
        i = innov[0]
        yr = i['NMPA_year']
        src = (src + '; ' if src else '') + f"China innovative-drug list: {i['Chinese_name']} {i['NMPA_year']} ({i['source']})"
    return {'year': yr, 'src': src, 'matched_names': sorted({r['zh'] for r in recs})[:8]}


def pmda_app(e):
    jp = e['kegg_jp']; nj = e['kegg_new_jp']
    dc = [d['pmda_date'] for d in e['dc'] if d.get('pmda_date')]
    if not jp and not nj and not dc:
        return None
    parts, yr = [], None
    if nj:
        nj = sorted(nj, key=lambda r: r['date'])
        r = nj[0]; yr = r['date'][:4]
        parts.append(f"KEGG New Drug Approvals in Japan: {r['kegg']} {r['name']} ({r['brand']}) approved {r['date']}")
    if jp:
        parts.append('KEGG Japanese drug list (br08301): ' + ', '.join(f"{r['kegg']} {r['name']}" for r in jp[:3]))
    if dc:
        parts.append(f'DrugCentral PMDA date {dc[0]}')
        yr = yr or dc[0][:4]
    return {'year': yr, 'src': '; '.join(parts)}


def anvisa_app(e):
    recs = [r for r in e['anvisa'] if r.get('reg')]
    if not recs:
        return None
    def y(r):
        return (r.get('date') or '')[-4:]
    recs.sort(key=lambda r: y(r) or '9999')
    act = [r for r in recs if r['status'] == 'Ativo']
    r = recs[0]
    src = f"ANVISA registro {r['reg']} {r['name']} ({r['cat']}, processo {r['date']}, {r['status']}); {e['anvisa_n']} record(s), {len(act)} active in sample"
    if act and act[0] is not r:
        src += f"; active e.g. {act[0]['reg']} {act[0]['name']}"
    return {'year': y(r) or None, 'src': src}


APP = {'FDA': fda_app, 'EMA': ema_app, 'EU_National': eu_app, 'NMPA': nmpa_app, 'PMDA': pmda_app, 'ANVISA': anvisa_app}


def trial_src(top, prefix='ClinicalTrials.gov'):
    return f'{prefix}: ' + ', '.join(f"{s['nct']} ({s['phase'].replace('PHASE', 'Ph').replace('EARLY_Ph1', 'Early Ph1')}, {(s.get('status') or '').lower().replace('_', ' ')})" for s in top[:3])


def decide_one(e, snap):
    res = {}
    live = e['trials']['regions']
    for reg in REGS:
        cur = e['current'][reg]
        k = kind(cur)
        app = APP[reg](e)
        tr = live.get(TRIAL_REGION[reg])
        sb, stop = snapshot_stage(snap, TRIAL_REGION[reg])
        best_rank = max(tr and PHASE_RANK_BY_LABEL[tr['stage']] or 0, sb or 0)
        tsrc = None
        if tr and PHASE_RANK_BY_LABEL[tr['stage']] >= (sb or 0):
            tsrc = trial_src(tr['top'])
        elif sb:
            tsrc = trial_src(stop, 'ClinicalTrials.gov (ChEMBL-linked)')
        d = {'current': cur, 'proposed': cur, 'source': '', 'status': 'agree', 'why': ''}
        if k in ('year', 'approved'):
            if app:
                d['source'] = app['src']
                ay = app.get('year')
                if k == 'year' and ay and ay != cur:
                    if reg == 'NMPA' and not app.get('src', '').count('innovative'):
                        d['why'] = f'NMPA database date {ay} is a (re-)registration date, not first approval'
                        d['status'] = 'agree'
                    elif reg == 'ANVISA' and int(ay) > int(cur):
                        d['status'] = 'agree'; d['why'] = f'oldest ANVISA record in open data {ay}; table year {cur} kept'
                    elif reg == 'EU_National' and int(ay) == int(cur) + 1 and f'(aut. {ay}-01-01)' in app['src']:
                        # earlier pipeline read CIMA's local-midnight timestamp as UTC -> 31 Dec of the year before
                        d['status'] = 'update'; d['proposed'] = ay
                        d['why'] = f'AEMPS date is {ay}-01-01 (Madrid time); {cur} came from reading it as UTC'
                    else:
                        d['status'] = 'web'; d['why'] = f'year mismatch: table {cur}, local evidence {ay}'
                if reg == 'EMA' and app.get('pending'):
                    d['status'] = 'web'; d['why'] = 'EMA record without marketing authorisation date'
            else:
                d['status'] = 'web'; d['why'] = 'approval in table but no approval document found locally'
                if tsrc and reg != 'EMA':
                    d['source'] = tsrc
        else:
            if app and not app.get('pending'):
                d['status'] = 'web'
                d['why'] = f"table says {cur} but local approval record found ({(app.get('year') or 'no year')})"
                d['source'] = app['src']
                d['proposed_app'] = app.get('year') or 'Approved'
            elif app and app.get('pending'):
                d['status'] = 'web'; d['why'] = 'EMA record (application/refused/withdrawn?) to check'
                d['source'] = app['src']
            cr = stage_rank(cur)
            if reg == 'EU_National' and kind(e['current']['EMA']) == 'year' and k == 'na':
                # centrally authorised: valid in every member state; table convention leaves EU_National
                # for national (non-central) authorisations only, so do not fill it with a trial stage
                res[reg] = d
                continue
            if best_rank and best_rank > cr:
                d['proposed'] = label(best_rank)
                if d['status'] != 'web':
                    d['status'] = 'update'
                d['why'] = (d['why'] + '; ' if d['why'] else '') + f'trial evidence {label(best_rank)} > table {cur}'
                d['source'] = (d['source'] + ' | ' if d['source'] else '') + tsrc
            elif best_rank and best_rank == cr:
                d['source'] = (d['source'] + ' | ' if d['source'] else '') + tsrc
            elif k == 'stage':
                if d['status'] != 'web':
                    d['status'] = 'keep'
                d['why'] = (d['why'] + '; ' if d['why'] else '') + (
                    f'trial evidence only {label(best_rank)}' if best_rank else 'no matching trial found') + f' (table {cur})'
                if tsrc:
                    d['source'] = (d['source'] + ' | ' if d['source'] else '') + tsrc
        res[reg] = d
    return res


PHASE_RANK_BY_LABEL = {v[1]: v[0] for v in PHASE_RANK.values()}


def main():
    evs = [json.load(open(f)) for f in sorted(EV.glob('*.json'))]
    snapall = load_chembl_trials({e['chembl'] for e in evs if e['chembl']})
    out, flags = {}, []
    for e in evs:
        snap = snapall.get(e['chembl'], []) if e['chembl'] else []
        r = decide_one(e, snap)
        out[e['name']] = {'row': e['row'], 'decisions': r}
        for reg, d in r.items():
            if d['status'] in ('web', 'keep'):
                flags.append({'row': e['row'], 'Name': e['name'], 'Regulator': reg, 'Status': d['status'],
                              'Current': d['current'], 'Proposed': d.get('proposed_app') or d['proposed'],
                              'Why': d['why'], 'Source_so_far': d['source'][:400]})
    json.dump(out, open(HERE / 'out' / 'decisions.json', 'w'), ensure_ascii=False, indent=1)
    with open(HERE / 'out' / 'flags.csv', 'w', newline='', encoding='utf-8-sig') as f:
        w = csv.DictWriter(f, fieldnames=list(flags[0].keys()) if flags else ['row'])
        w.writeheader(); w.writerows(flags)
    from collections import Counter
    c = Counter((d['status']) for v in out.values() for d in v['decisions'].values())
    print('molecules', len(out), dict(c))
    print('web flags by regulator', Counter(f['Regulator'] for f in flags if f['Status'] == 'web'))
    print('molecules with web flags', len({f['Name'] for f in flags if f['Status'] == 'web'}))


if __name__ == '__main__':
    main()
