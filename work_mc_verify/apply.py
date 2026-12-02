"""Step 4: write verified values + sources back to the MC table.

Inputs: out/decisions.json (step 2), out/web/*.json (step 3, one per molecule), notes_structure.json.
Web result schema (out/web/NNN_<name>.json):
  {"row": 19, "name": "...", "checked": "2026-12-02",
   "cells": {"FDA": {"value": "1991", "source": "...", "note": "..."}, ...},   # only regulators that were checked
   "note": "molecule-level note (optional)"}
Outputs: [TOP]ApprovedDrug_CT_2026Nov_MC_only.csv and App_CT_MC/ApprovedDrug_CT_2026Nov_MC_only.csv
(identical copies, UTF-8 with BOM, same 281 rows in the same order, existing columns unchanged in position,
new columns appended), out/changes.csv (every changed cell).
Usage: python apply.py [--dry]
"""
import csv, json, re, sys
from datetime import date
from pathlib import Path

import lib

HERE = Path(__file__).resolve().parent
REGS = ['FDA', 'EMA', 'EU_National', 'NMPA', 'PMDA', 'ANVISA']
NEW_COLS = [f'{r}_Source' for r in REGS] + ['Note', 'Verified']


def main():
    dry = '--dry' in sys.argv
    src = lib.CUR
    rows = list(csv.DictReader(open(src, encoding='utf-8-sig')))
    cols = [c for c in rows[0].keys() if c not in NEW_COLS]
    dec = json.load(open(HERE / 'out' / 'decisions.json'))
    web = {}
    for f in sorted((HERE / 'out' / 'web').glob('*.json')):
        w = json.load(open(f))
        web[w['name']] = w
    snotes = json.load(open(HERE / 'notes_structure.json')) if (HERE / 'notes_structure.json').exists() else {}
    changes, out = [], []
    n_verified = 0
    for r in rows:
        n = r['Name']
        d = dec.get(n, {}).get('decisions', {})
        w = web.get(n, {})
        notes = []
        if snotes.get(n):
            notes.append(snotes[n])
        new = {c: r[c] for c in cols}
        for reg in REGS:
            cell = d.get(reg)
            wc = (w.get('cells') or {}).get(reg)
            old = r[reg]
            if wc:
                val, s = wc.get('value', old), wc.get('source', '')
                if wc.get('note'):
                    notes.append(f'{reg}: {wc["note"]}')
                how = 'web'
            elif cell:
                if cell['status'] == 'update':
                    val = cell['proposed']
                elif cell['status'] == 'web':
                    val = old   # unresolved: keep, say so
                    notes.append(f'{reg}: not yet confirmed online ({cell["why"]})')
                else:
                    val = old
                    if cell['status'] == 'keep':
                        notes.append(f'{reg}: {cell["why"]}')
                s = cell['source']
                how = cell['status']
            else:
                val, s, how = old, '', 'none'
            new[reg] = val
            new[f'{reg}_Source'] = s
            if val != old:
                changes.append({'row': len(out) + 1, 'Name': n, 'Regulator': reg, 'Old': old, 'New': val, 'How': how,
                                'Source': s[:300]})
                notes.append(f'{reg} changed {old} → {val}')
        if w.get('note'):
            notes.append(w['note'])
        if d:
            n_verified += 1
        new['Note'] = ' | '.join(dict.fromkeys(x for x in notes if x))
        new['Verified'] = (w.get('checked') and f"web {w['checked']}") or ('local+CT.gov 2026-12-02' if d else '')
        out.append(new)
    assert len(out) == len(rows) and [o['Name'] for o in out] == [r['Name'] for r in rows]
    print(f'rows {len(out)}, with evidence {n_verified}, web-checked {len(web)}, changed cells {len(changes)}')
    with open(HERE / 'out' / 'changes.csv', 'w', newline='', encoding='utf-8-sig') as f:
        wr = csv.DictWriter(f, fieldnames=['row', 'Name', 'Regulator', 'Old', 'New', 'How', 'Source'])
        wr.writeheader(); wr.writerows(changes)
    if dry:
        return
    for p in (src, lib.ROOT / 'App_CT_MC' / 'ApprovedDrug_CT_2026Nov_MC_only.csv'):
        with open(p, 'w', newline='', encoding='utf-8-sig') as f:
            wr = csv.DictWriter(f, fieldnames=cols + NEW_COLS)
            wr.writeheader(); wr.writerows(out)
        print('wrote', p)


if __name__ == '__main__':
    main()
