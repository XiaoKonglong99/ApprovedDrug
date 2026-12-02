#!/usr/bin/env python3
"""Macrocycle rescue: macrocycles (MRS >= 12) <= 2,000 Da that ChEMBL does not type as "Small molecule".

Why: round 1 built the molecule universe from ChEMBL molecule_type = "Small molecule" only, and every later
matcher (FDA, EMA, PMDA, NMPA, ANVISA, EU national, trials) looks names up in that small-molecule index. ChEMBL
types most cyclic peptides "Protein" (cyclodextrins "Oligosaccharide", many mixtures and radioligands
"Unknown"), so they were either missing (e.g. paluratide = LUNA18, polymyxin B, somatostatin) or present only
through DrugCentral with EU_National / PMDA / ANVISA / NMPA gaps (e.g. teicoplanin, octreotide).

What it does
  1. Universe: every clinical-phase ChEMBL record typed Protein / Oligosaccharide / Oligonucleotide / Unknown
     (fetch_chembl_nonsmall.py), folded into its ChEMBL parent like round 1 (salts, no-SMILES children),
     plus the hand-checked entries in mc_curated_Claude.csv (structures ChEMBL lacks, LUNA18-type compounds,
     extra synonyms, links to rows already in the table).
  2. Structure: ChEMBL parent SMILES, else the curated structure, else the SMILES of the table row it is linked
     to. Kept only if the parent (largest fragment, uncharged) is <= 2,000 Da and MRS >= 12 (MacrocycleWizard's
     definition, re-implemented below with RDKit only; App_CT_MC/flag_macrocycles.py makes the final call).
  3. Status at the six regulators, with exactly the round-1 / round-3 sources and rules, but looked up in a name
     index of these molecules: Drugs@FDA; KEGG br08329 + EMA medicines (centralised); ANSM + AEMPS + EMA
     Article 57 (EU national); KEGG br08318 + br08301 (PMDA); NMPA English news + the NMPA database snapshot
     (years <= 2003 -> Approved, re-registration window); ANVISA open data; ClinicalTrials.gov sites per region.
  4. Rows already in the final table are linked by InChIKey or by name (only to rows that are macrocycles, so
     e.g. gramicidin S never takes the products of the linear gramicidin D row); they use that row's name so the
     merge folds them together. In the merge this source ("MC") is last in every year tie-break, so it fills
     gaps but never replaces a year another source gave.

Outputs
  mc_rescue_rows_Claude.csv        Name,SMILES,FDA,EMA,EU_National,NMPA,PMDA,ANVISA (+ audit columns) -> merge "MC"
  mc_rescue_candidates_Claude.csv  every candidate considered, with MW, MRS, structure source and why it was kept
                                   or dropped

Usage: python3 pipeline/macrocycle_rescue/build_mc_rescue.py      (pandas, rdkit, openpyxl)
"""
import gzip
import json
import re
import sys
from collections import defaultdict
from pathlib import Path

import pandas as pd
from rdkit import Chem, RDLogger
from rdkit.Chem import AllChem, Descriptors, rdmolops
from rdkit.Chem.MolStandardize import rdMolStandardize

RDLogger.DisableLog("rdApp.*")
HERE = Path(__file__).resolve().parent
ROOT = HERE.parents[1]
sys.path.insert(0, str(ROOT / "round1_agents" / "claude"))
sys.path.insert(0, str(ROOT / "pipeline" / "common"))
sys.path.insert(0, str(ROOT / "pipeline" / "anvisa"))
sys.path.insert(0, str(ROOT / "pipeline" / "eu_national"))
import collect_drugs as cd  # noqa: E402  (round-1 loaders: FDA, EMA, KEGG, NMPA news, trials)
import build_anvisa as ba  # noqa: E402  (Portuguese name variants, ANVISA categories)
import build_eu_national as eu  # noqa: E402  (France / Spain / Article 57 readers)
from name_mapper import candidates as fr_es_variants  # noqa: E402

AG = ["FDA", "EMA", "EU_National", "NMPA", "PMDA", "ANVISA"]
CURATED = HERE / "mc_curated_Claude.csv"
PUBCHEM = HERE / "pubchem_name_hits.csv"
TABLE = ROOT / "results" / "final_small_molecule_drugs_detailed_Claude.csv"
IS_MC = ROOT / "App_CT_MC" / "[BEST]ApprovedDrug_CT_2026Nov_isMC.csv"
MAX_MW = 2000.0
_lfc, _unch = rdMolStandardize.LargestFragmentChooser(), rdMolStandardize.Uncharger()


# --------------------------------------------------------------------------- structure helpers
def parent_mol(smi):
    m = Chem.MolFromSmiles(str(smi)) if smi else None
    if m is None:
        return None
    try:
        return _unch.uncharge(_lfc.choose(m))
    except Exception:
        return m


def mrs(mol):
    """MacrocycleWizard A07 MRS: bonds of the largest SSSR ring, substituents stripped (MolD/base.py)."""
    mol = Chem.Mol(mol)
    Chem.RemoveStereochemistry(mol)
    try:
        Chem.Kekulize(mol, clearAromaticFlags=True)
    except Exception:
        pass
    rings = mol.GetRingInfo().AtomRings()
    if not rings:
        return 0
    ring = max(rings, key=len)
    m = Chem.MolFromSmiles(AllChem.MolFragmentToSmiles(mol, atomsToUse=list(ring)))
    if m is None:
        return len(ring)
    return max(rdmolops.GetMolFrags(m, asMols=True), default=m, key=lambda x: x.GetNumAtoms()).GetNumBonds()


def norm_name(n):                                    # same as crosscheck_merge_Claude.norm_name
    return re.sub(r"[\s\-_,'’()\[\]\.]", "", str(n).lower())


# --------------------------------------------------------------------------- universe
def load_universe():
    recs = json.load(gzip.open(HERE / "raw" / "chembl_nonsmall_clinical.json.gz"))
    by_id = {r["id"]: r for r in recs}

    def eff_parent(r):       # round-1 rule: fold salts / mixtures / no-SMILES children into the ChEMBL parent
        p = by_id.get(r["parent"])
        if p and (r["id"] == r["parent"] or "." in (r.get("smiles") or "") or not r.get("smiles")):
            return p
        return r

    groups = defaultdict(list)
    for r in recs:
        groups[eff_parent(r)["id"]].append(r)
    mols = {}
    for pid, members in groups.items():
        p = by_id[pid]
        names = {m["name"] for m in members if m.get("name")}
        syns = {s for m in members for s in m.get("syn") or []}
        phases = [float(m["max_phase"]) for m in members if m.get("max_phase") not in (None, "")]
        seqlen = max([len(x) for m in members for x in m.get("seq") or []] or [0])
        mols[pid] = {"seqlen": seqlen, "id": pid, "name": p.get("name") or pid, "type": p.get("type"), "smiles": p.get("smiles"),
                     "max_phase": max(phases) if phases else None, "names": names, "syns": syns,
                     "members": sorted(m["id"] for m in members), "structure_source": "ChEMBL " + pid
                     if p.get("smiles") else "", "display": "", "link": "", "note": ""}
    return mols


def chembl_smiles(chembl_id):
    """SMILES of any ChEMBL record (e.g. the unnamed literature record CHEMBL6147825 = LUNA18), cached in
    chembl_structures_Claude.json so reruns do not need the network."""
    f = HERE / "chembl_structures_Claude.json"
    have = json.loads(f.read_text()) if f.exists() else {}
    if chembl_id not in have:
        d = cd.http_get(f"{cd.CHEMBL}/molecule/{chembl_id}.json").json()
        have[chembl_id] = (d.get("molecule_structures") or {}).get("canonical_smiles")
        f.write_text(json.dumps(have, indent=1, sort_keys=True))
    return have[chembl_id]


def pubchem_smiles(cid):
    """Isomeric SMILES of a PubChem CID, cached in pubchem_structures_Claude.json."""
    f = HERE / "pubchem_structures_Claude.json"
    have = json.loads(f.read_text()) if f.exists() else {}
    if cid not in have:
        d = cd.http_get(f"https://pubchem.ncbi.nlm.nih.gov/rest/pug/compound/cid/{cid}/property/"
                        "SMILES,MolecularFormula,MolecularWeight,InChIKey,Title/JSON").json()
        have[cid] = d["PropertyTable"]["Properties"][0]
        f.write_text(json.dumps(have, indent=1, sort_keys=True, ensure_ascii=False))
    return have[cid]["SMILES"]


def apply_curated(mols, pubchem):
    """mc_curated_Claude.csv: structures ChEMBL lacks, compounds ChEMBL has no clinical record for, synonyms,
    links to table rows, exclusions."""
    if not CURATED.exists():
        return mols
    cur = pd.read_csv(CURATED, dtype=str, keep_default_na=False)
    for r in cur.itertuples():
        key = r.ChEMBL_ID or f"CUR:{r.Name}"
        if key not in mols:
            mols[key] = {"id": key, "name": r.Name, "type": "curated", "smiles": None, "max_phase": None,
                         "names": {r.Name}, "syns": set(), "members": [], "structure_source": "", "display": "",
                         "link": "", "note": ""}
        m = mols[key]
        if r.Action == "exclude":
            m["excluded"] = r.Note
            continue
        if r.Action == "mixture":       # product name of a mixture: its evidence goes to every component
            m["mixture"] = True
        m["component_of"] = [x.strip() for x in r.Component_of.split(";") if x.strip()]
        s = r.Structure
        if s.startswith("pubchem:"):
            cid = s.split(":", 1)[1]
            m["smiles"], m["structure_source"] = pubchem_smiles(cid), f"PubChem CID {cid}"
        elif s.startswith("smiles:"):
            m["smiles"], m["structure_source"] = s.split(":", 1)[1], "curated SMILES"
        elif s.startswith("chembl:"):
            src = s.split(":", 1)[1]
            m["smiles"], m["structure_source"] = chembl_smiles(src), f"ChEMBL {src}"
        if r.Name:
            m["display"] = r.Name
            m["names"].add(r.Name)
        m["syns"] |= {x.strip() for x in r.Synonyms.split(";") if x.strip()}
        m["drop_syns"] = {x.strip().lower() for x in r.Drop_synonyms.split(";") if x.strip()}
        m["link"] = r.Existing_row or m["link"]
        m["note"] = r.Note
    return mols


# --------------------------------------------------------------------------- regulators
def ema_central(index, fda):
    """EU centralised procedure only: KEGG br08329 NME years + EMA medicines report (round-1 rules)."""
    res = cd.kegg_new_approvals("br08329", index, fda)
    kegg_ids, fallback = set(res), {}
    df = cd.read_ema_excel(cd.cached_download("ema_medicines.xlsx",
                           "https://www.ema.europa.eu/en/documents/report/medicines-output-medicines-report_en.xlsx"),
                           "Name of medicine")
    df = df[(df["Category"].str.strip().str.lower() == "human") & df["Marketing authorisation date"].notna()]
    for _, r in df.iterrows():
        names = set()
        for col in ["International non-proprietary name (INN) / common name", "Active substance"]:
            if pd.notna(r.get(col)):
                names.update(cd.split_ingredients(r[col]))
        single = len(names) == 1 and str(r.get("Generic", "")).strip().lower() != "yes"
        ma = pd.to_datetime(r["Marketing authorisation date"], errors="coerce", dayfirst=True)
        for n in names:
            cid = index.lookup(n)
            if not cid:
                continue
            f = fda.get(cid)
            if single and pd.notna(ma) and cid not in kegg_ids and not (isinstance(f, int) and f <= ma.year - 3):
                fallback[cid] = min(fallback.get(cid, 9999), int(ma.year))
            res[cid] = cd.best_year(res.get(cid), "Approved")
    for cid, y in fallback.items():
        res[cid] = cd.best_year(res.get(cid), y)
    return res


def eu_national(index):
    """First national / MRP / DCP authorisation year (France ANSM, Spain AEMPS), else Article 57 presence."""
    def lookup(n, lang):
        for c in fr_es_variants(n, lang):
            cid = index.lookup(c)
            if cid:
                return cid
        return None
    fr, es, a57 = eu.france(), eu.spain(), eu.article57()
    fr["cid"] = fr.name.str.lower().map({n: lookup(n, "fr") for n in fr.name.str.lower().unique()})
    es["cid"] = es.name.str.lower().map({n: lookup(n, "es") for n in es.name.str.lower().unique()})
    a57["cid"] = a57.name.map({n: index.lookup(n) for n in a57.name.unique()})
    res, ev = {}, defaultdict(list)
    for src, d in (("FR", fr), ("ES", es)):
        for cid, y in d.dropna(subset=["cid"]).groupby("cid").year.min().items():
            res[cid] = cd.best_year(res.get(cid), int(y))
            ev[cid].append(f"{src} {int(y)}")
    for cid, g in a57.dropna(subset=["cid"]).groupby("cid"):
        res[cid] = cd.best_year(res.get(cid), "Approved")
        ev[cid].append(f"A57 {g.country.nunique()} countries")
    return res, ev


def nmpa(index, fda):
    """NMPA English news (2021-) + NMPA database snapshot (data/nmpa_candidates.csv, English product names);
    snapshot years <= 2003 fall in the nationwide re-registration window -> Approved (round-3 rule)."""
    res = cd.load_nmpa(index, fda)
    ev = defaultdict(list)
    snap = pd.read_csv(ROOT / "data" / "nmpa_candidates.csv", dtype=str, keep_default_na=False)
    for r in snap.itertuples():
        cid = index.lookup(r.en_raw) or index.lookup(r.key2)
        if not cid or not str(r.year).isdigit():
            continue
        y = int(r.year)
        res[cid] = cd.best_year(res.get(cid), "Approved" if y <= 2003 else y)
        ev[cid].append(f"{r.zh} {y}")
    return res, ev


def anvisa(index):
    """First ANVISA registration (single-ingredient products first), same reading rules as build_anvisa.py."""
    d = pd.read_csv(ROOT / "pipeline" / "anvisa" / "raw" / "medicamentos.csv", sep=";", encoding="latin1", dtype=str)
    d = d[d.CATEGORIA_REGULATORIA.isin(ba.KEEP_CAT)].copy()
    d["year"] = pd.to_datetime(d.DATA_FINALIZACAO_PROCESSO, format="%d/%m/%Y", errors="coerce").dt.year
    d.loc[~d.year.between(1950, 2026), "year"] = pd.NA
    py = d.NUMERO_PROCESSO.map(ba.process_year)
    use_py = py.notna() & (d.year.isna() | (py < d.year - 3))
    d.loc[use_py, "year"] = py[use_py]
    ing = d.PRINCIPIO_ATIVO.fillna("")
    gen = d.CATEGORIA_REGULATORIA.eq("Genérico") & ing.eq("")
    ing[gen] = d.NOME_PRODUTO[gen]
    rows = []
    for i, y in zip(ing, d.year):
        parts = [p.strip() for p in re.split(r",|\s\+\s|;", i) if p.strip()]
        rows += [(p.lower(), y, len(parts) > 1) for p in parts]
    x = pd.DataFrame(rows, columns=["ing", "year", "combo"])
    manual = pd.read_csv(ROOT / "pipeline" / "anvisa" / "dcb_to_inn_Claude.csv", dtype=str)
    manual = dict(zip(manual.dcb.str.lower(), manual.inn))
    hit = {}
    for n in x.ing.unique():
        cid = index.lookup(manual[n]) if n in manual else None
        for c in ([] if cid else ba.candidates(n)):
            cid = index.lookup(c)
            if cid:
                break
        hit[n] = cid
    x["cid"] = x.ing.map(hit)
    m = x[x.cid.notna()]
    first = m[~m.combo].groupby("cid").year.min().combine_first(m.groupby("cid").year.min())
    res = {cid: int(y) if pd.notna(y) else "Approved" for cid, y in first.items()}
    ev = {cid: "; ".join(sorted(set(g.ing))[:3]) for cid, g in m.groupby("cid")}
    return res, ev


def cell(appr, phase):
    if isinstance(appr, int):
        return str(appr)
    if appr == "Approved":
        return "Approved"
    if phase:
        return {0.5: "Stage 0/1", 1.5: "Stage 1/2", 2.5: "Stage 2/3"}.get(phase, f"Stage {int(phase)}")
    return "NA"


# --------------------------------------------------------------------------- main
def main():
    pubchem = pd.read_csv(PUBCHEM, dtype=str, keep_default_na=False) if PUBCHEM.exists() else pd.DataFrame(
        columns=["query", "cid", "smiles"])
    mols = apply_curated(load_universe(), pubchem)

    # rows of the current final table: names -> (row name, InChIKey, is macrocycle)
    tab = pd.read_csv(TABLE, dtype=str, keep_default_na=False)
    if "In_MC" in tab:          # rerun: ignore rows that exist only because of a previous rescue run
        other = [c for c in tab.columns if c.startswith("In_") and c != "In_MC"]
        tab = tab[tab[other].eq("1").any(axis=1)]
    # rows removed by a verified override (e.g. Epoetin alfa, a protein that carried a macrolide SMILES) are
    # never link targets, so nothing can borrow their structure
    ov = pd.read_csv(ROOT / "pipeline" / "curation" / "verified_overrides_Claude.csv", dtype=str, keep_default_na=False)
    dropped = {norm_name(n) for n in ov[ov.field == "DROP"].name}
    tab = tab[~tab.Names_in_sources.map(lambda v: any(norm_name(n) in dropped for n in v.split("; ")))]
    is_mc = pd.read_csv(IS_MC, dtype=str, keep_default_na=False).set_index("Name").is_MC.str.lower().eq("true")
    tab["is_mc"] = tab.Name.map(is_mc).fillna(False)
    row_of_name, row_of_ik = {}, {}
    for r in tab.itertuples():
        for n in r.Names_in_sources.split("; ") + [r.Name]:
            row_of_name.setdefault(norm_name(n), (r.Name, r.is_mc))
        if r.InChIKey:
            row_of_ik.setdefault(r.InChIKey, (r.Name, r.is_mc))
    smiles_of_row = dict(zip(tab.Name, tab.SMILES))

    cand = []
    for m in mols.values():
        if m.get("excluded"):
            m.update(status="excluded by curation (see Note)", note=m["excluded"])
            cand.append(m)
            continue
        if m.get("mixture"):
            m.update(status="mixture (status passed to its components)", mw=None, mrs=None, ik="",
                     match_names=sorted(m["names"] | m["syns"]), dropped_names=[])
            cand.append(m)
            continue
        if m.get("seqlen", 0) > 25 and not m["structure_source"]:
            # biologics (e.g. EPOETIN ALFA, 165 residues) must never borrow a table row's structure by name
            m.update(status="biologic (sequence > 25 residues)", mw=None, mrs=None, link="",
                     note=f"{m['seqlen']} residues")
            cand.append(m)
            continue
        names = {n for n in m["names"] | m["syns"] if n} - {x for x in m.get("drop_syns", set())}
        names = {n for n in names if n.lower() not in m.get("drop_syns", set())}
        # link to an existing table row: curated link > same parent InChIKey > same name (macrocycle rows only)
        link = m["link"]
        p = parent_mol(m["smiles"])
        ik = Chem.MolToInchiKey(p) if p is not None else ""
        if not link and ik in row_of_ik and row_of_ik[ik][1]:
            link = row_of_ik[ik][0]
        if not link:
            for n in [m["name"]] + sorted(names):
                hit = row_of_name.get(norm_name(n))
                if hit and hit[1]:
                    link = hit[0]
                    break
        # names that belong to a different, non-macrocycle table row are not used for matching
        clash = {n for n in names if norm_name(n) in row_of_name and not row_of_name[norm_name(n)][1]
                 and row_of_name[norm_name(n)][0] != link}
        m["match_names"] = sorted(names - clash)
        m["dropped_names"] = sorted(clash)
        if link and p is None and link in smiles_of_row:
            p = parent_mol(smiles_of_row[link])
            m["smiles"], m["structure_source"] = smiles_of_row[link], f"table row '{link}'"
        m["link"] = link
        m["ik"] = ik
        if p is None:
            m.update(mw=None, mrs=None, status="no structure")
        else:
            if m["structure_source"].startswith("PubChem"):     # salts / multi-component records -> parent
                m["smiles"] = Chem.MolToSmiles(p)
            m.update(mw=round(Descriptors.MolWt(p), 1), mrs=mrs(p))
            m["status"] = ("MW > 2000" if m["mw"] > MAX_MW else
                           "not a macrocycle (MRS < 12)" if m["mrs"] < 12 else "candidate")
        cand.append(m)

    keep = {m["id"]: m for m in cand if m["status"] == "candidate" or m.get("mixture")}
    index = cd.NameIndex()
    child_of = {}
    for cid, m in keep.items():
        index.add(m["name"], cid, preferred=True)
        if m["display"]:
            index.add(m["display"], cid, preferred=True)
        for n in m["match_names"]:
            index.add(n, cid)
        for mid in m["members"] or [cid]:
            child_of[mid] = cid
    print(f"candidates: {len(keep)} macrocycles <= {MAX_MW:.0f} Da ({sum(bool(m['link']) for m in keep.values())} "
          f"linked to existing table rows); name keys {len(index.idx)}")

    fda = cd.load_fda(index)
    ema = ema_central(index, fda)
    eun, eun_ev = eu_national(index)
    pmda = cd.load_pmda(index, fda)
    nm, nm_ev = nmpa(index, fda)
    br, br_ev = anvisa(index)
    cd.REGION_OF_COUNTRY["Brazil"] = "ANVISA"
    phases = cd.trial_phases_by_region(cd.load_trials(), cd.load_chembl_trial_links(), child_of, index)
    appr = {"FDA": fda, "EMA": ema, "EU_National": eun, "NMPA": nm, "PMDA": pmda, "ANVISA": br}
    region = {"FDA": "FDA", "EMA": "EMA", "EU_National": "EMA", "NMPA": "NMPA", "PMDA": "PMDA", "ANVISA": "ANVISA"}
    mix_id = {m["display"] or m["name"]: cid for cid, m in keep.items() if m.get("mixture")}
    for cid, m in keep.items():
        for mx in m.get("component_of", []):
            src = mix_id[mx]
            for a in AG:
                if src in appr[a]:
                    appr[a][cid] = cd.best_year(appr[a].get(cid), appr[a][src])
            for reg, ph in phases.get(src, {}).items():
                phases.setdefault(cid, {})[reg] = max(ph, phases.get(cid, {}).get(reg, 0))
            for ev in (eun_ev, nm_ev):
                ev[cid] = ev.get(cid, []) + [f"{mx}: {e}" for e in ev.get(src, [])]
            if src in br_ev:
                br_ev[cid] = "; ".join(x for x in (br_ev.get(cid), f"{mx}: {br_ev[src]}") if x)

    rows = []
    for cid, m in keep.items():
        if m.get("mixture"):
            continue
        vals = {a: cell(appr[a].get(cid), phases.get(cid, {}).get(region[a])) for a in AG}
        m["cells"] = vals
        if all(v == "NA" for v in vals.values()):
            m["status"] = "no regulator or trial record in the six regions"
            continue
        name = m["link"] or m["display"] or (m["name"].title() if m["name"] != cid else cid)
        # a row linked to the table carries that row's own SMILES, so the merge can only join it to that row
        # (two radiometal rows of one ligand, e.g. Lu-177 and Cu-64 dotatate, must not be joined through MC)
        smiles = smiles_of_row.get(m["link"], m["smiles"]) if m["link"] else m["smiles"]
        rows.append({"Name": name, "SMILES": smiles, **vals, "ChEMBL_ID": "" if cid.startswith("CUR:") else cid,
                     "ChEMBL_type": m["type"], "ChEMBL_max_phase": m["max_phase"], "MW": m["mw"], "MRS": m["mrs"],
                     "Structure_source": m["structure_source"], "Linked_table_row": m["link"],
                     "EU_National_evidence": "; ".join(eun_ev.get(cid, [])),
                     "NMPA_evidence": "; ".join(nm_ev.get(cid, [])[:3]), "ANVISA_evidence": br_ev.get(cid, ""),
                     "Note": m["note"], "Match_names": "; ".join(m["match_names"])})
        m["status"] = "kept (linked to table row)" if m["link"] else "kept (new molecule)"
    out = pd.DataFrame(rows).sort_values("Name", key=lambda s: s.str.lower())
    out.to_csv(HERE / "mc_rescue_rows_Claude.csv", index=False)

    audit = pd.DataFrame([{
        "ChEMBL_ID": m["id"], "Name": m.get("display") or m["name"], "ChEMBL_type": m["type"],
        "ChEMBL_max_phase": m["max_phase"], "MW": m.get("mw"), "MRS": m.get("mrs"), "Status": m["status"],
        "Structure_source": m["structure_source"], "Linked_table_row": m.get("link", ""),
        **{a: m.get("cells", {}).get(a, "") for a in AG},
        "Match_names": "; ".join(m.get("match_names", [])[:12]),
        "Names_not_used": "; ".join(m.get("dropped_names", [])), "Note": m["note"]} for m in cand])
    audit = audit.sort_values(["Status", "Name"])
    audit.to_csv(HERE / "mc_rescue_candidates_Claude.csv", index=False)
    print(audit.Status.value_counts().to_string())
    print(f"rows -> mc_rescue_rows_Claude.csv: {len(out)} ({(out.Linked_table_row == '').sum()} new molecules)")


if __name__ == "__main__":
    main()
