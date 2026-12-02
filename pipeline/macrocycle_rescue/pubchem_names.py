"""PubChem structures, by name, for clinical ChEMBL records that ChEMBL gives no SMILES (mixtures such as
polymyxin B, radiometal complexes such as indium In-111 pentetreotide, peptides typed "Protein").

For each record name (and, for radiopharmaceuticals, the metal-free ligand name, e.g. "LUTETIUM (177LU)
TEZUVOTIDE TETRAXETAN" -> "tezuvotide tetraxetan") the first PubChem CID is fetched with its SMILES, formula,
MW and InChIKey. Results are cached in pubchem_name_hits.csv (kept in the repository so reruns are stable).
Hits are NOT trusted automatically: build_mc_rescue.py only uses those listed in mc_curated_Claude.csv
(PubChem's name -> structure mapping is wrong for some peptides, e.g. its "LUNA18" record is a linear,
mis-drawn structure).

Usage: python3 pipeline/macrocycle_rescue/pubchem_names.py
"""
import csv
import gzip
import json
import re
import time
import urllib.parse
from pathlib import Path

import requests

HERE = Path(__file__).resolve().parent
OUT = HERE / "pubchem_name_hits.csv"
PUG = "https://pubchem.ncbi.nlm.nih.gov/rest/pug/compound/name/{}/property/Title,SMILES,MolecularFormula,MolecularWeight,InChIKey/JSON"
COLS = ["query", "cid", "title", "smiles", "formula", "mw", "inchikey", "status"]
METALS = r"lutetium|gallium|copper|lead|indium|technetium|yttrium|actinium|zirconium|rhenium|bismuth|iodine|fluorine"
ISOTOPE = r"\(\s*\d+\s*[a-z]{1,2}\s*\)|\b(?:lu|ga|cu|pb|in|tc|y|ac|zr|re|bi|i|f)[- ]?\d+m?\b|\b\d+m?[- ]?(?:lu|ga|cu|pb|in|tc|y|ac|zr|re|bi)\b"


def ligand_name(n):
    s = re.sub(ISOTOPE, " ", n.lower())
    s = re.sub(rf"\b(?:{METALS})\b", " ", s)
    return " ".join(s.split())


def queries():
    recs = json.load(gzip.open(HERE / "raw" / "chembl_nonsmall_clinical.json.gz"))
    out = []
    for r in recs:
        if r.get("smiles") or not r.get("name"):
            continue
        if r.get("seq") and max(len(s) for s in r["seq"]) > 25:     # > 25 residues cannot be <= 2 kDa
            continue
        out.append(r["name"].lower())
        lig = ligand_name(r["name"])
        if lig and lig != r["name"].lower():
            out.append(lig)
    return sorted(set(out))


def lookup(q):
    try:
        r = requests.get(PUG.format(urllib.parse.quote(q, safe="")), timeout=60)
    except requests.RequestException as e:
        return {"query": q, "status": f"error {e.__class__.__name__}"}
    if r.status_code == 404:
        return {"query": q, "status": "not found"}
    if r.status_code != 200:
        return {"query": q, "status": f"http {r.status_code}"}
    p = r.json()["PropertyTable"]["Properties"][0]
    return {"query": q, "cid": p.get("CID"), "title": p.get("Title"), "smiles": p.get("SMILES") or p.get("IsomericSMILES"),
            "formula": p.get("MolecularFormula"), "mw": p.get("MolecularWeight"), "inchikey": p.get("InChIKey"),
            "status": "ok"}


def main():
    done = {}
    if OUT.exists():
        with open(OUT, newline="", encoding="utf-8") as f:
            done = {r["query"]: r for r in csv.DictReader(f) if not r["status"].startswith(("error", "http"))}
    todo = [q for q in queries() if q not in done]
    print(f"{len(done)} cached, {len(todo)} to look up")
    for i, q in enumerate(todo, 1):
        done[q] = lookup(q)
        time.sleep(0.25)                                         # PubChem: <= 5 requests / second
        if i % 100 == 0:
            print(f"  {i}/{len(todo)}")
    with open(OUT, "w", newline="", encoding="utf-8") as f:
        w = csv.DictWriter(f, fieldnames=COLS)
        w.writeheader()
        for q in sorted(done):
            w.writerow({c: done[q].get(c, "") for c in COLS})
    ok = sum(r.get("status") == "ok" for r in done.values())
    print(f"wrote {OUT.name}: {len(done)} names, {ok} with a PubChem structure")


if __name__ == "__main__":
    main()
