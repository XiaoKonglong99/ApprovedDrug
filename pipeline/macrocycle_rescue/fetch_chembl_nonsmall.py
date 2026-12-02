"""Download every clinical-phase ChEMBL record that ChEMBL does NOT type as "Small molecule".

Round 1 (collect_drugs.py) only pulled molecule_type = "Small molecule", so cyclic peptides typed "Protein"
(and cyclodextrins typed "Oligosaccharide", cyclic dinucleotides typed "Oligonucleotide", records typed
"Unknown") never entered the table. Antibody / Enzyme / Cell / Gene records cannot be <= 2 kDa macrocycles
and are not fetched.

Output (git-ignored cache): raw/chembl_nonsmall_clinical.json.gz
Usage: python3 pipeline/macrocycle_rescue/fetch_chembl_nonsmall.py [--refresh]
"""
import gzip
import json
import sys
from pathlib import Path

HERE = Path(__file__).resolve().parent
sys.path.insert(0, str(HERE.parents[1] / "round1_agents" / "claude"))
import collect_drugs as cd  # noqa: E402  (ChEMBL paging + retrying HTTP helper)

TYPES = ["Protein", "Oligosaccharide", "Oligonucleotide", "Unknown"]
OUT = HERE / "raw" / "chembl_nonsmall_clinical.json.gz"


def slim(m):
    r = cd.slim_mol(m)
    bio = m.get("biotherapeutic") or {}
    r["helm"] = m.get("helm_notation")
    r["seq"] = [c.get("sequence") for c in bio.get("biocomponents") or [] if c.get("sequence")]
    r["first_approval"] = m.get("first_approval")
    r["natural_product"] = m.get("natural_product")
    return r


def main():
    if OUT.exists() and "--refresh" not in sys.argv:
        print(f"cached: {OUT}")
        return
    OUT.parent.mkdir(exist_ok=True)
    mols = []
    for t in TYPES:
        got = cd.chembl_paged("molecule", {"molecule_type": t, "max_phase__isnull": "false"}, "molecules")
        mols += [slim(m) for m in got]
        print(f"{t}: {len(got)}")
    # parent records (salts / radiometal complexes often have no SMILES; their ChEMBL parent may, and the
    # parent itself may carry no clinical phase)
    have = {m["id"] for m in mols}
    missing = sorted({m["parent"] for m in mols} - have)
    for i in range(0, len(missing), 50):
        d = cd.http_get(f"{cd.CHEMBL}/molecule/set/{';'.join(missing[i:i + 50])}.json").json()
        mols += [slim(m) for m in d["molecules"]]
    print(f"parents fetched: {len(missing)}")
    with gzip.open(OUT, "wt") as f:
        json.dump(mols, f)
    print(f"wrote {len(mols)} records -> {OUT}")


if __name__ == "__main__":
    main()
