# Brief for the web-check agents (step 3)

You are checking drug approval and clinical-trial cells for macrocyclic drugs in a research table.
Today is 2026-12-02. Trust current official web sources over your own memory (there were approvals in 2025–2026).

## Your input
`/Users/qiushifeng/Desktop/SOFTWARES/ApprovedDrug/work_mc_verify/out/web_batch_<N>.json`: a list of molecules. Each has
`row`, `name`, `all_current_cells` (the six regulator cells as they are now), `to_check` (the cells to verify, with
`status`, `table_value`, `proposed`, `why`, `evidence_so_far` from local databases), and sometimes an `identity_question`.

## Cell vocabulary (must follow exactly)
- `2019`: approved by that regulator, year of FIRST approval of a product containing this molecule.
- `Approved`: approved or marketed there, but no reliable first-approval year.
- `Stage 0/1`, `Stage 1`, `Stage 1/2`, `Stage 2`, `Stage 2/3`, `Stage 3`, `Stage 4`: not known to be approved there; the
  highest phase of a clinical trial WITH A SITE IN THAT REGION (Stage 4 = post-marketing study).
- `NA`: nothing found.

Regulators/regions: FDA = United States; EMA = EU centralised authorisation only (EPAR); for trials the EU/EEA;
EU_National = authorisation by any EU/EEA national authority through national / MRP / DCP procedures (e.g. ANSM, AEMPS,
BfArM, AIFA), for trials the EU/EEA; NMPA = mainland China; PMDA = Japan; ANVISA = Brazil.
Conventions: if a drug is approved only centrally by EMA, EU_National stays as it is (do not fill it with a trial stage).
China dates in 1998–2003 are mostly re-registration, so write `Approved` unless a real first-approval year is documented.
A mixture/component row (e.g. "Pristinamycin component: Pristinamycin IA") counts the approval of the mixture product.

## What to do per item
- `status: web`: confirm the approval and first-approval year with a document ID (NDA/ANDA/BLA number, EPAR
  EMEA/H/C number, national registration number such as French CIS or Spanish nº registro, 国药准字 / 注册证号, Japanese
  approval or KEGG DRUG D-number with the approval date, ANVISA registro). If the table value is wrong, give the
  corrected value. If you cannot confirm it, keep the table value and say "unconfirmed" in the note with the best
  evidence found.
- `status: update` (local trial search suggests a higher stage): open the NCT record (e.g.
  https://clinicaltrials.gov/api/v2/studies/NCTxxxxxxxx) and confirm that it really tests THIS molecule (not a similar
  name) with a site in that region. Keep the proposed value if correct; otherwise give the right one.
- `status: keep` (table stage not reproduced by CT.gov): look for the trial behind the table value (EU CTR / EudraCT,
  CTIS, jRCT, ChiCTR, CT.gov under other names/codes). If found give its ID; if not, give the highest stage you can
  document with an ID and use that.
- `identity_question`: answer it in the molecule-level `note` (short, factual, with a PubChem CID or other source).
Use official sources first: Drugs@FDA / DailyMed / FDA labels, EMA EPAR pages, ANSM base-donnees-publique.medicaments.gouv.fr,
AEMPS CIMA, NMPA (nmpa.gov.cn) or reliable Chinese sources, PMDA / KEGG DRUG / JAPIC package inserts, ANVISA consultas,
ClinicalTrials.gov, EU CTR, jRCT, ChiCTR. Be efficient: about 2–4 lookups per cell.

## Output: one file per molecule, written AS SOON AS that molecule is done (this is the checkpoint)
Path: `/Users/qiushifeng/Desktop/SOFTWARES/ApprovedDrug/work_mc_verify/out/web/NNN_<safe>.json`, with NNN = row padded to
3 digits and safe = Python `re.sub(r'[^A-Za-z0-9]+', '_', name)[:50]` (e.g. row 19 "Azithromycin" ->
`019_Azithromycin.json`, "Lutetium (177Lu) oxodotreotide" -> `140_Lutetium_177Lu_oxodotreotide.json`).
If the file already exists, skip that molecule (it was done before).
```json
{"row": 19, "name": "Azithromycin", "checked": "2026-12-02",
 "cells": {"FDA": {"value": "1991", "source": "Drugs@FDA NDA050670 Zithromax, approved 1991-11-01", "note": ""}},
 "note": "molecule-level note, or empty"}
```
- Include every regulator in `to_check` (and any other cell you found clearly wrong; say so in its note).
- `value` must use the vocabulary above. `source`: IDs + one URL where possible, at most ~300 characters.
- `note`: short English; say what changed and why, or "confirmed".
Do not edit any other file and do not touch the CSV tables. When finished, reply with a short summary: molecules done,
and every cell whose value you changed (old -> new).
