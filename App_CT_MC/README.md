# Macrocycles in the final table

Run from anywhere (needs a Python that can import MacrocycleWizard, which is not included in this repository):

```bash
cp "../[TOP]final_small_molecule_drugs_Claude.csv" "[BEST]ApprovedDrug_CT_2026Nov.csv"
python flag_macrocycles.py        # -> [BEST]ApprovedDrug_CT_2026Nov_isMC.csv, ApprovedDrug_CT_2026Nov_MC_only.csv
python calc_mc_molds_onion.py     # -> ApprovedDrug_CT_2026Nov_MC_MolDs_Onion.csv
python add_route_info.py          # adds Route_Class / Routes / Route_Source to the macrocycle files
cp ApprovedDrug_CT_2026Nov_MC_only.csv "../[TOP]ApprovedDrug_CT_2026Nov_MC_only.csv"
```

- `MRS` = MacrocycleWizard's macrocycle ring size (bonds in the largest SSSR ring after stripping substituents);
  `is_MC` = MRS >= 12. 281 of 6,342 molecules are macrocycles (195 until round 4 -> 281 after round 4 -> updated in
  round 5 via manual PubChem proofreading of `已订正_ApprovedMC_New.csv`: 35 SMILES updated, `InChIKey` added, 5
  erroneous/duplicate rows dropped (`Mannatide`, `Azitromycin`, `Rifandin`, `Rifandine`, `Pristinamycin I`), and 3
  mixtures split into separate component rows: Capreomycin IA/IB, Spinosad A/D, Spiramycin I/II/III).
- The MolDs file has all 151 descriptors (groups A–K) plus the Macrocycle Onion layer SMILES, 0 failures, for the
  195 macrocycles of 26 Nov 2026. It was not recalculated in rounds 4–5; `add_route_info.py` leaves it unchanged while
  it lists other molecules than `ApprovedDrug_CT_2026Nov_MC_only.csv`. Run `calc_mc_molds_onion.py` to bring it up to
  date for all 281 macrocycles.
- **Route of administration** (macrocycles only), columns inserted after `ANVISA` in
  `ApprovedDrug_CT_2026Nov_MC_only.csv` and `ApprovedDrug_CT_2026Nov_MC_MolDs_Onion.csv`:
  - `Route_Class`: `Oral` (103), `Injection` (135), `Oral + Injection` (27), `Non-oral (other)` (13: only topical,
    ophthalmic, nasal, vaginal… products, e.g. pimecrolimus, natamycin, lypressin, spinosad A/D), `Unknown` (3:
    BMS-986189, gamma-cyclodextrin, melanotan II).
  - `Routes`: routes found, e.g. `oral; intravenous`. `Route_Source`: the evidence that decided it.
  - Approved drugs: routes of marketed products from Drugs@FDA, EMA Article 57 (a route counts only if
    >= 10% of the substance's EU products report it, because the database has coding errors), France ANSM,
    and Chinese product names (片/胶囊 = oral, 注射 = injection). Trial-only compounds: ClinicalTrials.gov
    intervention descriptions (a route counts if it appears in >= 1/3 of the studies that state one).
    Round-4 compounds are also looked up under their code names (e.g. paluratide as "LUNA18").
    Last resort: ChEMBL route flags.
  - 38 doubtful or unresolved compounds were checked online; corrections and sources are in
    `route_overrides_Claude.csv`, which also holds hand-written notes (Berbamine, Oleandomycin, Utidelone,
    Primycin) and 11 round-4 compounds ("med": from the product or trial, not web-checked one by one). Per-source evidence for every compound: `ApprovedDrug_CT_2026Nov_MC_routes.csv`.
    Online lookups are cached in `route_cache/`.
- The macrocycle CSVs are UTF-8 with BOM, so Excel shows the Chinese product names correctly. Edit notes in
  `route_overrides_Claude.csv`, not in the generated CSVs, so that they survive a rebuild.
- Put MacrocycleWizard in `MacrocycleWizard_CP/` next to these scripts (it is git-ignored), or point
  `MACROCYCLEWIZARD_DIR` at a MacrocycleWizard checkout.
