# Benchmark & Example Structures Attribution

The files in `benchmarks/` are used for automated scientific regression tests and visual examples.

## 1. Public Experimental Structures (RCSB PDB / wwPDB)

Macromolecular coordinate data in the Worldwide Protein Data Bank (wwPDB / RCSB PDB) are made available under the **CC0 1.0 Universal (Public Domain Dedication)** license (https://www.rcsb.org/pages/usage-policy). Original structural biology publications are cited below:

| File | PDB ID | System | Primary Reference |
| :--- | :---: | :--- | :--- |
| `1M17.cif` | **1M17** | EGFR tyrosine kinase domain in complex with Erlotinib (`AQ4`) | Stamos J., Sliwkowski M.X., Eigenbrot C., *J. Biol. Chem.* **277**, 46265–46272 (2002). DOI: `10.1074/jbc.M207135200` |
| `5O45.cif` | **5O45** | Human PD-L1 in complex with macrocyclic thioether peptide inhibitor (Peptide-57) | Magiera-Mularz K. et al., *Angew. Chem. Int. Ed.* **56**, 13732–13735 (2017). DOI: `10.1002/anie.201707707` |
| `1CWA.cif` | **1CWA** | Cyclophilin A in complex with Cyclosporin A | Mikol V. et al., *J. Mol. Biol.* **234**, 1119–1130 (1993). DOI: `10.1006/jmbi.1993.1664` |
| `6M0J.cif` | **6M0J** | SARS-CoV-2 Spike RBD bound to human ACE2 | Lan J. et al., *Nature* **581**, 215–220 (2020). DOI: `10.1038/s41586-020-2180-5` |
| `7C8V.cif` | **7C8V** | SARS-CoV-2 Spike RBD bound to synthetic nanobody (Sybody SR4) | Li T. et al., *Nat. Commun.* **12**, 4635 (2021). DOI: `10.1038/s41467-021-24905-z` |

## 2. Synthetic Test Fixtures (Clearly Marked — NOT Actual Experimental or Model Predictions)

The following two files are **synthetic software test fixtures** constructed deterministically from public PDB **5O45** coordinates strictly to unit-test software features:

| File | Construction & Purpose |
| :--- | :--- |
| `synthetic_predicted_demo.cif` & `synthetic_predicted_demo_confidence.json` | **Synthetic AI-confidence fixture**: Atomic coordinates are copied verbatim from public PDB **5O45** (waters removed), with synthetic per-residue B-factors assigned across all 4 AlphaFold/Boltz pLDDT bands (`<50`, `50–70`, `70–90`, `>90`) and a synthetic symmetric zero-diagonal PAE matrix JSON. **This is NOT an actual Boltz-2 or AlphaFold 3 prediction** and must not be cited as a computational prediction result. |
| `synthetic_missing_conn_cyclic.cif` | **Synthetic cyclic-repair stress fixture**: Derived verbatim from public PDB **5O45** with `_struct_conn` records intentionally stripped to simulate unannotated macrocycle outputs and verify geometric closure detection (`PHE1.N–CCS13.CE`). |
