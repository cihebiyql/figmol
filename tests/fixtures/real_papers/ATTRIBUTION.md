# Real-Paper End-to-End Test Fixtures Attribution & Licensing

This directory contains compact, open-licensed real-world scientific paper PDF page excerpts paired with their own matching experimental crystal structures from the RCSB Protein Data Bank, used strictly for automated end-to-end verification tests (`tests/test_real_paper_positive_e2e.py`).

## 1. Open-Access Scientific Papers (CC-BY 4.0)

Both papers are published under the **Creative Commons Attribution 4.0 International License (CC-BY 4.0)** (`https://creativecommons.org/licenses/by/4.0/`), which permits reproduction, adaptation, and redistribution in any medium or format with attribution and indication of changes.

| Fixture File | Citation & DOI / PMCID | License | Modifications for Compact Test Storage |
| :--- | :--- | :---: | :--- |
| `PMC6557486_excerpt_p1_6_15.pdf` | Shi K., Cho S., Aukema K.G., Lee T., Bera A.K., Seffernick J.L., Wackett L.P., Aihara H. *Crystal structures of Moorella thermoacetica cyanuric acid hydrolase reveal conformational flexibility and asymmetry important for catalysis.* **PLOS ONE** 14(6): e0216979 (2019). DOI: `10.1371/journal.pone.0216979` · PMCID: `PMC6557486` | **CC-BY 4.0** (`© 2019 Shi et al.`) | Selected pages 1, 6, and 15 extracted verbatim from the publisher CC-BY 4.0 PDF with raster figure images removed; all vector text streams, fonts, ToUnicode CMaps, and layout coordinates remain verbatim unmodified. |
| `PMC12120022_excerpt_p1_3_4_11.pdf` | Rowland C.E., Newman H., Martin T.T., Dods R., Bournakas N., Wagstaff J.M. et al. *Discovery and chemical optimisation of a potent, Bi-cyclic antimicrobial inhibitor of Escherichia coli PBP3.* **Communications Biology** 8, 819 (2025). DOI: `10.1038/s42003-025-08246-x` · PMCID: `PMC12120022` | **CC-BY 4.0** (`© The Author(s) 2025`) | Selected pages 1, 3, 4, and 11 extracted verbatim from the publisher double-column CC-BY 4.0 PDF with raster figure images removed; all vector text streams, fonts, ToUnicode CMaps, and layout coordinates remain verbatim unmodified. |

## 2. Experimental Crystal Structures (RCSB PDB / wwPDB — CC0 1.0)

Macromolecular coordinate files from the Worldwide Protein Data Bank (wwPDB / RCSB PDB) are dedicated to the public domain under **CC0 1.0 Universal** (`https://www.rcsb.org/pages/usage-policy`). Files are stored gzip-compressed (`*.cif.gz`) without altering a single byte of the underlying RCSB mmCIF coordinate data.

| Fixture File | PDB ID | System | Uncompressed SHA-256 |
| :--- | :---: | :--- | :--- |
| `6BUR.cif.gz` | **6BUR** | *Moorella thermoacetica* cyanuric acid hydrolase complexed with barbituric acid (`BR8`) | `08af2ad3557d54b6c567d2e1a7c60cd74a9c730add40c96e5bd994e7f761f733` |
| `8RTZ.cif.gz` | **8RTZ** | *E. coli* penicillin-binding protein 3 (`PBP3`) in complex with bicyclic peptide inhibitor (`1.5 Å`) | `01cbceef0704aa12897e3c06b09a1dedafc3596f4044e29f999d3bae745fe42d` |
