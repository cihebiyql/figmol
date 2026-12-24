# Changelog

All notable changes to **FigMOL** are documented in this file.
The format follows [Keep a Changelog](https://keepachangelog.com/en/1.1.0/) and [Semantic Versioning](https://semver.org/).

## [0.2.1] - 2026-12-24

### Fixed & Changed
- Enabled SwiftShader software WebGL2 (`--use-angle=swiftshader`, `--enable-unsafe-swiftshader`) on GPU-less headless Linux servers and CI runners so `figmol render` works reliably out-of-the-box on Ubuntu/HPC/Docker without a physical GPU.
- Streamlined distribution strictly to Python (`pip install figmol` / `uvx figmol`) and GitHub Releases; removed unused npm launcher wrapper.

## [0.2.0] - 2026-12-24

### Added
- **v2 Scientific Interaction & Quantification Engine**:
  - PDB CCD (`_chem_comp_bond` / local cache + built-in heterocycle rules) & RDKit `rdDetermineBonds` chemistry typing: accurately types 5-membered heteroaromatic `-NH-` donors, sulfonyl `S=O`, phosphoryl `P=O`, cyano `-C≡N`, ligand/ncAA formal charges, and protein N-termini.
  - Hybridization-aware lone-pair cone geometry (ported from Mol\* MIT geometry principles) + Baker–Hubbard explicit-H geometry when hydrogens are present, with separate `donor_angle_deg` / `acceptor_angle_deg` and `ambiguous_flip` tagging for Asn/Gln/His sidechains.
  - True apolar hydrophobic filtering + vectorized **Shrake–Rupley `ΔSASA`** (total & apolar buried surface area in Å²), **Dunbrack 2025 `ipSAE`**, **LIS**, and **`pDockQ2`** computed locally from PAE matrices.
  - Full **`altloc`** primary-conformer deduplication, `(chain, auth_seq, icode)` 3-tuple antibody Kabat/Chothia numbering support, **`Metal`** coordination detection + receptor cofactor inclusion, asymmetric halogen σ-hole (`C–X···A ≥ 140°`), bifurcated water bridges with angle gating, **CH–π / S–π / Amide–π**, unannotated covalent warhead detection, and single-structure Bondi vdW steric clash gating.
  - **Cyclic Peptide Permeability Radar**: quantifies solvent-exposed backbone `-NH-` donors unshielded by IMHB or target H-bonds and prioritizes N-methylation sites.
  - **Antibody IMGT CDR1/2/3** conserved-anchor auto-detection.
- **Batch Pose Triage & 2D IFP Heatmap**: `figmol triage <folder>`, `/api/batch/triage`, MCP `triage_folder`, and interactive Triage Drawer with `J`/`K` keyboard flipping, starring, CSV export, and publication pure-vector IFP Heatmap SVG.
- **Single-File Offline Interactive HTML Share Export**: `figmol render --html`, `/api/export-html`, MCP `export_interactive_html`, and Web 1-click export producing a ~40 KB zero-CDN rotatable 3D + 2D vector HTML file.
- **Publication Visual & UX Overhaul**:
  - Isotropic ACS 2D ligand hexagons with circular aromatic rings, IUPAC formula labels (`OH`, `NH`, `NH₂`, `O⁻`), medicinal-chemistry spoked arcs for hydrophobic burial, 2-layer zero-line-piercing distance/H₂O badges, block-averaged PAE heatmap with colorbar & chain dividers, sleek cyclic sticks without covalent distance clutter, and haloed `a`/`b` panel letters.
  - Interactive 1D Sequence + ΔSASA + pLDDT + CDR + Exposed-NH Strip, draggable 3D/2D split divider, clickable 2D legend filter pills, Web 1-click complete `a+b` composite PNG export, and bilingual `中文 / EN` UI toggle.

## [0.1.0] - 2026-12-24

### Added
- Declarative `FigureSpec` Pydantic v2 IR with atomic `SpecPatch`, O(1) `SpecHistory` Undo/Redo, and reusable YAML `TemplateRecipe` save/replay.
- 8 built-in publication figure templates (`T1`–`T8`): Overview + Inset (`T1`), 3D Pocket + 2D Vector SVG (`T2`), Surface Formal Charge / Hydrophobicity (`T3`), Epitope Superposition & Bondi vdW Clash (`T4`), AF3/Boltz pLDDT + Validated PAE (`T5`), Cyclic Peptide Closure & IMHB (`T6`), Matte Goodsell Illustrative (`T7`), and 85 mm Single-Column Pocket (`T8`).
- Co-registered publication export bundle (`composite.png`, transparent `3d.png`, editable Arial/Helvetica `annotations.svg`, `recipe.yaml`, `state.mvsj`, `methods.txt`, `provenance.json`) with strict DPI synchronization.
- Minimalist React 19 + Mol\* v5.14 static UI and session-isolated MCP server (`stdio` / Streamable HTTP) for WorkBuddy, Claude Code, Claude Desktop, and Cursor.
