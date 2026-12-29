# Changelog

All notable changes to **FigMOL** are documented in this file.
The format follows [Keep a Changelog](https://keepachangelog.com/en/1.1.0/) and [Semantic Versioning](https://semver.org/).

## [Unreleased]

### Added
- **Zero-GPL Pure-Python Publication Vector PDF & A4 Manuscript Review Sheet (`pdf_exporter.py`)**: compiles exact physical journal-width (`85 mm` / `175 mm`) layered Vector PDFs (with Illustrator `/OCProperties` named `/OCG` layers, exact Helvetica Regular & Bold AFM advance widths, `/Symbol /ToUnicode` CMap, full `cp1252` Latin-1, SVG `S/T`/compact-arc/affine-transform/elliptical-rect support, and PNG bomb / XML DTD guards) and multi-page A4 Manuscript Review Sheets (physical-scale figure + flowing caption + paginated Table S1 + paginated Δ-Diff Table S2 + full word-wrapped Methods + untruncated CLI). Includes **cohesive Obsidian Dark 3D+2D export** and a **1-click Print-Ready White override** in the Export Drawer (covering PNG, SVG, Vector PDF, A4 Sheet, and PPTX without leaving dark mode), wired across `/api/export-pdf`, `HeadlessRenderer`, CLI (`figmol render --pdf --pdf-sheet`), and the **19th MCP tool** (`export_publication_pdf`).
- **Zero-GPL Paper PDF ↔ 3D Structure Companion & Live Fact-Checker (`paper_companion.py` + `PaperCompanionPane.tsx`)**: in-memory zero-disk PDF text/CMap/`ObjStm`/2-column reading-order extractor (supporting full 6-parameter cross-stream CTM, **nested `/Subtype /Form` XObject `Do` expansion with `/Matrix` propagation & cycle/depth/expansion DoS guards**, single-pass PDF content lexer immune to literal `ET`, indirect `/Length N 0 R` resolution, iterative bounded `/Resources` & `/Pages` traversal immune to `RecursionError`, table row-major preservation, and mixed 1/2-byte CMaps) paired with native browser PDF split view, strict pairwise & distance-tolerance claim fact-checking (`distance_mismatch` gating + dual-leg WaterBridge check), sticky **Mutation & Site Quick-Action Cards** jumping straight to `StructLint` / `Developability` / `Modification Advisor`, cached automatic re-grounding across structure/assembly/chain/numbering/Undo changes, and 5 offline classic structural biology paper digests (`1M17`, `6M0J`, `5O45`, `1CWA`, `7C8V`).
- **Dry-Wet Fusion Batch Triage Workbench, CSV Injection Safety & Cross-`PYTHONHASHSEED` Determinism (`batch_triage.py`, `clustering.py`, `BatchTriageDrawer.tsx`)**: full cross-suite ingestion of `AssayLink v0.2.0` (`assay_link.json` `assaylink.figmol_sidecar.v1` + `*_wetlab_overlay.json` `assaylink.figmol_wetlab_overlay.v1` with field-level overlay/base merging, censored `kd_nm_upper_bound` preservation, normalized QC/FDR gating & `dry_pose_fail` PoseBusters suppression) and `FigDock` (`figdock.triage_sidecar.v1` + `figdock_triage_bundle.v2`), collision-safe & traversal-hardened sidecar indexing with bounded `sidecar_warnings`, modality-aware Wet-Lab Affinity / Dry-Wet Concordance / Vina sorting, `PB PASS` / `Has Assay` / Sequence & Epitope Cluster filters synced across List, Pareto, and global `J`/`K` shortcuts, dual-theme Porcelain × Obsidian styling with keyboard accessibility, hardened OWASP CSV formula-injection neutralization across all 3 CSV/TSV exporters (`batch_triage`, `engine.export_contacts_table`, `peptide_cofold` CRO CSV), 100% byte-identical outputs across `PYTHONHASHSEED`, and strict release-tag vs package-metadata version gating in `.github/workflows/release.yml`.
- **Dual-Theme Editorial UI Redesign (*Archival Laboratory Porcelain* × *Luminous Obsidian Studio*)**: unified `data-theme="light|dark"` CSS token layer, 1-click Sun/Moon theme toggle in the top header, molecular-hex `F` monogram & SVG favicon, tonal header mode tabs, detoxed Export Drawer with single Cobalt primary CTA and bespoke artifact cards, integrated floating AI Command Dock, Archival Drafting Plate welcome screen, precision 1D Sequence Ruler, frosted glass HUDs, and dark-adaptive template cards.

### Fixed
- **StructLint (`SL009`) Metal Coordination & Polar H-Bond Clash Calibration**: added physical ionic/vdW metal radii (`_METAL_VDW`) and relaxed expected polar H-bond / metal-coordination contact distances (`6M0J` rises to Grade A `96.8/100` with 0 false catalytic Zn²⁺ clashes; `1M17` drops false polar H-bond clashes to ≤3).
- **Scientific & Concurrency Hardening**: deduplicated `pDockQ2` interface pairs & added AF3 ligand PAE prefix slicing (`metrics.py`); prevented aromatic carbon double-counting in `CHPi`, added circular `IMHB` detection & `plddt_min` weak-π gating with `v5` cache key (`interactions.py`); fixed Kabat `icode` residue lookup & VH–VL mate SASA masking (`developability.py`); persisted `assembly_mode` & `diff_variant_path` inside `FigureSpec` with full `undo()`/`redo()` rollback (`engine.py` & MCP `compare_interactions`); added per-session `RLock`s across all 19 MCP tools (`mcp_server/server.py`); guarded pure-Python PDF parser against crafted `/Columns` OOM and uncompressed `/Contents` amplification attacks.
- **Exporter Polish**: portable filename-only CLI footers & word-boundary wrapping in `pdf_exporter.py` and `pptx_exporter.py`; auto-scaled camera zoom & `r = 2.18` bonds in offline HTML (`html_exporter.py`).

## [0.4.1] - 2026-12-25

### Fixed
- **3D `Δ-Diff` Rigid-Body Kabsch Alignment**: `compare_interactions()` and `StudioEngine.compare_with_variant()` now automatically compute Cα Kabsch superposition `(R, t)` and chain mapping along the shared homologous receptor chain, transform variant contact coordinates into the reference structure's coordinate frame before constructing 3D tubes, and anchor `strengthened`/`weakened`/`conserved` tubes directly to reference coordinates (eliminating >60 Å coordinate drift across independently solved or predicted structures).
- **CLI & `build_equivalent_cli()` Parity**: added `--receptor`, `--partner`, and `--ligand` options to `figmol render` (forwarded to `StudioEngine.open_structure()`), and appended `--assembly bioassembly` (plus `--ligand` when active) in `build_equivalent_cli()` so every emitted command executes cleanly with zero `No such option` errors.
- **PPTX Methods Synchronization**: `export_pptx_from_engine()` now forwards `active_diff=engine._active_diff` into `generate_methods_snippet()` so Slide 1 speaker notes and Slide 2 Methods stay aligned with Slide 3's Δ-Diff table.
- **Hermetic Test Isolation**: passed `user_templates_dir=tmp_path / "templates"` in `test_gate7` so running pytest never writes into `~/.figmol/templates/`.

### Changed
- Synchronized package, frontend (`web/package.json`), and citation versions to `0.4.1`; updated `SECURITY.md` Supported Versions (`0.4.x`) and `docs/ARCHITECTURE_AND_ACCEPTANCE.md` (`18-tool` MCP).
- Excluded `docs/assets/**` from sdist builds in `pyproject.toml` to keep source distributions lean while preserving full wheel and `twine check --strict` compliance.
- Optimized GitHub Actions `test-matrix` (`ubuntu-latest` 3.11–3.13, `windows-latest` 3.11–3.12, `macos-latest` 3.12 with `timeout-minutes: 25`) to prevent free-tier macOS runner queue starvation.

## [0.4.0] - 2026-12-25

### Added
- **3D Red-Lost / Green-Gained `Δ-Diff` Overlay + Diverging `ΔΔSASA` Surface Heatmap**: overlays WT-vs-variant differential cylindrical tubes (emerald `+Gained`, crimson `−Lost`, violet `ΔMutated`, sky `↑Stronger`, amber `↓Weaker`) and per-residue diverging `ΔΔSASA` receptor surface coloring directly on the live Mol\* WebGL2 canvas, with clickable hotspot rows, top-left active `Δ-Diff` status pill, synced SVG legend & Methods text (`/api/diff/overlay-3d`, `/api/diff/clear-3d`, MCP `compare_interactions(overlay_3d=True)`).
- **One-Click Native Editable PowerPoint (`.pptx`) Slide Deck Export**: zero-dependency pure-Python ECMA-376 OpenXML exporter (`src/figmol/compiler/pptx_exporter.py`) generating widescreen 16:9 slides (Slide 1 hero figure + KPIs + speaker notes with Methods & CLI; Slide 2 native editable `<a:tbl>` Supplementary Table S1 + Methods; Slide 3 optional Δ-Diff comparison table), wired across Web Export Drawer (`/api/export-pptx`), CLI (`figmol render --pptx`), and the **18th MCP tool** (`export_pptx_slide`).
- **One-Click Local 360° Smooth Turntable Video (`.webm`)**: in-browser `MolstarCore.recordTurntableVideo()` using `canvas.captureStream` + `MediaRecorder` rotating smoothly around the orthogonalized camera up axis (`6s / 10s`) with progress bar and exact camera pose restoration.
- **Biological Assembly (`ASU` vs `BioAssembly 1`) Toggle**: inspects crystallographic `_pdbx_struct_assembly_gen` metadata and expands symmetry oligomers on demand via `gemmi.make_assembly(..., HowToNameCopiedChain.AddNumber)` (capped safely at `≤60,000` heavy atoms) via top-bar `ASU→Bio` toggle pill, `/api/assembly`, and `--assembly bioassembly` CLI option.
- **Live Collapsible `T1_overview_inset` Overview (a) Picture-in-Picture Card**: renders Panel (a) live in the top-right corner of the 3D viewport with an exact projected dashed `Zoom (b)` rectangle and 1-click collapse/expand.
- **Modular Architecture & Frontend Code-Splitting**: extracted `nucleic_chemistry.py` and `layout_2d.py` out of `interactions.py` (450 lines slimmer, 100% backward compatible); extracted `i18n.tsx`, `ExportDrawer.tsx`, `OverviewPipCard.tsx`, `ResidueActionBar.tsx`, and `ViewportHud.tsx` out of `StudioApp.tsx`; configured Vite `manualChunks` (`vendor-molstar`, `vendor-ui`) and `React.lazy` for `StudioToolsDrawer` & `BatchTriageDrawer` (main app JS reduced from 3.79 MB monolithic bundle to 185 kB / 56 kB gzip!).

### Fixed
- **Critical Chirality Sign Fix (`_check_chirality` in `structure.py`)**: corrected inverted right-handed scalar triple-product sign (`det([N-CA, C-CA, CB-CA]) > 0` for L-amino acids, `< 0` for D-amino acids), verified against `1M17.cif` (0 false inversions; StructLint Grade B `78.8/100`) and `1CWA.cif` (`DAL1` accurately detected as `D`), guarded permanently in `test_gate9`.
- Fixed `1280×720` top-bar responsive overlap when `StudioToolsDrawer` or `BioAsm` pill is shown, centered status toast relative to active canvas to avoid touching `OverviewPipCard`, shortened `RING:...` pill labels and enabled responsive SVG scaling inside `StudioToolsDrawer`, deferred `URL.revokeObjectURL` cleanly, and removed a local machine path comment in `packaging/license_ci_policy.json`.

## [0.3.0] - 2026-12-25

### Added
- **Multi-chain Antibody Fab (H+L), PROTAC Ternary, Protein–DNA/RNA & Context Chain Rendering**: full N-terminal variable-domain CDR detection across Fab VH/VL, scFv, and VHH with **clickable CDR1/2/3 chips** in the 1D sequence strip that fly the 3D camera directly onto each loop (`focusResidueRange`); proximity-verified smart default pairing (`receptor_chains` / `partner_chains`) automatically pairs Fab H+L vs Antigen, multi-receptor PROTAC pockets (E3 + Target), and base-paired dsDNA/RNA strands while keeping all remaining context chains visible in 3D.
- **Visual Studio Redesign & ChimeraX / PyMOL 3 / Maestro UX Upgrades**:
  - **2-column visual schematic template cards (`T1–T8`)** with inline SVG layout previews and a top **Keep Current Camera** lock toggle.
  - **Cohesive Dark-Canvas 3D + 2D Split Mode**: switching to `#0F172A` automatically adapts `Interactive2DPanel` (ligands, cyclic peptides, and PAE matrices) to a luminous dark-slate `#0B1220` theme.
  - **PyMOL 3 Visual Scene Bookmarks Popover** anchored to the bottom-left HUD (`Scenes (N)`): thumbnail cards, inline rename, `↻ Update to current view`, 1-click fly-to, delete, and YAML recipe persistence.
  - **Weightless Residue Micro-Action Capsule**: clicking any residue in 3D, 2D, or 1D opens a single-line floating pill (`Focus · Sticks · Label · Mod Advisor · Measure`) without hijacking drawers.
  - **Live 3D Atom Hover HUD** (with live measure-distance preview), **ChimeraX 4-preset Lighting Bar** (`Soft AO / Studio / Flat / Goodsell`) + silhouette width slider, **3D/2D synced interaction toggles**, **PyMOL-style per-chain focus & role badges**, **`?` Mouse & Keyboard Cheat-Sheet**, **ChimeraX-style Action History Log** with 1-click jump, **1-click PyMOL (`.pml`) & ChimeraX (`.cxc`) script export**, **100% EN/ZH bilingual UI** (including English template descriptions `description_en`), 2D zoom/pan + cyclic peptide IMHB/bridge arcs, and `↑/↓` NL command history.
- **Manual 3D camera pose preservation**: hand-orbited viewpoints survive every surface/opacity/color/selection/measurement edit, while opening a new structure (via UI, Triage `J/K`, CLI, or MCP/WebSocket) cleanly auto-reframes via `sha256` detection.
- **Supplementary Table S1 export** of all detected interface contacts as CSV / TSV / Markdown via `figmol contacts`, `/api/interactions/table`, MCP `export_contacts_table`, and 1-click Copy-Markdown / Download-CSV in the UI.
- **Two new scientific surface colorings**: `surface_interface` (binding-footprint ΔSASA hot-patch on a porcelain surface) and `surface_bfactor` (B-factor flexibility / pLDDT).
- **In-app receptor / partner / duplicate ligand copy switcher** in the Science drawer (with `partner_auth_seq` & `partner_icode` disambiguation and automatic role swapping) plus **1-click `Superpose` onto active complex** and error reporting in `BatchTriageDrawer`.
- **Viewport ergonomics**: floating quick-viewpoint HUD (Pocket Focus · Overview · Orthographic · Measure · Copy PNG · Save Scene), one-click 2× HD screenshot to clipboard, live camera-exact 3D scale bar (`camera.getPixelSize`), natural-language quick-prompt chips, and `R` / `F` / `M` / `Esc` / `?` / `Ctrl+Shift+C` shortcuts.

### Fixed & Changed
- **Stress-tested 121/121 PASS across real RCSB PDB structures** (18 Fab antibodies, 18 nanobodies, 20 small-molecule drugs, 14 covalent/metal/cofactor, 18 cyclic/stapled/linear peptides, 15 PPI/PROTAC/TCR-pMHC, 9 DNA/RNA/CRISPR/glycoproteins, 9 NMR/monomer edge cases) in both backend and live Chromium/Edge WebGL2 interactive browser testing, plus 21/21 automated gate tests (including `test_gate7` & `test_gate8`).
- Fixed `IndexError` 2D layout crash on metal-containing ligands (`HEM`, `1A3N`, `4HHB`, `3LN1`), cofactor self-clashes (`GDP`/`ADP`/`BTN`), same-chain intra-receptor disulfide `CovalentBridge` leaks, covalent warhead 1–3 false steric clashes, heavy-atom `rdDetermineBonds` cyclotriyne hallucinations, empty-report cache LRU eviction, safe DOM table construction in offline HTML exports (zero `innerHTML` interpolation), and `safe_child_path` enforcement across MCP disk exports.
- Fixed inverted Mol\* v5.14 Slab Clipping direction & reload persistence, stripped hijacking Mol\* `FocusLoci`/`CameraControls` behaviors, added `Bond.Loci` picking, switched to temporal MSAA + `_imagePass` VRAM release, fixed `mvs.metadata.timestamp` cache busting & 60fps commit-on-release sliders, fixed 2D/3D badge & label AABB overlap (`0/121`), fixed behind-camera ghost labels, fixed 600 DPI & `T1_overview_inset` Panel (a) composite export parity, fixed passive wheel & pan capture in 2D SVG, and sped up giant-complex Shrake–Rupley ΔSASA by 4–20×.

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
