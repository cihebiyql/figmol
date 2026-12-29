# FigMOL

[![License: MIT](https://img.shields.io/badge/License-MIT-blue.svg)](LICENSE)
[![CI](https://github.com/cihebiyql/figmol/actions/workflows/ci.yml/badge.svg)](https://github.com/cihebiyql/figmol/actions/workflows/ci.yml)
[![Python 3.11+](https://img.shields.io/badge/Python-3.11%2B-3776AB.svg)](https://www.python.org/)
[![PyPI](https://img.shields.io/badge/PyPI-figmol%20v0.4.1-3776AB.svg)](https://pypi.org/project/figmol/)
[![Static Showcase](https://img.shields.io/badge/GitHub%20Pages-Static%20Showcase-164E87.svg)](https://cihebiyql.github.io/figmol/)
[![MCP 19 Tools](https://img.shields.io/badge/MCP-19%20Tools%20%7C%20WorkBuddy%20%7C%20Claude%20%7C%20Cursor-0EA5E9.svg)](https://modelcontextprotocol.io/)
[![Local First](https://img.shields.io/badge/Privacy-100%25%20Local--First%20127.0.0.1-10B981.svg)](SECURITY.md)

**FigMOL** is an open-source, MIT-licensed, **local-first structural biology visualization and publication-figure workbench** built on **Mol\* v5.14 WebGL2** and **MolViewSpec (MVS) v1.8**. It combines an interactive dual-theme (*Archival Laboratory Porcelain* × *Luminous Obsidian*) local web/desktop Studio, co-registered **3D + 2D editable vector interaction diagrams**, **zero-GPL Vector PDF & A4 Manuscript Review Sheet export**, an in-memory **Paper PDF ↔ 3D Structure Companion & Claim Fact-Checker**, **3D red-lost/green-gained `Δ-Diff` + `ΔΔSASA` overlays**, **AlphaFold 3 / Boltz-2 dry-wet batch pose triage (`ipSAE` / `pDockQ2` / `ΔSASA`)**, a zero-GPL **StructLint / Developability / Peptide-to-CoFold** workbench, **editable PowerPoint (`.pptx`) & 360° turntable (`.webm`) export**, and a **19-tool Model Context Protocol (MCP) server**—while keeping unpublished structures and uploaded PDFs strictly local on `127.0.0.1`.

> **中文简介**：**FigMOL** 是一款开源（MIT）、本地优先的结构生物学可视化与论文出图工作台（基于 Mol\* v5.14 WebGL2 与 MolViewSpec v1.8）。核心能力覆盖：瓷白（Porcelain）× 曜石黑（Obsidian）双主题本地工作台、8 套期刊论文母版（`T1`–`T8`）、3D + 2D 联动矢量互作图、纯 Python 零 GPL 期刊矢量 PDF 与 A4 审稿单导出、内存级**论文 PDF ↔ 3D 伴读与论断核验**（支持成熟蛋白/临床突变编号偏移自动对齐）、3D 红减绿增 `Δ-Diff` 差分与 `ΔΔSASA` 热图、`ASU / BioAssembly 1` 一键切换、可编辑 `.pptx` 与 360° `.webm` 导出、干湿融合批量分诊选片台（`ipSAE` / `pDockQ2` / `ΔSASA` 与分层干湿一致率）、零 GPL 科学工具箱（StructLint / Developability / Peptide-to-CoFold）以及 **19 工具标准 MCP 服务**。

> **Version, Showcase & Local Computation Status / 版本、静态展示页与本地计算说明**
> - **GitHub Pages Static Interactive Showcase / 公开静态交互展示页**: **[`https://cihebiyql.github.io/figmol/`](https://cihebiyql.github.io/figmol/)** — browse 5 verified interactive views, structured outputs, 19-tool MCP reference, and copyable local commands. **Strictly a static showcase (no cloud backend)**: full 3D WebGL2 rendering, 2D vector synthesis, Paper PDF extraction, and MCP server execution run locally on `127.0.0.1` by design.
> - **Source Tree (`0.5.0` on `main`)**: includes Paper PDF ↔ 3D Companion & claim-verification hardening, Zero-GPL Vector PDF / A4 Manuscript Review Sheet, 19th MCP tool `export_publication_pdf`, dual-theme Porcelain × Obsidian UI, and dry-wet potency policy (build from source below).
> - **PyPI Package (`v0.4.1`)**: PyPI currently remains on **`v0.4.1`** (`pip install figmol` / `uvx figmol`, 18 MCP tools); `v0.5.0` is **not published to PyPI yet**. See [`docs/GEO_AND_RELEASE_CHECKLIST.md`](docs/GEO_AND_RELEASE_CHECKLIST.md) for release tracking.

---

## What You Can See & How to Try (你能看到什么 / 如何试用)

| Mode | Current Availability | What You Can Access | Entry Point |
| :--- | :---: | :--- | :--- |
| **GitHub Pages Static Interactive Showcase** | **Public static page** | Interactive 5-scene screenshot viewer (with full-res Lightbox), verified metrics, 19-tool MCP/CLI quick reference, 4-suite interlinks, and copyable commands *(static page only — no cloud backend)* | [`https://cihebiyql.github.io/figmol/`](https://cihebiyql.github.io/figmol/) |
| **Local Interactive Studio (`0.5.0` from GitHub `main`)** | **Build from source** | Full local web/desktop Studio UI (3D WebGL2 + 2D vector map, `T1`–`T8`, PAE heatmap, Paper Companion, Batch Triage, Export Drawer, Obsidian dark mode), local HTTP API, CLI, and 19-tool MCP server | `figmol open benchmarks/1M17.cif --offline` → `http://127.0.0.1:8765` |
| **Published PyPI Wheel (`v0.4.1`)** | **Available now on PyPI** | Released `v0.4.1` Studio UI, `T1`–`T8`, Kabsch 3D `Δ-Diff`, BioAssembly 1, editable `.pptx`, 360° `.webm`, Batch Triage, and 18-tool MCP server *(PyPI not yet updated to `0.5.0`)* | `pip install figmol` or `uvx figmol open 1M17` |

### Try the Local Studio (`0.5.0` Source Build vs. PyPI `v0.4.1`)

> **Important Version Note**: PyPI (`pip install figmol` / `uvx figmol`) currently serves **`v0.4.1`** (18 MCP tools). To run the full **`0.5.0`** feature set (Paper PDF ↔ 3D Companion, Zero-GPL Vector PDF / A4 Review Sheet, 19-tool MCP server, and Porcelain × Obsidian Studio), build from GitHub `main` using the PowerShell 5.1-compatible commands below (no `&&`).

1. **Clone, build the frontend (`web/` → `src/figmol/static_ui/`), and install the Python package** (Windows PowerShell 5.1 & POSIX compatible):
   ```powershell
   git clone https://github.com/cihebiyql/figmol.git
   Set-Location figmol
   Push-Location web
   npm ci
   npm run build
   Pop-Location
   pip install -e ".[dev]"
   ```
2. **Launch the local Studio server and browser UI** (binds strictly to `127.0.0.1:8765`, auto-opens your default browser; add `--no-browser` to open `http://127.0.0.1:8765` manually, or `--app` for a frameless Chrome/Edge window):
   ```powershell
   # Air-gapped local demo using the bundled CC0 EGFR-Erlotinib benchmark (1M17)
   figmol open benchmarks/1M17.cif --template T2_pocket_2d_split --offline

   # Or start on a custom port without auto-launching a browser
   figmol open benchmarks/1M17.cif --port 8765 --no-browser --offline
   ```
3. **Browser, API, and MCP entry points**:
   - **Frontend UI (Browser)**: `http://127.0.0.1:8765` (built from `web/index.html` + `web/src/` into `src/figmol/static_ui/`; static metadata also served at `/robots.txt` and `/sitemap.xml`)
   - **Local HTTP Health & API**: `GET http://127.0.0.1:8765/api/health` (public health check); all `/api/*` data/mutation routes and `/ws` require the per-process `X-FigMOL-Token` injected into `/`
   - **19-Tool MCP Server**: `figmol mcp serve` (or `figmol-mcp`, default `stdio` transport; print config with `figmol mcp snippet`)

---

## Visual Showcase

All screenshots below are real captures from the running local FigMOL build (stored in [`docs/assets/`](docs/assets/)). Exact filenames, pixel dimensions, file sizes, and reproducible capture commands are documented in [`docs/SHOWCASE.md`](docs/SHOWCASE.md).

### Live Local Studio Views (`0.5.0` Source)

| Main Studio UI — 3D Structure + 2D Vector Map (`1M17`, Porcelain) | `T5` AI Confidence (pLDDT) + Interactive 2D PAE Matrix *(synthetic test fixture)* |
| :---: | :---: |
| ![FigMOL Main Studio UI showing 3D EGFR 1M17 pocket, 2D vector interaction map, and 1D sequence strip](docs/assets/demo_v05_main_3d_2d.png) | ![FigMOL T5 AI confidence pLDDT 3D structure and 2D PAE matrix heatmap on synthetic_predicted_demo fixture](docs/assets/demo_v05_t5_pae.png) |

| Paper PDF ↔ 3D Companion & Live Claim Verification (`1M17`) | Dry-Wet Batch Triage Workbench (`选片台`, scanning `benchmarks/`) |
| :---: | :---: |
| ![FigMOL Paper PDF Companion verifying EGFR 1M17 residue mentions and interaction claims alongside 3D structure](docs/assets/demo_v05_paper_companion.png) | ![FigMOL Batch Triage drawer ranking structures in benchmarks with Pareto, cluster, and potency policy status](docs/assets/demo_v05_batch_triage.png) |

| Luminous Obsidian Dark Studio + Publication Export Drawer (`1M17`) | 3D Red-Lost / Green-Gained `Δ-Diff` Overlay + `ΔΔSASA` Heatmap |
| :---: | :---: |
| ![FigMOL Luminous Obsidian dark studio with Export Drawer for PNG, SVG, Vector PDF, A4 Sheet, PPTX, WebM, and HTML](docs/assets/demo_v05_export_obsidian.png) | ![FigMOL 3D Delta-Diff Red Lost Green Gained Contact Tubes and Delta-Delta SASA Surface Heatmap](docs/assets/showcase_v04_diff3d.png) |

### Publication Figure Outputs & Specialized Modes

| *J. Med. Chem.* 3D Pocket + ACS 2D Vector Map (`T2`, `1M17`) | Macrocyclic Peptide Closure & IMHB (`T6`, `5O45`) |
| :---: | :---: |
| ![FigMOL T2 EGFR Erlotinib 3D and 2D Vector Interaction Diagram](docs/assets/preview_t2_1m17.png) | ![FigMOL T6 PD-L1 Cyclic Peptide Macrocycle and IMHB](docs/assets/preview_t6_cyclic.png) |

| *Nature*-Style ΔSASA Binding Footprint Surface (`6M0J` RBD–ACE2) | Multi-Chain Fab Antibody (`1N8Z` Trastuzumab H+L) + Clickable CDRs |
| :---: | :---: |
| ![FigMOL Binding Epitope Footprint Delta SASA Surface on SARS-CoV-2 RBD ACE2](docs/assets/preview_v03_footprint_6m0j.png) | ![FigMOL Multi-Chain Fab Antibody Trastuzumab H and L with HER2 and Clickable CDRs](docs/assets/preview_v03_antibody_1n8z.png) |

| Crystallographic `ASU → BioAssembly 1` Homodimer + Live `T1` Overview PiP | 2-Column Visual Publication Templates & Bilingual EN/ZH UI |
| :---: | :---: |
| ![FigMOL BioAssembly 1 Homodimer Expansion on SARS-CoV-2 Mpro 5R84 with Live T1 Overview PiP](docs/assets/showcase_v04_bioassembly_pip.png) | ![FigMOL Visual Schematic Publication Templates T1 to T8 and Bilingual English UI](docs/assets/preview_v03_templates_en.png) |

> **Fixture Disclosure**: `demo_v05_t5_pae.png` uses `benchmarks/synthetic_predicted_demo.cif` and `benchmarks/synthetic_predicted_demo_confidence.json`, which are deterministic software test fixtures derived from public PDB `5O45` coordinates (not an actual AlphaFold 3 or Boltz-2 prediction; see [`benchmarks/ATTRIBUTION.md`](benchmarks/ATTRIBUTION.md)).

---

## Why FigMOL? Comparison with PyMOL, ChimeraX, Mol\* & LigPlot+

| Capability | **FigMOL** | **PyMOL (OSS / Incentive)** | **UCSF ChimeraX** | **Raw Mol\*** | **LigPlot+** |
| :--- | :---: | :---: | :---: | :---: | :---: |
| **License & Commercial Use** | **MIT (Free & Commercial)** | BSD / Paid Subscription | Academic Free / Paid Commercial | MIT | Academic Only |
| **Zero-Cloud Local Privacy (`127.0.0.1`)** | **Yes (+ `--offline` mode)** | Yes | Yes | Web / Local | Yes |
| **300/600 DPI 3D PNG + Editable SVG + Exact-mm Vector PDF / A4 Sheet** | **Yes (`0.5.0`, Zero-GPL)** | Raster PNG only | Raster PNG only | Raster PNG | 2D PostScript only |
| **Paper PDF ↔ 3D Live Fact-Checker & Numbering-Offset Detector** | **Built-in (`0.5.0`, In-Memory)** | No | No | No | No |
| **Synced 3D + ACS 2D Interaction Diagram** | **Yes (RDKit + Spoked Arcs)** | No (needs 3rd-party tools) | No | 3D only | 2D only |
| **AI Agent Native CLI + 19-Tool MCP Server** | **Yes (Declarative YAML/MVS)** | Community wrappers only | Community wrappers | Minimal | No |
| **3D `Δ-Diff` (Red-Lost / Green-Gained) + Editable `.pptx` + 360° Video** | **Built-in (Zero-Dep Local)** | Manual scripting | Movie command only | No | No |
| **AF3 / Boltz-2 Batch Triage (`ipSAE`, `pDockQ2`, `ΔSASA`, IFP)** | **Built-in (`figmol triage`)** | Manual scripting | Manual scripting | Single structure | No |
| **Cyclic Peptide Closure Auto-Repair & Exposed-NH Radar** | **Built-in (`T6` + Radar)** | Broken macrocycle ribbons | Partial | Partial | No |
| **Single-File Offline Interactive HTML Share** | **Yes (~44 KB, zero CDN)** | `.pse` binary (needs install) | `.cxs` binary | State JSON | No |
| **Infinite Undo / Redo (`Ctrl+Z`)** | **Yes (Immutable IR Stack)** | Limited / Unstable | Partial | Partial | No |
| **Cryo-EM Density Fitting / Long MD Trajectories** | Escape hatch (`.cxc`/`.pml`) | Partial | **Best-in-class** | Viewer only | No |

> **Honest Scope**: FigMOL is purpose-built for **structural biology publication figures, AI protein/peptide design triage, medicinal chemistry pocket analysis, paper-to-structure verification, and AI-agent automation**. For Cryo-EM map refinement or molecular dynamics trajectory physics, use UCSF ChimeraX / Coot / VMD—FigMOL exports `.cxc` and `.pml` escape-hatch scripts for interoperability.

---

## Core Capabilities

### 1. Publication-Grade Templates (`T1`–`T8`) & Direct Surface Controls
- **8 Built-in Journal Templates**:
  - `T1_overview_inset` — *Nature/Cell* Fig 2a–b dual-panel overview + synced dashed zoom box & live corner PiP
  - `T2_pocket_2d_split` — *J. Med. Chem.* 3D translucent pocket + isotropic ACS 2D vector diagram with IUPAC labels, hydrophobic spoked arcs, and water-bridge `d1/d2`
  - `T3_surface_physicochem` — Formal charge (red acidic / white neutral / blue basic) or Kyte–Doolittle hydrophobicity molecular/Gaussian surface
  - `T4_epitope_superposition` — Shared-receptor Cα `align` superposition + RMSD + Bondi vdW (`>0.40 Å`) steric clash quantification & shared epitope chips
  - `T5_ai_confidence_pae` — Standard 4-band AF3/Boltz pLDDT + block-averaged vector PAE heatmap with colorbar, chain dividers, and auto-computed `ipSAE` / `pDockQ2`
  - `T6_cyclic_modification` — Macrocycle closure highlight (auto-repairs missing `_struct_conn` in internal cache copy), intramolecular H-bonds (IMHB), and cyclic peptide exposed-NH permeability radar
  - `T7_goodsell_illustrative` — Matte flat-shaded Goodsell spacefill + Multi-Scale SSAO + ink contour outlines
  - `T8_pocket_single_col` — 85 × 72 mm *Nature* single-column pocket close-up (300/600 DPI)
- **Interactive Controls & Ergonomics**:
  - 8 receptor surface modes (`Cartoon`, `Cartoon+Surface`, `Solid Surface`, `Charge Surface`, `Hydrophobic Surface`, `Interface Footprint` ΔSASA hot-patch, `B-factor / pLDDT`, `Spacefill`), `Molecular`/`Gaussian` toggle, 4 lighting presets (`Soft AO / Studio / Flat / Goodsell`), live slab clipping, depth fog, orthographic/perspective projection, `ASU ↔ BioAssembly 1` toggle, dual-theme *Porcelain* × *Obsidian* UI, and EN/ZH bilingual toggle.
  - Automatic multi-chain Fab (`H+L`) antibody + clickable `CDR1/2/3` loop focus, PROTAC ternary complex pairing, protein–dsDNA/RNA grouping, free 2-point 3D distance measurement (`M`), `within R Å` selection manager, visual scene bookmarks persisted in YAML, manual camera pose preservation, and 1D synchronized sequence strip.

### 2. Commercial-Safe (Zero-GPL) Interaction & Quantification Engine
- **Altloc-deduplicated & antibody `icode`-aware**: selects primary conformers per `(chain, auth_seq, icode)` (Kabat/Chothia `100A/100B` safe).
- **Chemical Topology**: reads embedded mmCIF `_chem_comp_bond` / optional CCD cache + RDKit `rdDetermineBonds` perception.
- **Hybridization Lone-Pair Cones & Explicit H**: Baker–Hubbard geometry (`H···A ≤ 2.6 Å`, `D–H···A ≥ 120°`) when explicit hydrogens are present; Mol\*-style hybridization lone-pair cone geometry with separate `donor_angle_deg`/`acceptor_angle_deg` and transparent `ambiguous_flip` flagging on Asn/Gln/His when H-free.
- **Full Non-Covalent Spectrum**: charged-group centroid salt bridges (His neutral at pH 7.4 default), metal coordination (`Zn/Mg/Ca/Fe/Mn/Cu/Ni/Co`), asymmetric halogen σ-hole (`C–X···A ≥ 140°`), bifurcated water bridges (`72°–155°`), π–π stacking, cation–π, CH–π, S–π, amide–π, unannotated covalent warheads, and single-structure Bondi vdW steric clash gating.
- **Physical Quantitative Metrics**: Vectorized Shrake–Rupley `ΔSASA` (1.4 Å probe, total & apolar buried Å²), Dunbrack 2025 `ipSAE`, `LIS`, `pDockQ2`, conserved-anchor antibody `CDR1/2/3`, and cyclic peptide exposed-NH permeability radar.

### 3. Dry-Wet Batch Triage, Paper Companion, Studio Workbench & Exports
- **Dry-Wet Batch Pose Triage (`figmol triage`)**: scans Boltz-2 / AlphaFold 3 / BindCraft / RFdiffusion / experimental folders; ranks by `ipSAE` / `pDockQ2` / `ΔSASA` / hotspot `anchor_hits` / clashes; clusters by sequence & epitope; ingests optional `AssayLink` / `FigDock` sidecars with explicit `Kd`/`Ki` threshold provenance, Cheng–Prusoff IC50 conversion gating, undeclared-by-default EC50 discipline, and dry-evidence stratification (never pooling Vina / `ipSAE` / `ipTM` / composite; see [`docs/WET_LAB_POTENCY_POLICY.md`](docs/WET_LAB_POTENCY_POLICY.md)).
- **Paper PDF ↔ 3D Companion (`0.5.0` candidate)**: drops local paper PDFs strictly in RAM (never written to disk) or opens 5 bundled classic structural biology paper digests (`1M17`, `6M0J`, `5O45`, `1CWA`, `7C8V`), extracts PDB IDs / residue mentions / clinical mutations (with consensus numbering-offset alignment such as EGFR `T790M → Thr766 Δ-24`), and checks stated residue-pair contacts against the active 3D structure while keeping direct residue bonds distinct from water-mediated paths and respecting scope/negation/pending-confirmation safeguards.
- **Zero-GPL Studio Workbench**:
  - `StructLint` & `StructFixer` (`figmol lint` / `figmol fix`): SARIF v2.1.0 hygiene audit (clashes, Ramachandran, right-handed CORN-rule L/D chirality, altlocs, backbone breaks) with deterministic cleanup.
  - `Δ-Diff` (`figmol diff`): Kabsch-aligned 3D/2D differential contacts (`+Gained`, `−Lost`, `ΔMutated`, `↑Stronger`, `↓Weaker`) + diverging `ΔΔSASA` surface heatmap.
  - Green-Light Developability (`figmol developability`): Static SASA + TAP PSH/PPC/PNC patches + PTM liability scan (patented SAP `US9922164B2` explicitly avoided).
  - Peptide-to-CoFold Compiler (`figmol peptide-compile`): compiles modified/cyclic peptides to Boltz-2 YAML, Protenix-v1 JSON, AF3 JSON, HELM, BILN, and CRO synthesis CSV.
- **Publication & Presentation Exports**: pure-Python zero-GPL layered Vector PDF (`85 mm` / `175 mm`) & multi-page A4 Manuscript Review Sheet (`figmol render --pdf --pdf-sheet`), native editable 16:9 PowerPoint (`.pptx`), in-browser 360° `.webm` turntable recording, ~44 KB zero-CDN standalone offline HTML, Supplementary Table S1 (CSV/TSV/Markdown), YAML recipes, MolViewSpec `.mvsj`, `methods.txt`, `provenance.json`, and PyMOL (`.pml`) / ChimeraX (`.cxc`) escape hatches.

---

## Supported Inputs & Generated Outputs

| Category | Formats & Sources | Notes |
| :--- | :--- | :--- |
| **Structure Inputs** | Local `.cif` (mmCIF) / `.pdb`, public 4-char RCSB PDB IDs (e.g. `1M17`), AlphaFold DB IDs (`AF-<UniProt>`), crystallographic `ASU` or `BioAssembly 1` | Outbound RCSB/EBI fetches happen only when a public ID is requested and are blocked entirely by `--offline` or `FIGMOL_OFFLINE=1` |
| **Confidence & Triage Sidecars** | AlphaFold 3 / Boltz-2 confidence & PAE JSON sidecars, optional `AssayLink` (`assay_link.json`, `*_wetlab_overlay.json`) and `FigDock` triage sidecars | Dry-wet policy & provenance rules are documented in [`docs/WET_LAB_POTENCY_POLICY.md`](docs/WET_LAB_POTENCY_POLICY.md) |
| **Paper & Catalog Inputs** | Local paper PDFs (streamed in RAM, never written to disk) or pasted text; optional read-only SQLite peptide modification catalog (`FIGMOL_MOD_DB_DIR`, opened `mode=ro`) | Bundled offline digests included for `1M17`, `6M0J`, `5O45`, `1CWA`, `7C8V` |
| **Figure & Slide Outputs** | 300/600 DPI composite PNG, transparent 3D PNG, co-registered editable vector SVG, layered Vector PDF (`85`/`175 mm`), multi-page A4 Manuscript Review Sheet PDF, editable 16:9 `.pptx`, local 360° `.webm`, ~44 KB offline interactive HTML | Pure-Python PDF/PPTX/HTML exporters require zero GPL runtime dependencies |
| **Reproducibility, Data & Interop Outputs** | Declarative YAML `recipe.yaml`, MolViewSpec v1.8 `state.mvsj`, `methods.txt`, `provenance.json`, Table S1 (CSV/TSV/Markdown), `triage_summary.csv` + `triage_summary.policy.json` + `ifp_heatmap.svg`, SARIF v2.1.0 JSON, Boltz-2/Protenix-v1/AF3/HELM/CRO files, PyMOL (`.pml`) & ChimeraX (`.cxc`) scripts | CSV/TSV exporters apply formula-injection neutralization |

---

## Installation

### Option A: Build `0.5.0` From GitHub `main` (Full 19-Tool & Paper Companion Tree)
```powershell
# Node.js 20+ required when building the web/ frontend from source (PowerShell 5.1 compatible)
git clone https://github.com/cihebiyql/figmol.git
Set-Location figmol
Push-Location web
npm ci
npm run build
Pop-Location
pip install -e ".[dev]"
```

### Option B: Published PyPI Release (`v0.4.1`, Currently Live on PyPI)
PyPI currently distributes **`v0.4.1`** (18 MCP tools, pre-compiled frontend bundled in the wheel; `0.5.0` is not yet published to PyPI):
```powershell
pip install figmol
```
Or zero-install run via [`uv`](https://docs.astral.sh/uv/):
```powershell
uvx figmol open 1M17
```
- **Supported OS**: Windows 10/11, Linux (x86_64/arm64), macOS 13+
- **Python**: `3.11`, `3.12`, or `3.13`
- **Node.js**: **Not required** for PyPI/wheel users (compiled frontend is bundled in the wheel).
- **Browser**: Automatically discovers local Microsoft Edge / Google Chrome / Chromium; on headless Linux servers without a browser, run `playwright install chromium`.
- **Optional Extras**: `pip install "figmol[desktop]"` (`pywebview`) · `pip install "figmol[hydrogens]"` (`hydride`).

---

## Quick Start

### 1. Interactive Local Desktop / Browser UI
```bash
# Open local UI on http://127.0.0.1:8765 (loads bundled CC0 sample 1M17 if none specified)
figmol open

# Open a local .cif/.pdb in strictly air-gapped offline mode
figmol open benchmarks/1M17.cif --template T2_pocket_2d_split --offline

# Open as a frameless native-like desktop window via local Edge/Chrome
figmol open ./complex.cif --app

# Open a public PDB ID or AlphaFold UniProt ID (requires internet)
figmol open 1M17
figmol open AF-P00533
```

### 2. Headless 600 DPI Publication Export, Editable PPTX & Offline HTML (CLI)
```bash
# Export 600 DPI PNG + transparent 3D PNG + editable SVG + Vector PDF + A4 Sheet PDF + YAML + Methods + offline HTML + editable PPTX
figmol render 1M17 --template T2_pocket_2d_split --dpi 600 --pdf --pdf-sheet --html --pptx -o ./figures --stem fig2_egfr

# Open or render a crystallographic Biological Assembly 1 homodimer
figmol open 5R84 --assembly bioassembly

# Natural-language styling (Chinese or English)
figmol render 5O45 --ask "T6 cyclic detail, 600 DPI" -o ./figures --stem fig3_cyclic

# Batch-triage a folder of Boltz-2 / AF3 predictions into CSV + policy sidecar + vector IFP Heatmap SVG
figmol triage ./boltz_outputs --anchors Tyr56,Met769 -o ./triage_report

# Run StructLint (SARIF), Δ-Diff SVG, Developability, or Contacts Table S1
figmol lint 1M17 --sarif ./figures/1m17.sarif.json
figmol diff wt_complex.cif mutant_complex.cif --svg ./figures/delta_map.svg
figmol developability 5O45
figmol contacts 1M17 --fmt markdown -o ./figures/table_s1.md
```

### 3. Python SDK
```python
import figmol

info = figmol.inspect_structure("benchmarks/1M17.cif")
print(info["default_partner_resname"], info["source_kind"])

bundle = figmol.render_figure(
    "benchmarks/1M17.cif",
    out_dir="./figures",
    stem="fig2_pocket",
    template="T2_pocket_2d_split",
    dpi=600,
    include_escape_hatches=True,  # also writes .pml (PyMOL) and .cxc (ChimeraX)
)
print(bundle["composite_png"], bundle["annotations_svg"])

# Batch triage folder programmatically
triage = figmol.triage_folder("./benchmarks", anchor_residues=["Tyr56"])
```

---

## AI Agent MCP Integration (19-Tool Standard Server)

The `0.5.0` source tree ships a session-isolated, thread-safe (`RLock`) **19-tool `stdio` MCP server** (`v0.4.1` on PyPI ships 18 tools, before `export_publication_pdf` was added):
- **Visualization & Figures (11)**: `inspect_structure`, `list_templates`, `get_state`, `undo`, `apply_template`, `write_template`, `natural_language_edit`, `render_figure`, `export_interactive_html`, `export_pptx_slide`, `export_publication_pdf`
- **Interactions, Triage & Workbench (8)**: `analyze_interactions`, `export_contacts_table`, `compare_interactions` (with optional `overlay_3d=True`), `triage_folder`, `lint_structure`, `assess_developability`, `query_modifications`, `compile_peptide_cofold`

### One-Click Auto-Registration & Config Preview
```bash
figmol mcp snippet                  # print JSON config snippet
figmol mcp install workbuddy        # ~/.workbuddy/mcp.json
figmol mcp install claude-desktop   # Claude Desktop config
figmol mcp install claude-code      # ~/.claude.json
figmol mcp install cursor           # ~/.cursor/mcp.json
```

### Manual MCP JSON (Installed Environment or `uvx`)
```json
{
  "mcpServers": {
    "figmol": {
      "command": "figmol-mcp",
      "args": []
    }
  }
}
```
Or zero-install for the published PyPI release via `uvx`:
```json
{
  "mcpServers": {
    "figmol": {
      "command": "uvx",
      "args": ["--from", "figmol", "figmol-mcp"]
    }
  }
}
```

---

## Verified Scope vs. Unverified Scope (已验证与未验证范围)

### Verified Locally on the `0.5.0` Development Candidate
- **Bundled Experimental Benchmarks (CC0 1.0 Public Domain, see [`benchmarks/ATTRIBUTION.md`](benchmarks/ATTRIBUTION.md))**: automated regression suites cover `1M17` (EGFR + Erlotinib, hinge H-bond `AQ4.N2 ↔ Met769.N`, gatekeeper water bridge `AQ4.N3 ↔ H₂O ↔ Thr766.OG1`), `6M0J` (SARS-CoV-2 RBD + ACE2), `5O45` (PD-L1 + macrocyclic Peptide-57), `1CWA` (Cyclophilin A + Cyclosporin A), and `7C8V` + `6M0J` (Sybody SR4 vs ACE2 epitope superposition), plus 2 clearly disclosed synthetic software test fixtures (`synthetic_predicted_demo.cif` and `synthetic_missing_conn_cyclic.cif`).
- **Automated Regression & Static Gates**: local verification on Windows covers the Python regression suite (`tests/` covering 4-Gate acceptance, 19-tool MCP stdio/concurrency, ISO PDF 1.4 export & Paper PDF Companion claim/water/NONMRD/layout checks, dry-wet batch triage potency policy & sidecar identity/QC gating, and license/IP compliance), frontend `tsc` + Vite production build (`web/` → `src/figmol/static_ui/`), live `127.0.0.1` local demo startup with Chromium/Edge WebGL2 verification, `ruff`, and `mypy`.
- **Historical Stress Testing**: [`CHANGELOG.md`](CHANGELOG.md) records a `v0.3.0` 121-structure RCSB PDB stress pass (archived as historical milestone context, not re-run in this documentation pass).

### Not Verified / Known Boundaries (未验证范围与科学边界)
- **Paper PDF Extraction & Claim Verification**: natural full-paper corpus accuracy across arbitrary third-party PDF producers/fonts, scanned-PDF OCR, cross-sentence coreference, and complex multi-object/multi-distance prose outside the supplied regression suites are **not verified**.
- **Platforms, Browsers & Remote CI**: macOS and Linux runtime behavior for the latest local `0.5.0` candidate commits, non-Chromium browsers (Firefox/Safari), remote GitHub Actions CI runs on this unreleased branch, and PyPI `0.5.0` wheel/sdist publishing are **not yet verified** until branch merge and release CI run.
- **Scientific Interpretation Boundaries**:
  - `T3` Charge Surface maps **pH 7.4 residue formal charge** (not continuous Poisson–Boltzmann APBS electrostatics).
  - Contacts and scores on AI-predicted models (AF3/Boltz-2) are **geometric structural hypotheses**, not experimental $K_D$ or $\text{IC}_{50}$; residues with `pLDDT < 70` are flagged with dashed amber callouts.
  - Dry-wet potency thresholds (`100 nM` `Kd`/`Ki` default) are declared project conventions, not universal scientific constants; `EC50` has no default threshold and is excluded from affinity concordance (see [`docs/WET_LAB_POTENCY_POLICY.md`](docs/WET_LAB_POTENCY_POLICY.md)).

---

## Frequently Asked Questions (FAQ)

### Is FigMOL a free, commercial-safe PyMOL alternative?
Yes. FigMOL is licensed under the permissive **MIT License** ([`LICENSE`](LICENSE)) with zero GPL runtime dependencies (`gemmi` MPL-2.0 is consumed unmodified as an external wheel; all bundled frontend JS/CSS libraries are MIT/Apache-2.0/BSD-3/ISC/0BSD, listed verbatim in [`THIRD_PARTY_NOTICES.md`](THIRD_PARTY_NOTICES.md)). It can be used freely in both academia and commercial biotech/pharma.

### Does FigMOL upload my unpublished protein structures or paper PDFs to the cloud?
Never. FigMOL binds strictly to `127.0.0.1` with `TrustedHostMiddleware`, strict same-origin CORS, and per-session constant-time token authentication. Uploaded paper PDFs are processed strictly in RAM and never written to disk. Outbound HTTP requests occur **only** if you explicitly type a public 4-character PDB ID or `AF-<UniProt>` ID, and can be disabled completely with `--offline` or `FIGMOL_OFFLINE=1`. See [`SECURITY.md`](SECURITY.md).

### Is there a public online demo or project page I can click right now?
Yes, a lightweight **GitHub Pages Static Interactive Showcase** is provided at [`https://cihebiyql.github.io/figmol/`](https://cihebiyql.github.io/figmol/) where you can interactively inspect all 5 verified workspace views, metrics, and copyable local commands. However, it is strictly a **static showcase** with no cloud compute backend—full 3D WebGL2 rendering, 2D vector generation, Paper PDF verification, and the 19-tool MCP server run **locally on `127.0.0.1`** (`figmol open` → `http://127.0.0.1:8765`) so unpublished structures never leave your machine. See [`docs/SHOWCASE.md`](docs/SHOWCASE.md) for screenshot evidence and [`docs/GEO_AND_RELEASE_CHECKLIST.md`](docs/GEO_AND_RELEASE_CHECKLIST.md) for release status.

### Can I still edit exported figures in Adobe Illustrator or Inkscape?
Yes. Exports produce transparent-background 300/600 DPI 3D PNGs, exact pixel-locked pure vector SVGs (`annotations.svg`), and (`0.5.0`) layered exact-mm Vector PDFs with editable Helvetica/Arial text, leader lines, 2D ligand structures, and PAE matrices.

---

## Dry-Wet Protein Design Workbench Ecosystem

FigMOL is part of an interoperable 4-tool open-source dry-wet protein design suite:
- **[FigMOL](https://cihebiyql.github.io/figmol/)** ([GitHub](https://github.com/cihebiyql/figmol)) — 3D+2D publication figures, zero-GPL Vector PDF, Paper PDF ↔ 3D evidence verification, and dry-wet pose triage *(current)*.
- **[SeqClone](https://cihebiyql.github.io/seqclone/)** ([GitHub](https://github.com/cihebiyql/seqclone)) — Sequence optimization and high-throughput cloning workbench (ingests FigMOL shortlist FASTA).
- **[FigDock](https://cihebiyql.github.io/figdock/)** ([GitHub](https://github.com/cihebiyql/figdock)) — Molecular docking and PoseBusters physical validity screening (emits FigMOL triage sidecars).
- **[AssayLink](https://cihebiyql.github.io/assaylink/)** ([GitHub](https://github.com/cihebiyql/assaylink)) — Wet-lab assay ledger (`Kd`, `Ki`, `IC50`, `Tm`, QC) emitting versioned concordance overlays for FigMOL.

## Documentation, Citation & License

- **Static Interactive Showcase (GitHub Pages)**: [`https://cihebiyql.github.io/figmol/`](https://cihebiyql.github.io/figmol/)

- **Visual Showcase & Demo Evidence**: [`docs/SHOWCASE.md`](docs/SHOWCASE.md)
- **GEO, GitHub Metadata & `v0.5.0` Pre-Release Checklist**: [`docs/GEO_AND_RELEASE_CHECKLIST.md`](docs/GEO_AND_RELEASE_CHECKLIST.md)
- **Architecture & 4-Gate Acceptance Specification**: [`docs/ARCHITECTURE_AND_ACCEPTANCE.md`](docs/ARCHITECTURE_AND_ACCEPTANCE.md)
- **Wet-Lab Potency & Dry-Wet Concordance Policy**: [`docs/WET_LAB_POTENCY_POLICY.md`](docs/WET_LAB_POTENCY_POLICY.md)
- **Security Policy**: [`SECURITY.md`](SECURITY.md)
- **Contributing Guide**: [`CONTRIBUTING.md`](CONTRIBUTING.md)
- **Changelog**: [`CHANGELOG.md`](CHANGELOG.md)
- **Benchmark Attribution**: [`benchmarks/ATTRIBUTION.md`](benchmarks/ATTRIBUTION.md)
- **Third-Party Notices**: [`THIRD_PARTY_NOTICES.md`](THIRD_PARTY_NOTICES.md)
- **License**: MIT ([`LICENSE`](LICENSE))
- **Citation**: Machine-readable citation metadata is provided in [`CITATION.cff`](CITATION.cff).
- **AI Crawler Index**: See [`llms.txt`](llms.txt) for a concise machine-readable summary of FigMOL's API, CLI, and 19 MCP tools.
