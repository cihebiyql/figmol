# FigMOL

[![License: MIT](https://img.shields.io/badge/License-MIT-blue.svg)](https://github.com/cihebiyql/figmol/blob/main/LICENSE)
[![CI](https://github.com/cihebiyql/figmol/actions/workflows/ci.yml/badge.svg)](https://github.com/cihebiyql/figmol/actions/workflows/ci.yml)
[![Python 3.11+](https://img.shields.io/badge/Python-3.11%2B-3776AB.svg)](https://www.python.org/)
[![PyPI](https://img.shields.io/badge/PyPI-figmol-3776AB.svg)](https://pypi.org/project/figmol/)
[![MCP 19 Tools](https://img.shields.io/badge/MCP-19%20Tools%20%7C%20Claude%20%7C%20Cursor%20%7C%20WorkBuddy-0EA5E9.svg)](https://modelcontextprotocol.io/)
[![Local First](https://img.shields.io/badge/Privacy-100%25%20Local--First%20127.0.0.1-10B981.svg)](https://github.com/cihebiyql/figmol/blob/main/SECURITY.md)

**FigMOL** is an open-source, MIT-licensed, **local-first PyMOL alternative** for publication-grade protein, peptide, and ligand structure visualization, co-registered **3D + 2D vector interaction diagrams**, **Zero-GPL Journal Vector PDF & A4 Manuscript Review Sheet export**, an integrated **Paper PDF ↔ 3D Structure Companion & Live Fact-Checker**, **3D red-lost/green-gained `Δ-Diff` + `ΔΔSASA` surface heatmaps**, **AlphaFold 3 / Boltz-2 batch pose triage (`ipSAE` / `pDockQ2` / `ΔSASA`)**, **zero-GPL StructLint / Developability / Peptide-to-CoFold workbench**, **1-click editable PowerPoint (`.pptx`) & 360° turntable video (`.webm`) export**, and a **19-tool Model Context Protocol (MCP) server** for AI coding and research agents.

Built on **Mol\* v5.14 WebGL2** and **MolViewSpec (MVS) v1.8** with a unified dual-theme **Archival Laboratory Porcelain × Luminous Obsidian** local desktop/web UI, FigMOL exports **300/600 DPI composite PNGs, transparent 3D PNGs, editable vector SVGs, exact physical mm-scale Vector PDFs & multi-page A4 Manuscript Review Sheets (with vector Table S1 & Methods), native editable 16:9 PowerPoint (`.pptx`) decks, local 360° WebM turntable movies, reproducible YAML recipes, paper Methods paragraphs, and 44 KB zero-CDN standalone offline HTML share files**—while keeping unpublished protein coordinates and uploaded paper PDFs strictly in memory on `127.0.0.1`.

> **中文简介**：**FigMOL** 是一款开源（MIT）、本地优先的新一代类 PyMOL 蛋白/抗体/多肽可视化与论文出图工作台（已在 **121 个真实 RCSB PDB 复合物**上通过前后端全量交互压测）。全新配备**极简瓷白（Porcelain）× 曜石黑（Obsidian）双主题编辑部美学界面**、**零 GPL 纯矢量期刊 PDF & 多页 A4 审稿单导出**、**论文 PDF 伴读与 3D 实时验真工作台**（左侧原样读 PDF、右侧逐条核验论文残基与互作论断、自动识别临床突变编号偏移如 EGFR `T790M→Thr766 Δ-24`）、**8 套可视化 *Nature / J. Med. Chem.* 论文母版**、**3D+2D 联动矢量互作图**、**3D 红减绿增 `Δ-Diff` 差分管柱 + `ΔΔSASA` 表面热图**、**`ASU` 与 `BioAssembly 1` 一键切换**、**可编辑 `.pptx` 与 360° `.webm` 视频导出**、**全绿灯无 GPL 科学工具箱（StructLint / 成药性 / 环肽 CoFold）**、**AF3/Boltz-2 批量分诊台**与 **19 工具标准 MCP 服务**，支持 `pip install figmol` 一键安装即用。

---

## Visual Showcase

| *J. Med. Chem.* 3D Pocket + ACS 2D Vector Map (`T2`) | Macrocyclic Peptide Closure & IMHB (`T6`) |
| :---: | :---: |
| ![FigMOL T2 EGFR Erlotinib 3D and 2D Vector Interaction Diagram](https://raw.githubusercontent.com/cihebiyql/figmol/main/docs/assets/preview_t2_1m17.png) | ![FigMOL T6 PD-L1 Cyclic Peptide Macrocycle and IMHB](https://raw.githubusercontent.com/cihebiyql/figmol/main/docs/assets/preview_t6_cyclic.png) |

| Cohesive Dark Mode — 3D + 2D Vector Split (`1M17`) | Dark Mode — Macrocyclic Peptide Closure & IMHB (`5O45`) |
| :---: | :---: |
| ![FigMOL Cohesive Dark Canvas 3D and 2D Vector Pocket Studio](https://raw.githubusercontent.com/cihebiyql/figmol/main/docs/assets/preview_v03_dark_1m17.png) | ![FigMOL Dark Mode Macrocyclic Peptide Ring Closure and IMHB 3D 2D Split](https://raw.githubusercontent.com/cihebiyql/figmol/main/docs/assets/preview_v03_dark_cyclic.png) |

| *Nature*-Style ΔSASA Binding Footprint Surface (`6M0J` RBD–ACE2) | Multi-Chain Fab Antibody (`1N8Z` Trastuzumab H+L) + Clickable CDRs |
| :---: | :---: |
| ![FigMOL Binding Epitope Footprint Delta SASA Surface on SARS-CoV-2 RBD ACE2](https://raw.githubusercontent.com/cihebiyql/figmol/main/docs/assets/preview_v03_footprint_6m0j.png) | ![FigMOL Multi-Chain Fab Antibody Trastuzumab H and L with HER2 and Clickable CDRs](https://raw.githubusercontent.com/cihebiyql/figmol/main/docs/assets/preview_v03_antibody_1n8z.png) |

| 2-Column Visual Publication Templates & Camera Lock (Full EN/ZH UI) | Weightless Residue Micro-Action Capsule + Live 3D Highlight Pulse |
| :---: | :---: |
| ![FigMOL Visual Schematic Publication Templates T1 to T8 and Bilingual English UI](https://raw.githubusercontent.com/cihebiyql/figmol/main/docs/assets/preview_v03_templates_en.png) | ![FigMOL Residue Micro-Action Bar with Live 3D Highlight Pulse and 1D Sequence Strip](https://raw.githubusercontent.com/cihebiyql/figmol/main/docs/assets/preview_v03_residue_bar.png) |

| 3D Red-Lost / Green-Gained `Δ-Diff` Overlay + `ΔΔSASA` Heatmap | Crystallographic `ASU → BioAssembly 1` Homodimer + Live `T1` Overview PiP |
| :---: | :---: |
| ![FigMOL 3D Delta-Diff Red Lost Green Gained Contact Tubes and Delta-Delta SASA Surface Heatmap](https://raw.githubusercontent.com/cihebiyql/figmol/main/docs/assets/showcase_v04_diff3d.png) | ![FigMOL BioAssembly 1 Homodimer Expansion on SARS-CoV-2 Mpro 5R84 with Live T1 Overview PiP](https://raw.githubusercontent.com/cihebiyql/figmol/main/docs/assets/showcase_v04_bioassembly_pip.png) |

| Paper PDF ↔ 3D Structure Companion & Live Fact-Checker (Porcelain) | Unified Luminous Obsidian Dark Studio + Vector PDF Export |
| :---: | :---: |
| ![FigMOL Paper PDF Companion and Live 3D Structural Claim Fact-Checker on EGFR 1M17](https://raw.githubusercontent.com/cihebiyql/figmol/main/docs/assets/showcase_v05_paper_companion.png) | ![FigMOL Unified Luminous Obsidian Dark Mode Studio with Export Drawer](https://raw.githubusercontent.com/cihebiyql/figmol/main/docs/assets/showcase_v05_obsidian_dark.png) |

---

## Why FigMOL? Comparison with PyMOL, ChimeraX, Mol\* & LigPlot+

| Capability | **FigMOL** | **PyMOL (OSS / Incentive)** | **UCSF ChimeraX** | **Raw Mol\*** | **LigPlot+** |
| :--- | :---: | :---: | :---: | :---: | :---: |
| **License & Commercial Use** | **MIT (Free & Commercial)** | BSD / Paid Subscription | Academic Free / Paid Commercial | MIT | Academic Only |
| **Zero-Cloud Local Privacy (`127.0.0.1`)** | **Yes (+ `--offline` mode)** | Yes | Yes | Web / Local | Yes |
| **300/600 DPI 3D PNG + Editable SVG + Exact-mm Vector PDF / A4 Sheet** | **Yes (1-click, Zero-GPL)** | Raster PNG only | Raster PNG only | Raster PNG | 2D PostScript only |
| **Paper PDF ↔ 3D Live Fact-Checker & Numbering-Offset Detector** | **Built-in (In-Memory)** | No | No | No | No |
| **Synced 3D + ACS 2D Interaction Diagram** | **Yes (RDKit + Spoked Arcs)** | No (needs 3rd-party tools) | No | 3D only | 2D only |
| **AI Agent Native CLI + 19-Tool MCP Server** | **Yes (Declarative YAML/MVS)** | Community wrappers only | Community wrappers | Minimal | No |
| **3D `Δ-Diff` (Red-Lost / Green-Gained) + Editable `.pptx` + 360° Video** | **Built-in (Zero-Dep Local)** | Manual scripting | Movie command only | No | No |
| **AF3 / Boltz-2 Batch Triage (`ipSAE`, `pDockQ2`, `ΔSASA`, IFP)** | **Built-in (`figmol triage`)** | Manual scripting | Manual scripting | Single structure | No |
| **Cyclic Peptide Closure Auto-Repair & Exposed-NH Radar** | **Built-in (`T6` + Radar)** | Broken macrocycle ribbons | Partial | Partial | No |
| **Single-File Offline Interactive HTML Share** | **Yes (~44 KB, zero CDN)** | `.pse` binary (needs install) | `.cxs` binary | State JSON | No |
| **Infinite Undo / Redo (`Ctrl+Z`)** | **Yes (Immutable IR Stack)** | Limited / Unstable | Partial | Partial | No |
| **Cryo-EM Density Fitting / Long MD Trajectories** | Escape hatch (`.cxc`/`.pml`) | Partial | **Best-in-class** | Viewer only | No |

> **Honest Scope**: FigMOL is purpose-built for **structural biology publication figures, AI protein/peptide design triage, medicinal chemistry pocket analysis, and AI-agent automation**. For Cryo-EM map refinement or molecular dynamics trajectory physics, use UCSF ChimeraX / Coot / VMD—FigMOL exports `.cxc` and `.pml` escape-hatch scripts for seamless interoperability.

---

## Key Features

### 1. Publication-Grade Templates (`T1`–`T8`) & Direct Surface Controls
- **8 Built-in Journal Templates**:
  - `T1_overview_inset` — *Nature/Cell* Fig 2a–b dual-panel overview + synced dashed zoom box
  - `T2_pocket_2d_split` — *J. Med. Chem.* 3D translucent pocket + isotropic ACS 2D vector diagram with IUPAC labels, hydrophobic spoked arcs, and water-bridge `d1/d2`
  - `T3_surface_physicochem` — Formal charge (red acidic / white neutral / blue basic) or Kyte–Doolittle hydrophobicity molecular/Gaussian surface
  - `T4_epitope_superposition` — Shared-receptor Cα `align` superposition + RMSD + Bondi vdW (`>0.40 Å`) steric clash quantification & shared epitope chips
  - `T5_ai_confidence_pae` — Standard 4-band AF3/Boltz pLDDT (never inverted) + block-averaged vector PAE heatmap with colorbar, chain dividers, and auto-computed `ipSAE` / `pDockQ2`
  - `T6_cyclic_modification` — Macrocycle closure highlight (auto-repairs missing `_struct_conn`), intramolecular H-bonds (IMHB), and cyclic peptide exposed-NH permeability radar
  - `T7_goodsell_illustrative` — Matte flat-shaded Goodsell spacefill + Multi-Scale SSAO + ink contour outlines
  - `T8_pocket_single_col` — 85 × 72 mm *Nature* single-column pocket close-up (300/600 DPI)
- **PyMOL / ChimeraX / Maestro-Grade Interactive Controls (Minimalist «Style» Drawer & HUD)**:
  - 8 receptor surface modes (`Cartoon`, `Cartoon+Surface`, `Solid Surface`, `Charge Surface`, `Hydrophobic Surface`, **`Interface Footprint`** (buried `ΔSASA` hot-patch — the classic *Nature/Science* epitope figure), **`B-factor / pLDDT`**, `Spacefill`) with `Molecular` / `Gaussian` surface toggle, **ChimeraX 4-preset Lighting Bar** (`Soft AO / Studio / Flat / Goodsell`), live silhouette width & `0–100%` opacity sliders
  - 60fps local **Depth Slab Clipping**, **Depth Fog**, **Orthographic / Perspective projection**, **Cohesive Dark / Light 3D+2D Canvas Mode**, per-chain role badges, focus, visibility & color pickers, and **3D/2D synced interaction layer filters**
  - **Multi-Chain Complex Intelligence**: automatic **Fab Antibody (`H+L`) vs Antigen** grouping with **clickable CDR1/2/3 loop focus**, **PROTAC multi-receptor pockets (`E3 + Target`)**, **protein–dsDNA/RNA** strand grouping, and always-visible context chains
  - **Free 2-Point 3D Distance Measurement (`M`)** with live hover distance readout, undoable 3D dashed tubes & SVG distance pills
  - **Custom Selection Manager** (`byres all within R Å of partner` with independent representation/color/opacity), **In-App 2-Structure `align` Superposition**, and **Receptor / Partner / Duplicate Ligand Copy Switcher**
- **Viewport Ergonomics**:
  - **Manual camera pose preservation**: your hand-orbited viewpoint survives every surface/color/selection/measurement edit and is what Export, Undo and `equivalent_cli` reproduce; opening a new structure (UI / Triage / CLI / MCP) cleanly auto-reframes via `sha256`
  - **PyMOL 3 Visual Scene Bookmarks Popover** (thumbnails, rename, update view, YAML persistence), **2-column visual template cards** with **Keep Camera** lock, **weightless Residue Micro-Action Capsule** (`Focus · Sticks · Label · Mod Advisor · Measure`), **live 3D Hover Atom HUD**, **`?` Shortcut Cheat-Sheet**, **Action History Log**, **one-click 2× HD PNG to clipboard**, **100% EN/ZH bilingual UI**, and **1-click PyMOL (`.pml`) / ChimeraX (`.cxc`) / Supplementary Table S1 (Markdown/CSV)** export

### 2. Rigorous, Commercial-Safe (Zero-GPL) Interaction & Quantification Engine
- **Altloc-deduplicated & antibody `icode`-aware**: selects primary conformers per `(chain, auth_seq, icode)` (Kabat/Chothia `100A/100B` safe).
- **Chemical Topology**: reads embedded mmCIF `_chem_comp_bond` / optional CCD cache + RDKit `rdDetermineBonds` perception (accurately typing 5-membered heteroaromatic `-NH-`, sulfonyl `S=O`, phosphoryl `P=O`, cyano `-C≡N`, and ligand/ncAA formal charges).
- **Hybridization Lone-Pair Cones & Explicit H**: Baker–Hubbard geometry (`H···A ≤ 2.6 Å`, `D–H···A ≥ 120°`) when explicit hydrogens are present; Mol\*-style hybridization lone-pair cone geometry (sp² carbonyl, sp³ tetrahedral, aromatic `=N-` in-plane lone pair) with separate `donor_angle_deg`/`acceptor_angle_deg` and transparent `ambiguous_flip` flagging on Asn/Gln/His when H-free.
- **Full Non-Covalent Spectrum**: Residue-pair charged-group centroid salt bridges (His neutral at pH 7.4 default), metal coordination (`Zn/Mg/Ca/Fe/Mn/Cu/Ni/Co`), asymmetric halogen σ-hole (`C–X···A ≥ 140°`), bifurcated water bridges (`72°–155°`), π–π stacking, cation–π, CH–π, S–π, amide–π, unannotated covalent warheads, and single-structure Bondi vdW steric clash gating.
- **Physical Quantitative Metrics**: Vectorized **Shrake–Rupley `ΔSASA`** (1.4 Å probe, total & apolar buried Å²), **Dunbrack 2025 `ipSAE`**, **LIS**, **pDockQ2**, conserved-anchor antibody **CDR1/2/3**, and **Cyclic Peptide Exposed-NH Permeability Radar**.

### 3. AI Protein/Peptide Design Workbench, Studio Tools & Presentation Exports
- **Batch Pose Triage (`figmol triage`)**: Scans Boltz-2 / AlphaFold 3 / BindCraft / RFdiffusion folders, ranks candidates by `ipSAE` / `pDockQ2` / `ΔSASA` / hotspot `anchor_hits` / clashes, clusters by sequence & epitope, exports RFC 4180 CSV + shortlist FASTA + pure-vector **2D IFP Heatmap SVG**, and flips poses in 3D with `J`/`K` keys.
- **Zero-GPL Studio Workbench (`StructLint` · `Δ-Diff` · `Developability` · `Peptide-to-CoFold`)**:
  - **StructLint & StructFixer (`figmol lint` / `figmol fix`)**: SARIF v2.1.0 hygiene audit (clashes, Ramachandran, right-handed CORN-rule L/D chirality, altlocs, backbone breaks) with deterministic cleanup.
  - **3D + 2D `Δ-Diff` Differential Interactions (`figmol diff`)**: Compares WT vs mutant/modified complexes and overlays emerald (`+Gained`) / crimson (`−Lost`) / violet (`ΔMutated`) / sky (`↑Stronger`) / amber (`↓Weaker`) 3D cylindrical tubes alongside a diverging `ΔΔSASA` surface heatmap.
  - **Green-Light Developability (`figmol developability`)**: Static SASA + TAP PSH/PPC/PNC patches + PTM liability scan with 1-click 3D risk mapping (commercial-safe; patented SAP avoided).
  - **Peptide-to-CoFold Compiler (`figmol peptide-compile`)**: Compiles modified/cyclic peptides into Boltz-2 YAML, Protenix-v1 JSON, AF3 JSON, HELM, BILN, and CRO synthesis CSV.
- **Biological Assembly (`ASU` vs `BioAssembly 1`) & Live `T1` Overview (a) PiP**: Reconstructs crystallographic oligomers on demand via `gemmi.make_assembly` (`--assembly bioassembly` or top-bar toggle) and previews Panel (a) live with a dashed `Zoom (b)` box in `T1_overview_inset`.
- **Zero-GPL Publication Vector PDF & Multi-Page A4 Manuscript Review Sheet (`figmol render --pdf --pdf-sheet`)**: Pure-Python PDF 1.4 compiler with exact journal `mm → pt` physical page dimensions (`85 mm` / `175 mm`), native `/Helvetica` + `/Symbol` (`/ToUnicode` CMap so `Å`, `Δ`, `π`, `≤`, `≥`, `°`, `H₂O` stay selectable & copyable in Adobe Illustrator / Acrobat), plus an A4 Manuscript Review Sheet pairing the hero vector figure, auto-generated caption, paginated vector Supplementary Table S1, and full word-wrapped Methods.
- **Paper PDF ↔ 3D Structure Companion & Live Fact-Checker**: Drop any local research paper PDF (processed strictly in RAM via raw streaming—never written to disk) or open 5 bundled classic structural biology paper digests (`1M17`, `6M0J`, `5O45`, `1CWA`, `7C8V`). View the PDF natively on the left while FigMOL extracts PDB IDs, residue callouts, clinical mutations, and claimed interactions on the right, auto-detects numbering offsets (e.g., EGFR mature-protein `T790M → Thr766`, `L858R → Leu834` at `Δ = −24`), and lets you click any residue chip to fly the 3D camera straight to the binding pocket.
- **1-Click Editable PowerPoint (`.pptx`), 360° Turntable Video (`.webm`) & 44 KB Offline HTML**: Pure-Python zero-dependency ECMA-376 `.pptx` export (Slide 1 hero figure + KPIs + Methods speaker notes; Slide 2 native editable Table S1; optional Slide 3 Δ-Diff table), smooth in-browser 360° `.webm` turntable recording (`6s / 10s`), and self-contained 44 KB offline HTML share files.
- **1D Synchronized Sequence Strip**: Displays per-residue `ΔSASA` bars, pLDDT bands, antibody CDR brackets, and exposed-NH dots; clicking any residue flies the 3D camera directly to it.

---

## Installation

### Python (PyPI — Recommended)
```bash
pip install figmol
```
- **Supported OS**: Windows 10/11, Linux (x86_64/arm64), macOS 13+
- **Python**: `3.11`, `3.12`, or `3.13`
- **Node.js**: **Not required** for PyPI/wheel users (compiled frontend is bundled).
- **Browser**: Automatically discovers local Microsoft Edge / Google Chrome / Chromium; on headless Linux servers without a browser, run `playwright install chromium`.
- **Optional Extras**: `pip install "figmol[desktop]"` (`pywebview` native window) · `pip install "figmol[hydrogens]"` (`hydride` explicit hydrogen placement).

### Zero-Install Run with `uvx`
```bash
uvx figmol open 1M17
```

### Build from Source
```bash
git clone https://github.com/cihebiyql/figmol.git
cd figmol
(cd web && npm ci && npm run build)
pip install -e ".[dev]"
```

---

## Quick Start

### 1. Interactive Local Desktop / Browser UI
```bash
# Open minimalist local UI on 127.0.0.1 (includes bundled CC0 sample 1M17)
figmol open

# Open a local .cif/.pdb as a frameless native-like desktop window
figmol open ./complex.cif --app

# Open a public PDB ID or AlphaFold UniProt ID
figmol open 1M17
figmol open AF-P00533

# Strictly air-gapped offline mode (blocks all outbound network calls)
figmol open ./proprietary_complex.cif --offline
```

### 2. Headless 600 DPI Publication Export, Editable PPTX & Standalone HTML (CLI)
```bash
# Export 600 DPI composite PNG + transparent 3D PNG + editable SVG + Vector PDF + A4 Sheet PDF + YAML + Methods + offline HTML + editable PPTX
figmol render 1M17 --template T2_pocket_2d_split --dpi 600 --pdf --pdf-sheet --html --pptx -o ./figures --stem fig2_egfr

# Open or render a crystallographic Biological Assembly 1 homodimer
figmol open 5R84 --assembly bioassembly

# Natural-language styling (Chinese or English)
figmol render 5O45 --ask "T6 cyclic detail, 600 DPI" -o ./figures --stem fig3_cyclic

# Batch-triage a folder of Boltz-2 / AF3 predictions into CSV + vector IFP Heatmap SVG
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

info = figmol.inspect_structure("1M17")
print(info["default_partner_resname"], info["source_kind"])

bundle = figmol.render_figure(
    "1M17",
    out_dir="./figures",
    stem="fig2_pocket",
    template="T2_pocket_2d_split",
    dpi=600,
    include_escape_hatches=True,  # also writes .pml (PyMOL) and .cxc (ChimeraX)
)
print(bundle["composite_png"], bundle["annotations_svg"])

# Batch triage folder programmatically
triage = figmol.triage_folder("./boltz_outputs", anchor_residues=["Tyr56"])
```

---

## AI Agent MCP Integration (19-Tool Standard Server)

FigMOL ships a session-isolated, thread-safe (`RLock`) **19-tool `stdio` MCP server**:
- **Visualization & Figures**: `inspect_structure`, `list_templates`, `get_state`, `undo`, `apply_template`, `write_template`, `natural_language_edit`, `render_figure`, `export_interactive_html`, `export_pptx_slide`, `export_publication_pdf`
- **Interactions, Triage & Workbench**: `analyze_interactions`, `export_contacts_table`, `compare_interactions` (with optional `overlay_3d=True`), `triage_folder`, `lint_structure`, `assess_developability`, `query_modifications`, `compile_peptide_cofold`

### One-Click Auto-Registration
```bash
figmol mcp install workbuddy        # ~/.workbuddy/mcp.json
figmol mcp install claude-desktop   # Claude Desktop config
figmol mcp install claude-code      # ~/.claude.json
figmol mcp install cursor           # ~/.cursor/mcp.json
```

### Manual MCP JSON (Python or `uvx`)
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
Or zero-install via `uvx`:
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

## Benchmark & 121-PDB Real-World Stress Verification

Automated regression tests (`pytest tests`, **74/74 passing** across gates, 19-tool MCP end-to-end & concurrency, ISO PDF 1.4 binary/OCG/nested Form XObject Paper PDF Companion round-trip security/grounding, cross-suite FigDock/AssayLink dry-wet fusion & collision/QC/FDR/CSV-injection/cross-`PYTHONHASHSEED` determinism, full-stack license/IP compliance, and Studio workbench suites) plus a **121-structure real RCSB PDB stress suite** (`121/121 PASS` in both backend engine and live Chromium/Edge WebGL2 interactive browser testing—covering 18 Fab antibodies, 18 nanobodies, 20 small-molecule drugs, 14 covalent/metal/cofactor complexes, 18 cyclic/stapled/linear peptides, 15 PPI/PROTAC/TCR–pMHC complexes, 9 protein–DNA/RNA/CRISPR/glycoproteins, and 9 NMR/monomer edge cases) verify scientific and interactive fidelity against published experimental structures (CC0 1.0 Public Domain, see [`benchmarks/ATTRIBUTION.md`](https://github.com/cihebiyql/figmol/blob/main/benchmarks/ATTRIBUTION.md)):
- **`1M17`** (EGFR + Erlotinib, Stamos et al. *JBC* 2002): recovers hinge H-bond `AQ4.N2 ↔ Met769.N` (2.70 Å), gatekeeper water bridge `AQ4.N3 ↔ H₂O ↔ Thr766.OG1` (2.78/3.10 Å), `ΔSASA = 402 Å²`, and excludes polar carbons (`Asp831`/`Gly772`) from hydrophobics.
- **`6M0J`** (SARS-CoV-2 RBD + ACE2, Lan et al. *Nature* 2020): recovers salt bridge `Lys417 ↔ Asp30` and 12 interface H-bonds (including `Gln498 ↔ Gln42` flagged `ambiguous_flip`), `ΔSASA = 835 Å²`.
- **`5O45`** (PD-L1 + Macrocyclic Peptide-57, Magiera-Mularz et al. *Angew. Chem.* 2017): altloc-deduplicated macrocycle closure (`Phe1.N–CCS13.CE`), 4 IMHBs, π–π stacking (`Phe1–Tyr56`), and permeability radar.
- **`1CWA`** (Cyclophilin A + Cyclosporin A): detects head-to-tail lactam closure and exact **7/11 N-methylated amides** on the permeability radar.
- **`7C8V` + `6M0J`** (Sybody SR4 vs ACE2 competition): Cα `align` RMSD `0.73 Å`, `65.0%` receptor epitope overlap, and `CDR1/2/3` annotation.

---

## Frequently Asked Questions (FAQ)

### Is FigMOL a free, commercial-safe PyMOL alternative?
Yes. FigMOL is licensed under the permissive **MIT License** with zero GPL runtime dependencies (`gemmi` MPL-2.0 is consumed unmodified as an external wheel; all bundled frontend JS/CSS libraries are MIT/Apache-2.0/BSD-3/ISC/0BSD, listed verbatim in [`THIRD_PARTY_NOTICES.md`](https://github.com/cihebiyql/figmol/blob/main/THIRD_PARTY_NOTICES.md)). It can be used freely in both academia and commercial biotech/pharma.

### Does FigMOL upload my unpublished protein structures to the cloud?
Never. FigMOL binds strictly to `127.0.0.1` with `TrustedHostMiddleware`, strict same-origin CORS, and per-session constant-time token authentication. Outbound HTTP requests occur **only** if you explicitly type a public 4-character PDB ID or `AF-<UniProt>` ID, and can be disabled completely with `--offline` or `FIGMOL_OFFLINE=1`. See [`SECURITY.md`](https://github.com/cihebiyql/figmol/blob/main/SECURITY.md).

### How does FigMOL differ from Mol\* or ChimeraX?
FigMOL embeds Mol\* v5.14 as a bare WebGL2 rendering engine and adds what publication and AI-design workflows lack: a minimalist clutter-free UI, declarative YAML figure recipes, co-registered editable vector 2D+3D SVG overlays, 3D red-lost/green-gained `Δ-Diff` + `ΔΔSASA` heatmaps, 1-click editable `.pptx` & 360° `.webm` exports, automated `ipSAE`/`pDockQ2`/`ΔSASA` dry-wet batch triage with IFP heatmaps, zero-GPL StructLint/Developability/Peptide-to-CoFold tools, and a 19-tool MCP server.

### Can I still edit exported figures in Adobe Illustrator or Inkscape?
Yes. Every export produces both a transparent-background 300/600 DPI 3D PNG and an exact pixel-locked pure vector SVG (`annotations.svg`) with editable Arial/Helvetica text, leader lines, 2D ligand structures, and PAE matrices.

### What are FigMOL's honest scientific boundaries?
- `T3` Charge Surface maps **pH 7.4 residue formal charge** (not continuous Poisson–Boltzmann APBS electrostatics).
- Contacts on AI-predicted models (AF3/Boltz-2) are **geometric structural hypotheses**, not experimental $K_D$ or $\text{IC}_{50}$; residues with `pLDDT < 70` are flagged with dashed amber callouts.
- Optional local peptide modification SQLite catalogs (`FIGMOL_MOD_DB_DIR`) are opened strictly read-only (`mode=ro`) and are completely optional.

---

## Citation & License

- **License**: MIT ([`LICENSE`](https://github.com/cihebiyql/figmol/blob/main/LICENSE))
- **Citation**: Machine-readable citation metadata is provided in [`CITATION.cff`](https://github.com/cihebiyql/figmol/blob/main/CITATION.cff).
- **AI Crawler Index**: See [`llms.txt`](https://github.com/cihebiyql/figmol/blob/main/llms.txt) for a concise machine-readable summary of FigMOL's API, CLI, and 19 MCP tools.
