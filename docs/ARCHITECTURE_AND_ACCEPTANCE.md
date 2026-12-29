# FigMOL Architecture & 4-Gate Acceptance Specification

## 1. Core Architectural Design

FigMOL uses a **One Declarative Core + Two-Speed Science Cache + Three-Layer Compositor + Four Thin Adapters** architecture:

1. **Single Source of Truth (`src/figmol/spec/models.py`)**:
   - Immutable `FigureSpec` Pydantic v2 IR with `SpecPatch` atomic updates and O(1) `SpecHistory` Undo/Redo stack.
   - Reusable publication recipes (`TemplateRecipe`) are literally `FigureSpec` with structure bindings stripped, stored as human-readable YAML (`T1`–`T8` + user templates).
2. **Two-Speed Scientific Pipeline (`src/figmol/science/`)**:
   - **T0 (`structure.py`)**: SHA-256 content-addressed `gemmi` parser with `auth_seq_id`/`label_seq_id` dual numbering, strict experimental vs predicted detection, PAE matrix integrity validator (`validate_pae_matrix`), chemistry-whitelisted cyclic closure auto-repair (internal cache copy only), Bondi vdW overlap (>0.40 Å) superposition clash analysis, and `--offline` outbound fetch blocking.
   - **T1 (`interactions.py` + `autoframer.py`)**: 8 Å KD-Tree pre-filter + heavy-atom donor–acceptor chemistry typing (excluding Pro backbone N, ether/carbonyl–carbonyl pairs, and thioether S) + angle criteria (≥90° H-bond, ≥110° halogen, π–π lateral offset ≤2.2 Å, cation–π elevation ≥45°, water bridge separated `d1`/`d2`, IMHB `|i−j|≥3`) + RDKit `GetSymmSSSR` aromatic 2D coordinates + deterministic 48-view Fibonacci `AutoFramer`.
3. **Three-Layer Publication Compositor (`src/figmol/compiler/` + `adapters/headless_renderer.py`)**:
   - **Layer A**: Bare `Mol* v5.14` WebGL2 5-method wrapper (`MolstarCore.ts`) rendering pure transparent 3D PNGs (with true zero-specular matte Goodsell mode in `T7`).
   - **Layer B**: Co-registered pure editable vector SVG (`svg_composer.py`) using Mol\*'s real camera projection matrix, AABB collision-free label placement, low-pLDDT (<70) degradation callouts, RDKit aromatic 2D diagrams, and validated PAE heatmaps.
   - **Layer C**: Exact pixel-locked multi-panel composition + synchronized `recipe.yaml`, `state.mvsj`, `methods.txt`, and `provenance.json` sharing one effective `dpi`.
4. **Four Thin Entry Adapters**:
   - Python SDK (`import figmol`), CLI (`figmol`), Local `127.0.0.1` FastAPI+WebSocket server (strict per-session token on ALL `/api/*` data/mutation routes + `/ws`, 50 MB upload cap), and 19-tool session-isolated `stdio`/HTTP MCP server (`figmol.mcp_server`, including `export_publication_pdf` in `0.5.0`) with WorkBuddy `~/.workbuddy/mcp.json` safe installer.

## 2. Four Acceptance Gates

- **Gate 1 (Scientific Accuracy)**: True donor–acceptor H-bond chemistry, RDKit SSSR aromaticity, dual `auth`/`label` numbering, strict cyclic closure repair, PAE diagonal validation, low-pLDDT `<70` callout degradation, and strict Methods-to-figure alignment.
- **Gate 2 (Visual & Reproducibility Integrity)**: Zero label overlap, editable `<text>` SVG elements, co-registered transparent 3D PNG + SVG, 4-way DPI consistency (`composite PNG == recipe.yaml == methods.txt == provenance.json`), and WYSIWYG 2D parity between UI and exports.
- **Gate 3 (WorkBuddy MCP & Agent Ergonomics)**: Real `stdio` MCP client E2E verification across all 19 tools, read-only `analyze_interactions`, session isolation, `get_state`/`undo`, protected system directory rejection, and non-destructive `~/.workbuddy/mcp.json` backup+merge.
- **Gate 4 (Security, Offline Privacy & Packaging)**: Route-enumerated 403 token enforcement across all `/api/*` routes (except `/api/health`), regex-validated structure identifiers, browser sandbox preserved by default, offline mode blocking outbound RCSB/EBI requests, zero Node.js runtime dependency, and SHA-256 read-only invariance of local peptide modification SQLite databases.
