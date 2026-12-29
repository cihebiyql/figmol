# FigMOL Visual Showcase & Local Demo Evidence

This document catalogs the real, verified screenshots stored in [`docs/assets/`](assets/), including exact filenames, pixel dimensions, file sizes, visible UI coverage, reproducible local commands, and corresponding links in [`README.md`](../README.md).

> **Online Showcase vs. Local Computation Status**: FigMOL provides a lightweight **GitHub Pages Static Interactive Showcase** ([`https://cihebiyql.github.io/figmol/`](https://cihebiyql.github.io/figmol/)) to browse verified screenshots, structured outputs, and copyable local commands. It is strictly a **static showcase** (no cloud backend): full 3D WebGL2 rendering, 2D vector synthesis, Paper PDF extraction, and the 19-tool MCP server run locally on `127.0.0.1` against the built frontend (`web/` → `src/figmol/static_ui/`).

---

## 1. Current `0.5.0` Live-Demo Captures

> **Reproducibility Scope**: All 5 screenshots below were captured directly from the `0.5.0` source tree. Note that PyPI currently remains on **`v0.4.1`** (`pip install figmol` / `uvx figmol`); to reproduce these `0.5.0` views locally from GitHub `main`, clone and build using PowerShell 5.1-compatible commands (no `&&`):
> ```powershell
> git clone https://github.com/cihebiyql/figmol.git
> Set-Location figmol
> Push-Location web
> npm ci
> npm run build
> Pop-Location
> pip install -e ".[dev]"
> ```

Captured via `http://127.0.0.1` in headless Chromium WebGL2 at `1280×800` (`0` console errors, `0` uncaught page errors), compressed as lightweight PNGs totaling **596.0 KiB**:

| File | Dimensions | Size | Visible Page / Feature Covered | Local `0.5.0` Command (After Local Build) | README Link |
| :--- | :---: | :---: | :--- | :--- | :--- |
| [`docs/assets/demo_v05_main_3d_2d.png`](assets/demo_v05_main_3d_2d.png) | `1280×800` | `120.4 KiB` | **Main Studio UI (Porcelain)**: 3D WebGL2 EGFR–Erlotinib (`1M17`) pocket + co-registered 2D vector interaction map + 1D sequence strip | `figmol open benchmarks/1M17.cif --template T2_pocket_2d_split --offline` → open `http://127.0.0.1:8765` | [Visual Showcase](../README.md#live-local-studio-views-050-source) |
| [`docs/assets/demo_v05_t5_pae.png`](assets/demo_v05_t5_pae.png) | `1280×800` | `88.3 KiB` | **2D / PAE & AI Confidence (`T5`)**: 4-band pLDDT 3D structure + interactive 2D PAE matrix heatmap + `ipTM` / `ipSAE` / `pDockQ2` badges *(uses `synthetic_predicted_demo.cif` software test fixture derived from `5O45`, see [`benchmarks/ATTRIBUTION.md`](../benchmarks/ATTRIBUTION.md))* | `figmol open benchmarks/synthetic_predicted_demo.cif --template T5_ai_confidence_pae --offline` → open `http://127.0.0.1:8765` | [Visual Showcase](../README.md#live-local-studio-views-050-source) |
| [`docs/assets/demo_v05_paper_companion.png`](assets/demo_v05_paper_companion.png) | `1280×800` | `132.9 KiB` | **Paper Companion**: EGFR `1M17` curated digest with automatic numbering-offset alignment (`Δ-24`), residue verification chips, and claim distance checks beside the 3D view | Launch `figmol open benchmarks/1M17.cif --offline` → click **论文伴读 / Paper** → open curated `1M17` digest | [Visual Showcase](../README.md#live-local-studio-views-050-source) |
| [`docs/assets/demo_v05_batch_triage.png`](assets/demo_v05_batch_triage.png) | `1280×800` | `118.7 KiB` | **Batch Triage (`选片台`)**: folder scan on `benchmarks/` showing candidate ranking, Pareto/cluster filters, explicit `Kd/Ki 100 nM` default policy line, and 3D+2D workspace | Launch `figmol open benchmarks/1M17.cif --offline` → click **选片 / Triage** → enter `benchmarks` → click **扫描聚类 / Scan** | [Visual Showcase](../README.md#live-local-studio-views-050-source) |
| [`docs/assets/demo_v05_export_obsidian.png`](assets/demo_v05_export_obsidian.png) | `1280×800` | `135.7 KiB` | **Obsidian Dark Studio & Export Drawer**: Luminous Obsidian 3D+2D canvas + Export Drawer (300/600 DPI PNG, Editable SVG, Vector PDF, A4 Sheet, `.pptx`, 360° `.webm`, offline HTML, Table S1) | Launch `figmol open benchmarks/1M17.cif --offline` → toggle dark theme → click **导出 / Export** | [Visual Showcase](../README.md#live-local-studio-views-050-source) |

---

## 2. Existing Publication Figure & Feature Assets in `docs/assets/`

The repository also retains prior publication export outputs and feature captures (note: `pyproject.toml` excludes `docs/assets/**` from sdist and wheel builds so PyPI packages remain lean):

| File | Dimensions | Size | Description | Referenced in README |
| :--- | :---: | :---: | :--- | :---: |
| [`docs/assets/preview_t2_1m17.png`](assets/preview_t2_1m17.png) | `2067×1134` | `848.4 KB` | `T2_pocket_2d_split` exported composite figure (`1M17`) | Yes |
| [`docs/assets/preview_t6_cyclic.png`](assets/preview_t6_cyclic.png) | `2067×1134` | `772.2 KB` | `T6_cyclic_modification` exported composite figure (`5O45`) | Yes |
| [`docs/assets/preview_v03_footprint_6m0j.png`](assets/preview_v03_footprint_6m0j.png) | `1440×860` | `607.2 KB` | ΔSASA binding epitope footprint surface (`6M0J` RBD–ACE2) | Yes |
| [`docs/assets/preview_v03_antibody_1n8z.png`](assets/preview_v03_antibody_1n8z.png) | `1440×860` | `810.1 KB` | Multi-chain Fab antibody (`1N8Z`) with clickable CDR loops | Yes |
| [`docs/assets/preview_v03_templates_en.png`](assets/preview_v03_templates_en.png) | `1440×860` | `582.3 KB` | English UI showing 2-column `T1`–`T8` visual template selector | Yes |
| [`docs/assets/showcase_v04_diff3d.png`](assets/showcase_v04_diff3d.png) | `1440×860` | `755.9 KB` | 3D red-lost / green-gained `Δ-Diff` overlay + `ΔΔSASA` surface heatmap | Yes |
| [`docs/assets/showcase_v04_bioassembly_pip.png`](assets/showcase_v04_bioassembly_pip.png) | `1440×860` | `849.0 KB` | Crystallographic `ASU → BioAssembly 1` homodimer (`5R84`) + live `T1` Overview PiP | Yes |
| [`docs/assets/showcase_v05_paper_companion.png`](assets/showcase_v05_paper_companion.png) | `1440×900` | `537.5 KB` | High-resolution `0.5.0` Paper Companion capture (`1M17`) | Archive / Showcase |
| [`docs/assets/showcase_v05_obsidian_dark.png`](assets/showcase_v05_obsidian_dark.png) | `1440×900` | `576.5 KB` | High-resolution `0.5.0` Obsidian Dark + Export Drawer capture (`1M17`) | Archive / Showcase |
| [`docs/assets/preview_ui_studio.png`](assets/preview_ui_studio.png) | `2160×1290` | `959.7 KB` | Early `v0.2.0` Studio UI capture (`1M17`) | Archive |
| [`docs/assets/preview_surface_esp.png`](assets/preview_surface_esp.png) | `2160×1290` | `928.6 KB` | `T3` formal-charge surface preview | Archive |
| [`docs/assets/preview_v03_dark_1m17.png`](assets/preview_v03_dark_1m17.png) | `1440×860` | `623.6 KB` | `v0.3.0` dark canvas 3D+2D split (`1M17`) | Archive |
| [`docs/assets/preview_v03_dark_cyclic.png`](assets/preview_v03_dark_cyclic.png) | `1440×860` | `530.5 KB` | `v0.3.0` dark canvas cyclic peptide split (`5O45`) | Archive |
| [`docs/assets/preview_v03_residue_bar.png`](assets/preview_v03_residue_bar.png) | `1440×860` | `564.8 KB` | `v0.3.0` floating residue micro-action capsule & 1D sequence strip | Archive |

---

## 3. Repository Asset Size Check & Pre-Release Media Upload Checklist

- **Added lightweight `demo_v05_*.png` total**: `596.0 KB` across 5 PNGs (all `≤ 136 KB` each).
- **Total `docs/assets/` size**: `~10.3 MB` across 19 PNGs (excluded from PyPI sdist/wheel via `pyproject.toml`).
- **Large video / GIF walkthroughs (`.webm` / `.mp4` / animated GIF)**: **Do not commit large binary recordings directly to Git.** Before public `v0.5.0` release:
  - [ ] Record an optional 6–10 s 360° `.webm` turntable directly from the Export Drawer (`录制 6 秒 360° 视频 (.webm)`).
  - [ ] Attach any demo `.webm`/`.mp4` walkthroughs to the GitHub `v0.5.0` Release assets (or GitHub Issue/Release drag-and-drop CDN) rather than committing multi-megabyte videos into Git history.
  - [ ] After merging `0.5.0` to `main`, verify that every `docs/assets/demo_v05_*.png` image renders cleanly on `https://github.com/cihebiyql/figmol`.
  - [ ] Verify whether PyPI README image URLs need absolute `raw.githubusercontent.com/cihebiyql/figmol/v0.5.0/docs/assets/...` rewriting in a release-only commit or if GitHub-relative paths are acceptable for PyPI (PyPI does not resolve relative repository paths).
