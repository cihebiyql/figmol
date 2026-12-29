# FigMOL GEO, GitHub Metadata & `v0.5.0` Pre-Release Checklist

This document records the verified repository, branch, PyPI, GitHub Release, static showcase, and search-visibility status for FigMOL as of **2026-12-29**, distinguishes **already-live values** from **Phase A local preparations / Phase B pending actions**, and provides a pre-release checklist prior to pushing `main` and enabling GitHub Pages.

> **Search / GEO Principle**: All metadata follows [Google Search Central](https://developers.google.com/search/docs/fundamentals/seo-starter-guide) guidance—accurate entity descriptions, same-origin canonical URLs (`https://cihebiyql.github.io/figmol/`), zero keyword stuffing, zero fabricated ratings/metrics, and **no ranking promises**.

---

## 1. Verified Repository, Branch, Release & PyPI Snapshot

| Dimension | Verified Status | Evidence / Reference |
| :--- | :--- | :--- |
| **GitHub Repository** | `cihebiyql/figmol` (`https://github.com/cihebiyql/figmol`, remote SSH `git@github.com:cihebiyql/figmol.git`) | `git remote -v`, `gh repo view` |
| **Visibility** | **PUBLIC** (`isPrivate: false`) | `gh repo view` |
| **License** | **MIT License** (`LICENSE`, zero GPL runtime deps) | `gh repo view`, [`LICENSE`](../LICENSE) |
| **Default Branch (`origin/main`)** | `bb0077b8c2b655fd2f44f77e3af356c841bffa9b` (`v0.4.1`) | `git rev-parse origin/main` |
| **Candidate Base (`feat/v05-overnight-polish`)** | `950349b9bf1bd65ed7528d6468db0ca129d95094` (115 commits ahead of `origin/main`) | `git rev-parse feat/v05-overnight-polish` |
| **Latest Git Tag & GitHub Release** | **`v0.4.1`** (`f102b3a0285242f762b33a12bf28b7418e77817c`, published `2026-12-25T12:45:01Z`; prior tags: `v0.2.0`, `v0.2.1`, `v0.3.0`, `v0.4.0`) | `gh release list`, `git show-ref --tags` |
| **Latest PyPI Release (`figmol`)** | **`0.4.1`** (`https://pypi.org/project/figmol/`; **`0.5.0` NOT published to PyPI** — do NOT push `v*` tag until PyPI release is intentionally scheduled) | `.github/workflows/release.yml` (`tags: ["v*"]`) |
| **Local Package Metadata Version** | **`0.5.0`** (`pyproject.toml`, `src/figmol/_version.py`, `web/package.json`, `CITATION.cff`; `CHANGELOG.md` under `[Unreleased]`) | Local files |
| **GitHub Pages Static Interactive Showcase** | **Prepared locally in `site/` (Phase A)** for `https://cihebiyql.github.io/figmol/` — **static showcase only** (full 3D/2D/Paper PDF/MCP computation runs strictly locally on `127.0.0.1`); pending Phase B push & Pages deployment | [`site/index.html`](../site/index.html), [`site/og-card.png`](../site/og-card.png) |

---

## 2. GitHub Repository Metadata: Existing vs. Pending Recommended Values

Do **not** push or mutate GitHub settings during Phase A (wait for independent review sign-off and Phase B push + Pages deployment).

### A. Repository Description & Homepage

| Field | Existing Live Value on GitHub | Recommended Pending Value (Apply in Phase B After `main` Push & Pages 200) | Rationale |
| :--- | :--- | :--- | :--- |
| **`description`** | `Open-source local-first PyMOL alternative for publication-grade protein & peptide figures, 3D+2D vector interaction diagrams, Kabsch 3D Δ-Diff, AF3/Boltz-2 batch triage, and 18-tool MCP server.` *(193 chars)* | `Open-source MIT local-first structural biology studio for 3D+2D vector figures, zero-GPL Vector PDF, Paper PDF 3D fact-checking, AF3/Boltz-2 triage, and a 19-tool MCP server.` *(174 chars)* | Updates stale `18-tool` → `19-tool`, highlights `0.5.0` Vector PDF & Paper PDF 3D fact-checking, stays concise (<200 chars), zero keyword stuffing. |
| **`homepageUrl`** | `https://github.com/cihebiyql/figmol#readme` | `https://cihebiyql.github.io/figmol/` *(set ONLY after GitHub Pages returns `HTTP 200`)* | Points directly to the live GitHub Pages Static Interactive Showcase once deployed. |

### B. Repository Topics (GitHub Cap: 20 Topics Maximum)

- **Existing Live Topics (`20/20` slots used)**:
  `2d-interaction-diagram`, `ai4science`, `alphafold3`, `bioinformatics`, `boltz2`, `cyclic-peptides`, `drug-discovery`, `ipsae`, `local-first`, `mcp-server`, `molstar`, `molviewspec`, `open-source`, `protein-ligand-interactions`, `protein-visualization`, `publication-figures`, `pymol-alternative`, `rdkit`, `sasa`, `structural-biology`
- **Optional Swap Candidates (Phase B)**: replace `open-source`, `ai4science` with `vector-pdf`, `antibody-design` (or keep all 20 existing topics unchanged).

---

## 3. Local-Verifiable Static Showcase (`site/`) & Local Studio (`web/`) Metadata Inventory

All character counts below are measured with Python `len(html.unescape(...))` against the checked-in files:

| File | Verified Details & Python `len()` Counts | Local Verification Method |
| :--- | :--- | :--- |
| [`site/index.html`](../site/index.html) | Zero-CDN standalone GitHub Pages static showcase (`https://cihebiyql.github.io/figmol/`): decoded `<title>` **`79 chars`** (raw `83`), decoded `<meta name="description">` **`156 chars`** (raw `160`), `robots: index, follow`, same-origin `canonical`, Open Graph (`og:image` = `https://cihebiyql.github.io/figmol/og-card.png`, `1280×640`), Twitter `summary_large_image`, Schema.org JSON-LD `@graph` (`WebSite` + `SoftwareApplication` + `SoftwareSourceCode`, zero fabricated ratings), 5 interactive scenes with Lightbox, 4-suite interlinks, 19 MCP tools, PowerShell 5.1 commands, and BibTeX copy | Local HTTP server + Playwright headless Chromium (`1440×900` & `390×844`), `0` console/page/network errors, `0` horizontal overflow, `CLS < 0.01`, `tests/test_site_metadata_routes.py` |
| [`site/og-card.png`](../site/og-card.png) | Custom editorial `1280×640` RGB PNG social preview card rendered via Chromium + Pillow, stripped to core `IHDR/IDAT/IEND` chunks only (zero EXIF/text metadata) | Pillow dimensions + PNG chunk audit + direct visual inspection |
| [`site/assets/demo_v05_*.png`](../site/assets/) | 5 verified `1280×800` local Studio screenshots synced from `docs/assets/`, stripped to core `IHDR/PLTE/IDAT/IEND` chunks only | PNG chunk audit + Playwright load check |
| [`site/robots.txt`](../site/robots.txt) | `User-agent: *`, `Allow: /`, same-origin `Sitemap: https://cihebiyql.github.io/figmol/sitemap.xml` | `tests/test_site_metadata_routes.py` |
| [`site/sitemap.xml`](../site/sitemap.xml) | Valid `sitemaps.org/schemas/sitemap/0.9` XML containing same-origin `https://cihebiyql.github.io/figmol/` and `https://cihebiyql.github.io/figmol/llms.txt` | XML parse check + `tests/test_site_metadata_routes.py` |
| [`site/llms.txt`](../site/llms.txt) & [`llms.txt`](../llms.txt) | Synchronized AI-crawler index linking the static showcase (`https://cihebiyql.github.io/figmol/`), 4-suite ecosystem, 19 MCP tools, CLI commands, and honest PyPI `v0.4.1` vs `0.5.0` source status | Markdown & link check |
| [`site/.nojekyll`](../site/.nojekyll) | Empty marker preventing GitHub Pages Jekyll interference | Existence check |
| [`web/index.html`](../web/index.html) | Local Studio HTML shell: decoded `<title>` **`89 chars`** (raw `93`), decoded `<meta name="description">` **`151 chars`** (raw `151`), canonical & JSON-LD `url` aligned to `https://cihebiyql.github.io/figmol/`, `og:image` / `twitter:image` aligned to `https://cihebiyql.github.io/figmol/og-card.png` (`1280×640`) | `Push-Location web; npm run build; Pop-Location` + `tests/test_site_metadata_routes.py` |
| [`web/public/robots.txt`](../web/public/robots.txt) & [`web/public/sitemap.xml`](../web/public/sitemap.xml) | Local FastAPI metadata routes (`Disallow: /api/`, `Disallow: /ws`, `Allow: /`, `Sitemap: https://cihebiyql.github.io/figmol/sitemap.xml`; same-origin sitemap URLs); copied into `src/figmol/static_ui/` on build | `tests/test_site_metadata_routes.py` |

---

## 4. Phase B Launch & Future `v0.5.0` PyPI Checklist

### Phase B: Public `main` Merge & GitHub Pages Static Showcase Launch (No PyPI `v0.5.0` Tag Yet)
- [ ] **Independent Review**: Complete independent Gemini review of this Phase A branch.
- [ ] **Merge & Push `main` (NO `v*` tag)**: Merge into `main` and push via SSH (`git@github.com:cihebiyql/figmol.git`). Do **not** push any `v*` tag yet, because `.github/workflows/release.yml` automatically publishes to PyPI on `tags: ["v*"]`.
- [ ] **Deploy `site/` to GitHub Pages**: GitHub Pages branch deployment supports only `/` or `/docs`; deploy `site/` via a GitHub Actions Pages workflow (`actions/upload-pages-artifact` with `path: site` + `actions/deploy-pages`) or a dedicated `gh-pages` branch carrying `site/` contents at root.
- [ ] **Verify Live HTTP 200**: Confirm `https://cihebiyql.github.io/figmol/`, `/og-card.png`, `/robots.txt`, `/sitemap.xml`, and `/llms.txt` return `HTTP 200`, then update GitHub `homepageUrl` (`https://cihebiyql.github.io/figmol/`) and `description`.
- [ ] **Verify GitHub Actions CI**: Confirm `.github/workflows/ci.yml` passes across `lint-and-typecheck`, `frontend-build`, `test-matrix`, and `browser-and-packaging`.

### Future PyPI `v0.5.0` Release (Separate Scheduled Milestone)
- [ ] Move `CHANGELOG.md` `## [Unreleased]` items into `## [0.5.0] - YYYY-MM-DD` and add `date-released` to `CITATION.cff`.
- [ ] Verify `pyproject.toml`, `src/figmol/_version.py`, `web/package.json`, and `CITATION.cff` all match `0.5.0` (and consider adding `web/public/**` to `[tool.hatch.build.targets.sdist]` `include`).
- [ ] Push annotated tag `v0.5.0` to trigger `.github/workflows/release.yml` (GitHub Release + PyPI OIDC Trusted Publishing), then update PyPI badges (`v0.4.1` → `v0.5.0`) in `README.md`, `site/index.html`, and `llms.txt`.
