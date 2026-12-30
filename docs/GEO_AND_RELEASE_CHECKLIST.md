# FigMOL GEO, GitHub Metadata & `v0.5.0` Release Checklist

This document records the verified repository, branch, release metadata, static showcase, and search-visibility status for **FigMOL `v0.5.0`** as of **2026-12-30**, distinguishes **completed local release preparations** from **post-review push/tag actions**, and provides the verification inventory for GitHub Release + PyPI (`v0.5.0`) publishing.

> **Search / GEO Principle**: All metadata follows [Google Search Central](https://developers.google.com/search/docs/fundamentals/seo-starter-guide) guidance—accurate entity descriptions, same-origin canonical URLs (`https://cihebiyql.github.io/figmol/`), zero keyword stuffing, zero fabricated ratings/metrics, and **no ranking promises**.

---

## 1. Verified Repository, Branch, Release & Metadata Snapshot

| Dimension | Verified Status | Evidence / Reference |
| :--- | :--- | :--- |
| **GitHub Repository** | `cihebiyql/figmol` (`https://github.com/cihebiyql/figmol`, remote SSH `git@github.com:cihebiyql/figmol.git`) | `git remote -v` |
| **Visibility & License** | **PUBLIC** · **MIT License** (`LICENSE`, zero GPL runtime deps) | [`LICENSE`](../LICENSE), [`THIRD_PARTY_NOTICES.md`](../THIRD_PARTY_NOTICES.md) |
| **Remote `origin/main` Prior to Release Push** | `d72209fdebc6dfc775100621a25079a4ab1bfaee` (`fix(ci): make Python THIRD_PARTY_NOTICES table deterministic across PyPI releases`) | `git rev-parse origin/main` |
| **Verified `v0.5.0` Base (`main` Pre-Metadata)** | `998e0cb0fb38854f87ef0d0be16505c2efb3e27b` (8 scientific Paper Companion commits ahead of `origin/main`) | `git log origin/main..HEAD` |
| **Package & Citation Version Sources** | All aligned to **`0.5.0`**: `pyproject.toml`, `src/figmol/_version.py`, `web/package.json`, `web/package-lock.json`, `CITATION.cff` (`date-released: "2026-12-30"`), `CHANGELOG.md` (`## [0.5.0] - 2026-12-30`), `site/index.html` (JSON-LD `softwareVersion`/`version` + BibTeX), `web/index.html` (JSON-LD `softwareVersion`) | [`.github/workflows/release.yml`](../.github/workflows/release.yml), [`tests/test_site_metadata_routes.py`](../tests/test_site_metadata_routes.py) |
| **Release Automation (`v0.5.0` Tag)** | Pushing annotated tag **`v0.5.0`** triggers `.github/workflows/release.yml` (verifies `tag == pyproject.toml == web/package.json == src/figmol/_version.py`, runs full-stack license gate, lint/typecheck, non-browser pytest, `python -m build`, `twine check --strict`, publishes GitHub Release + PyPI OIDC Trusted Publishing) | [`.github/workflows/release.yml`](../.github/workflows/release.yml) |
| **GitHub Pages Static Interactive Showcase** | **`site/`** targeting `https://cihebiyql.github.io/figmol/` — **static showcase only** (no cloud backend; full 3D/2D/Paper PDF/MCP computation runs strictly locally on `127.0.0.1`) | [`site/index.html`](../site/index.html), [`site/og-card.png`](../site/og-card.png) |

---

## 2. GitHub Repository Metadata: Prior vs. Recommended `v0.5.0` Values

### A. Repository Description & Homepage

| Field | Prior Value on GitHub | Recommended `v0.5.0` Value (Confirm After `main` Push & Pages 200) | Rationale |
| :--- | :--- | :--- | :--- |
| **`description`** | `Open-source local-first PyMOL alternative for publication-grade protein & peptide figures, 3D+2D vector interaction diagrams, Kabsch 3D Δ-Diff, AF3/Boltz-2 batch triage, and 18-tool MCP server.` *(193 chars)* | `Open-source MIT local-first structural biology studio for 3D+2D vector figures, zero-GPL Vector PDF, Paper PDF 3D fact-checking, AF3/Boltz-2 triage, and a 19-tool MCP server.` *(174 chars)* | Updates `18-tool` → `19-tool`, highlights `v0.5.0` Vector PDF & Paper PDF 3D fact-checking, stays concise (<200 chars), zero keyword stuffing. |
| **`homepageUrl`** | `https://github.com/cihebiyql/figmol#readme` | `https://cihebiyql.github.io/figmol/` *(set after verifying GitHub Pages returns `HTTP 200`)* | Points directly to the live GitHub Pages Static Interactive Showcase. |

### B. Repository Topics (GitHub Cap: 20 Topics Maximum)

- **Existing Topics (`20/20` slots used)**:
  `2d-interaction-diagram`, `ai4science`, `alphafold3`, `bioinformatics`, `boltz2`, `cyclic-peptides`, `drug-discovery`, `ipsae`, `local-first`, `mcp-server`, `molstar`, `molviewspec`, `open-source`, `protein-ligand-interactions`, `protein-visualization`, `publication-figures`, `pymol-alternative`, `rdkit`, `sasa`, `structural-biology`
- **Optional Swap Candidates**: replace `open-source`, `ai4science` with `vector-pdf`, `antibody-design` (or keep all 20 existing topics unchanged).

---

## 3. Local-Verifiable Static Showcase (`site/`) & Local Studio (`web/`) Metadata Inventory

All character counts below are measured with Python `len(html.unescape(...))` against the checked-in files:

| File | Verified Details & Python `len()` Counts | Local Verification Method |
| :--- | :--- | :--- |
| [`site/index.html`](../site/index.html) | Zero-CDN standalone GitHub Pages static showcase (`https://cihebiyql.github.io/figmol/`): decoded `<title>` **`79 chars`** (raw `83`), decoded `<meta name="description">` **`156 chars`** (raw `160`), `robots: index, follow`, same-origin `canonical`, Open Graph (`og:image` = `https://cihebiyql.github.io/figmol/og-card.png`, `1280×640`), Twitter `summary_large_image`, Schema.org JSON-LD `@graph` (`WebSite` + `SoftwareApplication` `softwareVersion: "0.5.0"` + `SoftwareSourceCode` `version: "0.5.0"`, zero fabricated ratings), 5 interactive scenes with Lightbox, 4-suite interlinks, 19 MCP tools, `v0.5.0` PyPI + PowerShell 5.1 source commands, and BibTeX synced verbatim to `CITATION.cff` (`version = {0.5.0}`, `year = {2026}`) | Local HTTP server + Playwright headless Chromium (`1440×900` & `390×844`), `0` console/page/request/external errors, `0` horizontal overflow, `CLS = 0`, `tests/test_site_metadata_routes.py` |
| [`site/og-card.png`](../site/og-card.png) | Custom editorial `1280×640` RGB PNG social preview card rendered via Chromium + Pillow, stripped to core `IHDR/IDAT/IEND` chunks only (zero EXIF/text metadata) | Pillow dimensions + PNG chunk audit |
| [`site/assets/demo_v05_*.png`](../site/assets/) | 5 verified `1280×800` local Studio screenshots synced from `docs/assets/`, stripped to core `IHDR/PLTE/IDAT/IEND` chunks only | PNG chunk audit + Playwright load check |
| [`site/robots.txt`](../site/robots.txt) | `User-agent: *`, `Allow: /`, same-origin `Sitemap: https://cihebiyql.github.io/figmol/sitemap.xml` | `tests/test_site_metadata_routes.py` |
| [`site/sitemap.xml`](../site/sitemap.xml) | Valid `sitemaps.org/schemas/sitemap/0.9` XML containing same-origin `https://cihebiyql.github.io/figmol/` and `https://cihebiyql.github.io/figmol/llms.txt` | XML parse check + `tests/test_site_metadata_routes.py` |
| [`site/llms.txt`](../site/llms.txt) & [`llms.txt`](../llms.txt) | Byte-identical synchronized AI-crawler index linking the static showcase (`https://cihebiyql.github.io/figmol/`), 4-suite ecosystem, 19 MCP tools, CLI commands, and `v0.5.0` PyPI + source release status | `tests/test_site_metadata_routes.py` equality assertion |
| [`site/.nojekyll`](../site/.nojekyll) | Empty marker preventing GitHub Pages Jekyll interference | Existence check |
| [`web/index.html`](../web/index.html) | Local Studio HTML shell: decoded `<title>` **`89 chars`** (raw `93`), decoded `<meta name="description">` **`151 chars`** (raw `151`), canonical & JSON-LD `url` aligned to `https://cihebiyql.github.io/figmol/`, `softwareVersion: "0.5.0"`, `og:image` / `twitter:image` aligned to `https://cihebiyql.github.io/figmol/og-card.png` (`1280×640`) | `Push-Location web; npm run build; Pop-Location` + `tests/test_site_metadata_routes.py` |
| [`web/public/robots.txt`](../web/public/robots.txt) & [`web/public/sitemap.xml`](../web/public/sitemap.xml) | Local FastAPI metadata routes (`Disallow: /api/`, `Disallow: /ws`, `Allow: /`, `Sitemap: https://cihebiyql.github.io/figmol/sitemap.xml`; same-origin sitemap URLs); copied into `src/figmol/static_ui/` on build and included in sdist (`pyproject.toml` `web/public/**`) | `tests/test_site_metadata_routes.py` |

---

## 4. `v0.5.0` Release Execution Checklist

### Completed Locally (Pre-Review)
- [x] Verify `.github/workflows/release.yml` tag/version parity gate (`tag == pyproject.toml == web/package.json == src/figmol/_version.py`), license check, lint/typecheck, non-browser pytest, sdist/wheel build, `twine check --strict`, GitHub Release, and PyPI OIDC Trusted Publishing steps.
- [x] Finalize `CHANGELOG.md` (`## [0.5.0] - 2026-12-30`) and `CITATION.cff` (`version: "0.5.0"`, `date-released: "2026-12-30"`).
- [x] Synchronize `README.md`, `docs/SHOWCASE.md`, `llms.txt`, `site/llms.txt`, `site/index.html` (JSON-LD `softwareVersion`/`version` + BibTeX aligned verbatim with `CITATION.cff`), `docs/GEO_AND_RELEASE_CHECKLIST.md`, and `tests/test_site_metadata_routes.py` to `v0.5.0`.
- [x] Verify `web/` production build (`npm run build`), Playwright `site/index.html` (`1440×900` & `390×844`, `0` errors, `0` horizontal overflow, `CLS = 0`), targeted pytest gates, out-of-tree `python -m build --sdist --wheel` + `twine check --strict`, `ruff`, `mypy`, `collect_third_party_notices.py --check`, and `git diff --check`.

### Post-Review Push & Release Steps
- [ ] **Independent Review**: Complete independent review sign-off on the release-prep commit.
- [ ] **Merge & Push `main`**: Fast-forward/merge into `main` and push via SSH (`git@github.com:cihebiyql/figmol.git`).
- [ ] **Verify CI on `main`**: Confirm `.github/workflows/ci.yml` passes across `lint-and-typecheck`, `frontend-build`, `test-matrix`, and `browser-and-packaging`.
- [ ] **Create & Push Annotated Tag `v0.5.0`**: `git tag -a v0.5.0 -m "Release FigMOL v0.5.0"` and push tag to trigger `.github/workflows/release.yml` (GitHub Release + PyPI `figmol==0.5.0` via OIDC Trusted Publishing).
- [ ] **Verify Live Endpoints**: Confirm PyPI `https://pypi.org/project/figmol/0.5.0/`, GitHub Release `v0.5.0`, and GitHub Pages (`https://cihebiyql.github.io/figmol/`, `/og-card.png`, `/robots.txt`, `/sitemap.xml`, `/llms.txt`) return `HTTP 200`, and confirm GitHub repository `description` and `homepageUrl`.
