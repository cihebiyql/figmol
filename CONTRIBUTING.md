# Contributing to FigMOL

Thank you for your interest in contributing to **FigMOL**! We welcome bug reports, scientific threshold refinements, new publication figure templates (`T9+`), frontend polish, and documentation improvements.

## Development Setup

### Prerequisites
- Python **3.11+** (recommended: managed via [`uv`](https://docs.astral.sh/uv/))
- Node.js **20+** and `npm` (required only when building or modifying `web/`)
- Microsoft Edge, Google Chrome, or Playwright Chromium (for headless 300/600 DPI rendering)

### Local Environment
```bash
git clone https://github.com/cihebiyql/figmol.git
cd figmol

# 1. Python environment with dev tools
uv venv --python 3.12 .venv
# Linux/macOS: source .venv/bin/activate
# Windows:     .venv\Scripts\activate
uv pip install -e ".[dev]"

# 2. Build static frontend into src/figmol/static_ui/
cd web
npm ci
npm run build
cd ..

# 3. Install Playwright Chromium if no system Edge/Chrome is present
playwright install chromium
```

## Running Checks Before Opening a PR

```bash
# Lint & formatting
ruff check src tests packaging

# Type checking
mypy src/figmol packaging

# Full acceptance test suite
pytest tests -v

# Frontend typecheck, production build & license notices check
cd web && npm run build && cd .. && python packaging/collect_third_party_notices.py --check
```

## Adding a New Publication Template

1. Add a new declarative YAML recipe under `src/figmol/templates/recipes/` following the `TemplateRecipe` schema in `src/figmol/spec/models.py`.
2. Ensure all rendered interaction types and surface color mappings are reflected accurately in `generate_methods_snippet()` (`src/figmol/compiler/mvs_compiler.py`) — never leave Methods out of sync with the figure.
3. Add a deterministic regression test in `tests/test_gates.py` verifying scientific correctness, zero label overlap, and DPI consistency.

## Scientific Accuracy Standards

- Never fabricate experimental data or mislabel synthetic test fixtures as real model predictions.
- Keep `auth_seq_id` and `label_seq_id` numbering strictly separated.
- Any new interaction detector must enforce real donor/acceptor chemistry and geometric criteria, not distance-only heuristics.

## Pull Request Process

1. Fork the repository and create a feature branch from `main`.
2. Keep commits focused and well-scoped.
3. Ensure `ruff`, `mypy`, `pytest`, and `web` build all pass.
4. Fill out the Pull Request template with a clear summary and screenshots for visual changes.
