## Summary
Describe what changed and why.

## Checklist
- [ ] `ruff check src tests packaging` passes with 0 errors
- [ ] `mypy src/figmol packaging` passes with 0 errors
- [ ] `pytest tests -v` passes (including scientific and security assertions)
- [ ] Frontend builds cleanly (`cd web && npm ci && npm run build`) and `python packaging/collect_third_party_notices.py --check` passes if UI was touched
- [ ] No private paths, proprietary coordinates, or compiled build artifacts committed
- [ ] `README.md` / `CHANGELOG.md` / `methods_snippet` updated if behavior changed
