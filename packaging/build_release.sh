#!/usr/bin/env bash
set -euo pipefail

ROOT="$(cd "$(dirname "${BASH_SOURCE[0]}")/.." && pwd)"
cd "$ROOT"

echo "1. Building static React + Mol* frontend bundle..."
(cd "$ROOT/web" && npm ci && npm run build)

echo "2. Collecting verbatim third-party frontend licenses..."
python3 "$ROOT/packaging/collect_third_party_notices.py"

echo "3. Building Python sdist and wheel (embedding static_ui + licenses)..."
python3 -m build --sdist --wheel

echo "Release artifacts ready under $ROOT/dist/:"
ls -lh "$ROOT/dist/"
