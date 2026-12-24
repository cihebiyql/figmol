"""Collect full verbatim licenses for all bundled frontend dependencies into THIRD_PARTY_NOTICES.md."""

from __future__ import annotations

import argparse
import json
import sys
from pathlib import Path

ROOT = Path(__file__).resolve().parents[1]
WEB_DIR = ROOT / "web"
LOCK_FILE = WEB_DIR / "package-lock.json"
NODE_MODULES = WEB_DIR / "node_modules"
OUT_FILE = ROOT / "THIRD_PARTY_NOTICES.md"

# Dev-classified packages whose generated code/styles are emitted into static_ui/
SHIPPED_DEV_PACKAGES = {
    "tailwindcss",
}

LICENSE_FILENAMES = (
    "LICENSE",
    "LICENSE.md",
    "LICENSE.txt",
    "LICENSE-MIT",
    "LICENSE-MIT.txt",
    "LICENSE-APACHE",
    "LICENCE",
    "LICENCE.md",
    "LICENCE.txt",
    "COPYING",
)

PYTHON_DEPS = [
    ("gemmi", "MPL-2.0 (unmodified external wheel dependency)", "https://github.com/project-gemmi/gemmi"),
    ("rdkit", "BSD-3-Clause", "https://github.com/rdkit/rdkit"),
    ("numpy", "BSD-3-Clause", "https://github.com/numpy/numpy"),
    ("scipy", "BSD-3-Clause", "https://github.com/scipy/scipy"),
    ("pydantic", "MIT", "https://github.com/pydantic/pydantic"),
    ("pyyaml", "MIT", "https://github.com/yaml/pyyaml"),
    ("fastapi", "MIT", "https://github.com/fastapi/fastapi"),
    ("uvicorn", "BSD-3-Clause", "https://github.com/encode/uvicorn"),
    ("typer", "MIT", "https://github.com/fastapi/typer"),
    ("rich", "MIT", "https://github.com/Textualize/rich"),
    ("mcp", "MIT", "https://github.com/modelcontextprotocol/python-sdk"),
    ("pillow", "MIT-CMU", "https://github.com/python-pillow/Pillow"),
    ("playwright", "Apache-2.0", "https://github.com/microsoft/playwright-python"),
    ("httpx", "BSD-3-Clause", "https://github.com/encode/httpx"),
]


def _find_license_text(pkg_dir: Path) -> str | None:
    for fname in LICENSE_FILENAMES:
        p = pkg_dir / fname
        if p.exists() and p.is_file():
            return p.read_text(encoding="utf-8", errors="replace").strip()
    for p in sorted(pkg_dir.iterdir()):
        if p.is_file() and p.name.lower().startswith(("license", "licence", "copying")):
            return p.read_text(encoding="utf-8", errors="replace").strip()
    return None


def _find_notice_text(pkg_dir: Path) -> str | None:
    for p in sorted(pkg_dir.iterdir()):
        if p.is_file() and p.name.lower().startswith("notice"):
            txt = p.read_text(encoding="utf-8", errors="replace").strip()
            if txt:
                return txt
    return None


def _package_name_from_rel(rel_path: str) -> str:
    return rel_path.split("node_modules/")[-1]


def build_notices_text() -> tuple[str, int]:
    if not LOCK_FILE.exists():
        raise RuntimeError(f"Missing frontend lockfile: {LOCK_FILE}")
    if not NODE_MODULES.exists():
        raise RuntimeError(
            f"Missing {NODE_MODULES}. Run `npm ci` inside web/ before generating THIRD_PARTY_NOTICES.md."
        )

    lock = json.loads(LOCK_FILE.read_text(encoding="utf-8"))
    packages: dict[str, dict[str, object]] = lock.get("packages", {})

    collected: list[tuple[str, str, str, Path]] = []
    seen: set[tuple[str, str]] = set()
    missing_required: list[str] = []
    found_shipped_dev: set[str] = set()

    for rel_path, meta in sorted(packages.items()):
        if not rel_path or not rel_path.startswith("node_modules/"):
            continue
        inferred_name = _package_name_from_rel(rel_path)
        is_dev = meta.get("dev") is True
        is_shipped_dev = inferred_name in SHIPPED_DEV_PACKAGES
        if is_dev and not is_shipped_dev:
            continue
        # TypeScript declaration-only packages emit zero runtime code
        if inferred_name.startswith("@types/"):
            continue

        pkg_dir = WEB_DIR / rel_path
        if not pkg_dir.exists():
            if meta.get("optional") is True and not is_shipped_dev:
                continue
            missing_required.append(rel_path)
            continue

        pkg_json = pkg_dir / "package.json"
        if not pkg_json.exists():
            missing_required.append(f"{rel_path}/package.json")
            continue

        pj = json.loads(pkg_json.read_text(encoding="utf-8"))
        name = str(pj.get("name") or inferred_name)
        ver = str(pj.get("version") or meta.get("version") or "")
        lic = str(pj.get("license") or meta.get("license") or "Unknown")
        if is_shipped_dev:
            found_shipped_dev.add(name)
        if (name, ver) in seen:
            continue
        seen.add((name, ver))
        collected.append((name, ver, lic, pkg_dir))

    if missing_required:
        preview = ", ".join(missing_required[:10])
        raise RuntimeError(
            f"Incomplete web/node_modules: {len(missing_required)} required frontend package(s) missing ({preview}). "
            "Run `npm ci` inside web/ before building a release."
        )

    missing_dev = sorted(SHIPPED_DEV_PACKAGES - found_shipped_dev)
    if missing_dev:
        raise RuntimeError(
            f"Expected shipped CSS/build package(s) missing from web/node_modules: {', '.join(missing_dev)}."
        )

    if not collected:
        raise RuntimeError("No frontend dependencies collected; refusing to write empty THIRD_PARTY_NOTICES.md.")

    lines: list[str] = [
        "# Third-Party Licenses & Notices",
        "",
        "FigMOL is licensed under the MIT License (see [LICENSE](./LICENSE)).",
        "This file is auto-generated from `web/package-lock.json` and `web/node_modules/` during release packaging so that all frontend runtime dependencies (plus `tailwindcss`, whose compiled CSS utilities are bundled into `static_ui/`) retain their full verbatim copyright notice and license text inside distributed wheels and sdists.",
        "",
        "> Note: The table below is a complete superset of the bundled browser runtime (including transitive npm dependencies declared by `molstar` that Vite tree-shakes out of the final browser bundle; pure compile-time `@types/*` declaration packages are excluded).",
        "",
        "---",
        "",
        "## 1. Frontend Runtime & Emitted CSS Dependencies (Full Verbatim Notices)",
        "",
        "| Package | Version | License |",
        "| :--- | :--- | :--- |",
    ]
    for name, ver, lic, _ in collected:
        lines.append(f"| `{name}` | `{ver}` | {lic} |")
    lines.append("")

    for name, ver, lic, pkg_dir in collected:
        lic_txt = _find_license_text(pkg_dir)
        notice_txt = _find_notice_text(pkg_dir)
        lines.append(f"### {name} ({ver}) - {lic}")
        lines.append("")
        if lic_txt:
            lines.append("```text")
            lines.append(lic_txt)
            lines.append("```")
        else:
            lines.append(
                f"Declared license in package.json: `{lic}` (no separate LICENSE file shipped by upstream package)."
            )
        if notice_txt:
            lines.append("")
            lines.append("Upstream `NOTICE`:")
            lines.append("")
            lines.append("```text")
            lines.append(notice_txt)
            lines.append("```")
        lines.append("")

    lines.extend(
        [
            "---",
            "",
            "## 2. Python Runtime Dependencies (Installed Separately via PyPI)",
            "",
            "| Package | License | Project URL |",
            "| :--- | :--- | :--- |",
        ]
    )
    for name, lic, url in PYTHON_DEPS:
        lines.append(f"| `{name}` | {lic} | {url} |")

    lines.extend(
        [
            "",
            "> **License Compatibility Note**: All bundled frontend assets and Python dependencies use permissive OSI-approved licenses (MIT, BSD-3-Clause, Apache-2.0, ISC, 0BSD, MIT-CMU, Python-2.0) or weak file-level copyleft (`gemmi` MPL-2.0, consumed unmodified as an external wheel). No GPL runtime dependencies are required.",
            "",
            "## 3. Benchmark & Sample Structural Data",
            "",
            "See [`benchmarks/ATTRIBUTION.md`](./benchmarks/ATTRIBUTION.md) for RCSB PDB CC0 1.0 Public Domain attributions, original publications, and synthetic fixture disclosures.",
            "",
        ]
    )
    return "\n".join(lines), len(collected)


def main() -> int:
    parser = argparse.ArgumentParser(description="Generate or verify THIRD_PARTY_NOTICES.md.")
    parser.add_argument(
        "--check",
        action="store_true",
        help="Verify that THIRD_PARTY_NOTICES.md is up to date without modifying it.",
    )
    args = parser.parse_args()

    rendered, count = build_notices_text()
    if args.check:
        if not OUT_FILE.exists():
            print(f"ERROR: {OUT_FILE.name} does not exist.", file=sys.stderr)
            return 1
        current = OUT_FILE.read_text(encoding="utf-8").replace("\r\n", "\n")
        if current != rendered:
            print(
                f"ERROR: {OUT_FILE.name} is out of date. Run `python packaging/collect_third_party_notices.py`.",
                file=sys.stderr,
            )
            return 1
        print(f"OK: {OUT_FILE.name} is up to date ({count} frontend packages verified).")
        return 0

    OUT_FILE.write_text(rendered, encoding="utf-8", newline="\n")
    print(f"Generated {OUT_FILE.name}: {count} frontend packages, {OUT_FILE.stat().st_size // 1024} KB")
    return 0


if __name__ == "__main__":
    raise SystemExit(main())
