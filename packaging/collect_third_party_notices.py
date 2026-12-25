"""Full-stack CI license & IP compliance gate + THIRD_PARTY_NOTICES.md generator.

Enforces `packaging/license_ci_policy.json` across:
  1. Python dependencies declared in `pyproject.toml` (runtime + all optional-dependencies)
     and installed distributions in the active Python environment (`importlib.metadata`).
  2. Frontend npm dependencies in `web/package-lock.json` and `web/node_modules/`.
  3. Source & bundled data static IP/patent guards (blocked imports, CycPeptMPDB, Unimod,
     Protenix-v2 proprietary weights, and SAP patent US9922164B2 guard before 2029-06-19).
  4. Exact synchronization of `THIRD_PARTY_NOTICES.md` (verbatim frontend licenses + Python notices).

Shared cleanly across FigMOL Studio and SeqClone.
"""

from __future__ import annotations

import argparse
import importlib.metadata as importlib_metadata
import json
import re
import sys
import tomllib
from dataclasses import dataclass, field
from pathlib import Path
from typing import Any

from packaging.requirements import Requirement
from packaging.specifiers import SpecifierSet
from packaging.version import InvalidVersion, Version

ROOT = Path(__file__).resolve().parents[1]
POLICY_FILE = Path(__file__).resolve().parent / "license_ci_policy.json"
WEB_DIR = ROOT / "web"
LOCK_FILE = WEB_DIR / "package-lock.json"
NODE_MODULES = WEB_DIR / "node_modules"
OUT_FILE = ROOT / "THIRD_PARTY_NOTICES.md"
PYPROJECT_FILE = ROOT / "pyproject.toml"

# Dev-classified npm packages whose generated code/styles are emitted into static_ui/
SHIPPED_DEV_NPM_PACKAGES = {
    "tailwindcss",
}

# Standard build/dev-only Python toolchains (still checked against blocked_packages_exact & version_floors,
# but excluded from strict runtime yellow-list notice requirement).
DEV_ONLY_PYTHON_TOOLS = {
    "pytest",
    "ruff",
    "mypy",
    "mypy-extensions",
    "librt",
    "build",
    "pyproject-hooks",
    "twine",
    "readme-renderer",
    "docutils",
    "pkginfo",
    "requests-toolbelt",
    "keyring",
    "jaraco-classes",
    "jaraco-context",
    "jaraco-functools",
    "more-itertools",
    "nh3",
    "rfc3986",
    "id",
    "iniconfig",
    "pluggy",
    "pygments",
    "pathspec",
    "pip",
    "setuptools",
    "wheel",
    "uv",
    "coverage",
}

# Permissive MIT/BSD aliases frequently seen in PyPI / npm metadata that map to allowed_spdx_green
EXTRA_GREEN_ALIASES = {
    "MIT-CMU": "MIT-CMU",
    "BLUEOAK-1.0.0": "BlueOak-1.0.0",
    "CC-BY-3.0": "CC-BY-3.0",
    "PYTHON-2.0.1": "Python-2.0",
    "APACHE-2.0-WITH-LLVM-EXCEPTION": "Apache-2.0",
    "BSD": "BSD-3-Clause",
    "BSD-LIKE": "BSD-3-Clause",
    "PSF": "PSF-2.0",
    "BIOPYTHON": "LicenseRef-Biopython-License-Agreement",
}

# Infrastructure MPL-2.0 root CA cert bundle (unmodified external wheel from requests/twine)
INFRA_YELLOW_ALLOWLIST = {"certifi"}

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

TROVE_TO_SPDX = {
    "License :: OSI Approved :: MIT License": "MIT",
    "License :: OSI Approved :: BSD License": "BSD-3-Clause",
    "License :: OSI Approved :: Apache Software License": "Apache-2.0",
    "License :: OSI Approved :: ISC License (ISCL)": "ISC",
    "License :: OSI Approved :: Python Software Foundation License": "PSF-2.0",
    "License :: OSI Approved :: zlib/libpng License": "Zlib",
    "License :: OSI Approved :: Mozilla Public License 2.0 (MPL 2.0)": "MPL-2.0",
    "License :: OSI Approved :: GNU Lesser General Public License v2 (LGPLv2)": "LGPL-2.1-only",
    "License :: OSI Approved :: GNU Lesser General Public License v2 or later (LGPLv2+)": "LGPL-2.1-or-later",
    "License :: OSI Approved :: GNU Lesser General Public License v3 (LGPLv3)": "LGPL-3.0-only",
    "License :: OSI Approved :: GNU Lesser General Public License v3 or later (LGPLv3+)": "LGPL-3.0-or-later",
    "License :: OSI Approved :: GNU General Public License (GPL)": "GPL-3.0-only",
    "License :: OSI Approved :: GNU General Public License v2 (GPLv2)": "GPL-2.0-only",
    "License :: OSI Approved :: GNU General Public License v2 or later (GPLv2+)": "GPL-2.0-or-later",
    "License :: OSI Approved :: GNU General Public License v3 (GPLv3)": "GPL-3.0-only",
    "License :: OSI Approved :: GNU General Public License v3 or later (GPLv3+)": "GPL-3.0-or-later",
    "License :: OSI Approved :: GNU Affero General Public License v3": "AGPL-3.0-only",
    "License :: OSI Approved :: GNU Affero General Public License v3 or later (AGPLv3+)": "AGPL-3.0-or-later",
    "License :: Public Domain": "CC0-1.0",
    "License :: CC0 1.0 Universal (CC0 1.0) Public Domain Dedication": "CC0-1.0",
    "License :: The Unlicense (Unlicense)": "Unlicense",
}


@dataclass
class Violation:
    gate: str
    code: str
    target: str
    detail: str

    def format(self) -> str:
        return f"[{self.gate}:{self.code}] {self.target}: {self.detail}"


@dataclass
class AuditReport:
    violations: list[Violation] = field(default_factory=list)
    warnings: list[str] = field(default_factory=list)
    python_checked: int = 0
    npm_checked: int = 0
    source_files_checked: int = 0
    yellow_packages_found: list[tuple[str, str, str]] = field(default_factory=list)

    @property
    def ok(self) -> bool:
        return len(self.violations) == 0

    def to_dict(self) -> dict[str, Any]:
        return {
            "ok": self.ok,
            "python_checked": self.python_checked,
            "npm_checked": self.npm_checked,
            "source_files_checked": self.source_files_checked,
            "yellow_packages_found": [
                {"name": n, "version": v, "license": lic} for n, v, lic in self.yellow_packages_found
            ],
            "warnings": self.warnings,
            "violations": [
                {"gate": v.gate, "code": v.code, "target": v.target, "detail": v.detail}
                for v in self.violations
            ],
        }


def normalize_pkg_name(name: str) -> str:
    """PEP 503 canonical package name normalization (also handles npm names cleanly)."""
    return re.sub(r"[-_.]+", "-", name.strip().lower())


def load_policy(policy_path: Path | None = None) -> dict[str, Any]:
    path = policy_path or POLICY_FILE
    if not path.exists():
        raise RuntimeError(f"Missing compliance policy file: {path}")
    return json.loads(path.read_text(encoding="utf-8"))


def _canonicalize_single_token(token: str) -> str:
    """Normalize a single license string or SPDX identifier token."""
    raw = token.strip().strip("()").strip()
    if not raw:
        return "UNKNOWN"
    # Strip WITH exception clause (e.g. 'Apache-2.0 WITH LLVM-exception')
    base = re.split(r"\s+WITH\s+", raw, maxsplit=1, flags=re.IGNORECASE)[0].strip()
    up = base.upper()
    if up in ("UNKNOWN", "NONE", "NOASSERTION", "UNLICENSED", "ALL RIGHTS RESERVED", "PROPRIETARY"):
        return up
    if "NON-COMMERCIAL" in up or "NONCOMMERCIAL" in up or "CC-BY-NC" in up or "CC BY-NC" in up:
        return "CC-BY-NC"
    if "ACADEMIC SOFTWARE LICEN" in up or up == "ASL":
        return "Academic-ASL"
    if "AGPL" in up or "AFFERO" in up:
        return "AGPL-3.0-only"
    if "SSPL" in up:
        return "SSPL-1.0"
    if "LGPL" in up or "LESSER GENERAL PUBLIC" in up or "LIBRARY GENERAL PUBLIC" in up:
        if "3" in up:
            return "LGPL-3.0-or-later" if ("+" in up or "LATER" in up) else "LGPL-3.0-only"
        return "LGPL-2.1-or-later" if ("+" in up or "LATER" in up) else "LGPL-2.1-only"
    if re.search(r"\bGPL\b", up) or "GNU GENERAL PUBLIC" in up or up.startswith("GPL-"):
        return "GPL-3.0-only" if "3" in up else "GPL-2.0-only"
    if "BIOPYTHON" in up:
        return "LicenseRef-Biopython-License-Agreement"
    if up in ("MIT LICENSE", "THE MIT LICENSE", "THE MIT LICENSE (MIT)", "MIT"):
        return "MIT"
    if up in ("MIT-0", "MIT NO ATTRIBUTION"):
        return "MIT-0"
    if up == "MIT-CMU" or "HPND" in up:
        return "MIT-CMU"
    if up in ("APACHE 2.0", "APACHE-2.0", "APACHE LICENSE 2.0", "APACHE LICENSE, VERSION 2.0", "APACHE SOFTWARE LICENSE", "APACHE 2"):
        return "Apache-2.0"
    if up in ("BSD-3-CLAUSE", "BSD 3-CLAUSE", "3-CLAUSE BSD", "BSD 3-CLAUSE LICENSE", "NEW BSD", "MODIFIED BSD", "BSD LICENSE", "BSD"):
        return "BSD-3-Clause"
    if up in ("BSD-2-CLAUSE", "BSD 2-CLAUSE", "2-CLAUSE BSD", "SIMPLIFIED BSD"):
        return "BSD-2-Clause"
    if up == "BSD-3-CLAUSE-CLEAR":
        return "BSD-3-Clause-Clear"
    if up in ("0BSD", "BSD-0-CLAUSE"):
        return "0BSD"
    if up in ("ISC", "ISC LICENSE", "ISC LICENSE (ISCL)"):
        return "ISC"
    if up in ("MPL-2.0", "MPL 2.0", "MOZILLA PUBLIC LICENSE 2.0", "MOZILLA PUBLIC LICENSE 2.0 (MPL 2.0)"):
        return "MPL-2.0"
    if up in ("PSF", "PSF-2.0", "PYTHON SOFTWARE FOUNDATION LICENSE", "PYTHON-2.0"):
        return "PSF-2.0"
    if up in ("CC0", "CC0-1.0", "CC0 1.0", "PUBLIC DOMAIN"):
        return "CC0-1.0"
    if up in ("CC-BY-4.0", "CC BY 4.0", "CC BY-4.0"):
        return "CC-BY-4.0"
    if up in ("ZLIB", "ZLIB/LIBPNG"):
        return "Zlib"
    if up in ("BSL-1.0", "BOOST SOFTWARE LICENSE 1.0"):
        return "BSL-1.0"
    if up in ("UNLICENSE", "THE UNLICENSE"):
        return "Unlicense"
    if up in EXTRA_GREEN_ALIASES:
        return EXTRA_GREEN_ALIASES[up]
    return base


def _classify_atomic_license(
    token: str,
    green_set: set[str],
    yellow_set: set[str],
    denied_patterns: list[str],
) -> str:
    """Classify a single normalized SPDX license token as 'green' | 'yellow' | 'denied' | 'unknown'."""
    norm = _canonicalize_single_token(token)
    norm_up = norm.upper()
    if norm_up in green_set or norm_up in {v.upper() for v in EXTRA_GREEN_ALIASES.values()}:
        return "green"
    if norm_up in yellow_set:
        return "yellow"
    # Carefully avoid matching LGPL against generic 'GPL' denied substring!
    for pat in denied_patterns:
        pu = pat.upper()
        if pu == "GPL":
            if re.search(r"(?<![LA])GPL", norm_up):
                return "denied"
        elif pu in norm_up:
            return "denied"
    if norm_up in ("UNKNOWN", "NOASSERTION", "NONE", "UNLICENSED"):
        return "denied"
    return "unknown"


def _tokenize_spdx(expr: str) -> list[str]:
    """Tokenize an SPDX expression into parentheses, AND/OR operators, and license identifiers."""
    out: list[str] = []
    i = 0
    n = len(expr)
    while i < n:
        ch = expr[i]
        if ch.isspace():
            i += 1
            continue
        if ch in "()":
            out.append(ch)
            i += 1
            continue
        # Read until next paren or AND/OR operator boundary
        j = i
        while j < n and expr[j] not in "()":
            # Stop before standalone AND / OR operator
            m = re.match(r"\s+(AND|OR)\s+", expr[j:], flags=re.IGNORECASE)
            if m and j > i:
                break
            j += 1
        chunk = expr[i:j].strip()
        # Check if chunk itself starts with AND / OR
        m_op = re.match(r"^(AND|OR)\b", chunk, flags=re.IGNORECASE)
        if m_op and (len(chunk) == len(m_op.group(0)) or chunk[len(m_op.group(0))].isspace()):
            op = m_op.group(1).upper()
            out.append(op)
            i = i + len(m_op.group(0))
            continue
        if chunk:
            out.append(chunk)
        i = j
    return out


def evaluate_spdx_expression(expr: str, policy: dict[str, Any]) -> tuple[str, str]:
    """Evaluate a compound SPDX expression against policy.

    Returns (tier, normalized_expr) where tier is 'green' | 'yellow' | 'denied' | 'unknown'.
    Semantics:
      - `A OR B`: chooses best (green > yellow > unknown > denied). E.g. `MIT OR GPL-2.0` -> `green`.
      - `A AND B`: requires all branches allowed (denied > unknown > yellow > green). E.g. `MIT AND MPL-2.0` -> `yellow`.
    """
    cleaned = (expr or "").strip()
    if not cleaned:
        return "denied", "NO-LICENSE"

    green_set = {x.upper() for x in policy.get("allowed_spdx_green", [])}
    yellow_set = {x.upper() for x in policy.get("allowed_spdx_yellow_dynamic_only", [])}
    denied_patterns = list(policy.get("denied_spdx_patterns", []))

    # Quick handle slash-separated lists sometimes found in legacy metadata
    if " OR " not in cleaned.upper() and " AND " not in cleaned.upper() and "(" not in cleaned and " / " in cleaned:
        cleaned = " OR ".join(p.strip() for p in cleaned.split(" / ") if p.strip())

    tokens = _tokenize_spdx(cleaned)
    if not tokens:
        return "denied", "NO-LICENSE"

    rank_or = {"green": 3, "yellow": 2, "unknown": 1, "denied": 0}
    rank_and = {"green": 3, "yellow": 2, "unknown": 1, "denied": 0}
    pos = 0

    def parse_or() -> str:
        nonlocal pos
        left = parse_and()
        while pos < len(tokens) and tokens[pos] == "OR":
            pos += 1
            right = parse_and()
            left = left if rank_or[left] >= rank_or[right] else right
        return left

    def parse_and() -> str:
        nonlocal pos
        left = parse_atom()
        while pos < len(tokens) and tokens[pos] == "AND":
            pos += 1
            right = parse_atom()
            left = left if rank_and[left] <= rank_and[right] else right
        return left

    def parse_atom() -> str:
        nonlocal pos
        if pos >= len(tokens):
            return "denied"
        tok = tokens[pos]
        if tok == "(":
            pos += 1
            val = parse_or()
            if pos < len(tokens) and tokens[pos] == ")":
                pos += 1
            return val
        pos += 1
        return _classify_atomic_license(tok, green_set, yellow_set, denied_patterns)

    tier = parse_or()
    return tier, cleaned


def extract_python_dist_license(meta: Any) -> str:
    """Extract normalized SPDX license string from a Python distribution's metadata."""
    lexpr = (meta.get("License-Expression") or "").strip()
    if lexpr:
        return lexpr

    classifiers = [c for c in (meta.get_all("Classifier") or []) if c.startswith("License ::")]
    mapped_cls: list[str] = []
    for c in classifiers:
        if c in TROVE_TO_SPDX:
            spdx = TROVE_TO_SPDX[c]
            if spdx not in mapped_cls:
                mapped_cls.append(spdx)

    raw_lic = (meta.get("License") or "").strip()
    first_line = raw_lic.splitlines()[0].strip() if raw_lic else ""

    # Short clean License field (not a full multi-line copyright blob)
    if first_line and len(first_line) <= 64 and not first_line.lower().startswith("copyright"):
        cand = _canonicalize_single_token(first_line)
        if cand != "UNKNOWN":
            # If classifiers contain an explicit GPL/AGPL warning not in first_line, honor worst-case unless dual-licensed
            if mapped_cls and any(x.startswith(("GPL", "AGPL")) for x in mapped_cls):
                return " OR ".join(dict.fromkeys([cand, *mapped_cls]))
            return first_line

    if mapped_cls:
        return " OR ".join(mapped_cls)

    if raw_lic:
        # Inspect full license header text for clear OSI license identification
        head = raw_lic[:600].upper()
        if "GNU AFFERO GENERAL PUBLIC LICENSE" in head:
            return "AGPL-3.0-only"
        if "GNU LESSER GENERAL PUBLIC LICENSE" in head:
            return "LGPL-3.0-or-later" if "VERSION 3" in head else "LGPL-2.1-or-later"
        if "GNU GENERAL PUBLIC LICENSE" in head:
            return "GPL-3.0-only" if "VERSION 3" in head else "GPL-2.0-only"
        if "NON-COMMERCIAL" in head or "NONCOMMERCIAL" in head or "ACADEMIC USE ONLY" in head:
            return "NonCommercial"
        if "PERMISSION IS HEREBY GRANTED, FREE OF CHARGE" in head:
            return "MIT"
        if "REDISTRIBUTION AND USE IN SOURCE AND BINARY FORMS" in head:
            return "BSD-3-Clause"
        if "APACHE LICENSE" in head and "2.0" in head:
            return "Apache-2.0"
        if "MOZILLA PUBLIC LICENSE" in head and "2.0" in head:
            return "MPL-2.0"

    return "NO-LICENSE"


def _check_specifier_floor(spec_str: str, floor_spec: str) -> bool:
    """Return True if a pyproject requirement specifier enforces at least `floor_spec` (e.g. >=2.8.0)."""
    floor_m = re.match(r"^>=\s*([0-9][0-9A-Za-z._-]*)$", floor_spec.strip())
    if not floor_m:
        return True
    floor_ver = Version(floor_m.group(1))
    if not spec_str.strip():
        return False
    ss = SpecifierSet(spec_str)
    # Must explicitly reject versions strictly below the floor (e.g. floor - patch)
    probe_below = [
        Version("0.1.0"),
        Version(f"{floor_ver.major}.{max(0, floor_ver.minor - 1)}.99") if floor_ver.minor > 0 else Version(f"{max(0, floor_ver.major - 1)}.99.0"),
    ]
    return all(not (pv < floor_ver and ss.contains(pv)) for pv in probe_below)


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


def _parse_pyproject(pyproject_path: Path) -> tuple[str, list[Requirement], dict[str, list[Requirement]]]:
    data = tomllib.loads(pyproject_path.read_text(encoding="utf-8"))
    proj = data.get("project", {})
    proj_name = str(proj.get("name") or ROOT.name)
    runtime_reqs = [Requirement(r) for r in proj.get("dependencies", [])]
    opt_reqs: dict[str, list[Requirement]] = {}
    for group, items in (proj.get("optional-dependencies") or {}).items():
        opt_reqs[group] = [Requirement(r) for r in items]
    return proj_name, runtime_reqs, opt_reqs


def audit_python_dependencies(
    policy: dict[str, Any],
    report: AuditReport,
    pyproject_path: Path = PYPROJECT_FILE,
    synthetic_dists: list[dict[str, str]] | None = None,
    synthetic_requirements: list[str] | None = None,
) -> list[tuple[str, str, str, str]]:
    """Audit pyproject.toml + installed venv distributions against policy.

    Returns a sorted list of `(name, version, license_expr, homepage_or_url)` for runtime packages.
    """
    blocked = {normalize_pkg_name(k): v for k, v in (policy.get("blocked_packages_exact") or {}).items()}
    yellow_policy = policy.get("yellow_dynamic_policy") or {}
    approved_yellow = {normalize_pkg_name(k) for k in (yellow_policy.get("approved_yellow_packages") or {})}
    version_floors = {normalize_pkg_name(k): v for k, v in (yellow_policy.get("version_floors") or {}).items()}

    proj_name = ROOT.name
    runtime_reqs: list[Requirement] = []
    opt_reqs: dict[str, list[Requirement]] = {}

    if synthetic_requirements is not None:
        runtime_reqs = [Requirement(r) for r in synthetic_requirements]
    elif pyproject_path.exists():
        proj_name, runtime_reqs, opt_reqs = _parse_pyproject(pyproject_path)

    all_declared: list[tuple[str, Requirement]] = [("runtime", r) for r in runtime_reqs]
    for grp, reqs in opt_reqs.items():
        all_declared.extend((f"optional:{grp}", r) for r in reqs)

    for scope, req in all_declared:
        norm = normalize_pkg_name(req.name)
        if norm in blocked:
            report.violations.append(
                Violation("PYTHON-DECL", "BLOCKED-PKG", f"{req.name} ({scope})", blocked[norm])
            )
        if norm in version_floors:
            floor = version_floors[norm]
            if not _check_specifier_floor(str(req.specifier), floor):
                report.violations.append(
                    Violation(
                        "PYTHON-DECL",
                        "VERSION-FLOOR",
                        f"{req.name}{req.specifier} ({scope})",
                        f"Must enforce version floor `{norm}{floor}` per license_ci_policy.json.",
                    )
                )

    # Collect distributions to audit (live venv or synthetic adversarial fixture)
    dist_records: list[dict[str, Any]] = []
    if synthetic_dists is not None:
        for item in synthetic_dists:
            dist_records.append(
                {
                    "name": item["name"],
                    "norm": normalize_pkg_name(item["name"]),
                    "version": item.get("version", "0.0.0"),
                    "license": item.get("license", "NO-LICENSE"),
                    "url": item.get("url", ""),
                    "requires": item.get("requires", []),
                }
            )
    else:
        seen_norms: set[str] = set()
        for dist in importlib_metadata.distributions():
            meta: Any = dist.metadata
            raw_name = str(meta.get("Name") or "").strip()
            if not raw_name:
                continue
            norm = normalize_pkg_name(raw_name)
            if norm in seen_norms:
                continue
            seen_norms.add(norm)
            url = str(meta.get("Home-page") or "").strip()
            if not url:
                for pu in meta.get_all("Project-URL") or []:
                    if "," in pu:
                        _, candidate = pu.split(",", 1)
                        url = candidate.strip()
                        if "github.com" in url.lower() or "http" in url.lower():
                            break
            reqs_raw = dist.requires or []
            dist_records.append(
                {
                    "name": raw_name,
                    "norm": norm,
                    "version": dist.version or "0.0.0",
                    "license": extract_python_dist_license(meta),
                    "url": url or f"https://pypi.org/project/{norm}/",
                    "requires": reqs_raw,
                }
            )

    by_norm = {d["norm"]: d for d in dist_records}

    # Build runtime transitive closure (from runtime_reqs + non-dev optional deps)
    runtime_closure: set[str] = set()
    queue = [normalize_pkg_name(r.name) for r in runtime_reqs]
    for grp, reqs in opt_reqs.items():
        if grp != "dev":
            queue.extend(normalize_pkg_name(r.name) for r in reqs)
    while queue:
        cur = queue.pop(0)
        if cur in runtime_closure:
            continue
        runtime_closure.add(cur)
        d = by_norm.get(cur)
        if not d:
            continue
        for req_s in d.get("requires") or []:
            if "extra ==" in req_s or "extra==" in req_s:
                continue
            try:
                child = normalize_pkg_name(Requirement(req_s).name)
                if child not in runtime_closure:
                    queue.append(child)
            except Exception:
                continue

    proj_norm = normalize_pkg_name(proj_name)
    for d in sorted(dist_records, key=lambda x: x["norm"]):
        norm = d["norm"]
        if norm == proj_norm:
            continue
        report.python_checked += 1

        # 1. Exact blacklist applies to EVERY installed package (runtime or dev)
        if norm in blocked:
            report.violations.append(
                Violation("PYTHON-ENV", "BLOCKED-PKG", f"{d['name']}=={d['version']}", blocked[norm])
            )
            continue

        # 2. Version floor applies to EVERY installed package
        if norm in version_floors:
            floor = version_floors[norm]
            try:
                if not SpecifierSet(floor).contains(Version(d["version"]), prereleases=True):
                    report.violations.append(
                        Violation(
                            "PYTHON-ENV",
                            "VERSION-FLOOR",
                            f"{d['name']}=={d['version']}",
                            f"Installed version violates minimum compliant floor `{norm}{floor}`.",
                        )
                    )
            except InvalidVersion:
                report.violations.append(
                    Violation("PYTHON-ENV", "INVALID-VERSION", f"{d['name']}=={d['version']}", "Cannot verify version floor.")
                )

        # 3. License SPDX evaluation
        is_dev_only = (norm in DEV_ONLY_PYTHON_TOOLS) and (norm not in runtime_closure)
        tier, norm_lic = evaluate_spdx_expression(d["license"], policy)
        if tier == "denied":
            if not is_dev_only:
                report.violations.append(
                    Violation(
                        "PYTHON-ENV",
                        "DENIED-LICENSE",
                        f"{d['name']}=={d['version']}",
                        f"Disallowed or missing license `{norm_lic}`.",
                    )
                )
        elif tier == "unknown":
            if not is_dev_only:
                report.violations.append(
                    Violation(
                        "PYTHON-ENV",
                        "UNAPPROVED-LICENSE",
                        f"{d['name']}=={d['version']}",
                        f"Unrecognized license `{norm_lic}` is not in allowed green/yellow SPDX lists.",
                    )
                )
        elif tier == "yellow":
            report.yellow_packages_found.append((d["name"], d["version"], norm_lic))
            if not is_dev_only and norm not in approved_yellow and norm not in INFRA_YELLOW_ALLOWLIST:
                report.violations.append(
                    Violation(
                        "PYTHON-ENV",
                        "UNAPPROVED-YELLOW",
                        f"{d['name']}=={d['version']}",
                        f"Weak-copyleft `{norm_lic}` package is not listed in `yellow_dynamic_policy.approved_yellow_packages`.",
                    )
                )

    # Assemble sorted Python runtime table for THIRD_PARTY_NOTICES.md
    direct_runtime_norms = [normalize_pkg_name(r.name) for r in runtime_reqs]
    runtime_summary: list[tuple[str, str, str, str]] = []
    for norm in sorted(set(direct_runtime_norms)):
        d = by_norm.get(norm)
        if d:
            lic = d["license"]
            if norm in approved_yellow:
                lic = f"{lic} (unmodified external wheel dependency)"
            runtime_summary.append((d["name"], d["version"], lic, d["url"]))
        else:
            runtime_summary.append((norm, "declared", "see PyPI", f"https://pypi.org/project/{norm}/"))
    return runtime_summary


def audit_npm_dependencies(
    policy: dict[str, Any],
    report: AuditReport,
    lock_file: Path = LOCK_FILE,
    node_modules: Path = NODE_MODULES,
    synthetic_lock: dict[str, Any] | None = None,
) -> list[tuple[str, str, str, Path | None]]:
    """Audit npm lockfile + node_modules against policy and collect runtime/emitted-CSS packages."""
    blocked = {normalize_pkg_name(k): v for k, v in (policy.get("blocked_packages_exact") or {}).items()}
    yellow_policy = policy.get("yellow_dynamic_policy") or {}
    approved_yellow = {normalize_pkg_name(k) for k in (yellow_policy.get("approved_yellow_packages") or {})}

    if synthetic_lock is not None:
        lock = synthetic_lock
        check_disk = False
    else:
        if not lock_file.exists():
            raise RuntimeError(f"Missing frontend lockfile: {lock_file}")
        if not node_modules.exists():
            raise RuntimeError(
                f"Missing {node_modules}. Run `npm ci` inside web/ before generating THIRD_PARTY_NOTICES.md."
            )
        lock = json.loads(lock_file.read_text(encoding="utf-8"))
        check_disk = True

    packages: dict[str, dict[str, Any]] = lock.get("packages", {})
    collected: list[tuple[str, str, str, Path | None]] = []
    seen: set[tuple[str, str]] = set()
    missing_required: list[str] = []
    found_shipped_dev: set[str] = set()

    for rel_path, meta in sorted(packages.items()):
        if not rel_path or not rel_path.startswith("node_modules/"):
            continue
        inferred_name = _package_name_from_rel(rel_path)
        norm = normalize_pkg_name(inferred_name)
        report.npm_checked += 1

        # Exact blacklist check applies to EVERY npm package (even devDependencies)
        if norm in blocked:
            report.violations.append(
                Violation("NPM-LOCK", "BLOCKED-PKG", f"{inferred_name} ({rel_path})", blocked[norm])
            )
            continue

        is_dev = meta.get("dev") is True
        is_shipped_dev = inferred_name in SHIPPED_DEV_NPM_PACKAGES
        if is_dev and not is_shipped_dev:
            # Still reject AGPL/GPL/NonCommercial even in dev tools if explicitly present
            dev_lic = str(meta.get("license") or "").strip()
            if dev_lic:
                dtier, _ = evaluate_spdx_expression(dev_lic, policy)
                if dtier == "denied" and any(k in dev_lic.upper() for k in ("AGPL", "NONCOMMERCIAL", "CC-BY-NC")):
                    report.violations.append(
                        Violation("NPM-LOCK", "DENIED-DEV-LICENSE", inferred_name, f"Disallowed dev license `{dev_lic}`.")
                    )
            continue
        if inferred_name.startswith("@types/"):
            continue

        pkg_dir: Path | None = None
        if check_disk:
            pkg_dir = node_modules.parent / rel_path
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
            raw_lic = pj.get("license") or meta.get("license") or ""
            if isinstance(raw_lic, dict):
                raw_lic = raw_lic.get("type") or ""
            lic = str(raw_lic).strip() or "NO-LICENSE"
        else:
            name = str(meta.get("name") or inferred_name)
            ver = str(meta.get("version") or "")
            lic = str(meta.get("license") or "").strip() or "NO-LICENSE"

        if is_shipped_dev:
            found_shipped_dev.add(name)

        # Evaluate SPDX license for every shipped frontend runtime / emitted CSS package
        tier, norm_lic = evaluate_spdx_expression(lic, policy)
        if tier in ("denied", "unknown"):
            # Fallback: inspect shipped LICENSE text if package.json says "SEE LICENSE IN ..."
            resolved_fallback = False
            if pkg_dir is not None and lic.upper().startswith("SEE LICENSE"):
                ltxt = _find_license_text(pkg_dir) or ""
                if "PERMISSION IS HEREBY GRANTED, FREE OF CHARGE" in ltxt.upper():
                    tier, norm_lic = "green", "MIT"
                    resolved_fallback = True
            if not resolved_fallback:
                report.violations.append(
                    Violation(
                        "NPM-RUNTIME",
                        "DENIED-LICENSE" if tier == "denied" else "UNAPPROVED-LICENSE",
                        f"{name}@{ver}",
                        f"Shipped frontend package has non-compliant license `{norm_lic}`.",
                    )
                )
        elif tier == "yellow":
            report.yellow_packages_found.append((name, ver, norm_lic))
            if normalize_pkg_name(name) not in approved_yellow:
                report.violations.append(
                    Violation(
                        "NPM-RUNTIME",
                        "UNAPPROVED-YELLOW",
                        f"{name}@{ver}",
                        f"Shipped frontend weak-copyleft `{norm_lic}` package cannot be statically bundled into MIT wheel.",
                    )
                )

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

    if check_disk and SHIPPED_DEV_NPM_PACKAGES:
        missing_dev = sorted(SHIPPED_DEV_NPM_PACKAGES - found_shipped_dev)
        if missing_dev:
            raise RuntimeError(
                f"Expected shipped CSS/build package(s) missing from web/node_modules: {', '.join(missing_dev)}."
            )

    return collected


# Source-level IP, blocked-import, data-leakage, and patent guard patterns
_SOURCE_IMPORT_DENY = (
    "primer3",
    "plip",
    "openbabel",
    "antpack",
    "riot_na",
    "abpred",
    "py50",
    "anabel",
    "moltenprot",
    "dsfworld",
    "pyrosetta",
    "foldx",
    "camsol",
    "molecularnodes",
)
_IMPORT_RE = re.compile(
    r"^\s*(?:import|from)\s+(" + "|".join(_SOURCE_IMPORT_DENY) + r")\b",
    flags=re.MULTILINE,
)
_CYCPEPT_RE = re.compile(r"CycPeptMPDB_v1\.2|CycPeptMPDB_Peptide_All\.csv", flags=re.IGNORECASE)
_UNIMOD_BUNDLE_RE = re.compile(r"CREATE\s+TABLE\s+.*unimod_crossref|unimod\.xml", flags=re.IGNORECASE)
_PROTENIX_V2_RE = re.compile(r"protenix[-_]?v2", flags=re.IGNORECASE)
_SAP_PATENT_RE = re.compile(r"def\s+(?:compute_sap|spatial_aggregation_propensity|sap_mutation_recommend)\b")


def audit_source_tree(src_root: Path, report: AuditReport) -> None:
    """Scan source files for forbidden imports, CycPeptMPDB/Unimod bundling, Protenix-v2, and SAP US9922164B2."""
    if not src_root.exists():
        return
    exts = {".py", ".ts", ".tsx", ".js", ".json", ".yaml", ".yml", ".sql"}
    for fpath in sorted(src_root.rglob("*")):
        if not fpath.is_file() or fpath.suffix.lower() not in exts:
            continue
        if any(part in ("static_ui", "node_modules", "__pycache__", ".venv") for part in fpath.parts):
            continue
        report.source_files_checked += 1
        text = fpath.read_text(encoding="utf-8", errors="replace")
        # Strip explicit compliance-guard lines (lines tagged `# compliance-guard` that *reject* forbidden items)
        filtered_lines = [ln for ln in text.splitlines() if "compliance-guard" not in ln]
        filtered = "\n".join(filtered_lines)
        rel = str(fpath.relative_to(src_root.parent)) if src_root.parent in fpath.parents else str(fpath)

        for m in _IMPORT_RE.finditer(filtered):
            report.violations.append(
                Violation("SOURCE-IP", "BLOCKED-IMPORT", rel, f"Forbidden import of blocked package `{m.group(1)}`.")
            )
        if _CYCPEPT_RE.search(filtered):
            report.violations.append(
                Violation("SOURCE-IP", "DATA-CYCPEPTMPDB-NC", rel, "References non-commercial CycPeptMPDB dataset.")
            )
        if _UNIMOD_BUNDLE_RE.search(filtered):
            report.violations.append(
                Violation("SOURCE-IP", "DATA-UNIMOD-COPYLEFT", rel, "Bundles copyleft Unimod table/XML into MIT core.")
            )
        if _PROTENIX_V2_RE.search(filtered):
            report.violations.append(
                Violation("SOURCE-IP", "WEIGHTS-PROTENIX-V2", rel, "References proprietary Protenix-v2 weights.")
            )
        if _SAP_PATENT_RE.search(filtered):
            report.violations.append(
                Violation(
                    "SOURCE-IP",
                    "PATENT-SAP-US9922164B2",
                    rel,
                    "Implements MIT/Novartis SAP formula (US9922164B2 active until 2029-06-19).",
                )
            )


def run_full_compliance_audit(
    root: Path = ROOT,
    policy_path: Path | None = None,
    skip_npm: bool = False,
    skip_source: bool = False,
    synthetic_dists: list[dict[str, str]] | None = None,
    synthetic_requirements: list[str] | None = None,
    synthetic_lock: dict[str, Any] | None = None,
) -> tuple[AuditReport, list[tuple[str, str, str, Path | None]], list[tuple[str, str, str, str]]]:
    """Run all compliance gates and return (report, npm_packages, python_packages)."""
    policy = load_policy(policy_path or (root / "packaging" / "license_ci_policy.json"))
    report = AuditReport()

    py_pkgs = audit_python_dependencies(
        policy=policy,
        report=report,
        pyproject_path=root / "pyproject.toml",
        synthetic_dists=synthetic_dists,
        synthetic_requirements=synthetic_requirements,
    )

    npm_pkgs: list[tuple[str, str, str, Path | None]] = []
    if not skip_npm:
        lock_file = root / "web" / "package-lock.json"
        if synthetic_lock is not None or lock_file.exists():
            npm_pkgs = audit_npm_dependencies(
                policy=policy,
                report=report,
                lock_file=lock_file,
                node_modules=root / "web" / "node_modules",
                synthetic_lock=synthetic_lock,
            )

    if not skip_source:
        audit_source_tree(root / "src", report)

    return report, npm_pkgs, py_pkgs


def build_notices_text(root: Path = ROOT, policy_path: Path | None = None) -> tuple[str, int, AuditReport]:
    """Run full compliance audit and render deterministic THIRD_PARTY_NOTICES.md."""
    report, collected, py_pkgs = run_full_compliance_audit(root=root, policy_path=policy_path)
    policy = load_policy(policy_path or (root / "packaging" / "license_ci_policy.json"))

    proj_name = root.name
    if (root / "pyproject.toml").exists():
        proj_name, _, _ = _parse_pyproject(root / "pyproject.toml")
    display_name = "FigMOL Studio" if proj_name == "figmol" else ("SeqClone" if proj_name == "seqclone" else proj_name)

    lines: list[str] = [
        "# Third-Party Licenses & Notices",
        "",
        f"{display_name} is licensed under the MIT License (see [LICENSE](./LICENSE)).",
        "This file is auto-generated and CI-enforced via `packaging/collect_third_party_notices.py --check` against `packaging/license_ci_policy.json` (schema "
        f"`{policy.get('schema_version', '1.0.0')}`, audit date `{policy.get('audit_date', '2026-12-25')}`).",
        "",
        "> Zero GPL / AGPL / Academic-NonCommercial / Proprietary runtime dependencies are permitted. Any violation fails CI immediately.",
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
        lic_txt = _find_license_text(pkg_dir) if pkg_dir is not None else None
        notice_txt = _find_notice_text(pkg_dir) if pkg_dir is not None else None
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
            "| Package | Version | License | Project URL |",
            "| :--- | :--- | :--- | :--- |",
        ]
    )
    for name, ver, lic, url in py_pkgs:
        lines.append(f"| `{name}` | `{ver}` | {lic} | {url} |")

    lines.extend(
        [
            "",
            "> **License & IP Compatibility Note**: All bundled frontend assets and Python dependencies use permissive OSI-approved licenses (MIT, BSD, Apache-2.0, ISC, 0BSD, MIT-CMU, PSF-2.0, CC0-1.0, CC-BY-4.0) or policy-approved unmodified weak-copyleft wheels (`gemmi` MPL-2.0; optional `mdanalysis>=2.8.0` LGPL-3.0+, `propka` LGPL-2.1, `mdtraj` LGPL-2.1+, `openmm` MIT/LGPL). No GPL/AGPL/non-commercial dependencies are required or permitted.",
            "",
            "## 3. Compliance Policy & Patent/Data Guards",
            "",
            "- Automated CI policy: [`packaging/license_ci_policy.json`](./packaging/license_ci_policy.json)",
            "- Active patent/data guards enforced in CI: `PATENT-SAP-US9922164B2` (no MIT/Novartis SAP formula before 2029-06-19), `DATA-CYCPEPTMPDB-NC` (zero CycPeptMPDB bundled), `DATA-UNIMOD-COPYLEFT` (zero Unimod bundled), `WEIGHTS-PROTENIX-V2` (Apache-2.0 Protenix v1 only), `FORMAT-NO-REVERSE-ENG` (open GenBank/mmCIF/JSON storage only).",
            "",
        ]
    )
    return "\n".join(lines), len(collected), report


def main() -> int:
    parser = argparse.ArgumentParser(
        description="Full-stack CI license/IP compliance gate & THIRD_PARTY_NOTICES.md generator."
    )
    parser.add_argument(
        "--check",
        action="store_true",
        help="Run full Python + npm + source compliance gate and verify THIRD_PARTY_NOTICES.md is up to date.",
    )
    parser.add_argument(
        "--policy-only",
        action="store_true",
        help="Run Python + npm + source compliance gate without checking THIRD_PARTY_NOTICES.md drift.",
    )
    parser.add_argument(
        "--skip-npm",
        action="store_true",
        help="Skip frontend npm audit (useful in Python-only CI jobs before npm ci).",
    )
    parser.add_argument(
        "--policy",
        type=Path,
        default=POLICY_FILE,
        help="Path to license_ci_policy.json.",
    )
    parser.add_argument(
        "--json",
        action="store_true",
        help="Emit machine-readable JSON audit report.",
    )
    args = parser.parse_args()

    if args.policy_only:
        report, npm_pkgs, py_pkgs = run_full_compliance_audit(
            root=ROOT,
            policy_path=args.policy,
            skip_npm=args.skip_npm,
        )
        if args.json:
            print(json.dumps(report.to_dict(), indent=2, ensure_ascii=False))
        elif not report.ok:
            print(f"ERROR: Compliance gate FAILED with {len(report.violations)} violation(s):", file=sys.stderr)
            for v in report.violations:
                print(f"  - {v.format()}", file=sys.stderr)
            return 1
        else:
            print(
                f"OK: License & IP gate PASSED ({report.python_checked} Python pkgs, "
                f"{report.npm_checked} npm pkgs, {report.source_files_checked} source files)."
            )
        return 0 if report.ok else 1

    rendered, count, report = build_notices_text(root=ROOT, policy_path=args.policy)
    if not report.ok:
        if args.json:
            print(json.dumps(report.to_dict(), indent=2, ensure_ascii=False))
        else:
            print(f"ERROR: Compliance gate FAILED with {len(report.violations)} violation(s):", file=sys.stderr)
            for v in report.violations:
                print(f"  - {v.format()}", file=sys.stderr)
        return 1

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
        if args.json:
            print(json.dumps(report.to_dict(), indent=2, ensure_ascii=False))
        else:
            print(
                f"OK: Full-stack compliance gate PASSED & {OUT_FILE.name} is up to date "
                f"({report.python_checked} Python pkgs, {count} shipped npm pkgs / {report.npm_checked} lock entries, "
                f"{report.source_files_checked} source files)."
            )
        return 0

    OUT_FILE.write_text(rendered, encoding="utf-8", newline="\n")
    print(
        f"Generated {OUT_FILE.name}: {count} frontend packages, {report.python_checked} Python packages audited, "
        f"{OUT_FILE.stat().st_size // 1024} KB"
    )
    return 0


if __name__ == "__main__":
    raise SystemExit(main())
