"""Adversarial & positive acceptance tests for the full-stack CI License & IP Compliance Gate."""

from __future__ import annotations

import importlib.util
from pathlib import Path

import pytest

ROOT = Path(__file__).resolve().parents[1]
SCRIPT_PATH = ROOT / "packaging" / "collect_third_party_notices.py"
POLICY_PATH = ROOT / "packaging" / "license_ci_policy.json"


def _load_gate_module():
    spec = importlib.util.spec_from_file_location("collect_third_party_notices", SCRIPT_PATH)
    assert spec is not None and spec.loader is not None
    mod = importlib.util.module_from_spec(spec)
    import sys

    sys.modules["collect_third_party_notices"] = mod
    spec.loader.exec_module(mod)
    return mod


def test_live_repo_passes_full_stack_license_and_ip_gate():
    mod = _load_gate_module()
    has_node_modules = (ROOT / "web" / "node_modules").exists()
    report, npm_pkgs, py_pkgs = mod.run_full_compliance_audit(
        root=ROOT,
        policy_path=POLICY_PATH,
        skip_npm=not has_node_modules,
    )
    assert report.ok, f"Unexpected compliance violations: {[v.format() for v in report.violations]}"
    assert report.python_checked >= 10
    assert report.source_files_checked >= 5
    assert len(py_pkgs) >= 5
    if has_node_modules:
        assert report.npm_checked >= 5
        assert len(npm_pkgs) >= 5


@pytest.mark.parametrize(
    "blocked_pkg",
    [
        "primer3-py",
        "plip",
        "openbabel",
        "foldseek",
        "antpack",
        "riot-na",
        "abpred",
        "py50",
        "anabel",
        "moltenprot",
        "dsfworld",
    ],
)
def test_blocks_every_blacklisted_package_in_python_env_and_pyproject(blocked_pkg: str):
    mod = _load_gate_module()
    policy = mod.load_policy(POLICY_PATH)

    # 1. Blocked in installed venv
    rep1 = mod.AuditReport()
    mod.audit_python_dependencies(
        policy=policy,
        report=rep1,
        synthetic_requirements=["numpy>=1.26.0"],
        synthetic_dists=[
            {"name": "numpy", "version": "2.1.0", "license": "BSD-3-Clause"},
            {"name": blocked_pkg, "version": "1.0.0", "license": "MIT"},
        ],
    )
    assert not rep1.ok
    assert any(v.code == "BLOCKED-PKG" for v in rep1.violations)

    # 2. Blocked in pyproject.toml declaration
    rep2 = mod.AuditReport()
    mod.audit_python_dependencies(
        policy=policy,
        report=rep2,
        synthetic_requirements=[f"{blocked_pkg}>=1.0"],
        synthetic_dists=[],
    )
    assert not rep2.ok
    assert any(v.code == "BLOCKED-PKG" for v in rep2.violations)


@pytest.mark.parametrize(
    "bad_license",
    [
        "GPL-2.0-only",
        "GPL-3.0-or-later",
        "AGPL-3.0-only",
        "CC-BY-NC-4.0",
        "Academic Software License",
        "NonCommercial",
        "NOASSERTION",
        "UNKNOWN",
        "NO-LICENSE",
        "",
    ],
)
def test_blocks_denied_and_missing_licenses_in_python_and_npm(bad_license: str):
    mod = _load_gate_module()
    policy = mod.load_policy(POLICY_PATH)

    # Python runtime check
    rep_py = mod.AuditReport()
    mod.audit_python_dependencies(
        policy=policy,
        report=rep_py,
        synthetic_requirements=["evil-pkg>=1.0"],
        synthetic_dists=[{"name": "evil-pkg", "version": "1.0.0", "license": bad_license}],
    )
    assert not rep_py.ok, f"Should have rejected Python license: {bad_license!r}"

    # npm runtime check
    rep_npm = mod.AuditReport()
    mod.audit_npm_dependencies(
        policy=policy,
        report=rep_npm,
        synthetic_lock={
            "packages": {
                "node_modules/evil-js": {"name": "evil-js", "version": "1.2.3", "license": bad_license}
            }
        },
    )
    assert not rep_npm.ok, f"Should have rejected npm license: {bad_license!r}"


def test_enforces_version_floors_for_mdanalysis_and_pdb2pqr():
    mod = _load_gate_module()
    policy = mod.load_policy(POLICY_PATH)

    # Fail: mdanalysis 2.7.0 (was GPL-2.0!) & unpinned declaration
    rep_fail = mod.AuditReport()
    mod.audit_python_dependencies(
        policy=policy,
        report=rep_fail,
        synthetic_requirements=["mdanalysis>=2.7.0", "pdb2pqr>=2.1.0"],
        synthetic_dists=[
            {"name": "MDAnalysis", "version": "2.7.0", "license": "LGPL-3.0-or-later"},
            {"name": "pdb2pqr", "version": "2.1.1", "license": "BSD-3-Clause"},
        ],
    )
    assert not rep_fail.ok
    floor_violations = [v for v in rep_fail.violations if v.code == "VERSION-FLOOR"]
    assert len(floor_violations) >= 4  # 2 declared + 2 installed

    # Pass: mdanalysis 2.11.0 (LGPL-3.0-or-later, approved yellow) & pdb2pqr 3.8.0 (BSD-3)
    rep_pass = mod.AuditReport()
    mod.audit_python_dependencies(
        policy=policy,
        report=rep_pass,
        synthetic_requirements=["mdanalysis>=2.8.0", "pdb2pqr>=3.0.0"],
        synthetic_dists=[
            {"name": "MDAnalysis", "version": "2.11.0", "license": "LGPL-3.0-or-later"},
            {"name": "pdb2pqr", "version": "3.8.0", "license": "BSD-3-Clause"},
        ],
    )
    assert rep_pass.ok, f"Expected pass for compliant floors, got {[v.format() for v in rep_pass.violations]}"


def test_spdx_compound_expression_semantics():
    mod = _load_gate_module()
    policy = mod.load_policy(POLICY_PATH)

    assert mod.evaluate_spdx_expression("MIT OR GPL-2.0-only", policy)[0] == "green"
    assert mod.evaluate_spdx_expression("Apache-2.0 OR BSD-3-Clause", policy)[0] == "green"
    assert mod.evaluate_spdx_expression("MIT AND GPL-3.0-only", policy)[0] == "denied"
    assert mod.evaluate_spdx_expression("BSD-3-Clause AND 0BSD AND MIT AND CC0-1.0", policy)[0] == "green"
    assert mod.evaluate_spdx_expression("MIT AND MPL-2.0", policy)[0] == "yellow"


def test_source_ip_and_patent_guards_catch_violations(tmp_path: Path):
    mod = _load_gate_module()
    src = tmp_path / "src" / "pkg"
    src.mkdir(parents=True)
    (src / "bad.py").write_text(
        "\n".join(
            [
                "import primer3",
                "DATA = 'CycPeptMPDB_Peptide_All.csv'",
                "SQL = 'CREATE TABLE unimod_crossref (id INT)'",
                "MODEL = 'protenix-v2'",
                "def compute_sap(coords):",
                "    return 0.0",
            ]
        ),
        encoding="utf-8",
    )
    rep = mod.AuditReport()
    mod.audit_source_tree(tmp_path / "src", rep)
    codes = {v.code for v in rep.violations}
    assert "BLOCKED-IMPORT" in codes
    assert "DATA-CYCPEPTMPDB-NC" in codes
    assert "DATA-UNIMOD-COPYLEFT" in codes
    assert "WEIGHTS-PROTENIX-V2" in codes
    assert "PATENT-SAP-US9922164B2" in codes
