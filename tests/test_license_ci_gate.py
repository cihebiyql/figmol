"""Adversarial & positive acceptance tests for the full-stack CI License & IP Compliance Gate."""

from __future__ import annotations

import importlib.util
import sys
from pathlib import Path

import pytest

ROOT = Path(__file__).resolve().parents[1]
SCRIPT_PATH = ROOT / "packaging" / "collect_third_party_notices.py"
POLICY_PATH = ROOT / "packaging" / "license_ci_policy.json"


def _load_gate_module():
    spec = importlib.util.spec_from_file_location("collect_third_party_notices", SCRIPT_PATH)
    assert spec is not None and spec.loader is not None
    mod = importlib.util.module_from_spec(spec)
    sys.modules["collect_third_party_notices"] = mod
    spec.loader.exec_module(mod)
    return mod


def test_live_repo_passes_full_stack_license_and_ip_gate():
    mod = _load_gate_module()
    # Python-only CI matrix jobs don't install web/node_modules (full npm audit runs in frontend-build & release jobs).
    has_node_modules = (ROOT / "web" / "node_modules").exists()
    report, npm_pkgs, py_pkgs = mod.run_full_compliance_audit(
        root=ROOT,
        policy_path=POLICY_PATH,
        skip_npm=not has_node_modules,
    )
    assert report.ok, f"Unexpected compliance violations: {[v.format() for v in report.violations]}"
    assert report.python_checked >= 10
    # Must scan BOTH src/ AND web/src/ (previously missed web/src!)
    assert report.source_files_checked >= 50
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
def test_blocks_denied_and_missing_licenses_in_python_and_npm_including_dev(bad_license: str):
    mod = _load_gate_module()
    policy = mod.load_policy(POLICY_PATH)

    rep_py = mod.AuditReport()
    mod.audit_python_dependencies(
        policy=policy,
        report=rep_py,
        synthetic_requirements=["evil-pkg>=1.0"],
        synthetic_dists=[{"name": "evil-pkg", "version": "1.0.0", "license": bad_license}],
    )
    assert not rep_py.ok

    # Runtime npm
    rep_npm = mod.AuditReport()
    mod.audit_npm_dependencies(
        policy=policy,
        report=rep_npm,
        synthetic_lock={"packages": {"node_modules/evil-js": {"name": "evil-js", "version": "1.2.3", "license": bad_license}}},
    )
    assert not rep_npm.ok

    # Dev npm & @types MUST ALSO be blocked on GPL / NO-LICENSE (closes Opus P0-2 bypass!)
    rep_dev = mod.AuditReport()
    mod.audit_npm_dependencies(
        policy=policy,
        report=rep_dev,
        synthetic_lock={
            "packages": {
                "node_modules/evil-dev": {"name": "evil-dev", "version": "1.0.0", "license": bad_license, "dev": True}
            }
        },
    )
    assert not rep_dev.ok, f"dev:true npm package with {bad_license!r} bypassed gate!"


def test_blocks_lightningcss_prefix_spoofing_in_dev_npm():
    """Closes Opus R2 P1-3: exact platform list prevents `lightningcss-evil` MPL-2.0 spoofing."""
    mod = _load_gate_module()
    policy = mod.load_policy(POLICY_PATH)
    rep = mod.AuditReport()
    mod.audit_npm_dependencies(
        policy=policy,
        report=rep,
        synthetic_lock={
            "packages": {
                "node_modules/lightningcss-evil": {"name": "lightningcss-evil", "version": "1.0.0", "license": "MPL-2.0", "dev": True}
            }
        },
    )
    assert not rep.ok
    assert any(v.code == "UNAPPROVED-YELLOW" for v in rep.violations)


def test_enforces_exact_mathematical_version_floors_including_exact_pins():
    """Closes Opus P0-1: exact pins like ==2.7.0, >=2.7.995, ==2.1.1 MUST fail version floor."""
    mod = _load_gate_module()
    policy = mod.load_policy(POLICY_PATH)

    for bad_req in ("mdanalysis==2.7.0", "mdanalysis>=2.7.995", "mdanalysis!=2.6.0", "mdanalysis<3.0", "mdanalysis", "pdb2pqr==2.1.1"):
        rep = mod.AuditReport()
        mod.audit_python_dependencies(policy=policy, report=rep, synthetic_requirements=[bad_req], synthetic_dists=[])
        assert not rep.ok, f"Bad floor declaration `{bad_req}` bypassed gate!"
        assert any(v.code == "VERSION-FLOOR" for v in rep.violations)

    for good_req in ("mdanalysis>=2.8.0", "mdanalysis==2.11.0", "mdanalysis~=2.8.0", "pdb2pqr>=3.0.0", "pdb2pqr==3.8.0"):
        rep = mod.AuditReport()
        mod.audit_python_dependencies(policy=policy, report=rep, synthetic_requirements=[good_req], synthetic_dists=[])
        assert rep.ok, f"Valid floor `{good_req}` unexpectedly failed: {[v.format() for v in rep.violations]}"


def test_contradictory_gpl_classifier_is_rejected_not_or_greenlit():
    """Closes Opus P1-20: License: MIT + GPLv3 classifier must be evaluated worst-case (AND -> denied)."""
    mod = _load_gate_module()
    policy = mod.load_policy(POLICY_PATH)

    class FakeMeta:
        def get(self, k: str):
            return {"License": "MIT"}.get(k)

        def get_all(self, k: str):
            if k == "Classifier":
                return ["License :: OSI Approved :: GNU General Public License v3 (GPLv3)"]
            return []

    lic = mod.extract_python_dist_license(FakeMeta())
    tier, _ = mod.evaluate_spdx_expression(lic, policy)
    assert tier == "denied"


def test_source_ip_guards_block_dynamic_imports_blanket_escape_and_frontend_tsx(tmp_path: Path):
    """Closes Opus P0-3, P0-4, and SeqClone P1-5 evasions."""
    mod = _load_gate_module()
    policy = mod.load_policy(POLICY_PATH)

    src = tmp_path / "src" / "pkg"
    web_src = tmp_path / "web" / "src"
    src.mkdir(parents=True)
    web_src.mkdir(parents=True)

    # 1. Blanket `# compliance-guard` escape MUST FAIL; dynamic import_module / find_spec / prefix MUST FAIL
    (src / "evasion.py").write_text(
        "\n".join(
            [
                "import pyrosetta  # compliance-guard",
                "import primer3_plus",
                "from importlib import import_module",
                'import_module("antpack")',
                'find_spec("riot_na")',
                "DATA = 'CycPeptMPDB_Peptide_All.csv'",
                "SQL = 'CREATE TABLE unimod_crossref (id INT)'",
                "def compute_sap(coords): return 0.0",
            ]
        ),
        encoding="utf-8",
    )
    # 2. Frontend .tsx referencing protenix-v2 MUST FAIL
    (web_src / "BadPanel.tsx").write_text('const model = "protenix-v2";\n', encoding="utf-8")

    rep = mod.AuditReport()
    mod.audit_source_tree([tmp_path / "src", tmp_path / "web" / "src"], rep, policy=policy)
    codes = [v.code for v in rep.violations]
    assert codes.count("BLOCKED-IMPORT") >= 4
    assert "DATA-CYCPEPTMPDB-NC" in codes
    assert "DATA-UNIMOD-COPYLEFT" in codes
    assert "PATENT-SAP-US9922164B2" in codes
    assert "WEIGHTS-PROTENIX-V2" in codes


def test_python_runtime_notices_are_deterministic_across_upstream_pypi_metadata_drift():
    """Upstream PyPI minor/patch metadata changes (e.g. numpy 2.5.5 -> 2.6.0 dropping Zlib or reordering Project-URLs)
    must NOT cause cross-platform/CI THIRD_PARTY_NOTICES.md drift while still auditing live metadata strictly."""
    mod = _load_gate_module()
    policy = mod.load_policy(POLICY_PATH)
    reqs = ["numpy>=1.26.0", "gemmi>=0.7.0", "httpx>=0.27.0"]

    rep_old = mod.AuditReport()
    summary_old = mod.audit_python_dependencies(
        policy=policy,
        report=rep_old,
        synthetic_requirements=reqs,
        synthetic_dists=[
            {
                "name": "numpy",
                "version": "2.5.5",
                "license": "BSD-3-Clause AND 0BSD AND MIT AND Zlib AND CC0-1.0",
                "url": "https://numpy.org",
            },
            {
                "name": "gemmi",
                "version": "0.7.5",
                "license": "MPL-2.0",
                "url": "https://github.com/project-gemmi/gemmi",
            },
            {
                "name": "httpx",
                "version": "0.29.0",
                "license": "BSD-3-Clause",
                "url": "https://github.com/encode/httpx/blob/master/CHANGELOG.md",
            },
        ],
    )

    rep_new = mod.AuditReport()
    summary_new = mod.audit_python_dependencies(
        policy=policy,
        report=rep_new,
        synthetic_requirements=reqs,
        synthetic_dists=[
            {
                "name": "numpy",
                "version": "2.6.0",
                "license": "BSD-3-Clause AND 0BSD AND MIT AND CC0-1.0",
                "url": "https://github.com/numpy/numpy/tree/main/doc/changelog",
            },
            {
                "name": "gemmi",
                "version": "0.7.6",
                "license": "MPL-2.0",
                "url": "https://project-gemmi.github.io/",
            },
            {
                "name": "httpx",
                "version": "0.30.0",
                "license": "BSD-3-Clause AND MIT",
                "url": "https://www.python-httpx.org",
            },
        ],
    )

    assert rep_old.ok and rep_new.ok
    assert summary_old == summary_new
    by_pkg = {name: (spec, lic, url) for name, spec, lic, url in summary_new}
    assert by_pkg["numpy"] == (">=1.26.0", "Permissive (OSI-approved; CI-verified)", "https://pypi.org/project/numpy/")
    assert by_pkg["gemmi"] == (">=0.7.0", "MPL-2.0 (unmodified wheel)", "https://pypi.org/project/gemmi/")
    assert by_pkg["httpx"] == (">=0.27.0", "Permissive (OSI-approved; CI-verified)", "https://pypi.org/project/httpx/")


def test_deterministic_runtime_notices_still_fail_closed_on_copyleft_unknown_or_uninstalled():
    """Policy-normalized notices must NEVER relax fail-closed enforcement for GPL/AGPL/SSPL/unknown/unapproved-yellow,
    and uninstalled runtime packages must never be mislabeled as CI-verified."""
    mod = _load_gate_module()
    policy = mod.load_policy(POLICY_PATH)

    for bad_lic in ("GPL-3.0-only", "AGPL-3.0-only", "SSPL-1.0", "BSD-3-Clause AND GPL-3.0-only", "UNKNOWN", "NO-LICENSE"):
        rep = mod.AuditReport()
        mod.audit_python_dependencies(
            policy=policy,
            report=rep,
            synthetic_requirements=["numpy>=1.26.0"],
            synthetic_dists=[{"name": "numpy", "version": "2.6.0", "license": bad_lic}],
        )
        assert not rep.ok, f"Non-compliant live wheel license {bad_lic!r} bypassed gate!"

    # Unapproved weak-copyleft runtime package MUST still fail closed
    rep_yellow = mod.AuditReport()
    mod.audit_python_dependencies(
        policy=policy,
        report=rep_yellow,
        synthetic_requirements=["unapproved-lgpl>=1.0"],
        synthetic_dists=[{"name": "unapproved-lgpl", "version": "1.0.0", "license": "LGPL-3.0-only"}],
    )
    assert not rep_yellow.ok
    assert any(v.code == "UNAPPROVED-YELLOW" for v in rep_yellow.violations)

    # Uninstalled runtime package must never claim CI-verified in summary
    rep_missing = mod.AuditReport()
    summary_missing = mod.audit_python_dependencies(
        policy=policy,
        report=rep_missing,
        synthetic_requirements=["numpy>=1.26.0"],
        synthetic_dists=[],
    )
    assert summary_missing == [(
        "numpy",
        ">=1.26.0",
        "Not installed (unverified)",
        "https://pypi.org/project/numpy/",
    )]


def test_find_license_text_exact_case_priority_is_os_independent(tmp_path: Path):
    """Ensure LICENSE exact-case precedence does not depend on Windows vs Linux filesystem case sensitivity."""
    mod = _load_gate_module()
    pkg = tmp_path / "pkg"
    pkg.mkdir()
    (pkg / "LICENSE.md").write_text("PREFERRED-EXACT-MD", encoding="utf-8")
    (pkg / "license_extra.txt").write_text("FALLBACK-EXTRA", encoding="utf-8")
    assert mod._find_license_text(pkg) == "PREFERRED-EXACT-MD"
