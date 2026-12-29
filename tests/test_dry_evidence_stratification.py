"""Regression suite for dry-side concordance stratification (Item 41).

Verifies that FigMOL never pools heterogeneous dry-side scoring modalities (Vina docking energy,
Dunbrack ipSAE, interface ipTM, geometry-only composite fallback) into one unstratified headline
concordance rate:
  1. Every candidate row and CSV export carries canonical `dry_evidence_type` alongside
     `dry_strength_basis`.
  2. `wet_assessment_summary["by_dry_evidence_type"]` stratifies direct and including-derived
     concordance per dry modality, with counts strictly reconciling to batch totals.
  3. Homogeneous batches report `dry_evidence_homogeneous=True`, `headline_rate_key="concordance_rate_direct"`,
     and identify the single dry evidence type in `headline_concordance`.
  4. Heterogeneous batches report `dry_evidence_homogeneous=False`, `headline_rate_key="by_dry_evidence_type"`,
     and either report the uniquely largest homogeneous direct stratum or decline to emit a single
     headline rate on ties (`scope="mixed_unpooled"`), while preserving legacy keys.
  5. Python API, REST, CLI, MCP, CSV, and `triage_summary.policy.json` all expose consistent
     dry-wet two-sided stratification and caption notes.
"""

from __future__ import annotations

import asyncio
import csv
import io
import json
import os
import shutil
from pathlib import Path

import pytest
from fastapi.testclient import TestClient
from typer.testing import CliRunner

from figmol.cli import app as cli_app
from figmol.mcp_server.server import build_mcp_server
from figmol.science.batch_triage import (
    export_triage_csv,
    export_triage_policy_sidecar,
    triage_folder,
)
from figmol.server.app import create_app

BENCH = Path(__file__).resolve().parents[1] / "benchmarks"
_CIFS = ("1M17.cif", "5O45.cif", "6M0J.cif", "1CWA.cif", "7C8V.cif")


def _materialize_candidate(
    tdir: Path,
    cand_id: str,
    idx: int,
    *,
    dry_kind: str,
    dry_value: float | None = None,
) -> None:
    """Create a real benchmark structure with sidecar metrics matching the requested dry modality."""
    shutil.copy(BENCH / _CIFS[idx % len(_CIFS)], tdir / f"{cand_id}.cif")
    if dry_kind == "vina":
        (tdir / f"{cand_id}_metrics.json").write_text(
            json.dumps(
                {
                    "schema": "figdock.triage_sidecar.v1",
                    "vina_kcal_mol": -9.4 if dry_value is None else dry_value,
                    "pb_valid": True,
                    "pb_status": "PASS",
                }
            ),
            encoding="utf-8",
        )
    elif dry_kind == "ipsae":
        (tdir / f"{cand_id}_confidence.json").write_text(
            json.dumps({"ipsae": 0.72 if dry_value is None else dry_value, "iptm": 0.80}),
            encoding="utf-8",
        )
    elif dry_kind == "iptm":
        (tdir / f"{cand_id}_confidence.json").write_text(
            json.dumps({"iptm": 0.81 if dry_value is None else dry_value}),
            encoding="utf-8",
        )
    elif dry_kind == "composite":
        # No Vina / ipSAE / ipTM sidecar -> falls back to interface geometry composite score.
        pass
    else:
        raise ValueError(f"Unknown dry_kind: {dry_kind}")


def _write_assays(tdir: Path, assays: list[dict]) -> None:
    (tdir / "assay_link.json").write_text(
        json.dumps({"schema": "assaylink.figmol_sidecar.v1", "assays": assays}),
        encoding="utf-8",
    )


def _assert_reconciliation(summary: dict) -> None:
    """Assert strict arithmetic reconciliation between dry strata and batch concordance totals."""
    by_dry = summary["by_dry_evidence_type"]
    direct = summary["concordance_rate_direct"]
    incl = summary["concordance_rate_including_derived"]

    assert sum(s["direct"]["n"] for s in by_dry.values()) == direct["n"] == summary["direct_count"]
    assert sum(s["direct"]["concordant"] for s in by_dry.values()) == direct["concordant"]
    assert sum(s["direct"]["discordant"] for s in by_dry.values()) == direct["discordant"]

    assert (
        sum(s["including_derived"]["n"] for s in by_dry.values())
        == incl["n"]
        == summary["concordance_denominator"]
    )
    assert sum(s["including_derived"]["concordant"] for s in by_dry.values()) == incl["concordant"]
    assert sum(s["including_derived"]["discordant"] for s in by_dry.values()) == incl["discordant"]
    assert sum(s["direct_count"] for s in by_dry.values()) == summary["direct_count"]
    assert sum(s["derived_count"] for s in by_dry.values()) == summary["derived_count"]


# ---------------------------------------------------------------------------
# 1. Homogeneous single-modality batches
# ---------------------------------------------------------------------------


def test_homogeneous_batches_keep_single_headline_with_dry_evidence_label(tmp_path: Path):
    """Each single-modality batch reports `dry_evidence_homogeneous=True` and names its dry type."""
    expected_basis = {
        "vina": "vina_kcal_mol",
        "ipsae": "ipsae",
        "iptm": "iptm",
        "composite": "composite_score",
    }
    for dry_kind, basis in expected_basis.items():
        tdir = tmp_path / f"homog_{dry_kind}"
        tdir.mkdir()
        _materialize_candidate(tdir, "p1", 0, dry_kind=dry_kind)
        _materialize_candidate(tdir, "p2", 1, dry_kind=dry_kind)
        _write_assays(
            tdir,
            [
                {"candidate_id": "p1", "kd_nm": 1.0, "assay_status": "PASS"},
                {
                    "candidate_id": "p2",
                    "ic50_nm": 8.5,
                    "substrate_conc_uM": 90.0,
                    "km_uM": 10.0,
                    "assay_status": "PASS",
                },
            ],
        )
        res = triage_folder(tdir)
        rows = {c["name"]: c for c in res["candidates"]}
        assert rows["p1"]["dry_strength_basis"] == basis
        assert rows["p1"]["dry_evidence_type"] == dry_kind
        assert rows["p2"]["dry_evidence_type"] == dry_kind

        summary = res["wet_assessment_summary"]
        assert summary["dry_evidence_homogeneous"] is True
        assert summary["dry_evidence_types"] == [dry_kind]
        assert summary["headline_rate_key"] == "concordance_rate_direct"
        hc = summary["headline_concordance"]
        assert hc["scope"] == "homogeneous_batch"
        assert hc["dry_evidence_homogeneous"] is True
        assert hc["dry_evidence_type"] == dry_kind
        assert hc["dry_strength_basis"] == basis
        assert hc["n"] == 1
        assert hc["rate"] == summary["concordance_rate_direct"]["rate"]
        assert hc["pooled_warning"] is None
        _assert_reconciliation(summary)

        # CSV export carries `dry_evidence_type` alongside `dry_strength_basis`.
        csv_rows = {r["name"]: r for r in csv.DictReader(io.StringIO(export_triage_csv(res)))}
        assert csv_rows["p1"]["dry_strength_basis"] == basis
        assert csv_rows["p1"]["dry_evidence_type"] == dry_kind

        # Policy sidecar caption note states both wet and dry stratification.
        sidecar = json.loads(export_triage_policy_sidecar(res))
        assert dry_kind in sidecar["caption_note"]
        assert "direct vs derived split" in sidecar["caption_note"]


def test_unmeasured_other_modality_does_not_falsely_break_denominator_homogeneity(tmp_path: Path):
    """An unmeasured ipTM pose does not enter the concordance denominator, so Vina-only assessed rows stay homogeneous."""
    tdir = tmp_path / "unmeasured_other"
    tdir.mkdir()
    _materialize_candidate(tdir, "vina_a", 0, dry_kind="vina")
    _materialize_candidate(tdir, "iptm_unmeasured", 1, dry_kind="iptm")
    _write_assays(tdir, [{"candidate_id": "vina_a", "kd_nm": 1.0, "assay_status": "PASS"}])

    res = triage_folder(tdir)
    summary = res["wet_assessment_summary"]
    assert summary["dry_evidence_homogeneous"] is True
    assert summary["dry_evidence_types"] == ["vina"]
    assert summary["dry_evidence_counts_all"] == {"vina": 1, "iptm": 1}
    assert list(summary["by_dry_evidence_type"].keys()) == ["vina"]
    _assert_reconciliation(summary)


# ---------------------------------------------------------------------------
# 2. Heterogeneous mixed-modality batches (largest stratum vs tied unpooled)
# ---------------------------------------------------------------------------


def test_mixed_vina_ipsae_iptm_composite_reconciles_and_nominates_largest_stratum(tmp_path: Path):
    """Mixed batch with a uniquely largest direct stratum refuses to pool and reports strict per-stratum counts."""
    tdir = tmp_path / "mixed_dominant"
    tdir.mkdir()
    # 2 direct Vina (both concordant -> 100%) + 1 derived Vina (discordant)
    _materialize_candidate(tdir, "v_hit1", 0, dry_kind="vina", dry_value=-9.5)
    _materialize_candidate(tdir, "v_hit2", 1, dry_kind="vina", dry_value=-8.8)
    _materialize_candidate(tdir, "v_derived_fp", 2, dry_kind="vina", dry_value=-9.2)
    # 1 direct ipSAE (discordant -> 0%)
    _materialize_candidate(tdir, "s_fp", 3, dry_kind="ipsae", dry_value=0.74)
    # 1 direct ipTM (concordant -> 100%)
    _materialize_candidate(tdir, "t_hit", 4, dry_kind="iptm", dry_value=0.82)
    # 1 derived composite (no direct)
    _materialize_candidate(tdir, "c_derived", 0, dry_kind="composite")

    _write_assays(
        tdir,
        [
            {"candidate_id": "v_hit1", "kd_nm": 1.5, "assay_status": "PASS"},
            {"candidate_id": "v_hit2", "kd_nm": 5.0, "assay_status": "PASS"},
            {
                "candidate_id": "v_derived_fp",
                "ic50_nm": 20000.0,
                "substrate_conc_uM": 90.0,
                "km_uM": 10.0,
                "assay_status": "PASS",
            },
            {"candidate_id": "s_fp", "kd_nm": 5000.0, "assay_status": "PASS"},
            {"candidate_id": "t_hit", "kd_nm": 2.0, "assay_status": "PASS"},
            {
                "candidate_id": "c_derived",
                "ic50_nm": 10.0,
                "substrate_conc_uM": 90.0,
                "km_uM": 10.0,
                "assay_status": "PASS",
            },
        ],
    )

    res = triage_folder(tdir)
    summary = res["wet_assessment_summary"]
    _assert_reconciliation(summary)

    assert summary["dry_evidence_homogeneous"] is False
    assert summary["dry_evidence_types"] == ["vina", "ipsae", "iptm", "composite"]
    assert summary["headline_rate_key"] == "by_dry_evidence_type"

    # Legacy pooled totals remain intact for backward compatibility.
    assert summary["concordance_denominator"] == 6
    assert summary["concordance_rate_direct"] == {"n": 4, "concordant": 3, "discordant": 1, "rate": 0.75}
    assert summary["concordance_rate_including_derived"]["n"] == 6

    by_dry = summary["by_dry_evidence_type"]
    assert by_dry["vina"]["direct"] == {"n": 2, "concordant": 2, "discordant": 0, "rate": 1.0}
    assert by_dry["vina"]["including_derived"] == {"n": 3, "concordant": 2, "discordant": 1, "rate": 2 / 3}
    assert by_dry["ipsae"]["direct"] == {"n": 1, "concordant": 0, "discordant": 1, "rate": 0.0}
    assert by_dry["iptm"]["direct"] == {"n": 1, "concordant": 1, "discordant": 0, "rate": 1.0}
    assert by_dry["composite"]["direct"] == {"n": 0, "concordant": 0, "discordant": 0, "rate": None}
    assert by_dry["composite"]["including_derived"]["n"] == 1

    # Headline picks ONLY the uniquely largest homogeneous direct stratum (vina, n=2, rate=1.0),
    # never the pooled 0.75 across mixed modalities.
    hc = summary["headline_concordance"]
    assert hc["scope"] == "largest_homogeneous_stratum"
    assert hc["dry_evidence_homogeneous"] is False
    assert hc["dry_evidence_type"] == "vina"
    assert hc["n"] == 2
    assert hc["rate"] == 1.0
    assert hc["excluded_dry_evidence_types"] == ["ipsae", "iptm", "composite"]
    assert hc["excluded_direct_n"] == 2
    assert hc["pooled_warning"]

    assert "HETEROGENEOUS" in summary["disclosure"]
    assert "do not pool" in summary["disclosure"]


def test_mixed_tied_direct_strata_refuses_arbitrary_tie_break(tmp_path: Path):
    """When Vina (n=1, 100%) and ipSAE (n=1, 0%) tie in direct n, no single headline rate is emitted."""
    tdir = tmp_path / "mixed_tied"
    tdir.mkdir()
    _materialize_candidate(tdir, "v1", 0, dry_kind="vina", dry_value=-9.4)
    _materialize_candidate(tdir, "s1", 1, dry_kind="ipsae", dry_value=0.72)
    _materialize_candidate(tdir, "t1", 2, dry_kind="iptm", dry_value=0.81)
    _write_assays(
        tdir,
        [
            {"candidate_id": "v1", "kd_nm": 1.0, "assay_status": "PASS"},
            {"candidate_id": "s1", "kd_nm": 5000.0, "assay_status": "PASS"},
            {"candidate_id": "t1", "kd_nm": 2.0, "assay_status": "PASS"},
        ],
    )

    res = triage_folder(tdir)
    summary = res["wet_assessment_summary"]
    _assert_reconciliation(summary)
    assert summary["dry_evidence_homogeneous"] is False
    assert summary["headline_rate_key"] == "by_dry_evidence_type"

    hc = summary["headline_concordance"]
    assert hc["scope"] == "mixed_unpooled"
    assert hc["dry_evidence_homogeneous"] is False
    assert hc["dry_evidence_type"] is None
    assert hc["rate"] is None
    assert hc["n"] == 0
    assert hc["tied_dry_evidence_types"] == ["vina", "ipsae", "iptm"]
    assert hc["pooled_warning"]


def test_mixed_direct_and_derived_only_stratum_flags_non_homogeneous(tmp_path: Path):
    """2 Vina direct + 1 ipSAE derived-only is still heterogeneous in the overall concordance denominator."""
    tdir = tmp_path / "mixed_derived_stratum"
    tdir.mkdir()
    _materialize_candidate(tdir, "v1", 0, dry_kind="vina")
    _materialize_candidate(tdir, "v2", 1, dry_kind="vina")
    _materialize_candidate(tdir, "s_der", 2, dry_kind="ipsae")
    _write_assays(
        tdir,
        [
            {"candidate_id": "v1", "kd_nm": 1.0, "assay_status": "PASS"},
            {"candidate_id": "v2", "kd_nm": 2.0, "assay_status": "PASS"},
            {
                "candidate_id": "s_der",
                "ic50_nm": 8.5,
                "substrate_conc_uM": 90.0,
                "km_uM": 10.0,
                "assay_status": "PASS",
            },
        ],
    )
    res = triage_folder(tdir)
    summary = res["wet_assessment_summary"]
    _assert_reconciliation(summary)
    assert summary["dry_evidence_homogeneous"] is False
    assert summary["dry_evidence_types"] == ["vina", "ipsae"]
    hc = summary["headline_concordance"]
    assert hc["scope"] == "largest_homogeneous_stratum"
    assert hc["dry_evidence_type"] == "vina"
    assert hc["n"] == 2
    assert hc["excluded_dry_evidence_types"] == ["ipsae"]
    assert hc["excluded_direct_n"] == 0


def test_empty_concordance_denominator_handles_dry_stratification_cleanly(tmp_path: Path):
    """Batch with zero assessed candidates stays homogeneous with empty strata and scope='empty'."""
    tdir = tmp_path / "empty_denom"
    tdir.mkdir()
    _materialize_candidate(tdir, "v1", 0, dry_kind="vina")
    _materialize_candidate(tdir, "s1", 1, dry_kind="ipsae")

    res = triage_folder(tdir)
    summary = res["wet_assessment_summary"]
    _assert_reconciliation(summary)
    assert summary["concordance_denominator"] == 0
    assert summary["dry_evidence_homogeneous"] is True
    assert summary["dry_evidence_types"] == []
    assert summary["by_dry_evidence_type"] == {}
    assert summary["dry_evidence_counts_all"] == {"vina": 1, "ipsae": 1}
    assert summary["headline_concordance"]["scope"] == "empty"
    assert summary["headline_concordance"]["rate"] is None


# ---------------------------------------------------------------------------
# 3. Four-entrypoint consistency (Python API / REST / CLI / MCP) + policy JSON
# ---------------------------------------------------------------------------


def test_all_four_entrypoints_and_policy_sidecar_agree_on_dry_stratification(tmp_path: Path):
    """Python API, REST, CLI (`triage_summary.policy.json` + CSV), and MCP return identical dry stratification."""
    tdir = tmp_path / "four_surfaces"
    tdir.mkdir()
    _materialize_candidate(tdir, "v1", 0, dry_kind="vina", dry_value=-9.4)
    _materialize_candidate(tdir, "v2", 1, dry_kind="vina", dry_value=-8.9)
    _materialize_candidate(tdir, "s1", 2, dry_kind="ipsae", dry_value=0.73)
    _materialize_candidate(tdir, "t1", 3, dry_kind="iptm", dry_value=0.80)
    _write_assays(
        tdir,
        [
            {"candidate_id": "v1", "kd_nm": 1.0, "assay_status": "PASS"},
            {"candidate_id": "v2", "kd_nm": 2.0, "assay_status": "PASS"},
            {"candidate_id": "s1", "kd_nm": 5000.0, "assay_status": "PASS"},
            {"candidate_id": "t1", "kd_nm": 3.0, "assay_status": "PASS"},
        ],
    )

    # 1. Python API
    native = triage_folder(tdir)
    native_summary = native["wet_assessment_summary"]
    native_dry_map = {c["name"]: c["dry_evidence_type"] for c in native["candidates"]}
    assert native_dry_map == {"v1": "vina", "v2": "vina", "s1": "ipsae", "t1": "iptm"}

    # 2. REST API
    app = create_app()
    client = TestClient(app)
    hdr = {"X-FigMOL-Token": app.state.session_token}
    rest = client.post("/api/batch/triage", json={"folder": str(tdir)}, headers=hdr).json()
    assert rest["wet_assessment_summary"] == native_summary
    assert {c["name"]: c["dry_evidence_type"] for c in rest["candidates"]} == native_dry_map

    # 3. MCP tool (including policy sidecar write)
    mcp = build_mcp_server()
    mcp_out = tmp_path / "mcp_out"
    mcp_res = asyncio.run(mcp.call_tool("triage_folder", {"folder": str(tdir), "out_dir": str(mcp_out)}))
    mcp_payload = json.loads(mcp_res.content[0].text)
    assert mcp_payload["wet_assessment_summary"] == native_summary
    assert {c["name"]: c["dry_evidence_type"] for c in mcp_payload["top_candidates"]} == native_dry_map
    mcp_policy = json.loads((mcp_out / "triage_summary.policy.json").read_text(encoding="utf-8"))
    assert mcp_policy["wet_assessment_summary"] == native_summary
    assert "do not pool" in mcp_policy["caption_note"]
    assert "by_dry_evidence_type" in mcp_policy["caption_note"]
    assert "direct vs derived split" in mcp_policy["caption_note"]

    # 4. CLI (`triage_summary.policy.json` + `triage_summary.csv` + console disclosure)
    cli_out = tmp_path / "cli_out"
    cli_res = CliRunner().invoke(cli_app, ["triage", str(tdir), "--out-dir", str(cli_out)])
    assert cli_res.exit_code == 0, cli_res.output
    assert "mixed dry sources" in cli_res.output.lower()
    cli_policy = json.loads((cli_out / "triage_summary.policy.json").read_text(encoding="utf-8"))
    assert cli_policy["wet_assessment_summary"] == native_summary
    assert cli_policy["caption_note"] == mcp_policy["caption_note"]
    cli_csv = {
        r["name"]: r["dry_evidence_type"]
        for r in csv.DictReader((cli_out / "triage_summary.csv").read_text(encoding="utf-8").splitlines())
    }
    assert cli_csv == native_dry_map


# ---------------------------------------------------------------------------
# 4. Round-2 audit regressions: disclosure scope, half-up rounding, cache isolation
# ---------------------------------------------------------------------------


def test_disclosure_and_caption_note_match_headline_scope_and_never_claim_pooled_n_as_headline(
    tmp_path: Path,
):
    """Disclosure and policy caption_note must reflect headline_concordance.scope accurately."""
    # Case A: largest_homogeneous_stratum (8 direct Vina [1/8=12.5%], 2 direct ipSAE, 2 direct ipTM -> 12 direct total)
    dom_dir = tmp_path / "dom_12"
    dom_dir.mkdir()
    assays_dom: list[dict] = []
    for i in range(8):
        cid = f"v{i + 1}"
        _materialize_candidate(dom_dir, cid, i, dry_kind="vina", dry_value=-9.4)
        assays_dom.append({"candidate_id": cid, "kd_nm": 1.0 if i == 0 else 5000.0, "assay_status": "PASS"})
    for i in range(2):
        cid = f"s{i + 1}"
        _materialize_candidate(dom_dir, cid, i, dry_kind="ipsae", dry_value=0.75)
        assays_dom.append({"candidate_id": cid, "kd_nm": 1.0, "assay_status": "PASS"})
    for i in range(2):
        cid = f"t{i + 1}"
        _materialize_candidate(dom_dir, cid, i, dry_kind="iptm", dry_value=0.80)
        assays_dom.append({"candidate_id": cid, "kd_nm": 1.0 if i == 0 else 5000.0, "assay_status": "PASS"})
    _write_assays(dom_dir, assays_dom)

    res_dom = triage_folder(dom_dir)
    sum_dom = res_dom["wet_assessment_summary"]
    assert sum_dom["concordance_rate_direct"]["n"] == 12
    assert sum_dom["headline_concordance"]["scope"] == "largest_homogeneous_stratum"
    assert sum_dom["headline_concordance"]["dry_evidence_type"] == "vina"
    assert sum_dom["headline_concordance"]["n"] == 8
    assert sum_dom["headline_concordance"]["rate"] == 1 / 8

    disc_dom = sum_dom["disclosure"]
    assert "Headline dry-wet concordance uses directly measured Kd/Ki only (n=12)" not in disc_dom
    assert "vina (n=8)" in disc_dom
    assert "unpooled" in disc_dom.lower()
    cap_dom = json.loads(export_triage_policy_sidecar(res_dom))["caption_note"]
    assert "vina" in cap_dom and "n=8" in cap_dom
    assert "unpooled" in cap_dom.lower()

    # Case B: mixed_unpooled (1 direct Vina, 1 direct ipSAE, 1 derived ipTM -> tied direct n=1, batch direct=2)
    tie_dir = tmp_path / "tie_unpooled"
    tie_dir.mkdir()
    _materialize_candidate(tie_dir, "v1", 0, dry_kind="vina", dry_value=-9.4)
    _materialize_candidate(tie_dir, "s1", 1, dry_kind="ipsae", dry_value=0.75)
    _materialize_candidate(tie_dir, "t_der", 2, dry_kind="iptm", dry_value=0.82)
    _write_assays(
        tie_dir,
        [
            {"candidate_id": "v1", "kd_nm": 1.0, "assay_status": "PASS"},
            {"candidate_id": "s1", "kd_nm": 5000.0, "assay_status": "PASS"},
            {
                "candidate_id": "t_der",
                "ic50_nm": 8.5,
                "substrate_conc_uM": 90.0,
                "km_uM": 10.0,
                "assay_status": "PASS",
            },
        ],
    )
    res_tie = triage_folder(tie_dir)
    sum_tie = res_tie["wet_assessment_summary"]
    assert sum_tie["headline_concordance"]["scope"] == "mixed_unpooled"
    assert sum_tie["headline_concordance"]["rate"] is None
    assert sum_tie["concordance_rate_direct"]["n"] == 2
    disc_tie = sum_tie["disclosure"]
    assert "Headline dry-wet concordance uses directly measured Kd/Ki only (n=2)" not in disc_tie
    assert "no single headline concordance rate" in disc_tie.lower()
    cap_tie = json.loads(export_triage_policy_sidecar(res_tie))["caption_note"]
    assert "no single headline concordance rate" in cap_tie.lower()

    # Case C: empty (0 assessed)
    empty_dir = tmp_path / "empty_scope"
    empty_dir.mkdir()
    _materialize_candidate(empty_dir, "v1", 0, dry_kind="vina")
    res_empty = triage_folder(empty_dir)
    sum_empty = res_empty["wet_assessment_summary"]
    assert sum_empty["headline_concordance"]["scope"] == "empty"
    disc_empty = sum_empty["disclosure"]
    assert "no single headline concordance rate" in disc_empty.lower()
    assert "0" in disc_empty
    cap_empty = json.loads(export_triage_policy_sidecar(res_empty))["caption_note"]
    assert "no single headline concordance rate" in cap_empty.lower()
    assert "0" in cap_empty


def test_cli_percentage_rounding_uses_half_up_matching_frontend_for_one_eighth(tmp_path: Path):
    """1/8 = 0.125 must render as 13% in CLI (half-up, matching JS Math.round), not 12% (banker's rounding)."""
    tdir = tmp_path / "one_eighth"
    tdir.mkdir()
    assays: list[dict] = []
    for i in range(8):
        cid = f"v{i + 1}"
        _materialize_candidate(tdir, cid, i, dry_kind="vina", dry_value=-9.5)
        assays.append({"candidate_id": cid, "kd_nm": 1.0 if i == 0 else 5000.0, "assay_status": "PASS"})
    _write_assays(tdir, assays)

    cli_res = CliRunner().invoke(cli_app, ["triage", str(tdir)])
    assert cli_res.exit_code == 0, cli_res.output
    assert "direct 13% (n=8)" in cli_res.output
    assert "direct 12% (n=8)" not in cli_res.output


def test_identical_cif_bytes_do_not_bleed_sidecar_confidence_and_reflect_inplace_edits(tmp_path: Path):
    """Same-byte CIF files at distinct paths must never share sidecar confidence, and in-place edits must take effect immediately."""
    tdir = tmp_path / "same_bytes_sidecar"
    tdir.mkdir()
    shutil.copy(BENCH / "1M17.cif", tdir / "a.cif")
    shutil.copy(BENCH / "1M17.cif", tdir / "b.cif")
    a_conf = tdir / "a_confidence.json"
    b_conf = tdir / "b_confidence.json"
    a_conf.write_text('{"ipsae": 0.95}', encoding="utf-8")
    b_conf.write_text('{"iptm": 0.10}', encoding="utf-8")
    _write_assays(
        tdir,
        [
            {"candidate_id": "a", "kd_nm": 1.0, "assay_status": "PASS"},
            {"candidate_id": "b", "kd_nm": 1.0, "assay_status": "PASS"},
        ],
    )

    app = create_app()
    client = TestClient(app)
    hdr = {"X-FigMOL-Token": app.state.session_token}

    # First scan: a=ipsae(0.95), b=iptm(0.10) -> heterogeneous 1:1 tie, NOT homogeneous ipsae n=2!
    r1 = client.post("/api/batch/triage", json={"folder": str(tdir)}, headers=hdr).json()
    rows1 = {c["name"]: c for c in r1["candidates"]}
    assert rows1["a"]["ipsae"] == 0.95
    assert rows1["a"]["dry_evidence_type"] == "ipsae"
    assert rows1["a"]["dry_strong"] is True
    assert rows1["b"]["ipsae"] is None
    assert rows1["b"]["iptm"] == 0.10
    assert rows1["b"]["dry_evidence_type"] == "iptm"
    assert rows1["b"]["dry_strong"] is False
    sum1 = r1["wet_assessment_summary"]
    assert sum1["dry_evidence_homogeneous"] is False
    assert sum1["dry_evidence_types"] == ["ipsae", "iptm"]
    assert sum1["headline_concordance"]["scope"] == "mixed_unpooled"

    # Second scan in the SAME REST session after in-place same-length overwrite of a_confidence.json.
    a_conf.write_text('{"ipsae": 0.15}', encoding="utf-8")
    r2 = client.post("/api/batch/triage", json={"folder": str(tdir)}, headers=hdr).json()
    rows2 = {c["name"]: c for c in r2["candidates"]}
    assert rows2["a"]["ipsae"] == 0.15
    assert rows2["a"]["dry_strong"] is False
    assert rows2["b"]["ipsae"] is None
    assert rows2["b"]["iptm"] == 0.10

    # Third scan after removing a_confidence.json: must drop stale ipsae and fall back to composite.
    a_conf.unlink()
    r3 = client.post("/api/batch/triage", json={"folder": str(tdir)}, headers=hdr).json()
    rows3 = {c["name"]: c for c in r3["candidates"]}
    assert rows3["a"]["ipsae"] is None
    assert rows3["a"]["dry_evidence_type"] == "composite"
    assert rows3["b"]["dry_evidence_type"] == "iptm"


# ---------------------------------------------------------------------------
# 5. Round-3 audit regressions: contact pLDDT cache, structure isolation,
#    derived-only note, grey-band disclosure reason, exact decimal half-up
# ---------------------------------------------------------------------------


def test_interaction_cache_isolates_plddt_across_same_byte_structures_and_sidecar_edits(tmp_path: Path):
    """Batch triage -> open b, a->b, b->a, and deleting a's sidecar must match cold start on contacts & CSV."""
    from figmol.engine import StudioEngine

    folder = tmp_path / "twins"
    folder.mkdir()
    a, b = folder / "a.cif", folder / "b.cif"
    for path in (a, b):
        shutil.copyfile(BENCH / "1M17.cif", path)
    sidecar = folder / "a_confidence.json"
    sidecar.write_text('{"ipsae":0.95}', encoding="utf-8")

    def session(label: str) -> TestClient:
        app = create_app(engine=StudioEngine(cache_dir=tmp_path / label))
        return TestClient(app, headers={"X-FigMOL-Token": app.state.session_token})

    def snapshot(client: TestClient, path: Path) -> tuple[dict, list[dict], str, str]:
        opened = client.post("/api/open", json={"path_or_id": str(path)}).raise_for_status().json()
        state = client.get("/api/state").raise_for_status().json()
        assert state["inspect"] == opened["inspect"]
        assert state["interactions"] == opened["interactions"]
        table = client.post("/api/interactions/table", json={"fmt": "csv"}).raise_for_status()
        assert state["methods_snippet"] == opened["methods_snippet"]
        return opened["inspect"], opened["interactions"]["contacts"], table.text, opened["methods_snippet"]

    with session("cold_a") as client:
        predicted = snapshot(client, a)
    with session("cold_b") as client:
        experimental = snapshot(client, b)
    assert predicted[0]["plddt_detected"] and predicted[0]["source_kind"] == "predicted"
    assert not experimental[0]["plddt_detected"] and experimental[0]["source_kind"] == "experimental"
    assert len(predicted[1]) == len(experimental[1]) == 9
    assert all(c["plddt_min"] is not None for c in predicted[1])
    assert all(c["plddt_min"] is None for c in experimental[1])
    assert "annotated contact residues span pLDDT" in predicted[3]
    assert "pLDDT" not in experimental[3]
    for _, contacts, table, _ in (predicted, experimental):
        values = [row["Min pLDDT"] for row in csv.DictReader(io.StringIO(table))]
        assert values == ["'-" if c["plddt_min"] is None else f"{c['plddt_min']:.2f}" for c in contacts]

    with session("from_batch") as client:
        client.post("/api/batch/triage", json={"folder": str(folder)}).raise_for_status()
        assert snapshot(client, b) == experimental
        assert snapshot(client, a) == predicted
    with session("reverse") as client:
        assert snapshot(client, b) == experimental
        assert snapshot(client, a) == predicted
    with session("forward") as client:
        assert snapshot(client, a) == predicted
        assert snapshot(client, b) == experimental
        stamp = sidecar.stat()
        for payload in ('{"ipsae":0.05}', '{"other":0.05}'):
            sidecar.write_text(payload, encoding="utf-8")
            os.utime(sidecar, ns=(stamp.st_atime_ns, stamp.st_mtime_ns))
            with session("cold_update") as fresh:
                assert snapshot(client, a) == snapshot(fresh, a)
        sidecar.write_text('{"ipsae":0.95}', encoding="utf-8")
        assert snapshot(client, a) == predicted
        sidecar.unlink()
        with session("cold_deleted") as fresh:
            assert snapshot(client, a) == snapshot(fresh, a)


def test_geometry_cache_isolates_mutable_public_dicts(tmp_path: Path):
    from figmol.engine import StudioEngine

    mut_dir = tmp_path / "mut"
    mut_dir.mkdir()
    raw_cif = (BENCH / "1M17.cif").read_bytes()
    (mut_dir / "a.cif").write_bytes(raw_cif)
    (mut_dir / "b.cif").write_bytes(raw_cif)
    eng = StudioEngine(cache_dir=tmp_path / "mut_cache")
    va = eng.open_structure(str(mut_dir / "a.cif"))
    orig_rec = list(va["inspect"]["default_receptor_chains"])
    orig_lbl = list(va["inspect"]["chains"][0]["label_asym_ids"])
    va["inspect"]["default_receptor_chains"].append("ZZ")
    va["inspect"]["chains"][0]["label_asym_ids"].append("XX")
    va["interactions"]["summary_counts"]["FAKE"] = 99
    va["interactions"]["contacts"][0]["partner_coord"][0] = 9999
    anchor = next(k for k in va["anchors_3d"] if k.startswith("res:"))
    va["anchors_3d"][anchor][0] = 9999
    vb = eng.open_structure(str(mut_dir / "b.cif"))
    assert vb["inspect"]["default_receptor_chains"] == orig_rec
    assert vb["inspect"]["chains"][0]["label_asym_ids"] == orig_lbl
    assert vb["spec"]["receptor_chains"] == orig_rec
    assert "FAKE" not in vb["interactions"]["summary_counts"]
    assert vb["interactions"]["contacts"][0]["partner_coord"][0] != 9999
    assert vb["anchors_3d"][anchor][0] != 9999
    assert len(eng.store._mem) == 1
    assert eng.active_complex is not None
    report = eng.interactions.analyze(eng.active_complex, eng.spec.interactions)
    report.contacts[0].partner_coord[0] = 9999
    report.summary_counts.clear()
    (mut_dir / "a_confidence.json").write_text('{"ipsae":0.95}', encoding="utf-8")
    predicted = eng.open_structure(str(mut_dir / "a.cif"))
    assert predicted["interactions"]["contacts"][0]["partner_coord"][0] != 9999
    assert predicted["interactions"]["summary_counts"] == vb["interactions"]["summary_counts"]
    assert all(c["plddt_min"] is not None for c in predicted["interactions"]["contacts"])
    assert len(eng.interactions._cache) == 1
    base = next(iter(eng.store._mem.values())).base_complex
    assert base.default_receptor_chains == orig_rec and base.chains[0].label_asym_ids == orig_lbl


def test_geometry_cache_uses_path_independent_pdb_names(tmp_path: Path):
    import gemmi

    from figmol.science.structure import StructureStore

    pdb_dir = tmp_path / "pdb_names"
    pdb_dir.mkdir()
    pdb_txt = gemmi.read_structure(str(BENCH / "1M17.cif")).make_minimal_pdb()
    pdb_no_hdr = "\n".join(line for line in pdb_txt.splitlines() if not line.startswith(("TITLE", "HEADER"))) + "\n"
    (pdb_dir / "alpha.pdb").write_text(pdb_no_hdr, encoding="ascii")
    (pdb_dir / "beta.pdb").write_text(pdb_no_hdr, encoding="ascii")

    warm_store = StructureStore(cache_dir=tmp_path / "pdb_warm")
    ca = warm_store.load(str(pdb_dir / "alpha.pdb"))
    cb = warm_store.load(str(pdb_dir / "beta.pdb"))
    assert len(warm_store._mem) == 1
    assert cb.chains is ca.chains and cb.residues is ca.residues and cb._gemmi_structure is ca._gemmi_structure

    cold_store = StructureStore(cache_dir=tmp_path / "pdb_cold")
    cb_cold = cold_store.load(str(pdb_dir / "beta.pdb"))

    assert cb.title == "beta" and cb.source_path.name == "beta.pdb"
    assert cb._gemmi_structure is not None and cb_cold._gemmi_structure is not None
    assert cb._gemmi_structure.name == cb_cold._gemmi_structure.name
    assert "alpha" not in cb._gemmi_structure.name
    warm_block = cb.served_cif_path.read_text(encoding="utf-8").splitlines()[0]
    cold_block = cb_cold.served_cif_path.read_text(encoding="utf-8").splitlines()[0]
    assert warm_block == cold_block
    assert "alpha" not in warm_block
    base_entry = next(iter(warm_store._mem.values())).base_complex
    assert "alpha" not in base_entry.source_path.name
    assert "alpha" not in base_entry.title


def test_homogeneous_derived_only_note(tmp_path: Path):
    der_dir = tmp_path / "homog_derived_only"
    der_dir.mkdir()
    _materialize_candidate(der_dir, "v1", 0, dry_kind="vina", dry_value=-9.5)
    _write_assays(
        der_dir,
        [
            {
                "candidate_id": "v1",
                "ic50_nm": 8.5,
                "substrate_conc_uM": 90.0,
                "km_uM": 10.0,
                "assay_status": "PASS",
            }
        ],
    )
    res_der = triage_folder(der_dir)
    hc_der = res_der["wet_assessment_summary"]["headline_concordance"]
    assert hc_der["scope"] == "homogeneous_batch"
    assert hc_der["n"] == 0 and hc_der["rate"] is None
    assert "no single headline concordance rate" in hc_der["note"].lower()
    assert "headline reports directly measured" not in hc_der["note"].lower()


def test_grey_band_disclosure_reason(tmp_path: Path):
    grey_dir = tmp_path / "grey_only"
    grey_dir.mkdir()
    _materialize_candidate(grey_dir, "g1", 0, dry_kind="vina", dry_value=-9.5)
    _write_assays(grey_dir, [{"candidate_id": "g1", "kd_nm": 150.0, "assay_status": "PASS"}])
    res_grey = triage_folder(grey_dir)
    sum_grey = res_grey["wet_assessment_summary"]
    assert sum_grey["by_status"].get("ambiguous_band") == 1
    assert sum_grey["not_assessed_count"] == 1
    assert "grey-band" in sum_grey["disclosure"].lower()
    assert "lack of a declared threshold" not in sum_grey["disclosure"].lower()


@pytest.mark.browser
def test_empty_bare_and_grey_scans_show_zero_denominator(tmp_path: Path):
    from playwright.sync_api import expect

    from figmol.adapters.headless_renderer import HeadlessRenderer
    from figmol.engine import StudioEngine

    folder = tmp_path / "scan"
    folder.mkdir()
    engine = StudioEngine(cache_dir=tmp_path / "cache")
    engine.open_structure(str(BENCH / "1M17.cif"))
    renderer = HeadlessRenderer(engine)
    try:
        renderer._ensure_started()
        page = renderer._page
        assert page is not None
        page.goto(f"http://127.0.0.1:{renderer._port}/", wait_until="networkidle")
        item = page.get_by_test_id
        item("btn-triage").click()
        item("triage-folder-input").fill(str(folder))
        for case in ("empty", "bare", "grey"):
            if case == "bare":
                shutil.copyfile(BENCH / "1M17.cif", folder / "g1.cif")
            elif case == "grey":
                _write_assays(folder, [{"candidate_id": "g1", "kd_nm": 150, "assay_status": "PASS"}])
            with page.expect_response("**/api/batch/triage") as response:
                item("btn-triage-scan").click()
            summary = response.value.json()["wet_assessment_summary"]
            assert summary["headline_concordance"]["scope"] == "empty"
            expect(item("btn-triage-scan")).to_be_enabled()
            expect(item("triage-concordance-direct")).to_contain_text("n/a")
            expect(item("triage-concordance-direct")).to_have_attribute("title", summary["disclosure"])
            disclosure = item("triage-assessment-disclosure").inner_text()
            assert f"0/{summary['total_candidates']}" in disclosure
            if case == "bare":
                assert "未测 1" in disclosure or "1 unmeasured" in disclosure
            if case == "grey":
                assert "灰带" in disclosure or "grey band" in disclosure.lower()
                assert "缺阈值" not in disclosure and "no threshold" not in disclosure.lower()
            cli = CliRunner().invoke(cli_app, ["triage", str(folder)])
            assert cli.exit_code == 0 and "no single headline" in cli.output.lower()
    finally:
        renderer.close()


def test_exact_decimal_half_up_rounding_across_all_integer_fractions_up_to_500():
    """Integer-count and decimal fallback half-up rounding must match exact (200*c+n)//(2*n) on all n=1..500."""
    from figmol.science.batch_triage import format_concordance_pct

    # Explicit boundary fractions that binary float `* 100` previously rounded down:
    for concordant, n, expected in (
        (1, 8, "13%"),
        (3, 8, "38%"),
        (5, 8, "63%"),
        (7, 8, "88%"),
        (29, 200, "15%"),
        (57, 200, "29%"),
        (113, 200, "57%"),
        (23, 40, "58%"),
    ):
        assert format_concordance_pct(concordant / n, concordant=concordant, n=n) == expected
        assert format_concordance_pct(concordant / n) == expected

    # Exhaustive check across all 125,750 fractions n=1..500:
    for n in range(1, 501):
        for c in range(n + 1):
            expected = f"{(200 * c + n) // (2 * n)}%"
            assert format_concordance_pct(c / n, concordant=c, n=n) == expected
            assert format_concordance_pct(c / n) == expected

    # Sub-half boundary just below 0.005:
    assert format_concordance_pct(0.004999999999999999) == "0%"
    assert format_concordance_pct(None) == "n/a"
    assert format_concordance_pct(None, concordant=0, n=0) == "n/a"
