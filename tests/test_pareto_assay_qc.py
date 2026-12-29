"""Assay QC failures remain auditable but cannot dominate the recommendation frontier."""

import csv
import io
import json
import shutil
from pathlib import Path

import pytest

from figmol.science.batch_triage import export_triage_csv, triage_folder

BENCH = Path(__file__).resolve().parents[1] / "benchmarks"


def _batch(folder: Path, scores: dict[str, float], assays: list[dict]) -> Path:
    # Identical coordinates keep area and clashes fixed. Only ipTM changes the score.
    for name, iptm in scores.items():
        shutil.copyfile(BENCH / "1M17.cif", folder / f"{name}.cif")
        (folder / f"{name}_metrics.json").write_text(json.dumps({"iptm": iptm}), encoding="utf-8")
    (folder / "assay_link.json").write_text(
        json.dumps({"schema": "assaylink.figmol_sidecar.v1", "assays": assays}), encoding="utf-8"
    )
    return folder


@pytest.mark.parametrize(
    ("field", "value"),
    [("overall_qc", "FAIL"), ("assay_status", "FAIL"), ("fdr_pass", False), ("qc_pass", False), ("qc_status", "FAIL")],
)
def test_failed_dry_leader_cannot_dominate_valid_runner_up(tmp_path: Path, field: str, value: str | bool):
    folder = _batch(
        tmp_path,
        {"leader": 0.99, "runner": 0.75},
        [
            {"candidate_id": "leader", "kd_nm": 0.85, field: value},
            {"candidate_id": "runner", "kd_nm": 2.0, "assay_status": "PASS"},
        ],
    )
    result = triage_folder(folder)
    leader, runner = result["candidates"]
    assert (leader["name"], runner["name"]) == ("leader", "runner")
    assert leader["composite_score"] > runner["composite_score"]
    for key in ("buried_area_a2", "steric_clashes", "scoring_scale"):
        assert leader[key] == runner[key]
    assert leader["assay_feedback"]["qc_pass"] is False
    assert leader["dry_wet_concordance"] == "assay_qc_fail"
    assert leader["assay_feedback"]["reported_kinetic_kd_nm"] == 0.85
    assert result["pareto_frontier_paths"] == [runner["path"]]
    assert leader["is_pareto_optimal"] is False
    assert leader["pareto_excluded_reason"] == "assay_qc_fail"
    assert runner["is_pareto_optimal"] is True
    assert runner["pareto_excluded_reason"] is None

    failed, passed = csv.DictReader(io.StringIO(export_triage_csv(result)))
    assert failed["is_pareto_optimal"] == "False"
    assert failed["pareto_excluded_reason"] == "assay_qc_fail"
    assert failed["assay_reported_kinetic_kd_nm"] == "0.85"
    assert passed["is_pareto_optimal"] == "True"
    assert passed["pareto_excluded_reason"] == ""


def test_warn_and_unmeasured_are_eligible_and_can_dominate(tmp_path: Path):
    folder = _batch(
        tmp_path,
        {"warn": 0.9, "unmeasured": 0.9, "lower": 0.7},
        [{"candidate_id": "warn", "qc_status": "WARN", "kd_nm": 2.0}],
    )
    result = triage_folder(folder)
    rows = {row["name"]: row for row in result["candidates"]}
    assert rows["warn"]["assay_feedback"]["qc_status"] == "WARN"
    assert rows["unmeasured"]["wet_assessment_status"] == "unmeasured"
    assert result["pareto_frontier_paths"] == [rows["unmeasured"]["path"], rows["warn"]["path"]]
    assert all(row["pareto_excluded_reason"] is None for row in rows.values())
    assert rows["lower"]["is_pareto_optimal"] is False


@pytest.mark.parametrize(
    "unset",
    [
        None, "", "   ", float("nan"), "UNMEASURED", "UNSPECIFIED", "UNTESTED", "NOT_TESTED",
        " not tested ", "not-tested", "NA", "N/A", "nan", "NONE", "NULL", "-",
    ],
)
def test_unset_assaylink_qc_and_fdr_are_silent_and_eligible(tmp_path: Path, unset):
    folder = _batch(
        tmp_path,
        {"unmeasured": 0.9, "measured": 0.9},
        [
            {"candidate_id": "unmeasured", "assay_status": unset, "overall_qc": unset},
            {"candidate_id": "measured", "assay_status": "PASS", "fdr_pass": unset, "kd_nm": 2.0},
        ],
    )
    result = triage_folder(folder)
    measured, unmeasured = result["candidates"]
    assert unmeasured["wet_assessment_status"] == "unmeasured"
    assert not (unmeasured["assay_feedback"] or {}).get("unreadable_status_tokens")
    assert measured["assay_feedback"]["qc_pass"] is True
    assert measured["assay_feedback"]["fdr_pass"] is None
    assert measured["assay_feedback"]["unreadable_status_tokens"] == []
    assert measured["assay_feedback"]["qc_alarms"] == []
    assert result["pareto_frontier_paths"] == [measured["path"], unmeasured["path"]]
    assert all(row["pareto_excluded_reason"] is None for row in result["candidates"])


def test_only_failed_assays_leave_an_empty_frontier(tmp_path: Path):
    result = triage_folder(_batch(tmp_path, {"solo": 0.99}, [{"candidate_id": "solo", "assay_status": "REJECT"}]))
    assert result["pareto_frontier_paths"] == []
    assert result["succeeded_count"] == 1
    assert result["candidates"][0]["pareto_excluded_reason"] == "assay_qc_fail"
    assert result["candidates"][0]["is_pareto_optimal"] is False


@pytest.mark.parametrize(
    ("field", "token"),
    [
        ("assay_status", "TOXIC"), ("overall_qc", "UNRECOGNIZED"), ("qc_status", "OOS"),
        ("assay_status", "INACTIVE"), ("overall_qc", "NO BINDING"), ("qc_pass", "ND"),
        ("fdr_pass", "maybe"), ("fdr_pass", "OOS"),
    ],
)
def test_unknown_gate_cannot_displace_pass_or_erase_measurements(tmp_path: Path, field: str, token: str):
    folder = _batch(
        tmp_path,
        {"leader": 0.99, "runner": 0.75},
        [
            {"candidate_id": "leader", "kd_nm": 0.85, "assay_status": "PASS", field: token},
            {"candidate_id": "runner", "kd_nm": 2.0, "assay_status": "PASS"},
        ],
    )
    result = triage_folder(folder)
    leader, runner = result["candidates"]
    assert leader["name"] == "leader" and leader["composite_score"] > runner["composite_score"]
    feedback = leader["assay_feedback"]
    assert feedback["qc_pass"] is None and feedback["qc_status"] != "FAIL"
    assert feedback["assay_status"] != "PASS"
    assert feedback["unreadable_status_tokens"] == [f"{field}={token}"]
    assert feedback["kd_nm"] == 0.85
    assert leader["wet_potency_call"] is None
    assert leader["pareto_excluded_reason"] == "assay_qc_unrecognized"
    assert leader["is_pareto_optimal"] is False
    assert result["pareto_frontier_paths"] == [runner["path"]]
    assert runner["is_pareto_optimal"] is True
    first, second = csv.DictReader(io.StringIO(export_triage_csv(result)))
    assert first["pareto_excluded_reason"] == "assay_qc_unrecognized"
    assert first["assay_unreadable_status_tokens"] == f"{field}={token}"
    assert first["assay_qc_pass"] == "" and first["assay_kd_nm"] == "0.85"
    assert second["is_pareto_optimal"] == "True"


@pytest.mark.parametrize("concordance", ["dry_pose_fail", "assay_identity_ambiguous"])
def test_unknown_qc_exclusion_survives_other_concordance_gates(tmp_path: Path, concordance: str):
    folder = _batch(tmp_path, {"p": 0.9}, [{"candidate_id": "p", "kd_nm": 2, "overall_qc": "TOXIC"}])
    if concordance == "dry_pose_fail":
        (folder / "p_metrics.json").write_text(
            json.dumps({"schema": "figdock.triage_sidecar.v1", "iptm": 0.9, "pb_valid": False}), encoding="utf-8"
        )
    else:
        (folder / "p_wetlab_overlay.json").write_text(
            json.dumps({"schema": "assaylink.figmol_wetlab_overlay.v1", "assays": [{"candidate_id": "p", "kd_nm": 800}]}),
            encoding="utf-8",
        )
    result = triage_folder(folder)
    (row,) = result["candidates"]
    assert row["dry_wet_concordance"] == concordance
    assert row["assay_feedback"]["unreadable_status_tokens"] == ["overall_qc=TOXIC"]
    assert row["pareto_excluded_reason"] == "assay_qc_unrecognized"
    assert result["pareto_frontier_paths"] == []


def test_fdr_unknown_outranks_pass_but_not_fail_and_off_rate_is_separate(tmp_path: Path):
    folder = _batch(
        tmp_path,
        {"mixed": 0.99, "failed": 0.95, "kinetic": 0.9},
        [
            {"candidate_id": "mixed", "assay_status": "PASS", "fdr_pass": "maybe", "fdr_ok": True},
            {"candidate_id": "failed", "overall_qc": "TOXIC", "fdr_pass": False},
            {"candidate_id": "kinetic", "assay_status": "PASS", "k_off_identifiable": "maybe", "kd_nm": 2},
        ],
    )
    result = triage_folder(folder)
    mixed, failed, kinetic = result["candidates"]
    assert mixed["assay_feedback"]["fdr_pass"] is None
    assert mixed["assay_feedback"]["qc_pass"] is None
    assert mixed["pareto_excluded_reason"] == "assay_qc_unrecognized"
    assert failed["assay_feedback"]["qc_pass"] is False
    assert failed["pareto_excluded_reason"] == "assay_qc_fail"
    assert kinetic["assay_feedback"]["qc_pass"] is True
    assert "unrecognized_k_off_identifiable:maybe" in kinetic["assay_feedback"]["qc_alarms"]
    assert kinetic["assay_feedback"]["unreadable_status_tokens"] == []
    assert kinetic["pareto_excluded_reason"] is None
    assert result["pareto_frontier_paths"] == [kinetic["path"]]


def test_rest_and_mcp_distinguish_dry_ranking_from_pareto_recommendations(tmp_path: Path):
    import asyncio

    from fastapi.testclient import TestClient

    from figmol.mcp_server.server import build_mcp_server
    from figmol.server.app import create_app

    folder = _batch(
        tmp_path,
        {"leader": 0.99, "unknown": 0.9, "runner": 0.75},
        [
            {"candidate_id": "leader", "fdr_pass": False},
            {"candidate_id": "unknown", "assay_status": "PASS", "fdr_pass": "maybe", "kd_nm": 2},
        ],
    )
    request = {"folder": str(folder)}
    app = create_app()
    client = TestClient(app)
    headers = {"X-FigMOL-Token": app.state.session_token}
    rest = client.post("/api/batch/triage", json=request, headers=headers).json()
    result = asyncio.run(build_mcp_server().call_tool("triage_folder", request))
    mcp = json.loads(result.content[0].text)

    for payload, key in ((rest, "candidates"), (mcp, "top_candidates")):
        leader, unknown, runner = payload[key]
        assert leader["pareto_excluded_reason"] == "assay_qc_fail"
        assert leader["is_pareto_optimal"] is False
        assert unknown["pareto_excluded_reason"] == "assay_qc_unrecognized"
        assert unknown["assay_feedback"]["qc_pass"] is None
        assert unknown["assay_feedback"]["kd_nm"] == 2
        assert unknown["is_pareto_optimal"] is False
        assert runner["is_pareto_optimal"] is True
        assert payload["pareto_frontier_paths"] == [runner["path"]]


def test_cli_shows_qc_exclusion_and_exports_it_to_csv(tmp_path: Path):
    from typer.testing import CliRunner

    from figmol.cli import app

    folder = _batch(
        tmp_path,
        {"failed": 0.99, "unknown": 0.9},
        [{"candidate_id": "failed", "qc_pass": False}, {"candidate_id": "unknown", "assay_status": "ND"}],
    )
    out = tmp_path / "out"
    result = CliRunner().invoke(app, ["triage", str(folder), "--out-dir", str(out)])
    assert result.exit_code == 0, result.output
    assert "Pareto" in result.output
    assert any("failed" in line and "QC FAIL" in line for line in result.output.splitlines())
    assert any("unknown" in line and "QC UNREC" in line for line in result.output.splitlines())
    with (out / "triage_summary.csv").open(encoding="utf-8") as stream:
        failed, unknown = csv.DictReader(stream)
    assert failed["is_pareto_optimal"] == unknown["is_pareto_optimal"] == "False"
    assert failed["pareto_excluded_reason"] == "assay_qc_fail"
    assert unknown["pareto_excluded_reason"] == "assay_qc_unrecognized"
