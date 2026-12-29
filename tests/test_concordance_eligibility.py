"""Input-defined cohort checks: never use the product's assessed rows to infer expected membership."""

from __future__ import annotations

import csv
import io
import json
import shutil
from dataclasses import replace
from pathlib import Path

import gemmi
import pytest
from fastapi.testclient import TestClient

from figmol.engine import StudioEngine
from figmol.science.batch_triage import (
    _summarize_wet_assessment,
    export_triage_csv,
    export_triage_policy_sidecar,
    triage_folder,
)
from figmol.science.interactions import InteractionEngine
from figmol.science.structure import StructureStore
from figmol.server.app import create_app
from figmol.spec.models import InteractionRuleSpec

BENCH = Path(__file__).resolve().parents[1] / "benchmarks"


def _pose(gap: float | None = 7, *, partner: str = "B") -> str:
    """One chain without a ligand, or two six-residue chains at a known separation."""
    lines = []
    for chain, y in (("A", 0), (partner, gap)):
        if y is None:
            break
        for i in range(1, 7):
            for atom, dx, dy in (("N", -1.3, 0.2), ("CA", 0, 0), ("C", 1.3, 0.25), ("O", 1.6, 1.3), ("CB", 0, -1.5)):
                lines.append(
                    f"ATOM  {len(lines) + 1:5d} {(' ' + atom):4} ALA {chain}{i:4d}    "
                    f"{3.8 * i + dx:8.3f}{y + dy:8.3f}{0:8.3f}{1:6.2f}{80:6.2f}          {atom[0]:>2}"
                )
        lines.append("TER")
    return "\n".join([*lines, "END", ""])


def _scan(folder: Path, inputs: dict, *, single=(), clashes=(), blank=()) -> dict:
    folder.mkdir(exist_ok=True)
    records = []
    for name, (dry, wet) in inputs.items():
        gap = None if name in single else 4.2 if name in clashes else 7
        pose = _pose(45, partner=" ") if name in blank else _pose(gap)
        (folder / f"{name}.pdb").write_text(pose, encoding="ascii")
        if dry:
            (folder / f"{name}_confidence.json").write_text(json.dumps(dry), encoding="utf-8")
        records.append({"candidate_id": name, **wet})
    (folder / "assay_link.json").write_text(
        json.dumps({"schema": "assaylink.figmol_sidecar.v1", "records": records}), encoding="utf-8"
    )
    return triage_folder(folder)


def _vina(score: float) -> dict:
    return {"schema": "figdock.triage_sidecar.v1", "vina_kcal_mol": score}


def _counts(rate: dict) -> tuple[int, int, int]:
    return rate["n"], rate["concordant"], rate["discordant"]


def _session(tmp_path: Path) -> TestClient:
    app = create_app(engine=StudioEngine(cache_dir=tmp_path / "cache"))
    return TestClient(app, headers={"X-FigMOL-Token": app.state.session_token})


def _check_default_scan(client: TestClient, folder: Path, cold: dict) -> None:
    body = {"folder": str(folder)}
    result = client.post("/api/batch/triage", json=body).raise_for_status().json()
    assert result["wet_assessment_summary"] == cold["wet_assessment_summary"]
    assert result["candidates"] == cold["candidates"]
    assert client.post("/api/batch/triage-csv", json=body).raise_for_status().text == export_triage_csv(cold)


@pytest.mark.parametrize("batch_first", [False, True])
@pytest.mark.parametrize("mixed", [False, True])
def test_rest_blank_partner_is_distinct_from_default_scan(tmp_path: Path, batch_first: bool, mixed: bool):
    folder = tmp_path / "poses"
    inputs = {"a": ({}, {"kd_nm": 1500})}
    if mixed:
        inputs.update(
            {
                "b": ({}, {"kd_nm": 1400}),
                "c": ({}, {"kd_nm": 10}),
                "d": (_vina(-8), {"kd_nm": 1600}),
                "e": (_vina(-7.5), {"kd_nm": 10}),
            }
        )
    cold = _scan(folder, inputs, blank=("a", "b"))
    summary = cold["wet_assessment_summary"]
    assert summary["missing_dry_evidence_count"] == (2 if mixed else 1)
    for tier in ("direct", "including_derived"):
        assert _counts(summary[f"concordance_rate_{tier}"]) == ((3, 1, 2) if mixed else (0, 0, 0))
    head = summary["headline_concordance"]
    assert (head["dry_evidence_type"], head["n"], head["rate"]) == (("vina", 2, 0.5) if mixed else (None, 0, None))
    for row in cold["candidates"]:
        if row["name"] in ("a", "b"):
            assert row["wet_affinity_value_nm"] == inputs[row["name"]][1]["kd_nm"]
            assert row["wet_assessment_status"] == "missing_dry_evidence"
            assert row["dry_strong"] is row["dry_wet_concordance"] is None

    with _session(tmp_path) as client:
        if batch_first:
            _check_default_scan(client, folder, cold)
        opened = client.post("/api/open", json={"path_or_id": str(folder / "a.pdb")}).raise_for_status().json()
        assert opened["inspect"]["default_partner_chains"] == []
        assert "" in {chain["auth_asym_id"] for chain in opened["inspect"]["chains"]}
        for show in (True, False):
            patch = {"partner_chains": [""], "interactions": {"show_imhb": show}}
            view = client.post("/api/patch", json={"updates": patch}).raise_for_status().json()
            assert view["interactions"]["partner_chain"] == ""
            _check_default_scan(client, folder, cold)
            cleared = client.post("/api/patch", json={"updates": {"partner_chains": []}}).raise_for_status().json()
            assert cleared["interactions"]["partner_chain"] is None


@pytest.mark.parametrize("batch_first", [False, True])
def test_rest_numeric_insertion_code_cannot_shadow_default_ligand(tmp_path: Path, batch_first: bool):
    folder = tmp_path / "poses"
    folder.mkdir()
    path = folder / "p.cif"
    shutil.copyfile(BENCH / "1M17.cif", path)
    (folder / "assay_link.json").write_text(
        '{"schema":"assaylink.figmol_sidecar.v1","records":[{"candidate_id":"p","kd_nm":1500}]}', encoding="utf-8"
    )
    cold = triage_folder(folder)
    assert cold["wet_assessment_summary"]["concordance_denominator"] == 1
    assert cold["candidates"][0]["buried_area_a2"] == pytest.approx(404.2)
    with _session(tmp_path) as client:
        if batch_first:
            _check_default_scan(client, folder, cold)
        client.post("/api/open", json={"path_or_id": str(path), "partner_resname": "HOH"}).raise_for_status()
        for seq, code, count in [(99, "9", 0), (999, "", 9), (99, "A", 0)]:
            patch = {
                "partner_resname": "AQ4",
                "partner_auth_seq": seq,
                "partner_icode": code,
                "interactions": {"show_imhb": True},
            }
            view = client.post("/api/patch", json={"updates": patch}).raise_for_status().json()
            assert len(view["interactions"]["contacts"]) == count
            _check_default_scan(client, folder, cold)


@pytest.mark.parametrize("reverse", [False, True])
def test_blank_receptor_and_absent_receptor_are_distinct(tmp_path: Path, reverse: bool):
    path = tmp_path / "blank.pdb"
    path.write_text(_pose(45, partner=" "), encoding="ascii")
    cpx = StructureStore(tmp_path / "cache").load(str(path))
    cpx = replace(cpx, default_receptor_chains=[], default_receptor_chain=None)
    engine = InteractionEngine()
    for chains in [[""], []] if reverse else [[], [""]]:
        report = engine.analyze(cpx, InteractionRuleSpec(), receptor_chains=chains, partner_chains=["A"])
        assert report.interface_evaluated == bool(chains)
        assert report.receptor_chain == ("" if chains else None)


@pytest.mark.parametrize("reverse", [False, True])
def test_rest_chain_ids_preserve_delimiters_and_group_boundaries(tmp_path: Path, reverse: bool):
    st = gemmi.read_pdb_string(_pose())
    for name, y in [("A,B", 45), ("R", 13), ("A:B", 19), ("B:R", 60)]:
        chain = st[0][0].clone()
        chain.name = name
        for residue in chain:
            for atom in residue:
                atom.pos.y += y
        st[0].add_chain(chain)
    st.setup_entities()
    st.assign_subchains(force=True)
    path = tmp_path / "delimiters.cif"
    st.make_mmcif_document().write_file(str(path))
    # B and A:B are each 6 Å from R. The literal A,B and B:R chains are distant.
    choices = [
        (["R"], ["A,B"], False),
        (["R"], ["A", "B"], True),
        (["A,B"], ["R"], False),
        (["A", "B"], ["R"], True),
        (["A:B"], ["R"], True),
        (["A"], ["B:R"], False),
    ]
    with _session(tmp_path) as client:
        client.post("/api/open", json={"path_or_id": str(path)}).raise_for_status()
        for receptor, partner, buried in reversed(choices) if reverse else choices:
            updates = {"receptor_chains": receptor, "partner_chains": partner}
            view = client.post("/api/patch", json={"updates": updates}).raise_for_status().json()
            report = view["interactions"]
            assert (report["receptor_chain"], report["partner_chain"]) == (receptor[0], partner[0])
            assert (report["buried_area_a2"] > 0) == buried


def test_show_imhb_reuses_only_the_matching_geometry(tmp_path: Path):
    cpx = StructureStore(tmp_path / "cache").load(str(BENCH / "5O45.cif"))
    engine = InteractionEngine()
    for show in (True, False):
        rules = InteractionRuleSpec(show_imhb=show)
        warm = engine.analyze(cpx, rules)
        assert warm == InteractionEngine().analyze(cpx, rules)
        assert any(c.kind == "IMHB" for c in warm.contacts) == show
    cached = engine._cache.copy()
    assert len(cached) == 2
    for show in (True, False):
        report = engine.analyze(cpx, InteractionRuleSpec(show_imhb=show))
        assert any(c.kind == "IMHB" for c in report.contacts) == show
    assert all(engine._cache[key] is value for key, value in cached.items())


TRACE = {"ic50_nm": 120, "tracer_conc_nM": 10, "tracer_kd_nM": 10}


def test_monomers_cannot_flip_the_largest_direct_stratum(tmp_path: Path):
    # c has a weak interface vs strong Kd. d and e have strong Vina vs weak and strong Kd.
    valid = {"c": ({}, {"kd_nm": 10}), "d": (_vina(-8), {"kd_nm": 1600}), "e": (_vina(-7.5), {"kd_nm": 10})}
    missing = {"a": ({}, {"kd_nm": 1400}), "b": ({}, {"kd_nm": 1500})}
    for label, inputs in (
        ("M2", missing | valid),
        ("M2clean", valid),
        ("reversed", dict(reversed((missing | valid).items()))),
    ):
        result = _scan(tmp_path / label, inputs, single=missing)
        summary = result["wet_assessment_summary"]
        for key in ("direct", "including_derived"):
            assert _counts(summary[f"concordance_rate_{key}"]) == (3, 1, 2)
            assert _counts(summary["by_dry_evidence_type"]["vina"][key]) == (2, 1, 1)
            assert _counts(summary["by_dry_evidence_type"]["composite"][key]) == (1, 0, 1)
        head = summary["headline_concordance"]
        assert head["dry_evidence_type"] == "vina" and head["rate"] == 0.5 and head["n"] == 2
        assert summary["missing_dry_evidence_count"] == len(inputs) - 3
        assert _summarize_wet_assessment(result["candidates"][::-1]) == summary
        caption = json.loads(export_triage_policy_sidecar(result))["caption_note"]
        assert "vina, direct n=2" in caption
        for row in result["candidates"]:
            if row["name"] in missing:
                assert row["wet_affinity_value_nm"] == missing[row["name"]][1]["kd_nm"]
                assert row["wet_potency_call"] == row["wet_strength_call"] == "weak"
                assert row["dry_strong"] is row["dry_strength_basis"] is row["dry_wet_concordance"] is None
                assert row["wet_assessment_status"] == "missing_dry_evidence"
                assert "interface" in row["wet_assessment_detail"]
        for row in csv.DictReader(io.StringIO(export_triage_csv(result))):
            if row["name"] in missing:
                assert row["dry_strong"] == row["dry_wet_concordance"] == ""
                assert row["dry_evidence_type"] == "unknown" and "interface" in row["dry_evidence_missing_reason"]
    m = _scan(tmp_path / "M", missing | {"d": valid["d"]}, single=missing)["wet_assessment_summary"]
    assert _counts(m["headline_concordance"]) == (1, 0, 1)
    assert m["dry_evidence_types"] == ["vina"]


def test_no_geometry_keeps_direct_and_converted_wet_values_out_of_both_rates(tmp_path: Path):
    inputs = {"direct": ({}, {"ki_nm": 10}), "derived": ({}, TRACE)}
    result = _scan(tmp_path, inputs, single=inputs)
    summary = result["wet_assessment_summary"]
    assert summary["dry_evidence_counts_all"] == {"unknown": 2}
    assert summary["concordance_denominator"] == 0 and summary["by_dry_evidence_type"] == {}
    assert summary["missing_dry_evidence_count"] == summary["not_assessed_count"] == 2
    assert summary["headline_concordance"]["rate"] is None
    assert summary["assumed_competitive_count"] == 2
    assert summary["assumed_competitive_counts"]["including_derived"] == 0
    assert sorted(r["wet_affinity_value_nm"] for r in result["candidates"]) == [10, 60]
    assert all(r["wet_potency_call"] == "strong" and r["dry_strong"] is None for r in result["candidates"])


def test_zero_score_and_missing_partner_are_not_global_exclusion_rules(tmp_path: Path):
    scores = {"v": _vina(-7.5) | {"ipsae": 0.1}, "s": {"ipsae": 0.55, "iptm": 0.1}, "t": {"iptm": 0.65}}
    inputs = {k: (v, {"kd_nm": 10}) for k, v in scores.items()}
    inputs.update({"zero": ({}, {"kd_nm": 1500}), "low": ({}, {"kd_nm": 1500})})
    result = _scan(tmp_path, inputs, single=scores, clashes={"zero"})
    rows = {r["name"]: r for r in result["candidates"]}
    assert [rows[k]["dry_evidence_type"] for k in scores] == ["vina", "ipsae", "iptm"]
    assert rows["zero"]["composite_score"] == 0 and rows["zero"]["buried_area_a2"] > 0
    assert 0 < rows["low"]["composite_score"] < 0.55 and rows["low"]["ifp"] == {}
    assert _counts(result["wet_assessment_summary"]["concordance_rate_direct"]) == (5, 5, 0)


@pytest.mark.parametrize("case,all_flags,n", [("A", 3, 1), ("A_mix", 4, 3), ("emptyKi", 1, 0), ("empty", 0, 0)])
def test_excluded_assumptions_do_not_describe_included_kd(tmp_path: Path, case: str, all_flags: int, n: int):
    t = {"iptm": 0.81}
    inputs = {"amb": (t, {"ki_nm": 200})} if case != "empty" else {}
    if n:
        inputs.update(
            {"k": (t, {"kd_nm": 10}), "bd": (t, {"ki_nm": 151}), "pb": (_vina(-8) | {"pb_valid": False}, TRACE)}
        )
    if case == "A_mix":
        inputs.update({"k2": (t, {"kd_nm": 1300}), "v": (_vina(-8), {"kd_nm": 20}), "amb3": (t, {"ki_nm": 350})})
    result = _scan(tmp_path, inputs)
    summary = result["wet_assessment_summary"]
    assert summary["assumed_competitive_count"] == all_flags
    assert summary["assumed_competitive_count_scope"] == "all_candidates"
    assert summary["concordance_denominator"] == n
    assert summary["headline_concordance"]["assumed_competitive_count"] == 0
    for group in [summary, *summary["by_dry_evidence_type"].values()]:
        assert group["assumed_competitive_counts"] == {"direct": 0, "derived": 0, "including_derived": 0}
    for text in (summary["disclosure"], json.loads(export_triage_policy_sidecar(result))["caption_note"]):
        assert f"including derived 0 of {n}" in text
        assert f"all candidates {all_flags} of {len(inputs)}" in text


def test_direct_ki_and_derived_assumptions_follow_the_selected_stratum(tmp_path: Path):
    result = _scan(
        tmp_path,
        {
            "d1": (_vina(-8), {"ki_nm": 10}),
            "d2": (_vina(-8), {"kd_nm": 1400}),
            "s": ({"ipsae": 0.7}, {"ki_nm": 10}),
            "derived": ({"ipsae": 0.7}, TRACE),
            "excluded": ({"ipsae": 0.7}, {"ki_nm": 200}),
        },
    )
    summary = result["wet_assessment_summary"]
    assert summary["assumed_competitive_count"] == 4
    assert summary["assumed_competitive_counts"] == {"direct": 2, "derived": 1, "including_derived": 3}
    head = summary["headline_concordance"]
    assert head["dry_evidence_type"] == "vina" and head["assumed_competitive_count"] == 1
    assert summary["by_dry_evidence_type"]["ipsae"]["assumed_competitive_counts"] == {
        "direct": 1,
        "derived": 1,
        "including_derived": 2,
    }
    assert "headline 1 of 2" in summary["disclosure"]
