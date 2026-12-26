"""Sidecar identity & assay-merge regression suite.

Covers how a wet-lab measurement is allowed to attach to a pose, and what happens when two sources
disagree. The governing rules, all reviewer-mandated:

  1. A weaker (fuzzier) identity match never overrides a stronger one, and the suppressed value is
     still reported rather than dropped in silence.
  2. Two equally-strong records that genuinely contradict each other yield NO value for that field
     plus an explicit `ambiguous_assay_identity` status carried IN-ROW -- mirroring the way
     `_SidecarLayerIndex._put_rel` / `._put_dir` drop colliding records instead of tie-breaking them.
     "Conflict" is judged on scientific content: notes/operator/timestamp differences are not
     conflicts, and a sub-2x spread on a concentration readout is a flagged replicate, never averaged.
  3. Wet-lab layers refuse the bare filename-stem fallback outright; dry-side metadata keeps it.
  4. Strictness floors are a general rule: no source, at any match strength, may relax a FAIL/False
     into a pass.
"""

from __future__ import annotations

import json
import shutil
from pathlib import Path

from figmol.science.batch_triage import (
    ASSAY_IDENTITY_AMBIGUOUS,
    ASSAY_REPLICATE_DISAGREEMENT,
    ASSAY_WEAK_MATCH_SUPPRESSED,
    _SidecarLayerIndex,
    _SidecarWarningLog,
    export_triage_csv,
    triage_folder,
)

BENCH = Path(__file__).resolve().parents[1] / "benchmarks"
_OV_SCHEMA = "assaylink.figmol_wetlab_overlay.v1"
_BS_SCHEMA = "assaylink.figmol_sidecar.v1"


def _write_overlay(path: Path, construct_id: str, **fields: object) -> None:
    path.write_text(
        json.dumps({"schema": _OV_SCHEMA, "constructs": [{"construct_id": construct_id, **fields}]}),
        encoding="utf-8",
    )


def _write_base(path: Path, candidate_id: str, **fields: object) -> None:
    path.write_text(
        json.dumps({"schema": _BS_SCHEMA, "assays": [{"candidate_id": candidate_id, **fields}]}),
        encoding="utf-8",
    )


def _one_candidate(tdir: Path, rel: str = "a/pose.cif") -> Path:
    out = tdir / rel
    out.parent.mkdir(parents=True, exist_ok=True)
    shutil.copy(BENCH / "1M17.cif", out)
    return out


def _feedback(tdir: Path) -> dict:
    res = triage_folder(tdir)
    assert res["succeeded_count"] == 1, res.get("errors")
    return res["candidates"][0]["assay_feedback"] or {}


# ----------------------------------------------------------------------------------------------
# 1. Wet-lab layers refuse the bare filename-stem fallback.
# ----------------------------------------------------------------------------------------------


def test_wetlab_assay_never_attaches_via_bare_filename_stem(tmp_path: Path):
    """A root `assay_link.json` naming only `pose` MUST NOT attach its Kd to `a/pose.cif`.

    A unique stem proves there is no collision *in this folder*; it says nothing about whether the
    `pose` the wet lab measured is this molecule. Attaching anyway asserts a real measured Kd of a
    molecule that may never have been assayed.
    """
    tdir = tmp_path / "bare_stem_wet"
    _one_candidate(tdir)
    _write_base(tdir / "assay_link.json", "pose", kd_nm=999.0, assay_status="PASS")

    res = triage_folder(tdir)
    assert res["succeeded_count"] == 1
    assert res["candidates"][0]["assay_feedback"] is None, "wet-lab Kd attached on bare-stem evidence alone"


def test_dry_side_sidecar_keeps_bare_filename_stem_fallback(tmp_path: Path):
    """Dry metadata (FigDock docking scores) still resolves by bare stem: same pipeline, same tree."""
    tdir = tmp_path / "bare_stem_dry"
    _one_candidate(tdir)
    (tdir / "triage_bundle.json").write_text(
        json.dumps({"schema": "figdock.triage_sidecar.v1", "candidates": [
            {"candidate_id": "pose", "generator": "figdock:vina", "vina_kcal_mol": -9.42}
        ]}),
        encoding="utf-8",
    )
    res = triage_folder(tdir)
    assert res["candidates"][0]["vina_kcal_mol"] == -9.42


def test_record_naming_its_own_directory_is_not_bare_stem_matched(tmp_path: Path):
    """A record id of `other/pose` has stated where it belongs; it must not match `a/pose.cif`."""
    idx = _SidecarLayerIndex("figdock", _SidecarWarningLog(), allow_bare_stem_fallback=True)
    idx.add_record("other/pose", {"vina_kcal_mol": -9.4}, tmp_path, tmp_path, "triage_bundle.json")
    m = idx.lookup_match(tmp_path / "a" / "pose.cif", tmp_path, allow_bare_stem=True)
    assert m.rec is None, f"record pointing at 'other/' was paired with a/pose.cif via bare stem: {m}"
    # It still resolves for the directory it actually named.
    assert idx.lookup_match(tmp_path / "other" / "pose.cif", tmp_path).rec == {"vina_kcal_mol": -9.4}


# ----------------------------------------------------------------------------------------------
# 2. Equal-strength contradiction -> no value + explicit in-row status.
# ----------------------------------------------------------------------------------------------


def test_equal_strength_conflict_publishes_no_value_and_an_explicit_status(tmp_path: Path):
    """Two equally-strong contradicting Kd values MUST NOT be tie-broken into a published number."""
    tdir = tmp_path / "equal_conflict"
    _one_candidate(tdir)
    _write_overlay(tdir / "a" / "a_wetlab_overlay.json", "pose", kd_nm=1.2)
    _write_base(tdir / "a" / "assay_link.json", "pose", kd_nm=750.0)

    res = triage_folder(tdir)
    fb = res["candidates"][0]["assay_feedback"]
    assert fb is not None
    # No value at all -- neither candidate, and nothing averaged.
    assert fb["kd_nm"] is None, f"an arbitrary tie-break was published as a Kd: {fb['kd_nm']}"
    assert fb["affinity_metric"] is None
    # Explicit status, in the row itself.
    assert fb["assay_identity_status"] == ASSAY_IDENTITY_AMBIGUOUS
    assert ASSAY_IDENTITY_AMBIGUOUS in fb["qc_alarms"]
    # Both candidate values are carried in the row, with their sources, for on-the-spot checking.
    conflicts = fb["assay_conflicts"]
    assert len(conflicts) == 1
    c = conflicts[0]
    assert c["field"] == "kd_nm" and c["kind"] == ASSAY_IDENTITY_AMBIGUOUS and c["kept"] is None
    assert {c["overlay_value"], c["base_value"]} == {1.2, 750.0}
    assert c["overlay_source"] == "a/a_wetlab_overlay.json" and c["base_source"] == "a/assay_link.json"
    # And the row may not claim a dry-wet concordance it cannot support.
    assert res["candidates"][0]["dry_wet_concordance"] == "assay_identity_ambiguous"


def test_equal_strength_conflict_is_visible_in_the_csv_export(tmp_path: Path):
    """CSV/leaderboard readers see the status and both values -- not a number with a hidden caveat."""
    tdir = tmp_path / "equal_conflict_csv"
    _one_candidate(tdir)
    _write_overlay(tdir / "a" / "a_wetlab_overlay.json", "pose", kd_nm=1.2)
    _write_base(tdir / "a" / "assay_link.json", "pose", kd_nm=750.0)

    csv_out = export_triage_csv(triage_folder(tdir))
    assert "assay_identity_status" in csv_out and ASSAY_IDENTITY_AMBIGUOUS in csv_out
    assert "1.2" in csv_out and "750.0" in csv_out
    data_line = csv_out.splitlines()[1]
    assert "750.0" in data_line and "1.2" in data_line


def test_bookkeeping_only_differences_are_not_conflicts(tmp_path: Path):
    """Differing note / operator / timestamp / plate MUST NOT be reported as a scientific conflict."""
    tdir = tmp_path / "bookkeeping"
    _one_candidate(tdir)
    _write_overlay(
        tdir / "a" / "a_wetlab_overlay.json", "pose",
        kd_nm=1.2, note="run on bench A", operator="alice", timestamp="2026-01-01T00:00:00Z", plate="P1",
    )
    _write_base(
        tdir / "a" / "assay_link.json", "pose",
        kd_nm=1.2, note="re-exported", operator="bob", timestamp="2026-02-02T00:00:00Z", plate="P2",
    )
    fb = _feedback(tdir)
    assert fb["kd_nm"] == 1.2, "a bookkeeping difference suppressed a perfectly consistent measurement"
    assert fb["assay_identity_status"] is None
    assert fb["assay_conflicts"] == []
    assert ASSAY_IDENTITY_AMBIGUOUS not in fb["qc_alarms"]


def test_within_replicate_spread_is_flagged_not_averaged(tmp_path: Path):
    """A sub-2x Kd spread is two reports of one measurement: keep a value, flag it, never average."""
    tdir = tmp_path / "replicate"
    _one_candidate(tdir)
    _write_overlay(tdir / "a" / "a_wetlab_overlay.json", "pose", kd_nm=1.0)
    _write_base(tdir / "a" / "assay_link.json", "pose", kd_nm=1.8)

    fb = _feedback(tdir)
    assert fb["kd_nm"] in (1.0, 1.8), "replicate spread was resolved into a value from neither record"
    assert fb["kd_nm"] != 1.4, "replicate values were silently averaged"
    assert ASSAY_REPLICATE_DISAGREEMENT in fb["qc_alarms"]
    assert fb["assay_identity_status"] is None  # a replicate is not an identity failure
    kinds = {c["kind"] for c in fb["assay_conflicts"]}
    assert kinds == {ASSAY_REPLICATE_DISAGREEMENT}
    assert {c["overlay_value"] for c in fb["assay_conflicts"]} == {1.0}

    # Beyond the replicate window the same pair becomes an identity conflict with no value.
    tdir2 = tmp_path / "beyond_replicate"
    _one_candidate(tdir2)
    _write_overlay(tdir2 / "a" / "a_wetlab_overlay.json", "pose", kd_nm=1.0)
    _write_base(tdir2 / "a" / "assay_link.json", "pose", kd_nm=2.6)
    fb2 = _feedback(tdir2)
    assert fb2["kd_nm"] is None
    assert fb2["assay_identity_status"] == ASSAY_IDENTITY_AMBIGUOUS


# ----------------------------------------------------------------------------------------------
# 3. Weak-vs-strong: strong wins, and the suppressed weak value is still reported.
# ----------------------------------------------------------------------------------------------


def test_weaker_match_loses_and_the_suppressed_value_is_reported(tmp_path: Path):
    """The stronger (dir-scoped) record wins, and the discarded weaker value stays visible in-row."""
    tdir = tmp_path / "weak_suppressed"
    _one_candidate(tdir, "a/pose.cif")
    # Overlay names the exact file -> rel_path; base names the bare stem inside `a/` -> dir_scoped.
    _write_overlay(tdir / "a" / "a_wetlab_overlay.json", "pose.cif", kd_nm=1.2)
    _write_base(tdir / "a" / "assay_link.json", "poseX", kd_nm=900.0)
    # Register the base record against the same dir stem via its own id so tiers genuinely differ.
    _write_base(tdir / "a" / "assay_results.json", "pose", kd_nm=900.0)

    res = triage_folder(tdir)
    fb = res["candidates"][0]["assay_feedback"]
    assert fb["kd_nm"] == 1.2, "a weaker identity match overrode a stronger one"
    tiers = {(c["overlay_match_tier"], c["base_match_tier"]) for c in fb["assay_conflicts"]}
    assert tiers == {("rel_path", "rel_path_noext")}, tiers
    c = fb["assay_conflicts"][0]
    assert c["kind"] == ASSAY_WEAK_MATCH_SUPPRESSED
    assert c["kept"] == "overlay" and c["suppressed"] == "base"
    assert c["base_value"] == 900.0, "the suppressed weak value vanished without trace"
    assert ASSAY_WEAK_MATCH_SUPPRESSED in fb["qc_alarms"]
    # A suppression is not an identity failure: the stronger match did resolve the identity.
    assert fb["assay_identity_status"] is None


def test_match_tier_is_recorded_so_the_pairing_is_auditable(tmp_path: Path):
    """Every attached measurement states how the pairing was established."""
    tdir = tmp_path / "tier_recorded"
    _one_candidate(tdir)
    _write_base(tdir / "a" / "assay_link.json", "pose", kd_nm=1.2)
    fb = _feedback(tdir)
    assert fb["match_tier"] == "rel_path_noext"
    assert fb["base_match_tier"] == "rel_path_noext" and fb["base_source"] == "a/assay_link.json"
    assert fb["overlay_match_tier"] is None


# ----------------------------------------------------------------------------------------------
# 4. Strictness floors as a general rule, in both directions.
# ----------------------------------------------------------------------------------------------


def test_stronger_source_may_not_relax_a_weaker_sources_failing_verdict(tmp_path: Path):
    """A FAIL in ANY layer survives, even when the other layer matched more specifically and says PASS.

    This is the direction the earlier fix got wrong: "the stronger source wins" must never become
    "the stronger source relaxed a gate".
    """
    tdir = tmp_path / "floor_qc"
    _one_candidate(tdir)
    # Overlay matches by exact path (stronger) and claims PASS; base matches by dir stem and says REJECT.
    _write_overlay(tdir / "a" / "a_wetlab_overlay.json", "pose.cif", kd_nm=1.2,
                   assay_status="PASS", overall_qc="PASS")
    _write_base(tdir / "a" / "assay_link.json", "pose", assay_status="REJECT", overall_qc="FAIL")

    fb = _feedback(tdir)
    assert fb["qc_status"] == "FAIL", f"a stronger source relaxed a FAIL into {fb['qc_status']}"
    assert fb["qc_pass"] is False
    assert triage_folder(tdir)["candidates"][0]["dry_wet_concordance"] == "assay_qc_fail"


def test_stronger_source_may_not_relax_boolean_gates(tmp_path: Path):
    """Same rule for the boolean gates, whichever layer is the stronger match."""
    for strong_says_pass_in in ("overlay", "base"):
        tdir = tmp_path / f"floor_bool_{strong_says_pass_in}"
        _one_candidate(tdir)
        ov_fields: dict[str, object] = {"kd_nm": 1.2}
        bs_fields: dict[str, object] = {}
        if strong_says_pass_in == "overlay":
            ov_id, bs_id = "pose.cif", "pose"  # overlay stronger
            ov_fields |= {"fdr_pass": True, "k_off_identifiable": True}
            bs_fields |= {"fdr_pass": False, "k_off_identifiable": False}
        else:
            ov_id, bs_id = "pose", "pose.cif"  # base stronger
            ov_fields |= {"fdr_pass": False, "k_off_identifiable": False}
            bs_fields |= {"fdr_pass": True, "k_off_identifiable": True}
        _write_overlay(tdir / "a" / "a_wetlab_overlay.json", ov_id, **ov_fields)
        _write_base(tdir / "a" / "assay_link.json", bs_id, **bs_fields)

        fb = _feedback(tdir)
        assert fb["fdr_pass"] is False, f"fdr_pass relaxed (strong layer = {strong_says_pass_in})"
        assert fb["kd_nm"] is None, "potency survived an FDR failure"


# ----------------------------------------------------------------------------------------------
# 5. Reporting channels stay honest.
# ----------------------------------------------------------------------------------------------


def test_warning_cap_does_not_hide_how_many_warnings_there_were(tmp_path: Path):
    """The warning list is capped; the reported total and the truncation flag must not be."""
    log = _SidecarWarningLog(cap=3)
    for i in range(10):
        log.append({"file": f"f{i}.json", "error": "boom"})
    assert len(log) == 3
    assert log.total_count == 10
    assert log.truncated is True


def test_conflict_status_survives_the_warning_cap(tmp_path: Path):
    """Past the 24-warning cap the in-row status must still be there -- that is why it is in the row.

    If the conflict were expressed only as a warning, every candidate beyond the cap would silently
    present as clean.
    """
    tdir = tmp_path / "many_conflicts"
    n = 30
    for i in range(n):
        sub = tdir / f"c{i:02d}"
        sub.mkdir(parents=True)
        shutil.copy(BENCH / "1M17.cif", sub / "pose.cif")
        _write_overlay(sub / "w_wetlab_overlay.json", "pose", kd_nm=1.0)
        _write_base(sub / "assay_link.json", "pose", kd_nm=900.0)

    res = triage_folder(tdir)
    assert res["succeeded_count"] == n
    # The list is capped and says so, while the total stays honest.
    assert len(res["sidecar_warnings"]) == 24
    assert res["sidecar_warning_total"] >= n
    assert res["sidecar_warnings_truncated"] is True
    # Every single candidate still carries the status and both values in its own row.
    flagged = [c for c in res["candidates"] if (c["assay_feedback"] or {}).get("assay_identity_status")]
    assert len(flagged) == n, f"only {len(flagged)}/{n} rows kept the conflict status past the warning cap"
    assert all((c["assay_feedback"] or {}).get("kd_nm") is None for c in res["candidates"])


def test_scan_truncation_is_reported(tmp_path: Path):
    """`scanned_count` must not read as "this is everything in the folder"."""
    tdir = tmp_path / "trunc"
    tdir.mkdir()
    for i in range(3):
        shutil.copy(BENCH / "1M17.cif", tdir / f"pose{i}.cif")
    res = triage_folder(tdir, max_files=2)
    assert res["scanned_count"] == 2
    assert res["discovered_count"] == 3
    assert res["files_truncated"] is True
    assert any("scan truncated" in w["error"] for w in res["sidecar_warnings"]), res["sidecar_warnings"]
