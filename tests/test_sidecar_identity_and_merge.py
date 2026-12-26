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

import pytest

from figmol.science.batch_triage import (
    ASSAY_BARE_STEM_REJECTED,
    ASSAY_IDENTITY_AMBIGUOUS,
    ASSAY_IDENTITY_FIELD_DIVERGENCE,
    ASSAY_KEY_ALIAS_NORMALIZED,
    ASSAY_REPLICATE_DISAGREEMENT,
    ASSAY_WEAK_MATCH_SUPPRESSED,
    _classify_qc_token,
    _resolve_assay_gate,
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
    """Differing note / operator / timestamp MUST NOT be reported as a scientific conflict."""
    tdir = tmp_path / "bookkeeping"
    _one_candidate(tdir)
    _write_overlay(
        tdir / "a" / "a_wetlab_overlay.json", "pose",
        kd_nm=1.2, note="run on bench A", operator="alice", timestamp="2026-01-01T00:00:00Z",
    )
    _write_base(
        tdir / "a" / "assay_link.json", "pose",
        kd_nm=1.2, note="re-exported", operator="bob", timestamp="2026-02-02T00:00:00Z",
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


# ----------------------------------------------------------------------------------------------
# 6. The strictness floor is a SINGLE EXIT: no field name, value type, or code path routes past it.
# ----------------------------------------------------------------------------------------------


@pytest.mark.parametrize(
    "fail_field,fail_value",
    [
        # Cross-field: a FAIL under any QC alias, while another alias says PASS.
        ("status", "FAIL"),
        ("status", "REJECT"),
        ("overall_qc", "FAIL"),
        ("qc_status", "INVALID"),
        ("qc", "FAIL"),
        ("assay_qc", "REJECTED"),
        ("overall_status", "FAIL"),
        ("qc_verdict", "FAIL"),
        # Boolean-typed verdicts in a verdict field -- `_classify_qc_token` alone never sees these.
        ("overall_qc", False),
        ("status", False),
        ("assay_status", 0),
        # Verdict-token strings in a boolean gate field -- `_safe_bool` alone never sees these.
        ("fdr_pass", "REJECT"),
        ("fdr_pass", "INVALID"),
        ("fdr_pass", False),
        ("fdr_pass", 0),
        ("fdr", False),
        ("fdr_ok", "FAIL"),
    ],
)
def test_strictness_floor_has_no_bypass_by_field_name_or_value_type(tmp_path: Path, fail_field, fail_value):
    """A failing reading ANYWHERE must reach the verdict, whatever it is called or typed.

    The stronger layer (exact path) loudly claims PASS; the weaker layer carries the failure. Before
    the single-exit gate, renaming the field or changing its type routed straight past the floor.
    """
    safe_field = str(fail_field).replace("/", "_")
    tdir = tmp_path / f"floor_{safe_field}_{str(fail_value).lower()}"
    _one_candidate(tdir)
    _write_overlay(
        tdir / "a" / "a_wetlab_overlay.json", "pose.cif",  # stronger: exact relative path
        kd_nm=1.2, assay_status="PASS", overall_qc="PASS", fdr_pass=True, k_off_identifiable=True,
    )
    _write_base(tdir / "a" / "assay_link.json", "pose", **{fail_field: fail_value})  # weaker: dir stem

    fb = _feedback(tdir)
    assert fb["qc_pass"] is False, (
        f"a failing '{fail_field}'={fail_value!r} bypassed the strictness floor: "
        f"qc_status={fb['qc_status']!r} qc_pass={fb['qc_pass']!r} floor={fb['qc_floor_sources']!r}"
    )
    assert fb["qc_status"] == "FAIL"
    assert fb["qc_floor_sources"], "the floor fired but recorded no source"


@pytest.mark.parametrize("field,value", [("k_off_identifiable", False), ("koff_ok", "FAIL"), ("k_off_ok", 0)])
def test_unidentifiable_off_rate_suppresses_the_kd_and_says_so(tmp_path: Path, field, value):
    """An unidentifiable off-rate is a value suppression, not a QC failure -- but it must not be silent.

    Forcing FAIL here would invent a QC verdict the lab never gave; staying silent would make the Kd
    vanish from a row that still reads PASS. So: no value, an alarm, and the verdict left alone.
    """
    tdir = tmp_path / f"koff_{field}_{value}"
    _one_candidate(tdir)
    _write_overlay(tdir / "a" / "a_wetlab_overlay.json", "pose.cif", kd_nm=1.2, assay_status="PASS")
    _write_base(tdir / "a" / "assay_link.json", "pose", **{field: value})

    fb = _feedback(tdir)
    assert fb["kd_nm"] is None, "a Kd survived an unidentifiable off-rate"
    assert "k_off_unidentifiable" in fb["qc_alarms"], (
        f"the Kd disappeared with no explanation: alarms={fb['qc_alarms']!r}"
    )


def test_collision_in_one_layer_does_not_discard_the_other_layers_failure(tmp_path: Path):
    """The subtlest bypass: the merge used to `return None` on a collision, deleting the gate itself.

    Two colliding records in the base layer make it ambiguous; the overlay independently reports an
    FDR failure. That failure must survive -- the gate must not vanish along with the values.
    """
    tdir = tmp_path / "collision_keeps_gate"
    _one_candidate(tdir)
    _write_overlay(tdir / "a" / "a_wetlab_overlay.json", "pose", fdr_pass=False, assay_status="REJECT")
    # Two contradicting base records for the same id -> the index marks the whole key ambiguous.
    (tdir / "a" / "assay_link.json").write_text(
        json.dumps({"schema": _BS_SCHEMA, "assays": [
            {"candidate_id": "pose", "kd_nm": 2.0},
            {"candidate_id": "pose", "kd_nm": 888.0},
        ]}),
        encoding="utf-8",
    )

    res = triage_folder(tdir)
    fb = res["candidates"][0]["assay_feedback"]
    assert fb is not None, "the collision discarded the record, and the other layer's FAIL with it"
    assert fb["kd_nm"] is None
    assert fb["assay_identity_status"] == ASSAY_IDENTITY_AMBIGUOUS
    assert fb["fdr_pass"] is False, "the overlay's FDR failure disappeared with the collided layer"
    assert fb["qc_pass"] is False
    assert res["candidates"][0]["dry_wet_concordance"] == "assay_qc_fail"


def test_gate_runs_once_and_its_verdict_cannot_be_edited():
    """`_resolve_assay_gate` is the only producer of a verdict, and it returns an immutable value."""
    gate = _resolve_assay_gate(({"assay_status": "PASS"}, {"status": "FAIL"}))
    assert gate.qc_status == "FAIL" and gate.qc_pass is False
    assert isinstance(gate, tuple), "the verdict must be immutable so nothing can revise it later"
    with pytest.raises(AttributeError):
        gate.qc_pass = True  # type: ignore[misc]
    # Even with no layers at all it yields an honest unknown rather than a pass.
    empty = _resolve_assay_gate((None, None))
    assert empty.qc_status is None and empty.qc_pass is None


# ----------------------------------------------------------------------------------------------
# 7. Replicate resolution must not depend on which file was the base layer.
# ----------------------------------------------------------------------------------------------


def test_replicate_pick_is_independent_of_which_file_is_the_base_layer(tmp_path: Path):
    """Swapping the two replicate values between the layers must not move the published number."""
    seen = []
    for ov_kd, bs_kd in ((1.0, 1.8), (1.8, 1.0)):
        tdir = tmp_path / f"rep_{ov_kd}_{bs_kd}"
        _one_candidate(tdir)
        _write_overlay(tdir / "a" / "a_wetlab_overlay.json", "pose", kd_nm=ov_kd)
        _write_base(tdir / "a" / "assay_link.json", "pose", kd_nm=bs_kd)
        seen.append(_feedback(tdir)["kd_nm"])
    assert seen[0] == seen[1], f"the replicate value followed the file role: {seen}"
    # Role-free AND conservative: the weaker (larger) affinity, never an average.
    assert seen[0] == 1.8, seen


def test_replicates_straddling_the_potency_cut_yield_no_value(tmp_path: Path):
    """Within 2x but on opposite sides of the 100 nM cut: picking either one picks the conclusion."""
    tdir = tmp_path / "straddle"
    _one_candidate(tdir)
    _write_overlay(tdir / "a" / "a_wetlab_overlay.json", "pose", kd_nm=80.0)
    _write_base(tdir / "a" / "assay_link.json", "pose", kd_nm=140.0)  # 1.75x apart, straddles 100 nM

    res = triage_folder(tdir)
    fb = res["candidates"][0]["assay_feedback"]
    assert fb["kd_nm"] is None, f"a conclusion-flipping replicate pair still published {fb['kd_nm']}"
    assert fb["assay_identity_status"] == ASSAY_IDENTITY_AMBIGUOUS
    assert res["candidates"][0]["dry_wet_concordance"] == "assay_identity_ambiguous"


# ----------------------------------------------------------------------------------------------
# 8. Alias keys, identity fields, and the refusal notice.
# ----------------------------------------------------------------------------------------------


def test_case_variant_alias_keys_cannot_both_carry_a_value(tmp_path: Path):
    """`Kd_nM` in one layer and `kd_nm` in the other must collide, not silently produce a number."""
    tdir = tmp_path / "alias_keys"
    _one_candidate(tdir)
    _write_overlay(tdir / "a" / "a_wetlab_overlay.json", "pose", Kd_nM=1.2)
    _write_base(tdir / "a" / "assay_link.json", "pose", kd_nm=750.0)

    fb = _feedback(tdir)
    assert fb["kd_nm"] is None, f"differently-cased alias keys silently produced {fb['kd_nm']}"
    assert fb["assay_identity_status"] == ASSAY_IDENTITY_AMBIGUOUS
    # And the normalisation itself is traceable.
    norms = fb["assay_key_normalizations"]
    assert any(n["raw_key"] == "Kd_nM" and n["canonical_key"] == "kd_nm" for n in norms), norms
    assert ASSAY_KEY_ALIAS_NORMALIZED in fb["qc_alarms"]


def test_alias_keys_within_one_record_are_reported_not_silently_picked(tmp_path: Path):
    """One record quoting the same quantity twice under different cases yields no value either."""
    tdir = tmp_path / "alias_same_record"
    _one_candidate(tdir)
    (tdir / "a" / "assay_link.json").write_text(
        json.dumps({"schema": _BS_SCHEMA, "assays": [{"candidate_id": "pose", "kd_nm": 1.2, "Kd_nM": 750.0}]}),
        encoding="utf-8",
    )
    fb = _feedback(tdir)
    assert fb["kd_nm"] is None, f"an intra-record alias collision silently produced {fb['kd_nm']}"
    assert any(n["collision"] for n in fb["assay_key_normalizations"])


def test_weak_source_cannot_rewrite_plate_or_well_and_overrides_leave_a_trace(tmp_path: Path):
    """plate/well say WHICH sample the number is: a weaker source may not quietly change them."""
    tdir = tmp_path / "identity_fields"
    _one_candidate(tdir)
    _write_overlay(tdir / "a" / "a_wetlab_overlay.json", "pose.cif", kd_nm=1.2, plate="P1", well="A01")
    _write_base(tdir / "a" / "assay_link.json", "pose", plate="P9", well="H12")  # weaker: dir stem

    fb = _feedback(tdir)
    assert fb["plate"] == "P1", f"a weaker source rewrote the plate to {fb['plate']!r}"
    assert fb["well"] == "A01", f"a weaker source rewrote the well to {fb['well']!r}"
    fields = {c["field"]: c for c in fb["assay_conflicts"]}
    assert {"plate", "well"} <= set(fields), f"the override left no trace: {fb['assay_conflicts']}"
    assert fields["well"]["base_value"] == "H12" and fields["well"]["kind"] == ASSAY_WEAK_MATCH_SUPPRESSED


def test_well_and_plate_are_never_numerically_normalised(tmp_path: Path):
    """'01' and '1' are different wells. Numeric comparison would silently equate them."""
    tdir = tmp_path / "leading_zeros"
    _one_candidate(tdir)
    _write_overlay(tdir / "a" / "a_wetlab_overlay.json", "pose", kd_nm=1.2, plate="01", well="007")
    _write_base(tdir / "a" / "assay_link.json", "pose", plate="1", well="7")

    fb = _feedback(tdir)
    # Treated as a divergence, not as "the same number" -- and the stored value keeps its zeros.
    kinds = {c["field"]: c["kind"] for c in fb["assay_conflicts"]}
    assert kinds.get("plate") == ASSAY_IDENTITY_FIELD_DIVERGENCE, fb["assay_conflicts"]
    assert kinds.get("well") == ASSAY_IDENTITY_FIELD_DIVERGENCE, fb["assay_conflicts"]
    raw = {c["field"]: c["overlay_value"] for c in fb["assay_conflicts"]}
    assert raw["plate"] == "01" and raw["well"] == "007", f"leading zeros were lost: {raw}"
    # Measurements still stand: a diverging well is not escalated to full identity ambiguity.
    assert fb["kd_nm"] == 1.2
    assert fb["assay_identity_status"] is None


def test_refused_bare_stem_wetlab_record_is_reported(tmp_path: Path):
    """A refused wet-lab record must be distinguishable from one that never existed."""
    tdir = tmp_path / "refusal_notice"
    _one_candidate(tdir)
    _write_base(tdir / "assay_link.json", "pose", kd_nm=999.0)  # root record: bare stem only

    res = triage_folder(tdir)
    cand = res["candidates"][0]
    assert cand["assay_feedback"] is None  # still not attached
    assert cand["assay_identity_rejected"] == ASSAY_BARE_STEM_REJECTED, (
        "the refusal is invisible: an unattached record looks exactly like no record"
    )
    assert cand["assay_identity_rejected_source"] == "assay_link.json"
    hits = [w for w in res["sidecar_warnings"] if ASSAY_BARE_STEM_REJECTED in w["error"]]
    assert hits, res["sidecar_warnings"]
    assert "bare filename stem" in hits[0]["error"] and "a/pose.cif" in hits[0]["error"]


def test_mcp_projection_carries_truncation_and_warning_honesty(tmp_path: Path):
    """The MCP tool hand-picks keys; the new honesty fields must not be dropped on the way out."""
    import inspect

    from figmol.mcp_server import server as mcp_server

    src = inspect.getsource(mcp_server)
    for key in (
        "discovered_count",
        "files_truncated",
        "sidecar_warning_total",
        "sidecar_warnings_truncated",
    ):
        assert f'"{key}": res["{key}"]' in src, f"MCP triage_folder projection drops {key}"


def test_displayed_status_token_never_contradicts_the_verdict(tmp_path: Path):
    """The human-readable `assay_status` is what the UI chip shows; it may not read PASS on a FAIL row.

    An FDR failure forces the verdict to FAIL after the verbatim token was seen, so the token has to be
    re-derived from the settled verdict -- otherwise the row carries a green 'PASS' chip over a FAIL.
    """
    tdir = tmp_path / "token_consistency"
    _one_candidate(tdir)
    _write_overlay(tdir / "a" / "a_wetlab_overlay.json", "pose", kd_nm=1.2, assay_status="PASS")
    _write_base(tdir / "a" / "assay_link.json", "pose", fdr_pass=False)

    fb = _feedback(tdir)
    assert fb["qc_status"] == "FAIL" and fb["qc_pass"] is False
    assert _classify_qc_token(fb["assay_status"]) != "PASS", (
        f"the displayed status says {fb['assay_status']!r} on a FAIL row"
    )


def test_strictness_floor_is_reached_from_exactly_one_call_site():
    """Structural guard for the single exit: one producer, one call, nothing re-deriving afterwards.

    This is the invariant the whole rework rests on, so it is pinned rather than left to review.
    """
    import inspect

    from figmol.science import batch_triage as bt

    src = inspect.getsource(bt)
    # Exactly one definition and exactly one invocation (backticked prose mentions carry no paren).
    assert src.count("def _resolve_assay_gate(") == 1
    invocations = src.count("_resolve_assay_gate(") - 1
    assert invocations == 1, f"the gate must be invoked from exactly one place, found {invocations}"

    # No verdict may be recomputed from the merged record after the gate: the only `_classify_qc_token`
    # and `_safe_bool` readings of gate fields live inside `_resolve_assay_gate` itself.
    triage_body = src.split("def triage_folder(", 1)[1]
    for forbidden in (
        '_classify_qc_token(a_meta',
        '_safe_bool(a_meta.get("fdr_pass")',
        '_safe_bool(a_meta.get("k_off_identifiable")',
        '_safe_bool(a_meta.get("assay_status")',
    ):
        assert forbidden not in triage_body, f"a verdict is re-derived after the gate: {forbidden}"
