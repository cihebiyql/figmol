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

import hashlib
import json
import math
import shutil
from pathlib import Path

import pytest

from figmol.science.batch_triage import (
    ASSAY_AFFINITY_SELF_CONTRADICTORY,
    ASSAY_AFFINITY_UNAVAILABLE_KINETIC,
    ASSAY_BARE_STEM_REJECTED,
    ASSAY_IDENTITY_AMBIGUOUS,
    ASSAY_IDENTITY_FIELD_DIVERGENCE,
    ASSAY_KEY_ALIAS_NORMALIZED,
    ASSAY_KEY_UNRECOGNIZED,
    ASSAY_REPLICATE_DISAGREEMENT,
    ASSAY_WEAK_MATCH_SUPPRESSED,
    _cap_status_label,
    _classify_qc_token,
    _label_favourability,
    _resolve_assay_gate,
    _ScannedStructures,
    _SidecarLayerIndex,
    _SidecarWarningLog,
    _SidecarWarnings,
    _squash_key,
    _verdict_favourability,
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


def _safe_dirname(raw: str) -> str:
    """Field names under test include tabs, NBSP and ideographic spaces; directories cannot."""
    return hashlib.sha1(raw.encode("utf-8")).hexdigest()[:12]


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
    scan = _ScannedStructures(tmp_path, ["a/pose.cif", "other/pose.cif"], None)
    idx = _SidecarLayerIndex("figdock", _SidecarWarnings(), scan, allow_bare_stem_fallback=True)
    idx.add_record("other/pose", {"vina_kcal_mol": -9.4}, tmp_path, tmp_path, "triage_bundle.json")
    m = idx.lookup_match(tmp_path / "a" / "pose.cif", tmp_path)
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


def test_replicate_spread_publishes_an_interval_instead_of_picking(tmp_path: Path):
    """Two replicates inside the window publish a RANGE. No selection, no arithmetic mean, no extremum.

    Picking the weaker value was a systematic bias toward weak affinity -- for a method whose claim is
    dry/wet concordance, a bias aimed at its own conclusion -- and a result-dependent selection rule.
    """
    tdir = tmp_path / "replicate"
    _one_candidate(tdir)
    _write_overlay(tdir / "a" / "a_wetlab_overlay.json", "pose", kd_nm=1.0)
    _write_base(tdir / "a" / "assay_link.json", "pose", kd_nm=1.8)

    fb = _feedback(tdir)
    # The published contract is the interval: both measurements, in order, with a replicate count.
    assert fb["kd_nm_range"] == [1.0, 1.8], fb["kd_nm_range"]
    assert fb["affinity_range_nm"] == [1.0, 1.8]
    assert fb["replicate_n"] == 2
    assert fb["replicate_disagreement"] is True
    # The single-value slot is the GEOMETRIC mean (arithmetic mean 1.4 over-weights the weak replicate;
    # either extremum is a selection rule).
    assert fb["kd_nm"] == pytest.approx(math.sqrt(1.0 * 1.8)), fb["kd_nm"]
    assert fb["kd_nm"] != 1.8 and fb["kd_nm"] != 1.0, "a replicate was selected rather than combined"
    assert fb["kd_nm"] != pytest.approx(1.4), "replicates were averaged arithmetically"
    assert ASSAY_REPLICATE_DISAGREEMENT in fb["qc_alarms"]
    assert fb["assay_identity_status"] is None  # a replicate is not an identity failure
    # Both values stay on the conflict record too, so nothing rests on the slot alone.
    entry = next(c for c in fb["assay_conflicts"] if c["field"] == "kd_nm")
    assert entry["kept"] == "geometric_mean" and entry["range"] == [1.0, 1.8]


def test_replicates_straddling_the_potency_cut_publish_data_and_withhold_only_the_conclusion(
    tmp_path: Path,
):
    """80 and 130 nM are informative: together they say "about 100 nM, right on the line".

    Suppressing them entirely rendered as "never tested" -- indistinguishable from no experiment, which
    is the exact failure this whole line of review started from. Withhold the conclusion, not the data.
    """
    tdir = tmp_path / "straddle"
    _one_candidate(tdir)
    _write_overlay(tdir / "a" / "a_wetlab_overlay.json", "pose", kd_nm=80.0)
    _write_base(tdir / "a" / "assay_link.json", "pose", kd_nm=130.0)

    res = triage_folder(tdir)
    c = res["candidates"][0]
    fb = c["assay_feedback"]
    # Data published.
    assert fb["kd_nm_range"] == [80.0, 130.0]
    assert fb["kd_nm"] == pytest.approx(math.sqrt(80.0 * 130.0))
    assert fb["replicate_n"] == 2
    # Conclusion withheld: the grey band is applied to the whole interval, which crosses the cut.
    assert fb["wet_strength_call"] == "unknown"
    assert c["dry_wet_concordance"] is None
    assert c["wet_assessment_status"] == "ambiguous_band"
    # Crucially NOT the same as never having been assayed.
    assert c["dry_wet_concordance"] != "unpaired"


def test_replicate_interval_entirely_on_one_side_still_yields_a_conclusion(tmp_path: Path):
    """The grey band only withholds when the interval actually crosses the cut."""
    tdir = tmp_path / "straddle_no"
    _one_candidate(tdir)
    _write_overlay(tdir / "a" / "a_wetlab_overlay.json", "pose", kd_nm=10.0)
    _write_base(tdir / "a" / "assay_link.json", "pose", kd_nm=18.0)
    fb = _feedback(tdir)
    assert fb["kd_nm_range"] == [10.0, 18.0]
    assert fb["wet_strength_call"] == "strong", fb["wet_strength_call"]

    # Under the default 10x soft zone (100..1000 nM), [400, 700] sits inside the grey band -> unknown,
    # while [1200, 2000] sits cleanly above the soft zone -> weak (and narrowing the band to 3x makes
    # [400, 700] weak as well).
    tdir2 = tmp_path / "straddle_no_weak"
    _one_candidate(tdir2)
    _write_overlay(tdir2 / "a" / "a_wetlab_overlay.json", "pose", kd_nm=1200.0)
    _write_base(tdir2 / "a" / "assay_link.json", "pose", kd_nm=2000.0)
    fb2 = _feedback(tdir2)
    assert fb2["wet_strength_call"] == "weak", fb2["wet_strength_call"]

    tdir3 = tmp_path / "straddle_grey_band"
    _one_candidate(tdir3)
    _write_overlay(tdir3 / "a" / "a_wetlab_overlay.json", "pose", kd_nm=400.0)
    _write_base(tdir3 / "a" / "assay_link.json", "pose", kd_nm=700.0)
    assert _feedback(tdir3)["wet_strength_call"] == "unknown"
    res3 = triage_folder(tdir3, ambiguous_band_factor=3.0)
    assert res3["candidates"][0]["assay_feedback"]["wet_strength_call"] == "weak"


def test_beyond_the_replicate_window_is_still_an_identity_conflict(tmp_path: Path):
    """Outside the reproducibility window the two numbers are not replicates at all."""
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
    assert fb["kd_nm"] is None, "a Kd survived a direction-less unidentifiable off-rate"
    # Legacy boolean only -> no failure mode reported -> the most conservative, direction-less reading.
    assert fb["k_off_status"] == "unreported", fb["k_off_status"]
    assert ASSAY_AFFINITY_UNAVAILABLE_KINETIC in fb["qc_alarms"], (
        f"the Kd disappeared with no explanation: alarms={fb['qc_alarms']!r}"
    )
    # Evidence is never deleted: the lab's own number survives even though we decline to use it.
    assert fb["reported_kinetic_kd_nm"] == 1.2
    assert fb["affinity_unavailable_kinetic"] is True
    # And the CONCLUSION collapses to unknown rather than to weak.
    assert fb["wet_strength_call"] == "unknown"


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
    # Role-free by construction: the geometric mean of the pair, not either endpoint.
    assert seen[0] == pytest.approx(math.sqrt(1.0 * 1.8)), seen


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


# ----------------------------------------------------------------------------------------------
# 9. The off-rate ruling table: three failure modes, two independent routes to a Kd.
# ----------------------------------------------------------------------------------------------


def test_slow_dissociation_becomes_a_censored_upper_bound_and_can_still_call_strong(tmp_path: Path):
    """`k_off below the resolvable limit` IS evidence of tight binding, not of a bad measurement.

    The fitted k_off is an upper bound, so the kinetic Kd bounds the true Kd from above: at least this
    tight, possibly tighter. Discarding it (old) or merely warning about it (previous round) threw away
    the single most valuable fact in a binder-design record.
    """
    tdir = tmp_path / "koff_below_limit"
    _one_candidate(tdir)
    _write_base(
        tdir / "a" / "assay_link.json", "pose",
        kd_nm=50.0, kd_method="kinetic", k_off_status="below_limit", assay_status="PASS",
    )
    res = triage_folder(tdir)
    c = res["candidates"][0]
    fb = c["assay_feedback"]
    assert fb["k_off_status"] == "below_limit"
    # No point estimate, but a bound -- with the reason stated.
    assert fb["kd_nm"] is None
    assert fb["kd_nm_upper_bound"] == 50.0
    assert fb["affinity_censored"] is True
    assert fb["censor_reason"] == "k_off below resolvable limit"
    assert fb["reported_kinetic_kd_nm"] == 50.0
    # A bound of 50 under a 100 nM cut carries real information, so a strength call IS available --
    # but kept in its own tier so it never inflates the headline concordance rate.
    assert fb["wet_strength_call"] == "strong_censored"
    assert c["dry_wet_concordance"].endswith("_censored"), c["dry_wet_concordance"]
    # The lab's QC verdict is untouched: declining to use a number is not a QC judgement.
    assert fb["qc_status"] == "PASS" and fb["qc_pass"] is True


def test_censored_bound_above_the_cut_is_unknown_not_weak(tmp_path: Path):
    """`Kd <= 400` under a 100 nM cut says nothing either way. Unknown, not weak."""
    tdir = tmp_path / "koff_bound_above_cut"
    _one_candidate(tdir)
    _write_base(
        tdir / "a" / "assay_link.json", "pose",
        kd_nm=400.0, kd_method="kinetic", k_off_status="below_limit",
    )
    res = triage_folder(tdir)
    fb = res["candidates"][0]["assay_feedback"]
    assert fb["kd_nm_upper_bound"] == 400.0
    assert fb["wet_strength_call"] == "unknown", fb["wet_strength_call"]
    assert res["candidates"][0]["dry_wet_concordance"] is None
    assert res["candidates"][0]["wet_assessment_status"] == "censored_above_threshold"


@pytest.mark.parametrize("status", ["drift", "no_convergence"])
def test_directionless_off_rate_failures_cannot_be_rescued_into_a_bound(tmp_path: Path, status):
    """Baseline drift and non-convergence have NO known error direction, so no bound can be derived.

    Drift inflates or deflates k_off depending on its sign; non-convergence usually means the 1:1 model
    itself is wrong, i.e. the quantity does not exist as modelled. The number is still reported.
    """
    tdir = tmp_path / f"koff_{status}"
    _one_candidate(tdir)
    _write_base(
        tdir / "a" / "assay_link.json", "pose",
        kd_nm=12.0, kd_method="kinetic", k_off_status=status, assay_status="PASS",
    )
    res = triage_folder(tdir)
    fb = res["candidates"][0]["assay_feedback"]
    assert fb["k_off_status"] == status
    assert fb["kd_nm"] is None, "a direction-less kinetic Kd was published as a point estimate"
    assert fb["kd_nm_upper_bound"] is None, "a direction-less failure was rescued into a bound"
    assert fb["affinity_unavailable_kinetic"] is True
    assert fb["affinity_unavailable_reason"] and status in fb["affinity_unavailable_reason"]
    # Evidence kept, conclusion withheld, QC verdict untouched.
    assert fb["reported_kinetic_kd_nm"] == 12.0
    assert fb["wet_strength_call"] == "unknown"
    assert fb["qc_status"] == "PASS"
    assert res["candidates"][0]["dry_wet_concordance"] is None
    assert res["candidates"][0]["wet_assessment_status"] == "gated"


@pytest.mark.parametrize("method", ["steady_state", "equilibrium", "langmuir", "isotherm"])
def test_steady_state_kd_survives_an_unresolvable_off_rate(tmp_path: Path, method):
    """A steady-state Kd is fitted from plateau response vs concentration and never touches k_off.

    With slow dissociation it is in fact the method of choice -- so the analyst who could not fit k_off
    has very likely reported exactly this. The old code wiped it out along with the kinetic Kd.
    """
    tdir = tmp_path / f"kd_method_{method}"
    _one_candidate(tdir)
    _write_base(
        tdir / "a" / "assay_link.json", "pose",
        kd_nm=4.0, kd_method=method, k_off_status="below_limit", assay_status="PASS",
    )
    fb = _feedback(tdir)
    assert fb["kd_nm"] == 4.0, f"a {method} Kd was discarded over an unresolvable off-rate"
    assert fb["affinity_censored"] is False
    assert fb["affinity_unavailable_kinetic"] is False
    assert fb["wet_strength_call"] == "strong"


def test_unreported_kd_method_is_treated_as_kinetic(tmp_path: Path):
    """With no method stated, assume the default SPR/BLI readout -- the conservative reading."""
    tdir = tmp_path / "kd_method_unreported"
    _one_candidate(tdir)
    _write_base(tdir / "a" / "assay_link.json", "pose", kd_nm=9.0, k_off_status="drift")
    fb = _feedback(tdir)
    assert fb["kd_method"] == "unreported"
    assert fb["kd_nm"] is None
    assert fb["reported_kinetic_kd_nm"] == 9.0


def test_explicit_k_off_status_outranks_a_resolved_legacy_boolean(tmp_path: Path):
    """A `resolved` claim must not overrule a stated failure, consistent with every other floor."""
    tdir = tmp_path / "koff_conflict"
    _one_candidate(tdir)
    _write_overlay(
        tdir / "a" / "a_wetlab_overlay.json", "pose",
        kd_nm=5.0, kd_method="kinetic", k_off_identifiable=True,
    )
    _write_base(tdir / "a" / "assay_link.json", "pose", k_off_status="no_convergence")
    fb = _feedback(tdir)
    assert fb["k_off_status"] == "no_convergence", fb["k_off_status"]
    assert fb["kd_nm"] is None


# ----------------------------------------------------------------------------------------------
# 10. The gate must see the same field under ANY spelling (round-4 bypass).
# ----------------------------------------------------------------------------------------------


@pytest.mark.parametrize(
    "fail_field",
    [
        # Raw spellings that the gate used to match case-sensitively and therefore ignore outright.
        "QC_STATUS", "Overall_QC", "Assay_Status", "STATUS", "Qc_Verdict", "ASSAY_QC",
        " overall_qc", "overall_qc ", "  Status  ", "OVERALL_STATUS",
        # Hyphenated: previously raised no alarm at all and never reached the gate.
        "qc-status", "overall-qc", "assay-status", "QC-STATUS", "Overall-QC",
        # camelCase: previously DID raise `assay_key_alias_normalized` yet still never reached the
        # gate -- reported but ineffective, which is worse than silent.
        "qcStatus", "overallQc", "assayStatus", "qcVerdict",
        # Non-ASCII and invisible whitespace, inside the key as well as around it.
        "qc\u3000status", "qc\xa0status", "\u3000overall_qc\u3000", "\xa0qc_status\xa0",
        "qc\tstatus", "qc status", " QC Status ",
    ],
)
def test_gate_sees_qc_fields_under_any_spelling(tmp_path: Path, fail_field):
    """A FAIL under any casing or padding must reach the gate, which canonicalises keys itself.

    The gate deliberately reads the RAW layer records (a merge can swallow a FAIL), but raw records
    carry raw spellings -- so folding has to happen inside the gate. Before that, `QC_STATUS: FAIL`
    beside any PASS produced a green badge with the Kd still published.
    """
    tdir = tmp_path / f"spell_{_safe_dirname(fail_field)}"
    _one_candidate(tdir)
    _write_overlay(
        tdir / "a" / "a_wetlab_overlay.json", "pose.cif",
        kd_nm=1.2, assay_status="PASS", overall_qc="PASS", fdr_pass=True,
    )
    (tdir / "a" / "assay_link.json").write_text(
        json.dumps({"schema": _BS_SCHEMA, "assays": [{"candidate_id": "pose", fail_field: "FAIL"}]}),
        encoding="utf-8",
    )
    fb = _feedback(tdir)
    assert fb["qc_pass"] is False, (
        f"a FAIL written as {fail_field!r} was ignored by the gate: "
        f"qc_status={fb['qc_status']!r} qc_pass={fb['qc_pass']!r}"
    )
    assert fb["qc_status"] == "FAIL"


@pytest.mark.parametrize(
    "fail_field,fail_value",
    [
        ("FDR_PASS", False), ("Fdr_Pass", "FAIL"), ("fdr_passed", False), (" FDR_OK ", False),
        ("K_Off_Identifiable", False), ("KOFF_OK", "FAIL"),
        ("fdr-pass", False), ("fdr-passed", "FAIL"), ("fdrPass", False), ("fdr\u3000pass", False),
        ("fdr\xa0pass", False), ("k-off-identifiable", False), ("kOffIdentifiable", False),
    ],
)
def test_gate_sees_boolean_gates_under_any_spelling(tmp_path: Path, fail_field, fail_value):
    """Same for the boolean gates and their aliases, in any casing, with or without padding."""
    tdir = tmp_path / f"bspell_{_safe_dirname(fail_field)}_{fail_value}"
    _one_candidate(tdir)
    _write_overlay(
        tdir / "a" / "a_wetlab_overlay.json", "pose.cif",
        kd_nm=1.2, assay_status="PASS", fdr_pass=True, k_off_identifiable=True,
    )
    (tdir / "a" / "assay_link.json").write_text(
        json.dumps({"schema": _BS_SCHEMA, "assays": [{"candidate_id": "pose", fail_field: fail_value}]}),
        encoding="utf-8",
    )
    fb = _feedback(tdir)
    is_fdr = "fdr" in fail_field.strip().lower()
    if is_fdr:
        assert fb["fdr_pass"] is False, f"{fail_field!r} was ignored: fdr_pass={fb['fdr_pass']!r}"
        assert fb["qc_pass"] is False
    else:
        assert fb["k_off_status"] == "unreported", f"{fail_field!r} was ignored: {fb['k_off_status']!r}"
    assert fb["kd_nm"] is None, f"the Kd was still published despite {fail_field!r}={fail_value!r}"


def test_k_off_status_is_read_under_any_spelling(tmp_path: Path):
    """The new provenance fields go through the same canonicalisation as every other gate field."""
    tdir = tmp_path / "koff_spelling"
    _one_candidate(tdir)
    (tdir / "a" / "assay_link.json").write_text(
        json.dumps({"schema": _BS_SCHEMA, "assays": [
            {"candidate_id": "pose", "Kd_nM": 50.0, "KD_METHOD": "Kinetic", "K_Off_Status": "Below-Limit"}
        ]}),
        encoding="utf-8",
    )
    fb = _feedback(tdir)
    assert fb["k_off_status"] == "below_limit", fb["k_off_status"]
    assert fb["kd_method"] == "kinetic", fb["kd_method"]
    assert fb["kd_nm_upper_bound"] == 50.0


def test_collision_does_not_hide_a_fail_written_in_the_colliding_records(tmp_path: Path):
    """Colliding records are unusable as VALUES but must still be readable as GATE readings.

    Dropping them wholesale meant a collision deleted the gate rather than relaxing it, and the badge
    stayed green.
    """
    tdir = tmp_path / "collision_gate_fail"
    _one_candidate(tdir)
    _write_overlay(tdir / "a" / "a_wetlab_overlay.json", "pose", assay_status="PASS")
    (tdir / "a" / "assay_link.json").write_text(
        json.dumps({"schema": _BS_SCHEMA, "assays": [
            {"candidate_id": "pose", "kd_nm": 2.0, "fdr_pass": False},
            {"candidate_id": "pose", "kd_nm": 888.0, "fdr_pass": False},
        ]}),
        encoding="utf-8",
    )
    res = triage_folder(tdir)
    fb = res["candidates"][0]["assay_feedback"]
    assert fb is not None
    assert fb["kd_nm"] is None
    assert fb["fdr_pass"] is False, "the FAIL inside the colliding records vanished with them"
    assert fb["qc_pass"] is False
    assert res["candidates"][0]["dry_wet_concordance"] == "assay_qc_fail"


# ----------------------------------------------------------------------------------------------
# 11. Verdict words the tool cannot read: keep them, flag them, conclude nothing.
# ----------------------------------------------------------------------------------------------


@pytest.mark.parametrize("token", ["INACTIVE", "NO BINDING", "TOXIC", "OOS", "INCONCLUSIVE", "ON HOLD"])
def test_unrecognized_verdict_tokens_are_preserved_flagged_and_collapse_the_conclusion(
    tmp_path: Path, token
):
    """The lab spoke in words the tool does not understand. Not discarded, not silence, not consent.

    Forging a FAIL would fabricate a judgement the lab never gave; reading it as PASS was the bypass.
    So the words survive verbatim, an alarm is raised, and the row's conclusion falls to unknown.
    """
    tdir = tmp_path / f"token_{token.replace(' ', '_').lower()}"
    _one_candidate(tdir)
    _write_base(tdir / "a" / "assay_link.json", "pose", kd_nm=5.0, assay_status=token)

    res = triage_folder(tdir)
    c = res["candidates"][0]
    fb = c["assay_feedback"]
    # Preserved verbatim.
    assert token in (fb["unreadable_status_tokens"] or [""])[0], fb["unreadable_status_tokens"]
    assert fb["assay_status"] == token, f"the lab's own words were lost: {fb['assay_status']!r}"
    # Flagged.
    assert any(a.startswith("unrecognized_qc_token:") and token in a for a in fb["qc_alarms"]), (
        f"an unreadable verdict raised no alarm: {fb['qc_alarms']!r}"
    )
    # Conclusion unknown -- neither a forged FAIL nor a free pass.
    assert fb["qc_pass"] is None, f"an unreadable verdict resolved to {fb['qc_pass']!r}"
    assert fb["wet_strength_call"] == "unknown"
    assert c["dry_wet_concordance"] != "concordant_hit"


# ----------------------------------------------------------------------------------------------
# 12. Key normalisation is one general function, and a reported fold has always taken effect.
# ----------------------------------------------------------------------------------------------


@pytest.mark.parametrize(
    "spelling",
    [
        "k_off_status", "k-off-status", "kOffStatus", "K_Off_Status", "K-OFF-STATUS",
        "koff_status", "koffStatus", "k off status", "k\u3000off\u3000status", "k\xa0off\xa0status",
        " k_off_status ", "K_Off_Status\t",
    ],
)
def test_k_off_status_reaches_the_gate_under_any_spelling(tmp_path: Path, spelling):
    """A hyphen must not be able to disable the whole off-rate censoring mechanism.

    This was the worst of the three: `k-off-status` was unreadable, so the slow-dissociation handling
    never ran and the Kd went out as a plain `strong` point estimate.
    """
    tdir = tmp_path / f"koffspell_{_safe_dirname(spelling)}"
    _one_candidate(tdir)
    (tdir / "a" / "assay_link.json").write_text(
        json.dumps({"schema": _BS_SCHEMA, "assays": [
            {"candidate_id": "pose", "kd_nm": 5.0, "kd_method": "kinetic", spelling: "below_limit"}
        ]}),
        encoding="utf-8",
    )
    fb = _feedback(tdir)
    assert fb["k_off_status"] == "below_limit", (
        f"{spelling!r} never reached the gate: k_off_status={fb['k_off_status']!r}, "
        f"so the Kd went out as {fb['kd_nm']!r} / call={fb['wet_strength_call']!r}"
    )
    # Censoring therefore ran: bound instead of point estimate, and a censored-tier call.
    assert fb["kd_nm"] is None and fb["kd_nm_upper_bound"] == 5.0
    assert fb["wet_strength_call"] == "strong_censored"


@pytest.mark.parametrize(
    "spelling", ["kd-method", "kdMethod", "KD_METHOD", "kd\u3000method", "kd\xa0method", "Kd Method"]
)
def test_kd_method_reaches_the_gate_under_any_spelling(tmp_path: Path, spelling):
    """Same for the Kd provenance field: a hyphen must not silently re-route to the kinetic branch."""
    tdir = tmp_path / f"kdmspell_{_safe_dirname(spelling)}"
    _one_candidate(tdir)
    (tdir / "a" / "assay_link.json").write_text(
        json.dumps({"schema": _BS_SCHEMA, "assays": [
            {"candidate_id": "pose", "kd_nm": 4.0, "k_off_status": "below_limit", spelling: "steady_state"}
        ]}),
        encoding="utf-8",
    )
    fb = _feedback(tdir)
    assert fb["kd_method"] == "steady_state", f"{spelling!r} was not read: {fb['kd_method']!r}"
    assert fb["kd_nm"] == 4.0, "a steady-state Kd was censored because its method field was unreadable"


def test_a_reported_normalization_has_always_taken_effect(tmp_path: Path):
    """`assay_key_alias_normalized` may only be raised for a fold that actually landed on a field.

    camelCase used to raise the alarm while STILL not reaching the gate -- reported but ineffective,
    which misleads more than saying nothing. A key the vocabulary cannot place now says exactly that.
    """
    tdir = tmp_path / "effective_fold"
    _one_candidate(tdir)
    (tdir / "a" / "assay_link.json").write_text(
        json.dumps({"schema": _BS_SCHEMA, "assays": [
            {"candidate_id": "pose", "kd_nm": 5.0, "qcStatus": "FAIL"}
        ]}),
        encoding="utf-8",
    )
    fb = _feedback(tdir)
    assert ASSAY_KEY_ALIAS_NORMALIZED in fb["qc_alarms"]
    # ...and it took effect.
    assert fb["qc_status"] == "FAIL" and fb["qc_pass"] is False
    norms = fb["assay_key_normalizations"]
    entry = next(n for n in norms if n["raw_key"] == "qcStatus")
    assert entry["canonical_key"] == "qc_status" and entry["recognized"] is True


def test_a_key_the_vocabulary_cannot_place_is_reported_as_unrecognized(tmp_path: Path):
    """The alternative to an effective fold is an explicit "cannot place this key", never a silent one."""
    tdir = tmp_path / "unknown_key"
    _one_candidate(tdir)
    (tdir / "a" / "assay_link.json").write_text(
        json.dumps({"schema": _BS_SCHEMA, "assays": [
            {"candidate_id": "pose", "kd_nm": 5.0, "Some-Vendor-Field": "whatever"}
        ]}),
        encoding="utf-8",
    )
    fb = _feedback(tdir)
    assert any(a.startswith(f"{ASSAY_KEY_UNRECOGNIZED}:") for a in fb["qc_alarms"]), fb["qc_alarms"]
    assert ASSAY_KEY_ALIAS_NORMALIZED not in fb["qc_alarms"], (
        "an unplaceable key was reported as a successful normalisation"
    )
    entry = next(n for n in fb["assay_key_normalizations"] if n["raw_key"] == "Some-Vendor-Field")
    assert entry["recognized"] is False


def test_squash_key_folds_every_separator_form():
    """The one normalisation function, exercised directly on the forms that used to slip through."""
    for spelling in (
        "qc_status", "qc-status", "qcStatus", "QC_STATUS", "QC-Status", "qc status",
        "qc\u3000status", "qc\xa0status", "qc\tstatus", " qc_status ", "Qc.Status", "qc__status",
    ):
        assert _squash_key(spelling) == "qcstatus", spelling
    # Camel boundaries are collapsed, never split: splitting would turn `Kd_nM` into `kd_n_m` and
    # break the very alias the folding exists to unify.
    assert _squash_key("Kd_nM") == _squash_key("kd_nm") == "kdnm"
    assert _squash_key("IC50_nM") == _squash_key("ic50-nm") == _squash_key("ic50NM") == "ic50nm"
    # Distinct fields must stay distinct.
    assert _squash_key("fdr") != _squash_key("fdr_pass")
    assert _squash_key("status") != _squash_key("assay_status")


# ----------------------------------------------------------------------------------------------
# 13. A record that contradicts itself yields no conclusion.
# ----------------------------------------------------------------------------------------------


def test_point_estimate_above_its_own_upper_bound_is_a_conflict(tmp_path: Path):
    """`kd_nm = 180` with `kd_nm_upper_bound = 50` cannot both be true. Previously accepted in silence.

    The old behaviour took the point estimate and published a clean `weak` call -- a conclusion drawn
    out of contradictory data, with no censoring flag and no alarm.
    """
    tdir = tmp_path / "self_contradiction"
    _one_candidate(tdir)
    _write_base(tdir / "a" / "assay_link.json", "pose", kd_nm=180.0, kd_nm_upper_bound=50.0)

    res = triage_folder(tdir)
    c = res["candidates"][0]
    fb = c["assay_feedback"]
    # No point estimate and no strength call.
    assert fb["kd_nm"] is None, f"a contradictory point estimate was published as {fb['kd_nm']}"
    assert fb["wet_strength_call"] == "unknown", fb["wet_strength_call"]
    assert c["dry_wet_concordance"] is None
    assert c["wet_assessment_status"] == "gated"
    # Explicit status and alarm.
    assert fb["affinity_self_contradiction"] == ASSAY_AFFINITY_SELF_CONTRADICTORY
    assert ASSAY_AFFINITY_SELF_CONTRADICTORY in fb["qc_alarms"], fb["qc_alarms"]
    assert fb["affinity_unavailable_reason"] and "180" in fb["affinity_unavailable_reason"]
    # Both numbers laid out, through the same conflict renderer as everything else.
    entry = next(c2 for c2 in fb["assay_conflicts"] if c2["kind"] == ASSAY_AFFINITY_SELF_CONTRADICTORY)
    assert entry["overlay_value"] == 180.0 and entry["base_value"] == 50.0
    assert fb["reported_kinetic_kd_nm"] == 180.0 and fb["kd_nm_upper_bound"] == 50.0


def test_a_point_estimate_within_its_upper_bound_is_not_a_conflict(tmp_path: Path):
    """The consistent case must stay untouched: `Kd = 20` with a bound of `50` is fine."""
    tdir = tmp_path / "no_contradiction"
    _one_candidate(tdir)
    _write_base(tdir / "a" / "assay_link.json", "pose", kd_nm=20.0, kd_nm_upper_bound=50.0)
    fb = _feedback(tdir)
    assert fb["kd_nm"] == 20.0
    assert fb["affinity_self_contradiction"] is None
    assert fb["wet_strength_call"] == "strong"


# ----------------------------------------------------------------------------------------------
# 14. Evidence kept, conclusion withheld: a QC FAIL may not carry a potency call.
# ----------------------------------------------------------------------------------------------


@pytest.mark.parametrize(
    "fail_field,fail_value",
    [
        ("assay_status", "FAIL"), ("assay_status", "REJECT"), ("overall_qc", "FAIL"),
        ("overall_qc", False), ("status", "INVALID"), ("qc_status", "FAIL"),
        ("qc-status", "FAIL"), ("qcStatus", "REJECT"), ("fdr_pass", False), ("FDR-PASS", False),
    ],
)
def test_qc_failure_keeps_the_number_but_withholds_the_potency_call(
    tmp_path: Path, fail_field, fail_value
):
    """One rule, keyed on the gate verdict, not one patch per field.

    Keeping the measured Kd on a QC-failed row is right -- deleting it would make "a measurement we
    declined to use" indistinguishable from "an experiment never run". But the tool must not then go
    on to conclude *strong binder* from a row the lab failed. Only `fdr_pass` used to suppress.
    """
    tdir = tmp_path / f"qcfail_{_safe_dirname(f'{fail_field}{fail_value}')}"
    _one_candidate(tdir)
    (tdir / "a" / "assay_link.json").write_text(
        json.dumps({"schema": _BS_SCHEMA, "assays": [
            {"candidate_id": "pose", "kd_nm": 5.0, fail_field: fail_value}
        ]}),
        encoding="utf-8",
    )
    res = triage_folder(tdir)
    c = res["candidates"][0]
    fb = c["assay_feedback"]
    assert fb["qc_pass"] is False, f"{fail_field}={fail_value!r} did not reach the gate"
    # Conclusion withheld...
    assert fb["wet_strength_call"] == "unknown", (
        f"a QC-failed row still claimed {fb['wet_strength_call']!r} from kd_nm={fb['kd_nm']!r}"
    )
    # ...and the row is kept out of the concordance rate entirely.
    assert c["dry_wet_concordance"] == "assay_qc_fail"
    # ...while the evidence survives somewhere readable (point estimate, or the reported-but-unused
    # number when another gate also suppressed publication).
    assert (fb["kd_nm"] == 5.0) or (fb["reported_kinetic_kd_nm"] == 5.0) or fb["fdr_pass"] is False


def test_qc_warn_still_permits_a_potency_call(tmp_path: Path):
    """WARN is not FAIL: the lab passed it with a caveat, so the call stands."""
    tdir = tmp_path / "qc_warn"
    _one_candidate(tdir)
    _write_base(tdir / "a" / "assay_link.json", "pose", kd_nm=5.0, assay_status="BORDERLINE")
    fb = _feedback(tdir)
    assert fb["qc_status"] == "WARN" and fb["qc_pass"] is True
    assert fb["wet_strength_call"] == "strong"


def test_intra_record_alias_collision_does_not_destroy_a_fail(tmp_path: Path):
    """`assay_status: PASS` plus `assayStatus: FAIL` in ONE record must not cancel into silence.

    Canonicalisation nulls a field quoted twice under different aliases, which is right for values --
    we cannot pick one. Applying that to gate readings destroyed the FAIL during normalisation, the
    same failure as a collision deleting the gate. The gate therefore reads every value per canonical
    key, deduplicating nothing.
    """
    tdir = tmp_path / "intra_alias_fail"
    _one_candidate(tdir)
    (tdir / "a" / "assay_link.json").write_text(
        json.dumps({"schema": _BS_SCHEMA, "assays": [
            {"candidate_id": "pose", "kd_nm": 5.0, "assay_status": "PASS", "assayStatus": "FAIL"}
        ]}),
        encoding="utf-8",
    )
    res = triage_folder(tdir)
    c = res["candidates"][0]
    fb = c["assay_feedback"]
    assert fb["qc_status"] == "FAIL", f"the FAIL was cancelled by its own alias: {fb['qc_status']!r}"
    assert fb["qc_pass"] is False
    assert fb["wet_strength_call"] == "unknown"
    assert c["dry_wet_concordance"] == "assay_qc_fail"
    # The VALUE side still refuses to pick between the two spellings, and says so.
    assert any(n.get("collision") for n in fb["assay_key_normalizations"]), fb["assay_key_normalizations"]


# ----------------------------------------------------------------------------------------------
# 15. A displayed label is never more favourable than the verdict behind it.
# ----------------------------------------------------------------------------------------------


@pytest.mark.parametrize("qc_pass", [True, False, None])
@pytest.mark.parametrize("qc_status", ["PASS", "WARN", "FAIL", None])
@pytest.mark.parametrize(
    "label_source",
    [
        # Classifiable verdict words, in each favourability band, plus aliases and casing.
        "PASS", "PASSED", "OK", "CONFIRMED_HIT", "pass",
        "WARN", "BORDERLINE", "WEAK", "CENSORED",
        "FAIL", "REJECT", "INVALID",
        # Words the tool cannot classify: they claim nothing and must read as indeterminate.
        "OOS", "INACTIVE", "NO BINDING", "TOXIC", "INCONCLUSIVE",
        # Degenerate inputs.
        "", None, "INDETERMINATE",
    ],
)
def test_display_label_is_never_more_favourable_than_the_verdict(qc_pass, qc_status, label_source):
    """The whole rule as one ordered comparison, over every verdict x label-source combination.

    Twice the label drifted above the verdict: once chosen before an FDR failure settled it, once
    chosen from only the word the tool could read while the unreadable word was what forced the
    verdict to unknown. Hence a ceiling, not another per-situation patch.
    """
    unreadable = [label_source] if (label_source and _classify_qc_token(label_source) is None) else []
    capped = _cap_status_label(label_source, qc_pass, qc_status, unreadable)
    assert _label_favourability(capped) <= _verdict_favourability(qc_pass, qc_status), (
        f"label {capped!r} (favourability {_label_favourability(capped)}) reads better than verdict "
        f"qc_pass={qc_pass!r}/qc_status={qc_status!r} (favourability "
        f"{_verdict_favourability(qc_pass, qc_status)})"
    )
    # The specific prohibitions the reviewer named, restated directly against the output.
    if qc_pass is None:
        assert _classify_qc_token(capped) not in ("PASS", "WARN"), capped
    if qc_pass is False:
        assert _classify_qc_token(capped) not in ("PASS", "WARN"), capped


def test_favourability_order_is_total_and_places_unknown_below_warn():
    """`INDETERMINATE` must sit strictly below WARN: "cannot tell" is not "passed with a caveat"."""
    fav = _label_favourability
    assert fav("FAIL") < fav("INDETERMINATE") < fav("WARN") < fav("PASS")
    # Anything unclassifiable lands on the indeterminate rung, never higher.
    for unknown in ("OOS", "INACTIVE", "NO BINDING", "TOXIC", "???", "INDETERMINATE (OOS)"):
        assert fav(unknown) == fav("INDETERMINATE"), unknown
    # Verdict side of the same scale.
    assert _verdict_favourability(False, "FAIL") < _verdict_favourability(None, "PASS")
    assert _verdict_favourability(None, "PASS") < _verdict_favourability(True, "WARN")
    assert _verdict_favourability(True, "WARN") < _verdict_favourability(True, "PASS")


@pytest.mark.parametrize("readable,expected_status", [("PASS", "PASS"), ("BORDERLINE", "WARN")])
def test_a_readable_pass_beside_an_unreadable_word_does_not_show_a_passing_badge(
    tmp_path: Path, readable, expected_status
):
    """`assay_status=PASS` + `qc_status=OOS` used to render a green QC PASS badge over a None verdict."""
    tdir = tmp_path / f"label_cap_{readable.lower()}"
    _one_candidate(tdir)
    (tdir / "a" / "assay_link.json").write_text(
        json.dumps({"schema": _BS_SCHEMA, "assays": [
            {"candidate_id": "pose", "kd_nm": 5.0, "assay_status": readable, "qc_status": "OOS"}
        ]}),
        encoding="utf-8",
    )
    fb = _feedback(tdir)
    # The verdict is unknown...
    assert fb["qc_status"] == expected_status  # the readable word still sets the classified status
    assert fb["qc_pass"] is None
    assert fb["wet_strength_call"] == "unknown"
    # ...so the label may not read as passing, and says why instead.
    assert _classify_qc_token(fb["assay_status"]) not in ("PASS", "WARN"), (
        f"a {expected_status} badge was shown over an unknown verdict: {fb['assay_status']!r}"
    )
    assert "OOS" in fb["assay_status"], f"the unreadable word was dropped from the label: {fb['assay_status']!r}"
    # Evidence untouched.
    assert fb["kd_nm"] == 5.0
    assert any("OOS" in a for a in fb["qc_alarms"])


def test_label_capping_holds_across_two_clean_layers(tmp_path: Path):
    """Not a collision artefact: one clean layer saying PASS and another saying OOS does it too."""
    tdir = tmp_path / "label_cap_two_layers"
    _one_candidate(tdir)
    _write_overlay(tdir / "a" / "w_wetlab_overlay.json", "pose", kd_nm=5.0, assay_status="PASS")
    _write_base(tdir / "a" / "assay_link.json", "pose", qc_status="OOS")
    fb = _feedback(tdir)
    assert fb["qc_pass"] is None
    assert _classify_qc_token(fb["assay_status"]) not in ("PASS", "WARN"), fb["assay_status"]


def test_unreadable_token_list_is_deduplicated_for_display(tmp_path: Path):
    """The same verbatim word repeated by a colliding record and its survivor is ONE problem.

    Values are deliberately NOT deduplicated -- that is what stops an alias cancelling a FAIL -- but
    the display list showing `OOS` three times reads as three distinct findings.
    """
    tdir = tmp_path / "unreadable_dedup"
    _one_candidate(tdir)
    _write_overlay(tdir / "a" / "w_wetlab_overlay.json", "pose", assay_status="OOS")
    (tdir / "a" / "assay_link.json").write_text(
        json.dumps({"schema": _BS_SCHEMA, "assays": [
            {"candidate_id": "pose", "kd_nm": 2.0, "assay_status": "OOS"},
            {"candidate_id": "pose", "kd_nm": 888.0, "assay_status": "OOS"},
        ]}),
        encoding="utf-8",
    )
    fb = _feedback(tdir)
    tokens = fb["unreadable_status_tokens"]
    assert tokens == ["assay_status=OOS"], f"the same word was listed {len(tokens)} times: {tokens}"
    # Distinct fields still produce distinct entries -- dedup is per (field, text), not global.
    tdir2 = tmp_path / "unreadable_distinct"
    _one_candidate(tdir2)
    _write_base(tdir2 / "a" / "assay_link.json", "pose", assay_status="OOS", overall_qc="TOXIC")
    fb2 = _feedback(tdir2)
    assert sorted(fb2["unreadable_status_tokens"]) == ["assay_status=OOS", "overall_qc=TOXIC"]
