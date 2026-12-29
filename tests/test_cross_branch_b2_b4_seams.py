"""Cross-branch B2 x B4 seam regression tests.

Pins the four cross-branch interaction bugs caught during independent review of `f38ff37`:
  X1. Cross-root synonym keys (`kd_method`/`kd_determination`, `ci_*`/`value_ci_*`,
      `spr_model`/`spr_recommended_model`) must collapse to one canonical identity during merge
      so a weaker/base record cannot shadow a stronger/overlay correction, and zero-call dead
      `_apply_overlay_corrections` must not remain in `batch_triage.py`.
  X2. `xc50_nm` + `xc50_metric="KD"` must route before `_resolve_wet_affinity` so it obeys the
      full `k_off_status x kd_method` ruling table and the point-above-upper-bound contradiction gate.
  X3. `wet_strength_call` (and CSV `assay_wet_strength_call`) must derive from the settled
      `WetPotencyPolicy` readout + gate so it never contradicts `wet_potency_call` on the same row.
  X4. Equal-strength `kd_nm_upper_bound` (and slow-off-rate censored `kd_nm`) replicate intervals
      must populate `affinity_range_nm` / `replicate_n` and withhold `strong_censored` when the
      upper-bound interval crosses the threshold.
"""

from __future__ import annotations

import csv
import io
import json
import shutil
from pathlib import Path

from figmol.science import batch_triage as bt
from figmol.science.batch_triage import (
    ASSAY_AFFINITY_SELF_CONTRADICTORY,
    export_triage_csv,
    triage_folder,
)

BENCH = Path(__file__).resolve().parents[1] / "benchmarks"
_OV_SCHEMA = "assaylink.figmol_wetlab_overlay.v1"
_BS_SCHEMA = "assaylink.figmol_sidecar.v1"


def _one_pose(tdir: Path, rel: str = "a/pose.cif") -> Path:
    dest = tdir / rel
    dest.parent.mkdir(parents=True, exist_ok=True)
    shutil.copy(BENCH / "1M17.cif", dest)
    return dest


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


def _csv_rows(res: dict) -> dict[str, dict[str, str]]:
    reader = csv.DictReader(io.StringIO(export_triage_csv(res)))
    return {r["name"]: r for r in reader}


# ---------------------------------------------------------------------------
# X1: Cross-root synonym folding & dead-code cleanup
# ---------------------------------------------------------------------------


def test_x1_stronger_overlay_kd_determination_overrides_weaker_base_kd_method(tmp_path: Path):
    """Weaker base `kd_method=steady_state` must not shadow stronger overlay `kd_determination=kinetic+drift`."""
    tdir = tmp_path / "x1_kd_method"
    _one_pose(tdir, "a/pose.cif")
    _write_base(
        tdir / "a" / "assay_link.json",
        "pose",
        kd_nm=5.0,
        kd_method="steady_state",
        assay_status="PASS",
    )
    _write_overlay(
        tdir / "a" / "a_wetlab_overlay.json",
        "pose.cif",
        kd_determination="kinetic",
        k_off_status="drift",
    )

    res = triage_folder(tdir)
    c = res["candidates"][0]
    fb = c["assay_feedback"]
    assert fb["kd_method"] == "kinetic", fb
    assert fb["kd_nm"] is None, "drifting kinetic Kd escaped via shadowed steady_state kd_method"
    assert fb["affinity_unavailable_kinetic"] is True
    assert fb["reported_kinetic_kd_nm"] == 5.0
    assert c["wet_potency_call"] is None
    assert c["wet_strength_call"] == "unknown"
    assert c["dry_wet_concordance"] is None


def test_x1_stronger_overlay_value_ci_overrides_weaker_base_ci(tmp_path: Path):
    """Weaker base narrow `ci_low_nm`/`ci_high_nm` must not shadow stronger overlay `value_ci_*`."""
    tdir = tmp_path / "x1_ci_alias"
    _one_pose(tdir, "a/pose.cif")
    _write_base(
        tdir / "a" / "assay_link.json",
        "pose",
        kd_nm=50.0,
        ci_low_nm=40.0,
        ci_high_nm=60.0,
        assay_status="PASS",
    )
    _write_overlay(
        tdir / "a" / "a_wetlab_overlay.json",
        "pose.cif",
        value_ci_low_nm=20.0,
        value_ci_high_nm=400.0,
    )

    res = triage_folder(tdir)
    c = res["candidates"][0]
    fb = c["assay_feedback"]
    assert fb["ci_low_nm"] == 20.0 and fb["ci_high_nm"] == 400.0, fb
    assert c["wet_potency_call"] == "ambiguous"
    assert c["wet_assessment_status"] == "ambiguous_band"
    assert c["dry_wet_concordance"] is None
    assert c["wet_strength_call"] == "unknown"


def test_x1_overlay_spr_recommended_model_overrides_base_spr_model(tmp_path: Path):
    """Equal-tier and stronger-tier overlay `spr_recommended_model` must replace base `spr_model`."""
    tdir = tmp_path / "x1_spr_model"
    _one_pose(tdir, "a/pose.cif")
    _write_base(tdir / "a" / "assay_link.json", "pose", kd_nm=5.0, spr_model="1:1_langmuir", assay_status="PASS")
    _write_overlay(tdir / "a" / "a_wetlab_overlay.json", "pose", spr_recommended_model="mtl")

    res = triage_folder(tdir)
    assert res["candidates"][0]["assay_feedback"]["spr_model"] == "mtl"


def test_x1_no_uncalled_dead_apply_overlay_corrections():
    """`_apply_overlay_corrections` must not remain as zero-call dead code in `batch_triage.py`."""
    src = Path(bt.__file__).read_text(encoding="utf-8")
    assert "def _apply_overlay_corrections(" not in src


# ---------------------------------------------------------------------------
# X2: `xc50_nm` + `xc50_metric="KD"` routed before `_resolve_wet_affinity`
# ---------------------------------------------------------------------------


def test_x2_xc50_kd_steady_state_survives_below_limit_k_off(tmp_path: Path):
    """Steady-state Kd delivered via `xc50_nm` + `xc50_metric='KD'` must survive `k_off_status='below_limit'`."""
    tdir = tmp_path / "x2_ss"
    _one_pose(tdir, "a/pose.cif")
    _write_base(
        tdir / "a" / "assay_link.json",
        "pose",
        xc50_nm=4.0,
        xc50_metric="KD",
        kd_method="steady_state",
        k_off_status="below_limit",
        assay_status="PASS",
    )

    res = triage_folder(tdir)
    c = res["candidates"][0]
    fb = c["assay_feedback"]
    assert fb["kd_nm"] == 4.0, fb
    assert fb["affinity_censored"] is False
    assert c["wet_potency_call"] == "strong"
    assert c["wet_strength_call"] == "strong"


def test_x2_xc50_kd_kinetic_below_limit_becomes_censored_upper_bound(tmp_path: Path):
    """Kinetic slow-off-rate `xc50_metric='KD'` must censor to `kd_nm_upper_bound` instead of vanishing."""
    tdir = tmp_path / "x2_censor"
    _one_pose(tdir, "a/pose.cif")
    _write_base(
        tdir / "a" / "assay_link.json",
        "pose",
        xc50_nm=25.0,
        xc50_metric="KD",
        kd_method="kinetic",
        k_off_status="below_limit",
        assay_status="PASS",
    )

    res = triage_folder(tdir)
    c = res["candidates"][0]
    fb = c["assay_feedback"]
    assert fb["kd_nm"] is None
    assert fb["kd_nm_upper_bound"] == 25.0
    assert fb["reported_kinetic_kd_nm"] == 25.0
    assert fb["censor_reason"] == "k_off below resolvable limit"
    assert fb["wet_strength_call"] == "strong_censored"
    assert c["wet_assessment_status"] == "assessed_censored"
    assert c["dry_wet_concordance"] in {"concordant_hit_censored", "wet_surprise_censored"}


def test_x2_xc50_kd_above_its_own_upper_bound_is_self_contradictory(tmp_path: Path):
    """`xc50_metric='KD'` above its own `kd_nm_upper_bound` must trigger the self-contradiction gate."""
    tdir = tmp_path / "x2_contradict"
    _one_pose(tdir, "a/pose.cif")
    _write_base(
        tdir / "a" / "assay_link.json",
        "pose",
        xc50_nm=180.0,
        xc50_metric="KD",
        kd_nm_upper_bound=50.0,
        assay_status="PASS",
    )

    res = triage_folder(tdir)
    c = res["candidates"][0]
    fb = c["assay_feedback"]
    assert fb["kd_nm"] is None
    assert fb["affinity_self_contradiction"] == ASSAY_AFFINITY_SELF_CONTRADICTORY
    assert ASSAY_AFFINITY_SELF_CONTRADICTORY in fb["qc_alarms"]
    assert c["wet_potency_call"] is None
    assert c["wet_strength_call"] == "unknown"
    assert c["dry_wet_concordance"] is None


# ---------------------------------------------------------------------------
# X3: `wet_strength_call` unified under B2 `WetPotencyPolicy`
# ---------------------------------------------------------------------------


def test_x3_wet_strength_call_aligns_with_wet_potency_policy_in_rows_and_csv(tmp_path: Path):
    """Same-row `wet_strength_call` / CSV `assay_wet_strength_call` must never contradict `wet_potency_call`."""
    tdir = tmp_path / "x3_policy"
    cases = {
        "raw_ic50": {"ic50_nm": 0.85, "assay_status": "PASS"},
        "cp_ic50": {"ic50_nm": 500.0, "substrate_conc_uM": 190.0, "km_uM": 10.0, "assay_status": "PASS"},
        "raw_ec50": {"ec50_nm": 0.85, "assay_status": "PASS"},
        "noncomp_ki": {"ki_nm": 0.85, "inhibition_mode": "non_competitive", "assay_status": "PASS"},
        "grey_kd": {"kd_nm": 300.0, "assay_status": "PASS"},
        "ci_cross_kd": {"kd_nm": 50.0, "ci_low_nm": 20.0, "ci_high_nm": 400.0, "assay_status": "PASS"},
        "ki_with_drift_kd": {"ki_nm": 0.85, "kd_nm": 12.0, "kd_method": "kinetic", "k_off_status": "drift", "assay_status": "PASS"},
    }
    assays = []
    for name, fields in cases.items():
        _one_pose(tdir, f"{name}.cif")
        assays.append({"candidate_id": name, **fields})
    (tdir / "assay_link.json").write_text(
        json.dumps({"schema": _BS_SCHEMA, "assays": assays}),
        encoding="utf-8",
    )

    res = triage_folder(tdir)
    rows = {c["name"]: c for c in res["candidates"]}
    crows = _csv_rows(res)

    # 1. Raw unconverted IC50 -> unknown
    assert rows["raw_ic50"]["wet_potency_call"] is None
    assert rows["raw_ic50"]["wet_strength_call"] == "unknown"
    assert crows["raw_ic50"]["assay_wet_strength_call"] == "unknown"

    # 2. Cheng-Prusoff converted IC50 (500 / (1 + 190/10) = 25 nM <= 100) -> strong
    assert rows["cp_ic50"]["wet_potency_call"] == "strong"
    assert rows["cp_ic50"]["wet_strength_call"] == "strong"
    assert crows["cp_ic50"]["assay_wet_strength_call"] == "strong"

    # 3. Unscoped EC50 and non-competitive Ki -> unknown
    assert rows["raw_ec50"]["wet_potency_call"] is None
    assert rows["raw_ec50"]["wet_strength_call"] == "unknown"
    assert rows["noncomp_ki"]["wet_potency_call"] is None
    assert rows["noncomp_ki"]["wet_strength_call"] == "unknown"

    # 4. Grey band & crossing CI -> unknown
    assert rows["grey_kd"]["wet_potency_call"] == "ambiguous"
    assert rows["grey_kd"]["wet_strength_call"] == "unknown"
    assert rows["ci_cross_kd"]["wet_potency_call"] == "ambiguous"
    assert rows["ci_cross_kd"]["wet_strength_call"] == "unknown"

    # 5. Valid Ki coexisting with drifting kinetic Kd -> strong (not clobbered by kinetic Kd failure)
    assert rows["ki_with_drift_kd"]["wet_potency_call"] == "strong"
    assert rows["ki_with_drift_kd"]["wet_strength_call"] == "strong"

    # 6. User-overridden threshold (1.0 nM -> soft zone ends at 10 nM, so 50 nM is weak)
    tdir_ov = tmp_path / "x3_override"
    _one_pose(tdir_ov, "p.cif")
    _write_base(tdir_ov / "assay_link.json", "p", kd_nm=50.0, assay_status="PASS")
    res_ov = triage_folder(tdir_ov, affinity_threshold_nm=1.0)
    r_ov = res_ov["candidates"][0]
    assert r_ov["wet_potency_call"] == "weak"
    assert r_ov["wet_strength_call"] == "weak"
    assert r_ov["assay_feedback"]["wet_strength_call"] == "weak"


# ---------------------------------------------------------------------------
# X4: `kd_nm_upper_bound` (and censored `kd_nm`) replicate intervals
# ---------------------------------------------------------------------------


def test_x4_kd_upper_bound_replicate_interval_crossing_threshold_withholds_call(tmp_path: Path):
    """Equal-strength `kd_nm_upper_bound` replicates [60, 115] crossing 100 nM must not call strong_censored."""
    tdir = tmp_path / "x4_ub_cross"
    _one_pose(tdir, "a/pose.cif")
    _write_overlay(tdir / "a" / "a_wetlab_overlay.json", "pose", kd_nm_upper_bound=60.0, assay_status="PASS")
    _write_base(tdir / "a" / "assay_link.json", "pose", kd_nm_upper_bound=115.0, assay_status="PASS")

    res = triage_folder(tdir)
    c = res["candidates"][0]
    fb = c["assay_feedback"]
    assert fb["replicate_n"] == 2
    assert fb["affinity_range_nm"] == [60.0, 115.0]
    assert c["wet_potency_call"] == "ambiguous"
    assert c["wet_assessment_status"] == "ambiguous_band"
    assert c["wet_strength_call"] == "unknown"
    assert c["dry_wet_concordance"] is None
    crow = _csv_rows(res)["pose"]
    assert crow["assay_kd_range_nm"] == "60.0-115.0"
    assert crow["assay_replicate_n"] == "2"
    assert crow["assay_wet_strength_call"] == "unknown"

    # Positive control: both upper bounds strictly below 100 nM -> strong_censored still works.
    tdir_ok = tmp_path / "x4_ub_below"
    _one_pose(tdir_ok, "a/pose.cif")
    _write_overlay(tdir_ok / "a" / "a_wetlab_overlay.json", "pose", kd_nm_upper_bound=20.0, assay_status="PASS")
    _write_base(tdir_ok / "a" / "assay_link.json", "pose", kd_nm_upper_bound=35.0, assay_status="PASS")
    res_ok = triage_folder(tdir_ok)
    c_ok = res_ok["candidates"][0]
    assert c_ok["assay_feedback"]["replicate_n"] == 2
    assert c_ok["assay_feedback"]["affinity_range_nm"] == [20.0, 35.0]
    assert c_ok["wet_potency_call"] == "strong"
    assert c_ok["wet_strength_call"] == "strong_censored"
    assert c_ok["dry_wet_concordance"] in {"concordant_hit_censored", "wet_surprise_censored"}

    # Kinetic below_limit replicates [60, 115] censored into kd_ub must also preserve the interval.
    tdir_kin = tmp_path / "x4_kin_cross"
    _one_pose(tdir_kin, "a/pose.cif")
    _write_overlay(
        tdir_kin / "a" / "a_wetlab_overlay.json",
        "pose",
        kd_nm=60.0,
        kd_method="kinetic",
        k_off_status="below_limit",
        assay_status="PASS",
    )
    _write_base(
        tdir_kin / "a" / "assay_link.json",
        "pose",
        kd_nm=115.0,
        kd_method="kinetic",
        k_off_status="below_limit",
        assay_status="PASS",
    )
    res_kin = triage_folder(tdir_kin)
    c_kin = res_kin["candidates"][0]
    assert c_kin["assay_feedback"]["affinity_range_nm"] == [60.0, 115.0]
    assert c_kin["wet_potency_call"] == "ambiguous"
    assert c_kin["wet_strength_call"] == "unknown"
    assert c_kin["dry_wet_concordance"] is None


def test_ic50_with_censored_kd_keeps_censor_reason_scoped_to_kd_metric(tmp_path: Path):
    """When `ic50_nm` is selected as `affinity_metric`, `censor_reason` must not claim IC50 is censored."""
    tdir = tmp_path / "ic50_koff_censor_reason"
    _one_pose(tdir, "a/pose.cif")
    _write_base(
        tdir / "a" / "assay_link.json",
        "pose",
        ic50_nm=0.85,
        kd_nm=25.0,
        kd_method="kinetic",
        k_off_status="below_limit",
        assay_status="PASS",
    )
    res = triage_folder(tdir)
    fb = res["candidates"][0]["assay_feedback"]
    assert fb["affinity_metric"] == "IC50"
    assert fb["affinity_censored"] is False
    assert fb["censor_reason"] is None
    assert fb["kd_nm_upper_bound"] == 25.0
