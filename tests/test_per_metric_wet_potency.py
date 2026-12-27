"""Regression: Kd / Ki / IC50 / EC50 are not interchangeable, and "cannot judge" is not a verdict.

Physical basis (independent protein-design review):
  * Kd / Ki are equilibrium constants and are directly comparable, so ONE declared numeric line acts
    on them -- and only on them.
  * IC50 is not a property of the molecule: it is a joint product of the molecule and the assay
    design. Under competitive inhibition `IC50 = Ki * (1 + [S]/Km)` (enzyme) or
    `IC50 = Ki * (1 + [L*]/Kd*)` (competition binding), and the bracket is set by the concentration
    the experimenter chose -- 1x to >100x in practice. One honest molecule can therefore report IC50
    values spanning two orders of magnitude, so NO fixed IC50 threshold can be correct. The fix is at
    the data layer: convert with the record's own context, or decline to judge.
  * EC50 has NO conversion to affinity at all (receptor reserve, signal amplification, intrinsic
    activity, permeability are each unknown), so it is permanently excluded from the affinity channel
    and never pooled into a dry-wet concordance rate.
  * A single hard cut is also wrong on its own terms: measured Kd repeats to only 2-3x across
    batches and labs, so 95 nM and 105 nM are indistinguishable. Calls use a band instead.
"""

from __future__ import annotations

import csv
import io
import json
import shutil
import warnings
from pathlib import Path

import pytest

import figmol.science.batch_triage
from figmol.science.batch_triage import (
    AFFINITY_THRESHOLD_DEFAULT_NM,
    AMBIGUOUS_BAND_FACTOR,
    AMBIGUOUS_BAND_FACTOR_DEFENSIBLE_FLOOR,
    ASSAY_FIELD_ALIASES,
    CHENG_PRUSOFF_DERIVATION,
    COMPETITIVE_MODE,
    FUNCTIONAL_METRICS,
    NOT_ASSESSED_STATUSES,
    OVERLAY_CORRECTABLE_FIELDS,
    OVERLAY_CORRECTABLE_IDENTITIES,
    OVERLAY_NON_CORRECTABLE_FIELDS,
    OVERLAY_PROTECTED_IDENTITIES,
    OVERLAY_STRICTEST_WINS_IDENTITIES,
    OVERLAY_UNIONED_IDENTITIES,
    WET_POTENCY_THRESHOLD_NM,
    Ec50Criterion,
    WetPotencyPolicy,
    _band_call,
    _classify_qc_value,
    _squash_key,
    _wet_potency_readout,
    canonical_assay_field,
    cheng_prusoff_ki_nm,
    classify_inhibition_mode,
    export_triage_csv,
    export_triage_policy_sidecar,
    triage_folder,
)

BENCH = Path(__file__).resolve().parents[1] / "benchmarks"

# A declared EC50 criterion always carries its scope; a bare number is rejected by design.
_EC50_CRITERION = {"value_nm": 10.0, "readout": "cAMP accumulation", "cell_system": "HEK293-GPCR"}

# One identical number, fed in under four different metric identities.
SHARED_VALUE_NM = 0.85

_CIFS = ("1M17.cif", "5O45.cif", "6M0J.cif", "1CWA.cif", "7C8V.cif")

# Conclusive dry-wet verdicts. Nothing non-judgeable may ever land in this column.
_CONCLUSIVE = {"concordant_hit", "dry_false_positive", "wet_surprise", "concordant_inactive"}


def _build_batch(tmp_path: Path, assays: list[dict], *, name: str = "batch") -> Path:
    """Materialize a folder of real structures sharing identical dry evidence plus an AssayLink sidecar."""
    tdir = tmp_path / name
    tdir.mkdir()
    for i, rec in enumerate(assays):
        cand_id = str(rec["candidate_id"])
        shutil.copy(BENCH / _CIFS[i % len(_CIFS)], tdir / f"{cand_id}.cif")
        # Identical dry-side evidence everywhere, so any divergence can only come from the wet side.
        (tdir / f"{cand_id}_metrics.json").write_text(
            json.dumps(
                {
                    "schema": "figdock.triage_sidecar.v1",
                    "vina_kcal_mol": -9.42,
                    "pb_valid": True,
                    "pb_status": "PASS",
                }
            ),
            encoding="utf-8",
        )
    (tdir / "assay_link.json").write_text(
        json.dumps({"schema": "assaylink.figmol_sidecar.v1", "assays": assays}), encoding="utf-8"
    )
    return tdir


def _rows_by_name(res: dict) -> dict[str, dict]:
    return {c["name"]: c for c in res["candidates"]}


def _csv_by_name(res: dict) -> dict[str, dict[str, str]]:
    return {r["name"]: r for r in csv.DictReader(io.StringIO(export_triage_csv(res)))}


# ---------------------------------------------------------------------------
# 1. One threshold, on comparable quantities only -- not a per-assay lookup table
# ---------------------------------------------------------------------------


def test_single_threshold_acts_only_on_equilibrium_constants():
    """There is one line, it has a name and a documented basis, and IC50/EC50 are not in the table."""
    assert set(WET_POTENCY_THRESHOLD_NM) == {"Kd", "Ki"}
    assert AFFINITY_THRESHOLD_DEFAULT_NM == 100.0
    pol = WetPotencyPolicy()
    assert pol.threshold_for("Kd") == (100.0, "default")
    assert pol.threshold_for("Ki") == (100.0, "default")
    # EC50 is ungated unless a project declares a criterion; IC50 is never gated directly at all.
    assert pol.threshold_for("EC50") == (None, "undeclared")
    assert pol.threshold_for("IC50") == (None, "undeclared")
    # The basis must be stated, not merely asserted to exist.
    assert pol.as_dict()["affinity_threshold_basis"]
    assert "lead-like" in pol.as_dict()["affinity_threshold_basis"]


def test_threshold_is_overridable_and_written_back(tmp_path: Path):
    """`threshold_nm` + `threshold_source` must reach every row and the result-level policy block."""
    assays = [{"candidate_id": "pose_kd", "kd_nm": 40.0, "assay_status": "PASS"}]

    default_res = triage_folder(_build_batch(tmp_path, assays, name="defaults"))
    row = _rows_by_name(default_res)["pose_kd"]
    assert row["wet_potency_threshold_nm"] == 100.0
    assert row["wet_potency_threshold_source"] == "default"
    assert row["wet_potency_call"] == "strong"
    assert default_res["wet_potency_policy"]["affinity_threshold_source"] == "default"

    # An antibody campaign declaring a sub-nanomolar line must flip the same 40 nM measurement.
    user_res = triage_folder(_build_batch(tmp_path, assays, name="override"), affinity_threshold_nm=1.0)
    urow = _rows_by_name(user_res)["pose_kd"]
    assert urow["wet_potency_threshold_nm"] == 1.0
    assert urow["wet_potency_threshold_source"] == "user"
    assert urow["wet_potency_call"] != "strong", "40 nM cannot still be 'strong' against a 1 nM line"
    assert user_res["wet_potency_policy"] == {
        **user_res["wet_potency_policy"],
        "affinity_threshold_nm": 1.0,
        "affinity_threshold_source": "user",
    }

    # And it must survive into the CSV, so any figure can state which line it used.
    crow = _csv_by_name(user_res)["pose_kd"]
    assert crow["wet_potency_threshold_nm"] == "1.0"
    assert crow["wet_potency_threshold_source"] == "user"


# ---------------------------------------------------------------------------
# 2. Grey band -- a single point cut is wrong independently of its value
# ---------------------------------------------------------------------------


def test_grey_band_replaces_the_single_hard_cut(tmp_path: Path):
    """<= line is strong, >= 10x line is weak, between is `ambiguous` -- never silently 'weak'."""
    assert AMBIGUOUS_BAND_FACTOR == 10.0
    assays = [
        {"candidate_id": "p_strong", "kd_nm": 50.0, "assay_status": "PASS"},
        {"candidate_id": "p_just_over", "kd_nm": 105.0, "assay_status": "PASS"},
        {"candidate_id": "p_mid", "kd_nm": 300.0, "assay_status": "PASS"},
        {"candidate_id": "p_weak", "kd_nm": 1500.0, "assay_status": "PASS"},
    ]
    rows = _rows_by_name(triage_folder(_build_batch(tmp_path, assays)))
    assert rows["p_strong"]["wet_potency_call"] == "strong"
    assert rows["p_weak"]["wet_potency_call"] == "weak"
    # 95 vs 105 nM is inside measurement noise: 105 must NOT be called weak.
    assert rows["p_just_over"]["wet_potency_call"] == "ambiguous"
    assert rows["p_mid"]["wet_potency_call"] == "ambiguous"
    for name in ("p_just_over", "p_mid"):
        assert rows[name]["wet_assessment_status"] == "ambiguous_band"
        # Ambiguity is not a conclusion, so it must not occupy the concordance column.
        assert rows[name]["dry_wet_concordance"] is None
        assert "not a meaningful distinction" in (rows[name]["wet_assessment_detail"] or "")
        assert rows[name]["wet_ambiguous_reason"] == "soft_zone"


# ---------------------------------------------------------------------------
# 3. Cheng-Prusoff: IC50 becomes judgeable when the record carries its own context
# ---------------------------------------------------------------------------


def test_cheng_prusoff_field_contract():
    """Both supported contexts convert; either one incomplete yields `None`, never a guess."""
    enzyme = cheng_prusoff_ki_nm({"ic50_nm": 8.5, "substrate_conc_uM": 90.0, "km_uM": 10.0})
    assert enzyme is not None
    assert enzyme["mode"] == "enzyme_inhibition"
    assert enzyme["shift_factor"] == 10.0
    assert abs(enzyme["ki_nm"] - 0.85) < 1e-9
    assert enzyme["derived_from"] == CHENG_PRUSOFF_DERIVATION

    binding = cheng_prusoff_ki_nm({"ic50_nm": 8.5, "tracer_conc_nM": 36.0, "tracer_kd_nM": 4.0})
    assert binding is not None
    assert binding["mode"] == "competition_binding"
    assert binding["shift_factor"] == 10.0
    assert abs(binding["ki_nm"] - 0.85) < 1e-9

    # Half a context is no context.
    assert cheng_prusoff_ki_nm({"ic50_nm": 8.5, "substrate_conc_uM": 90.0}) is None
    assert cheng_prusoff_ki_nm({"ic50_nm": 8.5, "km_uM": 10.0}) is None
    assert cheng_prusoff_ki_nm({"ic50_nm": 8.5, "tracer_conc_nM": 36.0}) is None
    assert cheng_prusoff_ki_nm({"ic50_nm": 8.5}) is None
    assert cheng_prusoff_ki_nm({"substrate_conc_uM": 90.0, "km_uM": 10.0}) is None
    # A zero or negative Km does not divide into anything meaningful -- and is REFUSED explicitly
    # rather than silently returning nothing, so the caller can say why no conversion happened.
    zero_km = cheng_prusoff_ki_nm({"ic50_nm": 8.5, "substrate_conc_uM": 90.0, "km_uM": 0.0})
    assert zero_km is not None and zero_km["refused"] is True
    assert zero_km["code"] == "implausible_context"


def test_ic50_with_context_is_converted_and_judged_without_faking_a_measured_ki(tmp_path: Path):
    """Conversion is tagged `IC50 via Cheng-Prusoff` and never written into the measured `ki_nm`."""
    assays = [
        {
            "candidate_id": "pose_enzyme",
            "ic50_nm": 8.5,
            "substrate_conc_uM": 90.0,
            "km_uM": 10.0,
            "assay_status": "PASS",
        },
        {
            "candidate_id": "pose_binding",
            "ic50_nm": 8.5,
            "tracer_conc_nM": 36.0,
            "tracer_kd_nM": 4.0,
            "assay_status": "PASS",
        },
        {"candidate_id": "pose_bare", "ic50_nm": 8.5, "assay_status": "PASS"},
    ]
    rows = _rows_by_name(triage_folder(_build_batch(tmp_path, assays)))

    for name in ("pose_enzyme", "pose_binding"):
        r = rows[name]
        assert r["wet_affinity_metric"] == "Ki"
        assert r["wet_affinity_reported_metric"] == "IC50", "the reported metric must survive"
        assert abs(r["wet_affinity_value_nm"] - 0.85) < 1e-9
        assert r["wet_affinity_reported_value_nm"] == 8.5
        assert r["wet_affinity_derived_from"] == CHENG_PRUSOFF_DERIVATION
        assert r["wet_potency_call"] == "strong"
        assert r["wet_assessment_status"] == "assessed"
        assert r["dry_wet_concordance"] in _CONCLUSIVE
        # The derived Ki must NOT masquerade as a measurement.
        assert r["assay_feedback"]["ki_nm"] is None
        assert r["assay_feedback"]["ic50_nm"] == 8.5
        assert "Cheng-Prusoff" in r["wet_affinity_label"]

    assert rows["pose_enzyme"]["wet_affinity_conversion"]["mode"] == "enzyme_inhibition"
    assert rows["pose_binding"]["wet_affinity_conversion"]["mode"] == "competition_binding"

    # Without context, "not assessed" stays -- but as a condition that can be satisfied, with the
    # exact fields to supply named in the detail text.
    bare = rows["pose_bare"]
    assert bare["wet_potency_call"] is None
    assert bare["wet_assessment_status"] == "context_incomplete"
    assert bare["dry_wet_concordance"] is None
    assert "substrate_conc_uM" in bare["wet_assessment_detail"]
    assert "tracer_kd_nM" in bare["wet_assessment_detail"]


def test_cheng_prusoff_context_round_trips_to_csv(tmp_path: Path):
    """The context that drove a conversion must be auditable from the export alone."""
    assays = [
        {
            "candidate_id": "pose_enzyme",
            "ic50_nm": 8.5,
            "substrate_conc_uM": 90.0,
            "km_uM": 10.0,
            "assay_status": "PASS",
        }
    ]
    row = _csv_by_name(triage_folder(_build_batch(tmp_path, assays)))["pose_enzyme"]
    assert row["assay_substrate_conc_uM"] == "90.0"
    assert row["assay_km_uM"] == "10.0"
    assert row["wet_affinity_derived_from"] == CHENG_PRUSOFF_DERIVATION
    assert row["wet_affinity_metric"] == "Ki"
    assert row["wet_affinity_reported_metric"] == "IC50"


# ---------------------------------------------------------------------------
# 4. EC50 is permanently separate
# ---------------------------------------------------------------------------


def test_ec50_never_enters_the_affinity_channel(tmp_path: Path):
    """No context, no override, nothing converts EC50 into an affinity call."""
    assert FUNCTIONAL_METRICS == ("EC50",)
    assays = [
        {
            "candidate_id": "pose_ec50_ctx",
            "ec50_nm": 0.85,
            # Even with a full Cheng-Prusoff context attached, EC50 must not be converted.
            "substrate_conc_uM": 90.0,
            "km_uM": 10.0,
            "assay_status": "PASS",
        }
    ]
    r = _rows_by_name(triage_folder(_build_batch(tmp_path, assays)))["pose_ec50_ctx"]
    assert r["wet_affinity_metric"] == "EC50"
    assert r["wet_affinity_derived_from"] is None
    assert r["wet_potency_call"] is None
    assert r["wet_assessment_status"] == "threshold_undeclared"
    assert r["dry_wet_concordance"] is None


def test_declared_functional_criterion_judges_ec50_in_its_own_channel(tmp_path: Path):
    """A declared EC50 gate yields a functional call that is structurally barred from concordance."""
    assays = [
        {"candidate_id": "pose_ec50", "ec50_nm": 0.85, "assay_status": "PASS"},
        {"candidate_id": "pose_kd", "kd_nm": 0.85, "assay_status": "PASS"},
    ]
    res = triage_folder(_build_batch(tmp_path, assays), ec50_criterion=_EC50_CRITERION)
    rows = _rows_by_name(res)
    ec50 = rows["pose_ec50"]
    assert ec50["functional_potency_call"] == "strong"
    assert ec50["wet_potency_call"] is None, "an EC50 call must never appear in the affinity column"
    assert ec50["wet_assessment_status"] == "assessed_functional"
    assert ec50["dry_wet_concordance"] is None, "EC50 must never be pooled into concordance"

    # The Kd row in the same batch is the only one in the concordance denominator.
    assert rows["pose_kd"]["dry_wet_concordance"] in _CONCLUSIVE
    summary = res["wet_assessment_summary"]
    assert summary["concordance_denominator"] == 1
    assert summary["functional_only_count"] == 1
    assert res["wet_potency_policy"]["functional_threshold_source"] == "user"


# ---------------------------------------------------------------------------
# 5. Censored Kd must not be frozen into a wrong call (coordinator finding #1)
# ---------------------------------------------------------------------------


def test_censored_kd_above_the_line_is_indeterminate_not_weak(tmp_path: Path):
    """`Kd <= 1000 nM` is equally consistent with 0.1 nM: neither `weak` nor `dry_false_positive`."""
    assays = [
        {"candidate_id": "pose_bound_hi", "kd_nm_upper_bound": 1000.0, "assay_status": "PASS"},
        {"candidate_id": "pose_bound_lo", "kd_nm_upper_bound": 0.8, "assay_status": "PASS"},
    ]
    res = triage_folder(_build_batch(tmp_path, assays))
    rows = _rows_by_name(res)

    hi = rows["pose_bound_hi"]
    assert hi["wet_potency_call"] == "indeterminate"
    assert hi["wet_potency_call"] != "weak"
    assert hi["dry_wet_concordance"] != "dry_false_positive"
    assert hi["dry_wet_concordance"] is None
    assert hi["wet_assessment_status"] == "censored_above_threshold"
    assert "far stronger" in hi["wet_assessment_detail"]

    # A bound BELOW the line is still sound, and stays in its own censored tier so upper bounds
    # never inflate the headline point-estimate concordance rate.
    lo = rows["pose_bound_lo"]
    assert lo["wet_potency_call"] == "strong"
    assert lo["dry_wet_concordance"] in {"concordant_hit_censored", "wet_surprise_censored"}
    assert lo["wet_assessment_status"] == "assessed_censored"
    assert res["wet_assessment_summary"]["censored_strong_count"] == 1
    assert res["wet_assessment_summary"]["concordance_denominator"] == 0

    # And the wrong call must not be frozen into the CSV either.
    crow = _csv_by_name(res)["pose_bound_hi"]
    assert crow["wet_potency_call"] == "indeterminate"
    assert crow["dry_wet_concordance"] == ""


# ---------------------------------------------------------------------------
# 6. Metric identity, labels and the backend/frontend selection contract
# ---------------------------------------------------------------------------


def test_same_number_under_different_metrics_yields_different_verdicts(tmp_path: Path):
    """0.85 nM as Kd is a hit call; 0.85 nM as IC50/EC50 must NOT produce an activity verdict."""
    assays = [
        {"candidate_id": "pose_kd", "kd_nm": SHARED_VALUE_NM, "assay_status": "PASS"},
        {"candidate_id": "pose_ki", "ki_nm": SHARED_VALUE_NM, "assay_status": "PASS"},
        {"candidate_id": "pose_ic50", "ic50_nm": SHARED_VALUE_NM, "assay_status": "PASS"},
        {"candidate_id": "pose_ec50", "ec50_nm": SHARED_VALUE_NM, "assay_status": "PASS"},
    ]
    rows = _rows_by_name(triage_folder(_build_batch(tmp_path, assays)))

    for name in ("pose_kd", "pose_ki"):
        assert rows[name]["wet_potency_call"] == "strong"
        assert rows[name]["dry_wet_concordance"] in _CONCLUSIVE

    for name in ("pose_ic50", "pose_ec50"):
        assert rows[name]["wet_potency_call"] is None
        assert rows[name]["dry_wet_concordance"] is None
        assert rows[name]["wet_assessment_status"] in NOT_ASSESSED_STATUSES

    assert rows["pose_kd"]["dry_wet_concordance"] != rows["pose_ec50"]["dry_wet_concordance"]
    assert rows["pose_ic50"]["wet_assessment_status"] == "context_incomplete"
    assert rows["pose_ec50"]["wet_assessment_status"] == "threshold_undeclared"

    # Values are still reported verbatim: declining to judge never suppresses the number.
    assert rows["pose_ic50"]["assay_feedback"]["ic50_nm"] == SHARED_VALUE_NM
    assert rows["pose_ec50"]["assay_feedback"]["ec50_nm"] == SHARED_VALUE_NM
    assert all(r["wet_affinity_value_nm"] == SHARED_VALUE_NM for r in rows.values())


def test_affinity_labels_always_carry_the_metric_name(tmp_path: Path):
    """A bare `0.85 nM` label is forbidden: every label must name its metric."""
    assays = [
        {"candidate_id": "pose_kd", "kd_nm": SHARED_VALUE_NM, "assay_status": "PASS"},
        {"candidate_id": "pose_ki", "ki_nm": SHARED_VALUE_NM, "assay_status": "PASS"},
        {"candidate_id": "pose_ic50", "ic50_nm": SHARED_VALUE_NM, "assay_status": "PASS"},
        {"candidate_id": "pose_ec50", "ec50_nm": SHARED_VALUE_NM, "assay_status": "PASS"},
    ]
    rows = _rows_by_name(triage_folder(_build_batch(tmp_path, assays)))
    expected = {
        "pose_kd": "Kd=0.85 nM",
        "pose_ki": "Ki=0.85 nM",
        "pose_ic50": "IC50=0.85 nM",
        "pose_ec50": "EC50=0.85 nM",
    }
    for name, label in expected.items():
        assert rows[name]["wet_affinity_label"] == label
        assert rows[name]["wet_affinity_reported_metric"] == label.split("=")[0]
    assert len({rows[n]["wet_affinity_label"] for n in expected}) == 4


def test_multi_metric_record_resolves_one_value_consistently(tmp_path: Path):
    """With both an IC50 and a censored Kd bound, metric and value must agree (coordinator finding #2).

    The frontend reads `wet_affinity_metric` / `wet_affinity_value_nm` straight off the row, so the
    backend must never emit an IC50 label beside a 1000 nM censored-Kd sort value.
    """
    assays = [
        {
            "candidate_id": "pose_mixed",
            "ic50_nm": 0.85,
            "kd_nm_upper_bound": 1000.0,
            "assay_status": "PASS",
        }
    ]
    res = triage_folder(_build_batch(tmp_path, assays))
    r = _rows_by_name(res)["pose_mixed"]
    assert r["wet_affinity_reported_metric"] == "IC50"
    assert r["wet_affinity_value_nm"] == 0.85, "the sort value must match the labelled metric"
    assert r["wet_affinity_label"] == "IC50=0.85 nM"
    assert r["wet_affinity_censored"] is False
    # Both numbers are still preserved; nothing is discarded.
    assert r["assay_feedback"]["ic50_nm"] == 0.85
    assert r["assay_feedback"]["kd_nm_upper_bound"] == 1000.0

    crow = _csv_by_name(res)["pose_mixed"]
    assert crow["wet_affinity_metric"] == "IC50"
    assert crow["wet_affinity_value_nm"] == "0.85"
    assert crow["assay_kd_upper_bound_nm"] == "1000.0"


def test_metric_identity_survives_ingest_to_csv_export(tmp_path: Path):
    """Metric name and value must be first-class CSV columns, not parsed out of a label string."""
    assays = [
        {"candidate_id": "pose_kd", "kd_nm": SHARED_VALUE_NM, "assay_status": "PASS"},
        {"candidate_id": "pose_ec50", "ec50_nm": SHARED_VALUE_NM, "assay_status": "PASS"},
    ]
    res = triage_folder(_build_batch(tmp_path, assays))
    rows = _csv_by_name(res)
    for col in (
        "assay_affinity_metric",
        "wet_affinity_metric",
        "wet_affinity_value_nm",
        "wet_affinity_label",
        "wet_potency_call",
        "wet_assessment_status",
        "wet_potency_threshold_source",
    ):
        assert col in rows["pose_kd"], f"CSV is missing metric-identity column {col}"
    assert rows["pose_kd"]["wet_affinity_metric"] == "Kd"
    assert rows["pose_ec50"]["wet_affinity_metric"] == "EC50"
    assert rows["pose_kd"]["wet_affinity_value_nm"] == "0.85"
    assert rows["pose_ec50"]["wet_affinity_value_nm"] == "0.85"
    assert rows["pose_kd"]["wet_potency_call"] == "strong"
    assert rows["pose_ec50"]["wet_potency_call"] == ""
    assert rows["pose_ec50"]["wet_assessment_status"] == "threshold_undeclared"
    assert rows["pose_kd"]["dry_wet_concordance"] != rows["pose_ec50"]["dry_wet_concordance"]


def test_assaylink_key_casing_variants_are_accepted(tmp_path: Path):
    """`ic50_nM` / `EC50_nM` / `Kd_nM` spellings must not silently drop the measurement."""
    assays = [
        {"candidate_id": "pose_a", "ic50_nM": 0.85, "assay_status": "PASS"},
        {"candidate_id": "pose_b", "Kd_nM": 0.85, "assay_status": "PASS"},
        {"candidate_id": "pose_c", "EC50_nM": 0.85, "assay_status": "PASS"},
    ]
    rows = _rows_by_name(triage_folder(_build_batch(tmp_path, assays)))
    assert rows["pose_a"]["assay_feedback"]["ic50_nm"] == 0.85
    assert rows["pose_a"]["wet_affinity_reported_metric"] == "IC50"
    assert rows["pose_b"]["assay_feedback"]["kd_nm"] == 0.85
    assert rows["pose_b"]["wet_potency_call"] == "strong"
    assert rows["pose_c"]["assay_feedback"]["ec50_nm"] == 0.85


def test_unknown_or_missing_xc50_metric_keeps_the_value_visible(tmp_path: Path):
    """A bad `xc50_metric` must raise an alarm without making the number vanish from the row."""
    assays = [
        {"candidate_id": "pose_bad", "xc50_nm": 0.85, "xc50_metric": "IC_50_TYPO", "assay_status": "PASS"},
        {"candidate_id": "pose_none", "xc50_nm": 0.85, "assay_status": "PASS"},
        {"candidate_id": "pose_ok", "xc50_nm": 0.85, "xc50_metric": "IC50", "assay_status": "PASS"},
    ]
    rows = _rows_by_name(triage_folder(_build_batch(tmp_path, assays)))

    # A recognized metric name routes the value into the right field.
    assert rows["pose_ok"]["assay_feedback"]["ic50_nm"] == 0.85
    assert rows["pose_ok"]["wet_affinity_reported_metric"] == "IC50"

    for name, alarm in (("pose_bad", "unknown_xc50_metric"), ("pose_none", "unspecified_xc50_metric")):
        af = rows[name]["assay_feedback"]
        assert any(alarm in a for a in af["qc_alarms"]), f"{name} must raise {alarm}"
        # An unroutable value must not be judged, and must not be presented as a verdict.
        assert rows[name]["wet_potency_call"] is None
        assert rows[name]["dry_wet_concordance"] in (None, "unpaired")


# ---------------------------------------------------------------------------
# 7. Dry evidence and denominator disclosure
# ---------------------------------------------------------------------------


def test_dry_strength_is_preserved_for_unassessable_candidates(tmp_path: Path):
    """A strong pose with only an IC50 must still expose its dry verdict (coordinator finding #4)."""
    assays = [{"candidate_id": "pose_ic50", "ic50_nm": 0.85, "assay_status": "PASS"}]
    res = triage_folder(_build_batch(tmp_path, assays))
    r = _rows_by_name(res)["pose_ic50"]
    assert r["dry_strong"] is True
    assert r["dry_strength_basis"] == "vina_kcal_mol"
    crow = _csv_by_name(res)["pose_ic50"]
    assert crow["dry_strong"] == "True"
    assert crow["dry_strength_basis"] == "vina_kcal_mol"


def test_assessment_summary_states_the_denominator(tmp_path: Path):
    """Without an explicit count, a concordance rate gets computed on a quietly shrunken set."""
    assays = [
        {"candidate_id": "pose_kd", "kd_nm": 0.85, "assay_status": "PASS"},
        {"candidate_id": "pose_ic50", "ic50_nm": 0.85, "assay_status": "PASS"},
        {"candidate_id": "pose_ec50", "ec50_nm": 0.85, "assay_status": "PASS"},
        {"candidate_id": "pose_amb", "kd_nm": 300.0, "assay_status": "PASS"},
    ]
    res = triage_folder(_build_batch(tmp_path, assays))
    summary = res["wet_assessment_summary"]
    assert summary["total_candidates"] == 4
    assert summary["concordance_denominator"] == 1, "only the 0.85 nM Kd is judgeable"
    assert summary["not_assessed_count"] == 3
    assert summary["by_status"]["context_incomplete"] == 1
    assert summary["by_status"]["threshold_undeclared"] == 1
    assert summary["by_status"]["ambiguous_band"] == 1
    assert "not assessed" in summary["disclosure"]
    assert "n=1" in summary["disclosure"]
    # The naive denominator must be discoverable as wrong.
    assert summary["concordance_denominator"] != summary["total_candidates"]


# ---------------------------------------------------------------------------
# 8. Unit contract of the resolver
# ---------------------------------------------------------------------------


def test_wet_potency_readout_unit_contract():
    """Direct contract: band edges, conversion tagging, censoring and the undeclared EC50 path."""
    strong = _wet_potency_readout({"affinity_metric": "Kd", "kd_nm": 0.85})
    assert strong is not None
    assert strong["call"] == "strong" and strong["status"] == "assessed"
    assert strong["label"] == "Kd=0.85 nM" and strong["threshold_nm"] == 100.0
    assert strong["threshold_source"] == "default" and strong["derived_from"] is None

    # Exactly on the line is strong; one step past it is ambiguous, not weak.
    assert _wet_potency_readout({"affinity_metric": "Kd", "kd_nm": 100.0})["call"] == "strong"
    assert _wet_potency_readout({"affinity_metric": "Kd", "kd_nm": 100.1})["call"] == "ambiguous"
    # Exactly at 10x the line is weak.
    assert _wet_potency_readout({"affinity_metric": "Kd", "kd_nm": 1000.0})["call"] == "weak"
    assert _wet_potency_readout({"affinity_metric": "Kd", "kd_nm": 999.0})["call"] == "ambiguous"

    censored = _wet_potency_readout(
        {"affinity_metric": "Kd", "affinity_censored": True, "kd_nm_upper_bound": 1000.0}
    )
    assert censored is not None
    assert censored["call"] == "indeterminate"
    assert censored["status"] == "censored_above_threshold"
    assert censored["label"] == "Kd<=1000 nM"

    ec50 = _wet_potency_readout({"affinity_metric": "EC50", "ec50_nm": 0.85})
    assert ec50 is not None
    assert ec50["call"] is None and ec50["status"] == "threshold_undeclared"
    assert ec50["is_functional"] is True and ec50["threshold_nm"] is None

    ec50_declared = _wet_potency_readout(
        {"affinity_metric": "EC50", "ec50_nm": 0.85},
        WetPotencyPolicy.resolve(ec50_criterion=_EC50_CRITERION),
    )
    assert ec50_declared is not None
    assert ec50_declared["call"] == "strong"
    assert ec50_declared["status"] == "assessed_functional", "must never be plain `assessed`"
    assert ec50_declared["threshold_source"] == "user"

    assert _wet_potency_readout(None) is None
    assert _wet_potency_readout({"affinity_metric": None, "tm_c": 66.4}) is None


def test_policy_rejects_nonsensical_overrides():
    """A non-positive threshold or a sub-unit band factor is a configuration error, not a silent default."""
    for bad in (0.0, -5.0):
        try:
            WetPotencyPolicy.resolve(affinity_threshold_nm=bad)
        except ValueError:
            pass
        else:
            raise AssertionError(f"affinity_threshold_nm={bad} must be rejected")
    try:
        WetPotencyPolicy.resolve(ambiguous_band_factor=0.5)
    except ValueError:
        pass
    else:
        raise AssertionError("ambiguous_band_factor < 1 must be rejected")


# ---------------------------------------------------------------------------
# 9. Kd/Ki share one line; the Ki gate is the inhibition MODE, not a number
# ---------------------------------------------------------------------------


def test_ki_shares_the_kd_line_and_the_config_slot_stays_empty():
    """For a competitive inhibitor, Ki IS the Kd of the inhibitor-target complex -- same number.

    Giving Ki a different threshold would assert that "strong binding" means something different for
    Ki than for Kd, which is false. What differs is the error budget, and that lives in the
    ambiguous band and in the direct/derived concordance split, never in the threshold.
    """
    pol = WetPotencyPolicy()
    assert pol.threshold_for("Ki") == pol.threshold_for("Kd")
    # The configuration slot exists so the question stays answered, and its emptiness IS the answer.
    assert pol.ki_threshold_nm is None
    d = pol.as_dict()
    assert d["ki_threshold_nm"] is None
    assert "same thermodynamic quantity" in d["ki_threshold_note"]
    assert "inhibition mode" in d["ki_threshold_note"]
    # Overriding the one line moves Kd and Ki together, which is the point.
    user = WetPotencyPolicy.resolve(affinity_threshold_nm=1.0)
    assert user.threshold_for("Ki") == user.threshold_for("Kd") == (1.0, "user")


def test_inhibition_mode_classification():
    """Unreported is `(None, True)`; an unrecognized token is reported-but-unverifiable."""
    for tok in ("competitive", "Competitive", "ATP-competitive", "substrate competitive"):
        assert classify_inhibition_mode(tok) == (COMPETITIVE_MODE, True)
    assert classify_inhibition_mode("non-competitive") == ("non_competitive", True)
    assert classify_inhibition_mode("noncompetitive") == ("non_competitive", True)
    assert classify_inhibition_mode("uncompetitive") == ("uncompetitive", True)
    assert classify_inhibition_mode("mixed") == ("mixed", True)
    assert classify_inhibition_mode(None) == (None, True)
    assert classify_inhibition_mode("  ") == (None, True)
    # Reported but unverifiable is NOT the same as unreported and must not be assumed away.
    mode, recognized = classify_inhibition_mode("partially_noncomp_ish")
    assert recognized is False and mode == "partially_noncomp_ish"


def test_inhibition_mode_gate_three_branches(tmp_path: Path):
    """competitive -> admitted; non/un/mixed -> refused; unreported -> admitted but flagged."""
    assays = [
        {"candidate_id": "ki_comp", "ki_nm": 0.85, "inhibition_mode": "competitive", "assay_status": "PASS"},
        {"candidate_id": "ki_noncomp", "ki_nm": 0.85, "inhibition_mode": "non-competitive", "assay_status": "PASS"},
        {"candidate_id": "ki_uncomp", "ki_nm": 0.85, "inhibition_mode": "uncompetitive", "assay_status": "PASS"},
        {"candidate_id": "ki_mixed", "ki_nm": 0.85, "inhibition_mode": "mixed", "assay_status": "PASS"},
        {"candidate_id": "ki_silent", "ki_nm": 0.85, "assay_status": "PASS"},
    ]
    res = triage_folder(_build_batch(tmp_path, assays))
    rows = _rows_by_name(res)

    # Branch 1: declared competitive -> normal admission to the affinity channel.
    comp = rows["ki_comp"]
    assert comp["wet_potency_call"] == "strong"
    assert comp["wet_assessment_status"] == "assessed"
    assert comp["wet_inhibition_mode"] == "competitive"
    assert comp["wet_assumed_competitive"] is False
    assert comp["dry_wet_concordance"] in _CONCLUSIVE

    # Branch 2: the quoted Ki may be Ki'/alpha*Ki for the ES complex -- refused outright.
    for name in ("ki_noncomp", "ki_uncomp", "ki_mixed"):
        r = rows[name]
        assert r["wet_potency_call"] is None, f"{name} must not reach the affinity channel"
        assert r["wet_assessment_status"] == "inhibition_mode_not_comparable"
        assert r["dry_wet_concordance"] is None
        assert "ES complex" in r["wet_assessment_detail"]

    # Branch 3: unreported -> treated as competitive, but separately peelable.
    silent = rows["ki_silent"]
    assert silent["wet_potency_call"] == "strong"
    assert silent["wet_assumed_competitive"] is True
    assert silent["wet_inhibition_mode"] == "competitive"
    assert res["wet_assessment_summary"]["assumed_competitive_count"] == 1
    assert res["wet_assessment_summary"]["mode_blocked_count"] == 3

    # Kd carries no inhibition mode and is unaffected by the gate.
    kd_res = triage_folder(_build_batch(tmp_path, [{"candidate_id": "kd", "kd_nm": 0.85, "assay_status": "PASS"}], name="kd_only"))
    kd_row = _rows_by_name(kd_res)["kd"]
    assert kd_row["wet_potency_call"] == "strong" and kd_row["wet_assumed_competitive"] is False


def test_inhibition_mode_gate_applies_to_derived_ki(tmp_path: Path):
    """Cheng-Prusoff assumes competition, so the gate must apply to a derived Ki too."""
    assays = [
        {
            "candidate_id": "derived_noncomp",
            "ic50_nm": 8.5,
            "substrate_conc_uM": 90.0,
            "km_uM": 10.0,
            "inhibition_mode": "non-competitive",
            "assay_status": "PASS",
        }
    ]
    r = _rows_by_name(triage_folder(_build_batch(tmp_path, assays)))["derived_noncomp"]
    assert r["wet_assessment_status"] == "inhibition_mode_not_comparable"
    assert r["wet_potency_call"] is None


# ---------------------------------------------------------------------------
# 10. EC50 criterion must carry its scope; no defaults and no "soft defaults"
# ---------------------------------------------------------------------------


def test_ec50_criterion_requires_scope():
    """A bare number is rejected: a criterion only means something with its readout and cell system."""
    crit = Ec50Criterion.parse(_EC50_CRITERION)
    assert crit is not None
    assert crit.value_nm == 10.0 and crit.readout == "cAMP accumulation"
    assert "cAMP accumulation" in crit.scope_label() and "HEK293-GPCR" in crit.scope_label()
    assert Ec50Criterion.parse(None) is None

    # The whole round started because an unsourced `100` was inherited across three releases.
    # Accepting a bare number here would manufacture the next inherited constant.
    for bare in (10.0, 50, 0.85):
        try:
            Ec50Criterion.parse(bare)
        except ValueError as exc:
            assert "declare its scope" in str(exc)
        else:
            raise AssertionError(f"a bare {bare!r} must be rejected")

    for partial in (
        {"value_nm": 10.0},
        {"value_nm": 10.0, "readout": "cAMP"},
        {"value_nm": 10.0, "cell_system": "HEK293"},
        {"readout": "cAMP", "cell_system": "HEK293"},
        {"value_nm": 0, "readout": "cAMP", "cell_system": "HEK293"},
        {"value_nm": 10.0, "readout": "  ", "cell_system": "HEK293"},
    ):
        try:
            Ec50Criterion.parse(partial)
        except ValueError as exc:
            assert "missing required scope field" in str(exc)
        else:
            raise AssertionError(f"{partial!r} must be rejected")


def test_ec50_criterion_scope_reaches_the_output(tmp_path: Path):
    """The declared scope must travel to the policy block and into the row's detail text."""
    assays = [{"candidate_id": "pose_ec50", "ec50_nm": 0.85, "assay_status": "PASS"}]
    res = triage_folder(_build_batch(tmp_path, assays), ec50_criterion=_EC50_CRITERION)
    assert res["wet_potency_policy"]["ec50_criterion"] == _EC50_CRITERION
    detail = _rows_by_name(res)["pose_ec50"]["wet_assessment_detail"]
    assert "cAMP accumulation" in detail and "HEK293-GPCR" in detail


def test_no_soft_default_for_ec50_at_any_magnitude(tmp_path: Path):
    """No undeclared criterion may sneak back in as a hedge like "probably inactive above 10 uM"."""
    assays = [
        {"candidate_id": "ec50_tiny", "ec50_nm": 0.001, "assay_status": "PASS"},
        {"candidate_id": "ec50_huge", "ec50_nm": 50_000.0, "assay_status": "PASS"},
    ]
    rows = _rows_by_name(triage_folder(_build_batch(tmp_path, assays)))
    for name in ("ec50_tiny", "ec50_huge"):
        r = rows[name]
        assert r["wet_potency_call"] is None
        assert r["functional_potency_call"] is None
        assert r["wet_assessment_status"] == "threshold_undeclared"
        text = (r["wet_assessment_detail"] or "").lower()
        for hedge in ("probably", "likely", "presumed", "inactive"):
            assert hedge not in text, f"{name} detail must not hedge a verdict: {text!r}"


# ---------------------------------------------------------------------------
# 11. Ambiguous band is a UNION, not a fallback
# ---------------------------------------------------------------------------


def test_band_union_rule_and_boundaries():
    """`ambiguous` iff the reported interval crosses the threshold OR the value is in the soft zone."""
    # Soft zone alone.
    assert _band_call(50.0, 100.0, 10.0) == ("strong", None)
    assert _band_call(100.0, 100.0, 10.0) == ("strong", None)
    assert _band_call(100.1, 100.0, 10.0) == ("ambiguous", "soft_zone")
    assert _band_call(999.0, 100.0, 10.0) == ("ambiguous", "soft_zone")
    assert _band_call(1000.0, 100.0, 10.0) == ("weak", None)

    # Reported interval alone: a value well below the line whose interval still straddles it.
    assert _band_call(50.0, 100.0, 10.0, (20.0, 400.0)) == ("ambiguous", "reported_ci_crosses_threshold")
    # And a value well above the soft zone whose interval straddles the line.
    assert _band_call(5000.0, 100.0, 10.0, (80.0, 9000.0)) == ("ambiguous", "reported_ci_crosses_threshold")
    # A tight interval that does not cross leaves the soft-zone answer untouched.
    assert _band_call(50.0, 100.0, 10.0, (45.0, 55.0)) == ("strong", None)
    assert _band_call(5000.0, 100.0, 10.0, (4800.0, 5200.0)) == ("weak", None)
    # Both arms firing is reported as such.
    assert _band_call(300.0, 100.0, 10.0, (90.0, 500.0)) == ("ambiguous", "ci_and_soft_zone")


def test_band_union_removes_the_perverse_incentive():
    """Reporting an interval may only ever WIDEN the ambiguous zone, never narrow it.

    A fallback rule ("interval if present, else the soft zone") would hand labs that report no error
    the wider band and penalise labs that report error carefully -- the sloppier the report, the
    harder it becomes to call a candidate weak. That inversion must not exist.
    """
    for value in (0.5, 50.0, 100.0, 300.0, 999.0, 1000.0, 5000.0):
        no_ci, _ = _band_call(value, 100.0, 10.0)
        for interval in ((value * 0.5, value * 2.0), (value * 0.99, value * 1.01), (1.0, 1e6)):
            with_ci, _ = _band_call(value, 100.0, 10.0, interval)
            if no_ci == "ambiguous":
                assert with_ci == "ambiguous", (
                    f"reporting an interval must never rescue {value} nM out of the ambiguous band"
                )
            if with_ci != "ambiguous":
                assert with_ci == no_ci, "a non-crossing interval must not change a decisive call"


def test_reported_interval_flows_from_the_sidecar_to_the_call(tmp_path: Path):
    """A lab that reports a straddling interval gets `ambiguous` even at a nominally strong value."""
    assays = [
        {"candidate_id": "kd_tight", "kd_nm": 50.0, "ci_low_nm": 45.0, "ci_high_nm": 55.0, "assay_status": "PASS"},
        {"candidate_id": "kd_wide", "kd_nm": 50.0, "ci_low_nm": 20.0, "ci_high_nm": 400.0, "assay_status": "PASS"},
        {"candidate_id": "kd_none", "kd_nm": 50.0, "assay_status": "PASS"},
    ]
    rows = _rows_by_name(triage_folder(_build_batch(tmp_path, assays)))
    assert rows["kd_tight"]["wet_potency_call"] == "strong"
    assert rows["kd_none"]["wet_potency_call"] == "strong"
    wide = rows["kd_wide"]
    assert wide["wet_potency_call"] == "ambiguous"
    assert wide["wet_ambiguous_reason"] == "reported_ci_crosses_threshold"
    assert wide["wet_affinity_ci_low_nm"] == 20.0 and wide["wet_affinity_ci_high_nm"] == 400.0
    assert "crosses" in wide["wet_assessment_detail"]


def test_band_factor_is_named_overridable_and_written_back(tmp_path: Path):
    """The soft-zone width gets the same treatment as the threshold: named, overridable, echoed."""
    assert AMBIGUOUS_BAND_FACTOR == 10.0
    assert AMBIGUOUS_BAND_FACTOR_DEFENSIBLE_FLOOR == 3.0
    assays = [{"candidate_id": "kd_mid", "kd_nm": 500.0, "assay_status": "PASS"}]
    default_res = triage_folder(_build_batch(tmp_path, assays, name="band_default"))
    assert _rows_by_name(default_res)["kd_mid"]["wet_potency_call"] == "ambiguous"
    assert default_res["wet_potency_policy"]["ambiguous_band_source"] == "default"
    assert default_res["wet_potency_policy"]["ambiguous_band_defensible_floor"] == 3.0

    # At the defensible 3x floor, 500 nM is past 300 nM and becomes decisively weak.
    tight = triage_folder(_build_batch(tmp_path, assays, name="band_floor"), ambiguous_band_factor=3.0)
    assert _rows_by_name(tight)["kd_mid"]["wet_potency_call"] == "weak"
    assert tight["wet_potency_policy"]["ambiguous_band_factor"] == 3.0
    assert tight["wet_potency_policy"]["ambiguous_band_source"] == "user"
    assert "union" in tight["wet_potency_policy"]["ambiguous_band_rule"]


# ---------------------------------------------------------------------------
# 12. Derived Ki is counted at its own tier, never silently pooled
# ---------------------------------------------------------------------------


def test_concordance_reported_at_two_evidence_tiers(tmp_path: Path):
    """Headline = direct Kd/Ki only; derived Ki is secondary, and both carry their own n."""
    assays = [
        {"candidate_id": "direct_kd", "kd_nm": 0.85, "assay_status": "PASS"},
        {"candidate_id": "direct_ki", "ki_nm": 0.85, "inhibition_mode": "competitive", "assay_status": "PASS"},
        {
            "candidate_id": "derived_a",
            "ic50_nm": 8.5,
            "substrate_conc_uM": 90.0,
            "km_uM": 10.0,
            "inhibition_mode": "competitive",
            "assay_status": "PASS",
        },
        {
            "candidate_id": "derived_b",
            "ic50_nm": 8.5,
            "tracer_conc_nM": 36.0,
            "tracer_kd_nM": 4.0,
            "assay_status": "PASS",
        },
    ]
    res = triage_folder(_build_batch(tmp_path, assays))
    rows = _rows_by_name(res)
    summary = res["wet_assessment_summary"]

    assert rows["direct_kd"]["wet_affinity_is_derived"] is False
    assert rows["derived_a"]["wet_affinity_is_derived"] is True
    # The measured field stays empty -- that design is what makes tiered counting possible.
    assert rows["derived_a"]["assay_feedback"]["ki_nm"] is None

    direct = summary["concordance_rate_direct"]
    including = summary["concordance_rate_including_derived"]
    assert direct["n"] == 2, "only the two directly measured rows belong to the headline claim"
    assert including["n"] == 4
    assert direct["n"] != including["n"], "the two tiers must not be the same denominator"
    assert summary["direct_count"] == 2 and summary["derived_count"] == 2
    assert summary["headline_rate_key"] == "concordance_rate_direct"
    # `derived_b` reported no inhibition mode, so it is separately peelable.
    assert summary["assumed_competitive_count"] == 1
    assert rows["derived_b"]["wet_assumed_competitive"] is True
    assert "state the split" in summary["disclosure"]
    assert f"n={direct['n']}" in summary["disclosure"]


def test_derived_rows_keep_their_conversion_inputs_auditable(tmp_path: Path):
    """[S], Km, tracer and tracer Kd must survive to the export so the conversion can be re-checked."""
    assays = [
        {
            "candidate_id": "derived",
            "ic50_nm": 8.5,
            "substrate_conc_uM": 90.0,
            "km_uM": 10.0,
            "inhibition_mode": "competitive",
            "assay_status": "PASS",
        }
    ]
    res = triage_folder(_build_batch(tmp_path, assays))
    row = _csv_by_name(res)["derived"]
    assert row["wet_affinity_is_derived"] == "True"
    assert row["assay_substrate_conc_uM"] == "90.0" and row["assay_km_uM"] == "10.0"
    assert row["assay_inhibition_mode"] == "competitive"
    assert row["wet_affinity_derived_from"] == CHENG_PRUSOFF_DERIVATION
    conv = _rows_by_name(res)["derived"]["wet_affinity_conversion"]
    assert conv["context"] == {"substrate_conc_uM": 90.0, "km_uM": 10.0}
    assert conv["shift_factor"] == 10.0


# ---------------------------------------------------------------------------
# 13. Conversion sanity: absurd context, conflicting context
# ---------------------------------------------------------------------------


def test_implausible_conversion_context_is_refused_not_computed(tmp_path: Path):
    """`Km=1e-9` used to yield `Ki=1.25e-8 nM` and sail through as `strong`. It must not convert."""
    assays = [
        {
            "candidate_id": "absurd_km",
            "ic50_nm": 8.5,
            "substrate_conc_uM": 90.0,
            "km_uM": 1e-9,
            "assay_status": "PASS",
        },
        {
            "candidate_id": "absurd_tracer",
            "ic50_nm": 8.5,
            "tracer_conc_nM": 1e12,
            "tracer_kd_nM": 4.0,
            "assay_status": "PASS",
        },
    ]
    res = triage_folder(_build_batch(tmp_path, assays))
    rows = _rows_by_name(res)
    for name in ("absurd_km", "absurd_tracer"):
        r = rows[name]
        assert r["wet_potency_call"] is None, f"{name} must not produce a verdict"
        assert r["wet_affinity_is_derived"] is False
        assert r["wet_assessment_status"] == "implausible_context"
        assert r["dry_wet_concordance"] is None
        assert "implausibl" in (r["wet_assessment_detail"] or "")
        # The advice must NOT be "add [S] and Km" -- those fields are present but untrustworthy.
        assert "Add [S] and Km" not in (r["wet_assessment_detail"] or "")
    assert res["wet_assessment_summary"]["concordance_rate_direct"]["n"] == 0
    assert _csv_by_name(res)["absurd_km"]["wet_conversion_refusal_code"] == "implausible_context"


def test_conflicting_conversion_contexts_are_never_resolved_silently(tmp_path: Path):
    """Carrying both contexts is itself evidence of a data problem; a human must decide."""
    assays = [
        {
            "candidate_id": "both_ctx",
            "ic50_nm": 8.5,
            "substrate_conc_uM": 90.0,
            "km_uM": 10.0,
            "tracer_conc_nM": 36.0,
            "tracer_kd_nM": 4.0,
            "assay_status": "PASS",
        }
    ]
    res = triage_folder(_build_batch(tmp_path, assays))
    r = _rows_by_name(res)["both_ctx"]
    assert r["wet_potency_call"] is None
    assert r["wet_assessment_status"] == "conversion_context_conflict"
    assert r["wet_affinity_is_derived"] is False
    detail = r["wet_assessment_detail"]
    # Both candidate answers must be stated so the discrepancy is visible.
    assert "Enzyme inhibition would give" in detail and "competition binding would give" in detail
    refusal = r["wet_conversion_refusal"]
    assert refusal["candidates"]["enzyme_inhibition"]["shift_factor"] == 10.0
    assert refusal["candidates"]["competition_binding"]["shift_factor"] == 10.0


# ---------------------------------------------------------------------------
# 14. A failed override must never be recorded as `default`
# ---------------------------------------------------------------------------


def test_invalid_override_values_are_rejected_not_swallowed(tmp_path: Path):
    """`nan` / `"abc"` / `""` must raise; silently claiming `source="default"` hides the failure."""
    for bad in (float("nan"), "abc", "", float("inf")):
        for kwargs in ({"affinity_threshold_nm": bad}, {"ambiguous_band_factor": bad}):
            try:
                WetPotencyPolicy.resolve(**kwargs)
            except ValueError as exc:
                assert "not a finite number" in str(exc)
                assert "omit" in str(exc), "the message must say how to ask for the default"
            else:
                raise AssertionError(f"{kwargs!r} must be rejected, not silently defaulted")

    # Zero is a different error (supplied, finite, but out of range) and must also not default.
    for kwargs, frag in (
        ({"affinity_threshold_nm": 0}, "must be > 0"),
        ({"ambiguous_band_factor": 0}, "must be > 1"),
    ):
        try:
            WetPotencyPolicy.resolve(**kwargs)
        except ValueError as exc:
            assert frag in str(exc)
        else:
            raise AssertionError(f"{kwargs!r} must be rejected")

    # And the whole scan must fail rather than silently producing default-labelled output.
    assays = [{"candidate_id": "pose", "kd_nm": 0.85, "assay_status": "PASS"}]
    folder = _build_batch(tmp_path, assays, name="bad_override")
    try:
        triage_folder(folder, affinity_threshold_nm=float("nan"))
    except ValueError:
        pass
    else:
        raise AssertionError("triage_folder must propagate an invalid override")


# ---------------------------------------------------------------------------
# 15. API surfaces must return what their docs promise
# ---------------------------------------------------------------------------


def test_all_three_api_surfaces_return_the_documented_policy_blocks(tmp_path: Path):
    """The MCP tool dropped both blocks while its docstring claimed to echo them back.

    Documentation that does not match behaviour is itself the defect, so this checks the native
    call, the REST endpoint and the MCP transport agree on the promised field set.
    """
    import asyncio

    from fastapi.testclient import TestClient

    from figmol.mcp_server.server import build_mcp_server
    from figmol.server.app import create_app

    promised = ("wet_potency_policy", "wet_assessment_summary")
    assays = [{"candidate_id": "pose", "kd_nm": 0.85, "assay_status": "PASS"}]
    folder = _build_batch(tmp_path, assays, name="mcp_batch")

    native = triage_folder(folder)
    for key in promised:
        assert key in native, f"triage_folder must return {key}"

    app = create_app()
    client = TestClient(app)
    hdr = {"X-FigMOL-Token": app.state.session_token}
    rest = client.post("/api/batch/triage", json={"folder": str(folder)}, headers=hdr).json()
    for key in promised:
        assert key in rest, f"REST /api/batch/triage must return {key}"

    mcp = build_mcp_server()
    result = asyncio.run(mcp.call_tool("triage_folder", {"folder": str(folder)}))
    payload = json.loads(result.content[0].text)
    for key in promised:
        assert key in payload, f"MCP triage_folder must return {key}, as its docstring promises"

    for source in (native, rest, payload):
        assert source["wet_potency_policy"]["affinity_threshold_nm"] == 100.0
        assert source["wet_potency_policy"]["ki_threshold_nm"] is None
        assert source["wet_assessment_summary"]["headline_rate_key"] == "concordance_rate_direct"


def test_rest_and_mcp_reject_invalid_overrides(tmp_path: Path):
    """A zero or unparseable override must fail loudly on every surface, never default silently."""
    import asyncio

    from fastapi.testclient import TestClient

    from figmol.mcp_server.server import build_mcp_server
    from figmol.server.app import create_app

    assays = [{"candidate_id": "pose", "kd_nm": 0.85, "assay_status": "PASS"}]
    folder = _build_batch(tmp_path, assays, name="bad_override_api")

    app = create_app()
    client = TestClient(app)
    hdr = {"X-FigMOL-Token": app.state.session_token}
    resp = client.post(
        "/api/batch/triage",
        json={"folder": str(folder), "affinity_threshold_nm": 0},
        headers=hdr,
    )
    assert resp.status_code == 400
    assert "must be > 0" in resp.json()["detail"]

    # MCP surfaces the rejection as a tool error rather than returning default-labelled output.
    mcp = build_mcp_server()
    try:
        asyncio.run(mcp.call_tool("triage_folder", {"folder": str(folder), "affinity_threshold_nm": 0}))
    except Exception as exc:  # noqa: BLE001 - the transport wraps the ValueError
        chain = []
        cur: BaseException | None = exc
        while cur is not None:
            chain.append(str(cur))
            cur = cur.__cause__ or cur.__context__
        assert any("must be > 0" in c for c in chain), chain
    else:
        raise AssertionError("MCP must reject a zero threshold, not silently fall back to the default")

    # A bare EC50 number is rejected the same way, with advice on what to pass instead.
    bare = client.post(
        "/api/batch/triage",
        json={"folder": str(folder), "ec50_criterion": 50},
        headers=hdr,
    )
    assert bare.status_code in (400, 422)


# ---------------------------------------------------------------------------
# 16. A QC FAIL must never leave a strength verdict behind (round-4 finding 1)
# ---------------------------------------------------------------------------


def _build_batch_with_overlays(
    tmp_path: Path, assays: list[dict], overlays: dict[str, dict], *, name: str = "ov_batch"
) -> Path:
    """Same as `_build_batch` plus per-candidate `*_wetlab_overlay.json` correction layers."""
    tdir = _build_batch(tmp_path, assays, name=name)
    for cand_id, fields in overlays.items():
        (tdir / f"{cand_id}_wetlab_overlay.json").write_text(
            json.dumps(
                {
                    "schema": "assaylink.figmol_wetlab_overlay.v1",
                    "assays": [{"candidate_id": cand_id, **fields}],
                }
            ),
            encoding="utf-8",
        )
    return tdir


def test_every_qc_failure_route_suppresses_the_strength_call(tmp_path: Path):
    """A QC FAIL arriving by ANY route must clear the call, not just `fdr_pass=False`.

    `assay_status=FAIL` used to leave `wet_potency_call="strong"` in both the row and the CSV, with
    only `wet_assessment_status` disclosing that the row had been gated -- a QC failure leaking into
    a strength verdict carried in a different field. The gate is now keyed on the single resolved
    `qc_pass` verdict, so every route is covered by one predicate.
    """
    assays = [
        {"candidate_id": "by_status", "kd_nm": 0.85, "assay_status": "FAIL"},
        {"candidate_id": "by_reject", "kd_nm": 0.85, "assay_status": "REJECT"},
        {"candidate_id": "by_overall_qc", "kd_nm": 0.85, "overall_qc": "FAIL"},
        {"candidate_id": "by_fdr", "kd_nm": 0.85, "fdr_pass": False},
        {"candidate_id": "clean", "kd_nm": 0.85, "assay_status": "PASS"},
    ]
    res = triage_folder(_build_batch(tmp_path, assays))
    rows = _rows_by_name(res)
    csv_rows = _csv_by_name(res)

    for name in ("by_status", "by_reject", "by_overall_qc", "by_fdr"):
        r = rows[name]
        assert r["wet_potency_call"] is None, f"{name} kept a strength call through a QC FAIL"
        assert r["functional_potency_call"] is None
        assert r["assay_feedback"]["qc_pass"] is False
        assert r["wet_assessment_status"] == "gated"
        assert r["dry_wet_concordance"] == "assay_qc_fail"
        # The CSV is what most people actually read; it must not say `strong` either.
        assert csv_rows[name]["wet_potency_call"] == "", f"{name} exported a strength call"
        assert "qc_failed_potency_suppressed" in r["assay_feedback"]["qc_alarms"]

    # The control row is unaffected, so the gate is not simply blanking everything.
    assert rows["clean"]["wet_potency_call"] == "strong"
    assert csv_rows["clean"]["wet_potency_call"] == "strong"
    assert res["wet_assessment_summary"]["gated_count"] == 4


def test_qc_gate_is_one_predicate_not_a_per_field_patch(tmp_path: Path):
    """Both known failure routes must behave identically, field for field."""
    by_status = _rows_by_name(
        triage_folder(_build_batch(tmp_path, [{"candidate_id": "p", "kd_nm": 0.85, "assay_status": "FAIL"}], name="s"))
    )["p"]
    by_fdr = _rows_by_name(
        triage_folder(_build_batch(tmp_path, [{"candidate_id": "p", "kd_nm": 0.85, "fdr_pass": False}], name="f"))
    )["p"]
    for field in (
        "wet_potency_call",
        "wet_assessment_status",
        "dry_wet_concordance",
        "wet_affinity_metric",
        "wet_affinity_value_nm",
    ):
        assert by_status[field] == by_fdr[field], f"{field} differs between QC failure routes"
    assert by_status["assay_feedback"]["kd_nm"] is None and by_fdr["assay_feedback"]["kd_nm"] is None


# ---------------------------------------------------------------------------
# 17. The overlay layer corrects the base layer (round-4 finding 2)
# ---------------------------------------------------------------------------


def test_overlay_corrects_the_base_layer_for_every_correctable_field(tmp_path: Path):
    """`*_wetlab_overlay.json` corrects assay context at equal tier, and corrects plate/well via stronger match tier."""
    base = {
        "candidate_id": "p",
        "ki_nm": 0.85,
        "inhibition_mode": "competitive",
        "km_uM": 10.0,
        "substrate_conc_uM": 90.0,
        "tm_c": 60.0,
        "monomer_pct": 90.0,
        "plate": "BASE_PLATE",
        "well": "A1",
        "spr_model": "1:1_langmuir",
        "ci_low_nm": 0.5,
        "ci_high_nm": 1.5,
        "assay_status": "PASS",
    }
    # Equal match tier: overlay corrects assay context fields and tightens inhibition_mode.
    overlay_ctx = {
        "inhibition_mode": "non_competitive",
        "km_uM": 99.0,
        "substrate_conc_uM": 11.0,
        "tm_c": 71.2,
        "monomer_pct": 95.1,
        "spr_model": "mtl",
        "ci_low_nm": 0.1,
        "ci_high_nm": 9.9,
    }
    row = _rows_by_name(
        triage_folder(_build_batch_with_overlays(tmp_path, [base], {"p": overlay_ctx}, name="ov_ctx"))
    )["p"]
    af = row["assay_feedback"]

    # The field that surfaced the bug.
    assert row["wet_inhibition_mode"] == "non_competitive"
    assert row["wet_assessment_status"] == "inhibition_mode_not_comparable"

    # ... and every assay-context field reached by overlay correction at equal tier.
    assert af["km_uM"] == 99.0
    assert af["substrate_conc_uM"] == 11.0
    assert af["tm_c"] == 71.2
    assert af["monomer_pct"] == 95.1
    assert af["spr_model"] == "mtl"
    assert af["ci_low_nm"] == 0.1 and af["ci_high_nm"] == 9.9

    # Sample-identity fields (`plate`/`well`) require a stronger identity match tier (`p.cif` vs `p`)
    # so equal-tier diverging sample identities are never silently overwritten.
    tdir_id = _build_batch(tmp_path, [base], name="ov_plate_stronger")
    (tdir_id / "p_wetlab_overlay.json").write_text(
        json.dumps(
            {
                "schema": "assaylink.figmol_wetlab_overlay.v1",
                "assays": [{"candidate_id": "p.cif", "plate": "OVERLAY_PLATE", "well": "H12"}],
            }
        ),
        encoding="utf-8",
    )
    af_id = _rows_by_name(triage_folder(tdir_id))["p"]["assay_feedback"]
    assert af_id["plate"] == "OVERLAY_PLATE"
    assert af_id["well"] == "H12"


def test_overlay_may_correct_data_but_never_relax_a_safety_verdict(tmp_path: Path):
    """Overlay precedence must not become a way to launder a FAIL into a PASS."""
    assays = [
        {"candidate_id": "fdr", "kd_nm": 0.85, "fdr_pass": False, "assay_status": "PASS"},
        {"candidate_id": "stat", "kd_nm": 0.85, "assay_status": "FAIL"},
        {"candidate_id": "koff", "kd_nm": 0.85, "k_off_identifiable": False, "assay_status": "PASS"},
        {"candidate_id": "alarm", "kd_nm": 0.85, "assay_status": "PASS", "qc_alarms": ["base_alarm"]},
    ]
    overlays = {
        "fdr": {"fdr_pass": True},
        "stat": {"assay_status": "PASS", "overall_qc": "PASS"},
        "koff": {"k_off_identifiable": True},
        "alarm": {"qc_alarms": ["overlay_alarm"]},
    }
    rows = _rows_by_name(triage_folder(_build_batch_with_overlays(tmp_path, assays, overlays)))

    assert rows["fdr"]["assay_feedback"]["fdr_pass"] is False, "False in either layer must still win"
    assert rows["fdr"]["wet_potency_call"] is None
    assert rows["stat"]["assay_feedback"]["qc_pass"] is False, "the stricter QC verdict must still win"
    assert rows["stat"]["wet_potency_call"] is None
    assert rows["koff"]["assay_feedback"]["kd_nm"] is None, "k_off_identifiable=False must still win"
    # Alarms are unioned, so an overlay can add but never erase.
    assert "base_alarm" in rows["alarm"]["assay_feedback"]["qc_alarms"]
    assert "overlay_alarm" in rows["alarm"]["assay_feedback"]["qc_alarms"]


def test_field_sets_are_disjoint_by_identity_with_no_field_left_out():
    """Disjoint BY CANONICAL IDENTITY, and no known spelling falls outside both sets.

    The previous version compared literal spellings, which is exactly how the alias hole survived:
    `status` sat in the correctable list while its synonym `assay_status` sat in the protected one,
    so the two sets looked disjoint as strings while naming the same field on opposite sides.
    """
    # 1. Disjoint at the level that actually decides behaviour.
    assert not (OVERLAY_CORRECTABLE_IDENTITIES & OVERLAY_PROTECTED_IDENTITIES)
    assert OVERLAY_STRICTEST_WINS_IDENTITIES.isdisjoint(OVERLAY_UNIONED_IDENTITIES)

    # 2. Total: every declared identity is classified, nothing is implicitly correctable.
    assert frozenset(ASSAY_FIELD_ALIASES) == OVERLAY_CORRECTABLE_IDENTITIES | OVERLAY_PROTECTED_IDENTITIES

    # 3. Every SPELLING of every field -- the hole was an alias, so spellings must be checked too.
    for canonical, spellings in ASSAY_FIELD_ALIASES.items():
        for spelling in spellings:
            assert canonical_assay_field(spelling) == canonical, f"{spelling} must resolve to {canonical}"
            in_correctable = spelling in OVERLAY_CORRECTABLE_FIELDS
            in_protected = spelling in OVERLAY_NON_CORRECTABLE_FIELDS
            assert in_correctable != in_protected, f"{spelling} is in both sets or in neither"

    # 4. All spellings of one field land on the SAME side. This is the assertion the old test
    #    could not make, and the one `status` / `assay_status` violated.
    for canonical, spellings in ASSAY_FIELD_ALIASES.items():
        sides = {spelling in OVERLAY_CORRECTABLE_FIELDS for spelling in spellings}
        assert len(sides) == 1, f"aliases of {canonical} straddle the two sets: {spellings}"

    # 5. Casing / separator variants resolve too, so a new spelling cannot sneak past the lists.
    assert canonical_assay_field("STATUS") == "assay_status"
    assert canonical_assay_field("Assay-Status") == "assay_status"
    assert canonical_assay_field("inhibitionType") == "inhibition_mode"
    assert canonical_assay_field("KD_NM") == "kd_nm"

    # 6. Spot-check the classification itself.
    for safety in ("fdr_pass", "k_off_identifiable", "assay_status", "overall_qc", "qc_alarms",
                   "qc_status", "qc_pass", "inhibition_mode", "status", "inhibition_type"):
        assert safety in OVERLAY_NON_CORRECTABLE_FIELDS
        assert safety not in OVERLAY_CORRECTABLE_FIELDS
    for data in ("km_uM", "kd_nm", "plate", "tm_c", "ci_low_nm", "Kd_nM"):
        assert data in OVERLAY_CORRECTABLE_FIELDS


def test_alias_table_matches_the_reader():
    """Every field the ingest reads must be declared, so nothing is protected only by accident."""
    src = Path(figmol.science.batch_triage.__file__).read_text(encoding="utf-8")
    declared = {sp for sps in ASSAY_FIELD_ALIASES.values() for sp in sps}
    for spelling in declared:
        assert f'"{spelling}"' in src, f"{spelling} is declared but never read"
    # Any field the reader consumes must be declared; an undeclared one defaults to "correctable",
    # which is exactly how a protected field could quietly become overridable.
    for read_key in ("assay_status", "status", "overall_qc", "fdr_pass", "k_off_identifiable",
                     "inhibition_mode", "inhibition_type", "qc_alarms", "qc_status", "qc_pass"):
        assert f'"{read_key}"' in src, f"{read_key} is not read anywhere"
        assert canonical_assay_field(read_key) in ASSAY_FIELD_ALIASES, f"{read_key} is undeclared"


# ---------------------------------------------------------------------------
# 18. "Filled in badly" is not "left blank" (round-4 finding 3)
# ---------------------------------------------------------------------------


def test_unparseable_context_is_distinguished_from_a_missing_field(tmp_path: Path):
    """`km_uM="abc"` must not be reported as a missing Km, and must raise an alarm quoting the value."""
    assays = [
        {"candidate_id": "unparseable", "ic50_nm": 8.5, "substrate_conc_uM": 90.0, "km_uM": "abc", "assay_status": "PASS"},
        {"candidate_id": "missing", "ic50_nm": 8.5, "substrate_conc_uM": 90.0, "assay_status": "PASS"},
    ]
    res = triage_folder(_build_batch(tmp_path, assays))
    rows = _rows_by_name(res)

    bad = rows["unparseable"]
    assert bad["wet_assessment_status"] == "context_unparseable"
    assert bad["wet_unparseable_context_fields"] == ["km_uM"]
    # The alarm must exist AND quote the offending text, so the typo is findable.
    assert "unparseable_km_uM:abc" in bad["assay_feedback"]["qc_alarms"]
    detail = bad["wet_assessment_detail"]
    assert "could not be parsed" in detail and "abc" in detail
    assert "Add [S] and Km" not in detail, "the user filled Km in; telling them to add it is wrong advice"

    # A genuinely absent field keeps the original, correct advice.
    absent = rows["missing"]
    assert absent["wet_assessment_status"] == "context_incomplete"
    assert absent["wet_unparseable_context_fields"] is None
    assert "Add [S] and Km" in absent["wet_assessment_detail"]
    assert not any("unparseable" in a for a in absent["assay_feedback"]["qc_alarms"])

    # The two cases must be distinguishable from the CSV alone.
    csv_rows = _csv_by_name(res)
    assert csv_rows["unparseable"]["wet_unparseable_context_fields"] == "km_uM"
    assert csv_rows["missing"]["wet_unparseable_context_fields"] == ""


def test_unparseable_interval_bounds_also_alarm(tmp_path: Path):
    """The same rule applies to every numeric context field, not just Km."""
    assays = [
        {"candidate_id": "p", "kd_nm": 50.0, "ci_low_nm": "n/a", "ci_high_nm": 400.0, "assay_status": "PASS"}
    ]
    row = _rows_by_name(triage_folder(_build_batch(tmp_path, assays)))["p"]
    assert "unparseable_ci_low_nm:n/a" in row["assay_feedback"]["qc_alarms"]


# ---------------------------------------------------------------------------
# 19. The documented band floor must actually bite (round-4 finding 4)
# ---------------------------------------------------------------------------


def test_band_factor_of_one_or_less_is_refused():
    """A factor of 1 silently switches the soft zone off; that must not be reachable."""
    for bad in (1.0, 0.5, 1):
        try:
            WetPotencyPolicy.resolve(ambiguous_band_factor=bad)
        except ValueError as exc:
            assert "must be > 1" in str(exc)
            assert "removes the soft zone" in str(exc)
        else:
            raise AssertionError(f"ambiguous_band_factor={bad!r} must be refused")


def test_band_factor_below_the_floor_warns_and_is_marked_in_the_output(tmp_path: Path):
    """Below 3x is allowed but never silent: it warns, and the output says the band was weakened."""
    for below in (1.5, 2.0, 2.9):
        with pytest.warns(UserWarning, match="below the documented defensible floor"):
            pol = WetPotencyPolicy.resolve(ambiguous_band_factor=below)
        assert pol.as_dict()["ambiguous_band_below_floor"] is True
        assert "defensible floor" in pol.as_dict()["ambiguous_band_warning"]

    # At or above the floor there is no warning and no mark.
    with warnings.catch_warnings():
        warnings.simplefilter("error")
        ok = WetPotencyPolicy.resolve(ambiguous_band_factor=AMBIGUOUS_BAND_FACTOR_DEFENSIBLE_FLOOR)
    assert ok.as_dict()["ambiguous_band_below_floor"] is False
    assert ok.as_dict()["ambiguous_band_warning"] is None

    # And the mark reaches a real scan's policy block and its CSV rows.
    assays = [{"candidate_id": "p", "kd_nm": 0.85, "assay_status": "PASS"}]
    with pytest.warns(UserWarning):
        res = triage_folder(_build_batch(tmp_path, assays, name="weak_band"), ambiguous_band_factor=2.0)
    assert res["wet_potency_policy"]["ambiguous_band_below_floor"] is True
    assert _csv_by_name(res)["p"]["wet_ambiguous_band_below_floor"] == "True"


# ---------------------------------------------------------------------------
# 20. MCP must not swallow the reason an override was rejected (round-4 finding 5)
# ---------------------------------------------------------------------------


def test_mcp_surfaces_the_specific_override_rejection_reason(tmp_path: Path):
    """A bare "Error executing tool triage_folder" hides the only useful information."""
    import asyncio

    from figmol.mcp_server.server import build_mcp_server

    folder = _build_batch(tmp_path, [{"candidate_id": "p", "kd_nm": 0.85, "assay_status": "PASS"}], name="mcp_reason")
    mcp = build_mcp_server()

    for kwargs, fragment in (
        ({"affinity_threshold_nm": 0}, "must be > 0"),
        ({"ambiguous_band_factor": 1}, "removes the soft zone"),
        # Rejected by the tool-schema layer before our own check; its message is equally specific,
        # which is the actual requirement -- the reason must survive, whoever produced it.
        ({"affinity_threshold_nm": "abc"}, "valid number"),
        ({"ec50_criterion": {"value_nm": 10.0}}, "missing required scope field"),
    ):
        try:
            asyncio.run(mcp.call_tool("triage_folder", {"folder": str(folder), **kwargs}))
        except Exception as exc:  # noqa: BLE001 - the transport wraps our error
            text = "".join(str(e) for e in _exception_chain(exc))
            assert fragment in text, f"{kwargs!r} lost its reason; got {text!r}"
        else:
            raise AssertionError(f"{kwargs!r} must be rejected")


def _exception_chain(exc: BaseException) -> list[BaseException]:
    chain: list[BaseException] = []
    cur: BaseException | None = exc
    while cur is not None and cur not in chain:
        chain.append(cur)
        cur = cur.__cause__ or cur.__context__
    return chain


# ---------------------------------------------------------------------------
# 21. CSV output must state which lines produced it (round-4 finding 6)
# ---------------------------------------------------------------------------


def test_csv_rows_carry_the_threshold_and_band_they_were_judged_against(tmp_path: Path):
    """"Any figure must be able to say which line it used" -- including a figure built from the CSV."""
    assays = [{"candidate_id": "p", "kd_nm": 0.85, "assay_status": "PASS"}]
    res = triage_folder(
        _build_batch(tmp_path, assays, name="prov"), affinity_threshold_nm=5.0, ambiguous_band_factor=4.0
    )
    row = _csv_by_name(res)["p"]
    assert row["wet_potency_threshold_nm"] == "5.0"
    assert row["wet_potency_threshold_source"] == "user"
    assert row["wet_ambiguous_band_factor"] == "4.0"
    assert row["wet_ambiguous_band_source"] == "user"
    assert row["wet_ambiguous_band_below_floor"] == "False"

    # Defaults are stated just as explicitly as overrides.
    default_row = _csv_by_name(triage_folder(_build_batch(tmp_path, assays, name="prov_def")))["p"]
    assert default_row["wet_ambiguous_band_factor"] == "10.0"
    assert default_row["wet_ambiguous_band_source"] == "default"


def test_policy_sidecar_carries_the_batch_level_facts(tmp_path: Path):
    """The concordance split is a batch property, so it ships beside the CSV rather than in a row."""
    assays = [
        {"candidate_id": "direct", "kd_nm": 0.85, "assay_status": "PASS"},
        {"candidate_id": "derived", "ic50_nm": 8.5, "substrate_conc_uM": 90.0, "km_uM": 10.0, "assay_status": "PASS"},
    ]
    res = triage_folder(_build_batch(tmp_path, assays, name="sidecar"))
    side = json.loads(export_triage_policy_sidecar(res))
    assert side["schema"] == "figmol.triage_policy.v1"
    assert side["wet_potency_policy"]["affinity_threshold_nm"] == 100.0
    assert side["wet_potency_policy"]["ambiguous_band_factor"] == 10.0
    assert side["wet_assessment_summary"]["concordance_rate_direct"]["n"] == 1
    assert side["wet_assessment_summary"]["concordance_rate_including_derived"]["n"] == 2
    assert "direct vs derived split" in side["caption_note"]


def test_cli_writes_the_policy_sidecar_next_to_the_csv(tmp_path: Path):
    """Someone who only has the exported files must still be able to state the threshold used."""
    from typer.testing import CliRunner

    from figmol.cli import app as cli_app

    folder = _build_batch(tmp_path, [{"candidate_id": "p", "kd_nm": 0.85, "assay_status": "PASS"}], name="cli_batch")
    out_dir = tmp_path / "cli_out"
    result = CliRunner().invoke(cli_app, ["triage", str(folder), "--out-dir", str(out_dir)])
    assert result.exit_code == 0, result.output
    sidecar = out_dir / "triage_summary.policy.json"
    assert (out_dir / "triage_summary.csv").exists()
    assert sidecar.exists(), "the CSV must not ship without its policy provenance"
    side = json.loads(sidecar.read_text(encoding="utf-8"))
    assert side["wet_potency_policy"]["affinity_threshold_nm"] == 100.0
    assert side["wet_potency_policy"]["ambiguous_band_factor"] == 10.0


# ---------------------------------------------------------------------------
# 22. Laundering, swept across EVERY spelling of every protected field (round-5 P1)
# ---------------------------------------------------------------------------


def test_no_spelling_of_a_protected_field_can_launder_a_fail(tmp_path: Path):
    """Walk every known spelling, not just the canonical one -- the hole WAS an alias.

    The round-4 anti-laundering test only exercised `assay_status`. The field that could actually
    be laundered was its synonym `status`, which sat in the correctable list.
    """
    for spelling in ASSAY_FIELD_ALIASES["assay_status"]:
        row = _rows_by_name(
            triage_folder(
                _build_batch_with_overlays(
                    tmp_path,
                    [{"candidate_id": "p", "kd_nm": 0.85, spelling: "INVALID"}],
                    {"p": {spelling: "PASS"}},
                    name=f"launder_{_squash_key(spelling)}",
                )
            )
        )["p"]
        assert row["assay_feedback"]["qc_pass"] is False, f"overlay laundered a FAIL via {spelling!r}"
        assert row["wet_potency_call"] is None
        assert row["dry_wet_concordance"] == "assay_qc_fail"

    # Cross-spelling too: base fails under one alias, overlay passes under the other.
    for base_sp, ov_sp in (("status", "assay_status"), ("assay_status", "status")):
        row = _rows_by_name(
            triage_folder(
                _build_batch_with_overlays(
                    tmp_path,
                    [{"candidate_id": "p", "kd_nm": 0.85, base_sp: "REJECT"}],
                    {"p": {ov_sp: "PASS"}},
                    name=f"cross_{_squash_key(base_sp)}_{_squash_key(ov_sp)}",
                )
            )
        )["p"]
        assert row["assay_feedback"]["qc_pass"] is False, f"{base_sp} -> {ov_sp} laundered a FAIL"
        assert row["wet_potency_call"] is None


def test_overlay_cannot_reopen_the_inhibition_mode_gate(tmp_path: Path):
    """An overlay may TIGHTEN the mode gate but never loosen it -- the gate rests on this field."""
    for spelling in ASSAY_FIELD_ALIASES["inhibition_mode"]:
        loosened = _rows_by_name(
            triage_folder(
                _build_batch_with_overlays(
                    tmp_path,
                    [{"candidate_id": "p", "ki_nm": 0.85, spelling: "non_competitive", "assay_status": "PASS"}],
                    {"p": {spelling: "competitive"}},
                    name=f"loosen_{_squash_key(spelling)}",
                )
            )
        )["p"]
        assert loosened["wet_assessment_status"] == "inhibition_mode_not_comparable", spelling
        assert loosened["wet_potency_call"] is None

    # The round-4 direction still works: an overlay that tightens the gate wins.
    tightened = _rows_by_name(
        triage_folder(
            _build_batch_with_overlays(
                tmp_path,
                [{"candidate_id": "p", "ki_nm": 0.85, "inhibition_mode": "competitive", "assay_status": "PASS"}],
                {"p": {"inhibition_mode": "non_competitive"}},
                name="tighten",
            )
        )
    )["p"]
    assert tightened["wet_assessment_status"] == "inhibition_mode_not_comparable"


# ---------------------------------------------------------------------------
# 23. Strictness is bidirectional (round-5 P2)
# ---------------------------------------------------------------------------


def test_a_fail_newly_reported_by_the_overlay_wins(tmp_path: Path):
    """"Stricter QC wins" must hold when the OVERLAY is the strict layer, not only the base."""
    for field in ("assay_status", "status", "overall_qc"):
        for base_value in ("PASS", "WARN"):
            row = _rows_by_name(
                triage_folder(
                    _build_batch_with_overlays(
                        tmp_path,
                        [{"candidate_id": "p", "kd_nm": 0.85, field: base_value}],
                        {"p": {field: "FAIL"}},
                        name=f"bidir_{_squash_key(field)}_{base_value}",
                    )
                )
            )["p"]
            assert row["assay_feedback"]["qc_pass"] is False, f"overlay FAIL dropped: {field}={base_value}"
            assert row["wet_potency_call"] is None
            assert row["dry_wet_concordance"] == "assay_qc_fail"

    # And the already-working direction is unchanged.
    base_strict = _rows_by_name(
        triage_folder(
            _build_batch_with_overlays(
                tmp_path,
                [{"candidate_id": "p", "kd_nm": 0.85, "assay_status": "FAIL"}],
                {"p": {"assay_status": "PASS"}},
                name="bidir_base",
            )
        )
    )["p"]
    assert base_strict["assay_feedback"]["qc_pass"] is False


def test_overlay_reported_fdr_failure_also_wins(tmp_path: Path):
    """The boolean gates were already bidirectional; this pins that they stay so."""
    row = _rows_by_name(
        triage_folder(
            _build_batch_with_overlays(
                tmp_path,
                [{"candidate_id": "p", "kd_nm": 0.85, "fdr_pass": True, "assay_status": "PASS"}],
                {"p": {"fdr_pass": False}},
                name="fdr_bidir",
            )
        )
    )["p"]
    assert row["assay_feedback"]["fdr_pass"] is False
    assert row["wet_potency_call"] is None


# ---------------------------------------------------------------------------
# 24. Boolean QC shapes are a real failure route (round-5 P3)
# ---------------------------------------------------------------------------


def test_boolean_and_numeric_qc_values_are_failure_routes(tmp_path: Path):
    """`overall_qc: false` is a QC verdict; `str(value or "")` used to erase it entirely."""
    for i, falsy in enumerate((False, "false", "False", 0, "0", "no")):
        row = _rows_by_name(
            triage_folder(
                _build_batch(
                    tmp_path, [{"candidate_id": "p", "kd_nm": 0.85, "overall_qc": falsy}], name=f"bq_{i}"
                )
            )
        )["p"]
        assert row["assay_feedback"]["qc_status"] == "FAIL", f"overall_qc={falsy!r} was not a failure"
        assert row["wet_potency_call"] is None
        assert row["dry_wet_concordance"] == "assay_qc_fail"

    for i, truthy in enumerate((True, "true", 1)):
        row = _rows_by_name(
            triage_folder(
                _build_batch(
                    tmp_path, [{"candidate_id": "p", "kd_nm": 0.85, "overall_qc": truthy}], name=f"bqt_{i}"
                )
            )
        )["p"]
        assert row["assay_feedback"]["qc_status"] == "PASS"
        assert row["wet_potency_call"] == "strong"


def test_classify_qc_value_handles_every_shape():
    """One classifier for strings, booleans and 0/1, so no shape is a blind spot."""
    assert _classify_qc_value(False) == "FAIL"
    assert _classify_qc_value(True) == "PASS"
    assert _classify_qc_value(0) == "FAIL"
    assert _classify_qc_value(1) == "PASS"
    assert _classify_qc_value("false") == "FAIL"
    assert _classify_qc_value("FAIL") == "FAIL"
    assert _classify_qc_value("WARN") == "WARN"
    assert _classify_qc_value("PASS") == "PASS"
    assert _classify_qc_value(None) is None
    assert _classify_qc_value(7) is None
    assert _classify_qc_value("purple") is None


# ---------------------------------------------------------------------------
# 25. qc_status / qc_pass are read as inputs (round-5 P4)
# ---------------------------------------------------------------------------


def test_lab_reported_qc_status_and_qc_pass_are_honoured(tmp_path: Path):
    """Not reading them would mean ignoring a verdict the lab stated outright."""
    for rec, label in (
        ({"qc_status": "FAIL"}, "qc_status"),
        ({"qc_pass": False}, "qc_pass"),
        ({"qc_pass": 0}, "qc_pass-numeric"),
    ):
        row = _rows_by_name(
            triage_folder(
                _build_batch(tmp_path, [{"candidate_id": "p", "kd_nm": 0.85, **rec}], name=f"in_{label}")
            )
        )["p"]
        assert row["assay_feedback"]["qc_pass"] is False, f"{label} was ignored"
        assert row["wet_potency_call"] is None

    # They are protected from overlay laundering like every other QC field.
    laundered = _rows_by_name(
        triage_folder(
            _build_batch_with_overlays(
                tmp_path,
                [{"candidate_id": "p", "kd_nm": 0.85, "qc_status": "FAIL"}],
                {"p": {"qc_status": "PASS"}},
                name="qcstatus_launder",
            )
        )
    )["p"]
    assert laundered["assay_feedback"]["qc_pass"] is False


# ---------------------------------------------------------------------------
# 26. An empty inhibition mode is a defect, not silence (round-5 P5)
# ---------------------------------------------------------------------------


def test_reported_but_empty_inhibition_mode_is_not_treated_as_unreported(tmp_path: Path):
    """`inhibition_mode: ""` says the upstream record is broken; silence says nothing at all."""
    for i, empty in enumerate(("", "   ", None, 0)):
        row = _rows_by_name(
            triage_folder(
                _build_batch(
                    tmp_path,
                    [{"candidate_id": "p", "ki_nm": 0.85, "inhibition_mode": empty, "assay_status": "PASS"}],
                    name=f"empty_{i}",
                )
            )
        )["p"]
        assert row["wet_assessment_status"] == "inhibition_mode_not_comparable", f"{empty!r} slipped through"
        assert row["wet_potency_call"] is None
        assert row["wet_assumed_competitive"] is False, f"{empty!r} must not take the assumed path"

    # A genuinely absent field keeps the benign assumed-competitive treatment.
    absent = _rows_by_name(
        triage_folder(_build_batch(tmp_path, [{"candidate_id": "p", "ki_nm": 0.85, "assay_status": "PASS"}], name="im_absent"))
    )["p"]
    assert absent["wet_assumed_competitive"] is True
    assert absent["wet_potency_call"] == "strong"


# ---------------------------------------------------------------------------
# 27. Silent suppressions and opaque errors (round-5 P6)
# ---------------------------------------------------------------------------


def test_k_off_suppression_raises_an_alarm(tmp_path: Path):
    """Dropping a reported Kd left no trace of why the row had no affinity."""
    row = _rows_by_name(
        triage_folder(
            _build_batch(
                tmp_path,
                [{"candidate_id": "p", "kd_nm": 0.85, "k_off_identifiable": False, "assay_status": "PASS"}],
                name="koff",
            )
        )
    )["p"]
    assert row["assay_feedback"]["kd_nm"] is None
    assert "k_off_unidentifiable_kd_suppressed" in row["assay_feedback"]["qc_alarms"]


def test_rest_reports_the_reason_a_nan_override_was_rejected(tmp_path: Path):
    """A bare 400 with no reason leaves the caller unable to fix the request."""
    from fastapi.testclient import TestClient

    from figmol.server.app import create_app

    folder = _build_batch(tmp_path, [{"candidate_id": "p", "kd_nm": 0.85, "assay_status": "PASS"}], name="rest_nan")
    app = create_app()
    client = TestClient(app)
    hdr = {"X-FigMOL-Token": app.state.session_token}
    resp = client.post(
        "/api/batch/triage",
        content=json.dumps({"folder": str(folder), "affinity_threshold_nm": float("nan")}),
        headers={**hdr, "Content-Type": "application/json"},
    )
    assert resp.status_code in (400, 422)
    detail = json.dumps(resp.json())
    assert "nan" in detail.lower() or "finite" in detail.lower(), detail


# ---------------------------------------------------------------------------
# 28. Single-layer non-canonical spellings & unioned fields (round-6 finding 1)
# ---------------------------------------------------------------------------


def test_base_only_noncanonical_spellings_trigger_fdr_and_koff_gates(tmp_path: Path):
    """Single-layer records without an overlay must canonicalize protected gate spellings too."""
    for spelling in ("FDR_PASS", "fdr-pass", "fdrPass"):
        row = _rows_by_name(
            triage_folder(
                _build_batch(
                    tmp_path,
                    [{"candidate_id": "p", "kd_nm": 0.85, spelling: False, "assay_status": "PASS"}],
                    name=f"base_fdr_{spelling}",
                )
            )
        )["p"]
        af = row["assay_feedback"]
        assert af["fdr_pass"] is False, f"base-only {spelling}=False was ignored"
        assert af["qc_pass"] is False
        assert row["wet_potency_call"] is None
        assert row["dry_wet_concordance"] == "assay_qc_fail"
        assert "fdr_failed" in af["qc_alarms"]
        assert "qc_failed_potency_suppressed" in af["qc_alarms"]

    for spelling in ("K_OFF_IDENTIFIABLE", "k-off-identifiable", "kOffIdentifiable"):
        row = _rows_by_name(
            triage_folder(
                _build_batch(
                    tmp_path,
                    [{"candidate_id": "p", "kd_nm": 0.85, spelling: False, "assay_status": "PASS"}],
                    name=f"base_koff_{spelling}",
                )
            )
        )["p"]
        af = row["assay_feedback"]
        assert af["kd_nm"] is None, f"base-only {spelling}=False did not suppress Kd"
        assert row["wet_potency_call"] is None
        assert "k_off_unidentifiable_kd_suppressed" in af["qc_alarms"]

    # Overlay-only (no base assay_link.json at all) with non-canonical spellings must also work.
    ov_only_dir = tmp_path / "overlay_only_noncanon"
    ov_only_dir.mkdir()
    shutil.copy(BENCH / _CIFS[0], ov_only_dir / "p.cif")
    (ov_only_dir / "p_wetlab_overlay.json").write_text(
        json.dumps(
            {
                "schema": "assaylink.figmol_wetlab_overlay.v1",
                "assays": [
                    {
                        "candidate_id": "p",
                        "kd_nm": 0.85,
                        "FDR_PASS": False,
                        "QC_ALARMS": ["ov_only_alarm"],
                        "NOTE": "overlay only note",
                    }
                ],
            }
        ),
        encoding="utf-8",
    )
    ov_only_row = _rows_by_name(triage_folder(ov_only_dir))["p"]
    assert ov_only_row["assay_feedback"]["fdr_pass"] is False
    assert ov_only_row["wet_potency_call"] is None
    assert "ov_only_alarm" in ov_only_row["assay_feedback"]["qc_alarms"]
    assert ov_only_row["assay_feedback"]["assay_note"] == "overlay only note"


def test_noncanonical_qc_alarms_and_assay_notes_survive_with_and_without_overlay(tmp_path: Path):
    """`QC_ALARMS`/`qc-alarms` and `ASSAY_NOTE`/`NOTE`/`assay-note` must be read in every layer config."""
    # Single-layer Base only (no overlay)
    for idx, rec in enumerate(
        (
            {"QC_ALARMS": ["high_chi2"], "ASSAY_NOTE": "upper note"},
            {"qc-alarms": ["baseline_drift"], "NOTE": "short upper note"},
            {"qcAlarms": ["low_rmax"], "assay-note": "kebab note"},
        )
    ):
        row = _rows_by_name(
            triage_folder(
                _build_batch(
                    tmp_path,
                    [{"candidate_id": "p", "kd_nm": 0.85, "assay_status": "PASS", **rec}],
                    name=f"base_union_{idx}",
                )
            )
        )["p"]
        af = row["assay_feedback"]
        expected_alarm = next(v[0] for k, v in rec.items() if canonical_assay_field(k) == "qc_alarms")
        expected_note = next(v for k, v in rec.items() if canonical_assay_field(k) == "assay_note")
        assert expected_alarm in af["qc_alarms"], f"base-only alarm lost: {rec}"
        assert af["assay_note"] == expected_note, f"base-only note lost: {rec}"

    # Base + Overlay with empty canonical keys (reproduces coexistence of empty canonical + non-canonical keys)
    row_empty_ov = _rows_by_name(
        triage_folder(
            _build_batch_with_overlays(
                tmp_path,
                [
                    {
                        "candidate_id": "p",
                        "kd_nm": 0.85,
                        "assay_status": "PASS",
                        "QC_ALARMS": ["high_chi2"],
                        "ASSAY_NOTE": "base upper note",
                    }
                ],
                {"p": {"qc_alarms": [], "assay_note": ""}},
                name="ov_empty_union",
            )
        )
    )["p"]
    assert "high_chi2" in row_empty_ov["assay_feedback"]["qc_alarms"]
    assert row_empty_ov["assay_feedback"]["assay_note"] == "base upper note"

    # Base + Overlay both carrying non-canonical alarms and notes
    row_both = _rows_by_name(
        triage_folder(
            _build_batch_with_overlays(
                tmp_path,
                [
                    {
                        "candidate_id": "p",
                        "kd_nm": 0.85,
                        "assay_status": "PASS",
                        "qc-alarms": ["high_chi2"],
                        "NOTE": "base note",
                    }
                ],
                {"p": {"QC_ALARMS": ["ov_drift"], "assay-note": "overlay note"}},
                name="ov_both_union",
            )
        )
    )["p"]
    assert {"high_chi2", "ov_drift"} <= set(row_both["assay_feedback"]["qc_alarms"])
    assert "assay_key_alias_normalized" in row_both["assay_feedback"]["qc_alarms"]
    assert row_both["assay_feedback"]["assay_note"] == "base note | overlay note"


# ---------------------------------------------------------------------------
# 29. Strict classification & unknown alarms on boolean gates (round-6 finding 2)
# ---------------------------------------------------------------------------


def test_fdr_pass_and_k_off_identifiable_classify_failures_and_alarm_on_unknowns(tmp_path: Path):
    """`fdr_pass` and `k_off_identifiable` must gate on explicit failures and alarm on unknown values."""
    for i, fail_val in enumerate((False, "false", 0, "0", "fail", "invalid", "no", "REJECT")):
        row_fdr = _rows_by_name(
            triage_folder(
                _build_batch(
                    tmp_path,
                    [{"candidate_id": "p", "kd_nm": 0.85, "fdr_pass": fail_val, "assay_status": "PASS"}],
                    name=f"fdr_fail_{i}",
                )
            )
        )["p"]
        af = row_fdr["assay_feedback"]
        assert af["fdr_pass"] is False, f"fdr_pass={fail_val!r} must fail"
        assert af["qc_pass"] is False
        assert row_fdr["wet_potency_call"] is None
        assert row_fdr["dry_wet_concordance"] == "assay_qc_fail"
        assert "fdr_failed" in af["qc_alarms"]
        assert "qc_failed_potency_suppressed" in af["qc_alarms"]

        row_koff = _rows_by_name(
            triage_folder(
                _build_batch(
                    tmp_path,
                    [{"candidate_id": "p", "kd_nm": 0.85, "k_off_identifiable": fail_val, "assay_status": "PASS"}],
                    name=f"koff_fail_{i}",
                )
            )
        )["p"]
        assert row_koff["assay_feedback"]["kd_nm"] is None, f"k_off_identifiable={fail_val!r} must suppress Kd"
        assert row_koff["wet_potency_call"] is None
        assert "k_off_unidentifiable_kd_suppressed" in row_koff["assay_feedback"]["qc_alarms"]

    for i, unknown_val in enumerate(("mystery_qc_word", "maybe", 2)):
        row_fdr = _rows_by_name(
            triage_folder(
                _build_batch(
                    tmp_path,
                    [{"candidate_id": "p", "kd_nm": 0.85, "fdr_pass": unknown_val, "assay_status": "PASS"}],
                    name=f"fdr_unk_{i}",
                )
            )
        )["p"]
        assert f"unrecognized_fdr_pass:{unknown_val}" in row_fdr["assay_feedback"]["qc_alarms"], (
            f"fdr_pass={unknown_val!r} must raise an unrecognized alarm"
        )

        row_koff = _rows_by_name(
            triage_folder(
                _build_batch(
                    tmp_path,
                    [{"candidate_id": "p", "kd_nm": 0.85, "k_off_identifiable": unknown_val, "assay_status": "PASS"}],
                    name=f"koff_unk_{i}",
                )
            )
        )["p"]
        assert f"unrecognized_k_off_identifiable:{unknown_val}" in row_koff["assay_feedback"]["qc_alarms"], (
            f"k_off_identifiable={unknown_val!r} must raise an unrecognized alarm"
        )

    # Absent / None / blank values remain benign unset semantics with zero false alarms.
    for i, unset_val in enumerate((None, "", "   ")):
        row_unset = _rows_by_name(
            triage_folder(
                _build_batch(
                    tmp_path,
                    [
                        {
                            "candidate_id": "p",
                            "kd_nm": 0.85,
                            "fdr_pass": unset_val,
                            "k_off_identifiable": unset_val,
                            "assay_status": "PASS",
                        }
                    ],
                    name=f"gate_unset_{i}",
                )
            )
        )["p"]
        assert row_unset["wet_potency_call"] == "strong"
        assert row_unset["dry_wet_concordance"] == "concordant_hit"
        assert row_unset["assay_feedback"]["qc_alarms"] == []


# ---------------------------------------------------------------------------
# 30. Overlay PASS cannot launder an unrecognized QC value (round-6 finding 3)
# ---------------------------------------------------------------------------


def test_overlay_pass_cannot_launder_base_unrecognized_qc_values(tmp_path: Path):
    """Strictness order `FAIL > UNRECOGNIZED >= WARN > PASS > UNSET` stops PASS from erasing unknown verdicts."""
    cases = (
        ("overall_qc", "overall_qc", "mystery_qc_word", "PASS", "overall_qc"),
        ("overall_qc", "overall_qc", "mystery_qc_word", True, "overall_qc"),
        ("assay_status", "assay_status", "NON-BINDER", "PASS", "assay_status"),
        ("status", "assay_status", "NON-BINDER", "PASS", "assay_status"),
        ("qc_status", "qc_status", "NON-BINDER", "PASS", "qc_status"),
        ("qc_pass", "qc_pass", "NON-BINDER", True, "qc_pass"),
        ("fdr_pass", "fdr_pass", "mystery_qc_word", True, "fdr_pass"),
        ("k_off_identifiable", "k_off_identifiable", "mystery_qc_word", True, "k_off_identifiable"),
    )
    for idx, (base_field, ov_field, bad_val, pass_val, canon) in enumerate(cases):
        row = _rows_by_name(
            triage_folder(
                _build_batch_with_overlays(
                    tmp_path,
                    [{"candidate_id": "p", "kd_nm": 0.85, base_field: bad_val}],
                    {"p": {ov_field: pass_val}},
                    name=f"unk_launder_{idx}",
                )
            )
        )["p"]
        expected_alarm = f"unrecognized_{canon}:{bad_val}"
        assert expected_alarm in row["assay_feedback"]["qc_alarms"], (
            f"overlay {ov_field}={pass_val!r} laundered base {base_field}={bad_val!r}"
        )

    # Bidirectional: an unrecognized token introduced by the overlay is also preserved over base PASS.
    for idx, (field, pass_val, bad_val) in enumerate(
        (
            ("overall_qc", "PASS", "mystery_qc_word"),
            ("fdr_pass", True, "mystery_qc_word"),
            ("k_off_identifiable", True, "mystery_qc_word"),
        )
    ):
        row = _rows_by_name(
            triage_folder(
                _build_batch_with_overlays(
                    tmp_path,
                    [{"candidate_id": "p", "kd_nm": 0.85, field: pass_val}],
                    {"p": {field: bad_val}},
                    name=f"unk_from_ov_{idx}",
                )
            )
        )["p"]
        assert f"unrecognized_{field}:{bad_val}" in row["assay_feedback"]["qc_alarms"]

    # Explicit FAIL from the overlay still outranks an unrecognized base value and tightens the gate.
    for idx, (field, bad_val, fail_val) in enumerate(
        (
            ("overall_qc", "mystery_qc_word", "FAIL"),
            ("assay_status", "NON-BINDER", "FAIL"),
            ("fdr_pass", "mystery_qc_word", False),
            ("fdr_pass", "mystery_qc_word", "invalid"),
        )
    ):
        row = _rows_by_name(
            triage_folder(
                _build_batch_with_overlays(
                    tmp_path,
                    [{"candidate_id": "p", "kd_nm": 0.85, field: bad_val}],
                    {"p": {field: fail_val}},
                    name=f"unk_tighten_{idx}",
                )
            )
        )["p"]
        assert row["assay_feedback"]["qc_pass"] is False, f"overlay {field}={fail_val!r} failed to tighten"
        assert row["wet_potency_call"] is None
        assert row["dry_wet_concordance"] == "assay_qc_fail"

    row_koff_tighten = _rows_by_name(
        triage_folder(
            _build_batch_with_overlays(
                tmp_path,
                [{"candidate_id": "p", "kd_nm": 0.85, "k_off_identifiable": "mystery_qc_word", "assay_status": "PASS"}],
                {"p": {"k_off_identifiable": "invalid"}},
                name="unk_koff_tighten",
            )
        )
    )["p"]
    assert row_koff_tighten["assay_feedback"]["kd_nm"] is None
    assert "k_off_unidentifiable_kd_suppressed" in row_koff_tighten["assay_feedback"]["qc_alarms"]
