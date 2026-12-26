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
from pathlib import Path

from figmol.science.batch_triage import (
    AFFINITY_THRESHOLD_DEFAULT_NM,
    AMBIGUOUS_BAND_FACTOR,
    CHENG_PRUSOFF_DERIVATION,
    FUNCTIONAL_METRICS,
    NOT_ASSESSED_STATUSES,
    WET_POTENCY_THRESHOLD_NM,
    WetPotencyPolicy,
    _wet_potency_readout,
    cheng_prusoff_ki_nm,
    export_triage_csv,
    triage_folder,
)

BENCH = Path(__file__).resolve().parents[1] / "benchmarks"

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
        assert "not distinguishable" in (rows[name]["wet_assessment_detail"] or "")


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
    # A zero or negative Km would divide by nothing meaningful.
    assert cheng_prusoff_ki_nm({"ic50_nm": 8.5, "substrate_conc_uM": 90.0, "km_uM": 0.0}) is None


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
    res = triage_folder(_build_batch(tmp_path, assays), functional_threshold_nm=10.0)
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

    # A bound BELOW the line is still sound: the true value can only be stronger.
    lo = rows["pose_bound_lo"]
    assert lo["wet_potency_call"] == "strong"
    assert lo["dry_wet_concordance"] in _CONCLUSIVE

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
    assert "denominator of 1" in summary["disclosure"]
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
        WetPotencyPolicy.resolve(functional_threshold_nm=10.0),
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
