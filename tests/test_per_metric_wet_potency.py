"""Regression: Kd / Ki / IC50 / EC50 must NEVER share a single numeric activity threshold.

Physical basis (independent protein-design review):
  * Kd is an equilibrium dissociation constant.
  * IC50 depends on competitor and substrate concentration -- under competitive inhibition
    ``IC50 = Ki * (1 + [S]/Km)`` -- so the same molecule's IC50 is normally LARGER than its Kd by a
    factor set by the experimental design.
  * EC50 is a functional potency that additionally convolves permeability, receptor reserve and
    intrinsic activity.
Judging all four against one shared cut asserts they are directly comparable, which they are not.
FigMOL therefore keeps the 100 nM cut for Kd/Ki only, and for IC50/EC50 reports the value and the
metric name verbatim with NO pass/fail verdict until a project owner or reviewer ratifies a cutoff.
"""

from __future__ import annotations

import csv
import io
import json
import shutil
from pathlib import Path

from figmol.science.batch_triage import (
    WET_POTENCY_THRESHOLD_NM,
    _wet_potency_readout,
    export_triage_csv,
    triage_folder,
)

BENCH = Path(__file__).resolve().parents[1] / "benchmarks"

# One identical number, fed in under four different metric identities.
SHARED_VALUE_NM = 0.85

_POSES = {
    "pose_kd": ("1M17.cif", {"kd_nm": SHARED_VALUE_NM}),
    "pose_ki": ("5O45.cif", {"ki_nm": SHARED_VALUE_NM}),
    "pose_ic50": ("6M0J.cif", {"ic50_nm": SHARED_VALUE_NM}),
    "pose_ec50": ("1CWA.cif", {"ec50_nm": SHARED_VALUE_NM}),
}

_CONCLUSIVE = {"concordant_hit", "dry_false_positive", "wet_surprise", "concordant_inactive"}


def _build_batch(tmp_path: Path) -> Path:
    tdir = tmp_path / "per_metric_batch"
    tdir.mkdir()
    assays = []
    for name, (bench_file, fields) in _POSES.items():
        shutil.copy(BENCH / bench_file, tdir / f"{name}.cif")
        # Identical dry-side evidence for all four, so any divergence can only come from the metric.
        (tdir / f"{name}_metrics.json").write_text(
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
        assays.append({"candidate_id": name, "assay_status": "PASS", **fields})
    (tdir / "assay_link.json").write_text(
        json.dumps({"schema": "assaylink.figmol_sidecar.v1", "assays": assays}), encoding="utf-8"
    )
    return tdir


def test_ic50_ec50_have_no_shared_numeric_threshold():
    """Only equilibrium constants carry a ratified cut; functional potencies must stay unthresholded."""
    assert set(WET_POTENCY_THRESHOLD_NM) == {"Kd", "Ki"}
    assert WET_POTENCY_THRESHOLD_NM["Kd"] == 100.0 and WET_POTENCY_THRESHOLD_NM["Ki"] == 100.0


def test_same_number_under_different_metrics_yields_different_verdicts(tmp_path: Path):
    """0.85 nM as Kd is a hit call; 0.85 nM as IC50/EC50 must NOT produce any activity verdict."""
    res = triage_folder(_build_batch(tmp_path))
    by_name = {c["name"]: c for c in res["candidates"]}
    assert set(by_name) == set(_POSES)

    kd, ki = by_name["pose_kd"], by_name["pose_ki"]
    ic50, ec50 = by_name["pose_ic50"], by_name["pose_ec50"]

    # Equilibrium constants keep the historical 100 nM behaviour.
    assert kd["wet_potency_call"] == "strong" and ki["wet_potency_call"] == "strong"
    assert kd["dry_wet_concordance"] in _CONCLUSIVE and ki["dry_wet_concordance"] in _CONCLUSIVE

    # Functional / competition-dependent metrics get no pass-fail call at all.
    for row in (ic50, ec50):
        assert row["wet_potency_call"] == "not_assessed_no_threshold"
        assert row["wet_potency_threshold_nm"] is None
        assert row["dry_wet_concordance"] == "wet_potency_unthresholded"
        assert row["dry_wet_concordance"] not in _CONCLUSIVE

    # The crux: identical number, identical dry evidence, yet the conclusive verdict must differ.
    assert kd["dry_wet_concordance"] != ec50["dry_wet_concordance"]
    assert kd["dry_wet_concordance"] != ic50["dry_wet_concordance"]
    assert kd["wet_potency_call"] != ec50["wet_potency_call"]

    # ... but the raw numbers are still reported verbatim, never suppressed.
    assert ic50["assay_feedback"]["ic50_nm"] == SHARED_VALUE_NM
    assert ec50["assay_feedback"]["ec50_nm"] == SHARED_VALUE_NM
    assert all(r["wet_affinity_value_nm"] == SHARED_VALUE_NM for r in by_name.values())


def test_affinity_labels_always_carry_the_metric_name(tmp_path: Path):
    """A bare `0.85 nM` label is forbidden: every label must name its metric."""
    res = triage_folder(_build_batch(tmp_path))
    by_name = {c["name"]: c for c in res["candidates"]}
    expected = {
        "pose_kd": "Kd=0.85 nM",
        "pose_ki": "Ki=0.85 nM",
        "pose_ic50": "IC50=0.85 nM",
        "pose_ec50": "EC50=0.85 nM",
    }
    for name, label in expected.items():
        assert by_name[name]["wet_affinity_label"] == label
        assert by_name[name]["wet_affinity_metric"] == label.split("=")[0]
    # Four distinct labels for one identical number.
    assert len({by_name[n]["wet_affinity_label"] for n in expected}) == 4


def test_metric_identity_survives_ingest_to_csv_export(tmp_path: Path):
    """`affinity_metric` plus the metric-qualified label and the honest call must reach the CSV."""
    res = triage_folder(_build_batch(tmp_path))
    csv_text = export_triage_csv(res)
    rows = {r["name"]: r for r in csv.DictReader(io.StringIO(csv_text))}
    for col in ("assay_affinity_metric", "wet_affinity_label", "wet_potency_call"):
        assert col in rows["pose_kd"], f"CSV is missing metric-identity column {col}"
    assert rows["pose_kd"]["assay_affinity_metric"] == "Kd"
    assert rows["pose_ec50"]["assay_affinity_metric"] == "EC50"
    assert rows["pose_ic50"]["assay_affinity_metric"] == "IC50"
    assert rows["pose_kd"]["wet_affinity_label"] == "Kd=0.85 nM"
    assert rows["pose_ec50"]["wet_affinity_label"] == "EC50=0.85 nM"
    assert rows["pose_kd"]["wet_potency_call"] == "strong"
    assert rows["pose_ec50"]["wet_potency_call"] == "not_assessed_no_threshold"
    # Same number, but the exported rows are not interchangeable.
    assert rows["pose_kd"]["dry_wet_concordance"] != rows["pose_ec50"]["dry_wet_concordance"]


def test_wet_potency_readout_unit_contract():
    """Direct contract of the per-metric resolver, including censored Kd bounds and weak Kd."""
    strong_kd = _wet_potency_readout({"affinity_metric": "Kd", "kd_nm": 0.85})
    assert strong_kd == {
        "metric": "Kd",
        "value_nm": 0.85,
        "censored": False,
        "label": "Kd=0.85 nM",
        "call": "strong",
        "threshold_nm": 100.0,
    }
    weak_kd = _wet_potency_readout({"affinity_metric": "Kd", "kd_nm": 850.0})
    assert weak_kd is not None and weak_kd["call"] == "weak" and weak_kd["label"] == "Kd=850 nM"

    ec50 = _wet_potency_readout({"affinity_metric": "EC50", "ec50_nm": 0.85})
    assert ec50 is not None
    assert ec50["call"] == "not_assessed_no_threshold" and ec50["threshold_nm"] is None
    assert ec50["label"] == "EC50=0.85 nM"

    censored = _wet_potency_readout(
        {"affinity_metric": "Kd", "affinity_censored": True, "kd_nm_upper_bound": 0.8}
    )
    assert censored is not None and censored["label"] == "Kd<=0.8 nM" and censored["censored"] is True

    assert _wet_potency_readout(None) is None
    assert _wet_potency_readout({"affinity_metric": None, "tm_c": 66.4}) is None
