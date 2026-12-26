"""Regression suite for integer-typed AssayLink `candidate_id` silently dropping a whole assay file.

Before the fix, `_load_bundle_and_assay_sidecars` required every sidecar identifier to already be a
`str`; a JSON/CSV export writing `"candidate_id": 123` instead of `"candidate_id": "123"` had every
record `continue`d without a single warning, so an entire assay file vanished while `triage_folder`
still reported success and downstream dry/wet concordance silently fell back to "unmeasured".
"""

from __future__ import annotations

import json
import shutil
from pathlib import Path

from figmol.science.batch_triage import triage_folder

BENCH = Path(__file__).resolve().parents[1] / "benchmarks"


def _make_assay_dir(tmp_path: Path, assays: list[dict], name: str = "assay_int_id") -> Path:
    tdir = tmp_path / name
    tdir.mkdir()
    shutil.copy(BENCH / "1M17.cif", tdir / "123.cif")
    shutil.copy(BENCH / "5O45.cif", tdir / "456.cif")
    shutil.copy(BENCH / "6M0J.cif", tdir / "789.cif")
    (tdir / "assay_results.json").write_text(
        json.dumps({"schema": "assaylink.figmol_sidecar.v1", "assays": assays}),
        encoding="utf-8",
    )
    return tdir


def test_integer_and_padded_candidate_ids_match_so_assay_file_is_not_dropped(tmp_path: Path):
    """Integer, plain-string and whitespace-padded `candidate_id` must all bind to their complex."""
    tdir = _make_assay_dir(
        tmp_path,
        [
            {"candidate_id": 123, "kd_nm": 14.2, "assay_status": "PASS"},
            {"candidate_id": "456", "kd_nm": 99.0, "assay_status": "PASS"},
            {"candidate_id": "  789  ", "kd_nm": 5.5, "assay_status": "PASS"},
        ],
    )

    res = triage_folder(tdir)
    assert res["succeeded_count"] == 3
    by_name = {c["name"]: c for c in res["candidates"]}

    # The integer id is the actual regression: it used to come back as `None`.
    assert by_name["123"]["assay_feedback"] is not None, "integer candidate_id was dropped"
    assert by_name["123"]["assay_feedback"]["kd_nm"] == 14.2
    assert by_name["456"]["assay_feedback"]["kd_nm"] == 99.0
    assert by_name["789"]["assay_feedback"]["kd_nm"] == 5.5, "whitespace-padded candidate_id was dropped"

    # Nothing above is a skip, so the assay file must not produce identifier warnings.
    id_warnings = [w for w in res["sidecar_warnings"] if "identifier" in w["error"]]
    assert id_warnings == []


def test_one_bad_record_skips_only_itself_and_warns_with_file_and_reason(tmp_path: Path):
    """A single unusable identifier must not take the rest of the file down, and must be visible."""
    tdir = _make_assay_dir(
        tmp_path,
        [
            {"candidate_id": 123, "kd_nm": 14.2, "assay_status": "PASS"},
            {"candidate_id": {"oops": "nested object"}, "kd_nm": 1.0, "assay_status": "PASS"},
            {"candidate_id": 789, "kd_nm": 5.5, "assay_status": "PASS"},
        ],
    )

    res = triage_folder(tdir)
    by_name = {c["name"]: c for c in res["candidates"]}

    # Neighbours of the bad row survive.
    assert by_name["123"]["assay_feedback"]["kd_nm"] == 14.2
    assert by_name["789"]["assay_feedback"]["kd_nm"] == 5.5
    # The unmatched complex stays honestly unmeasured rather than borrowing the bad row.
    assert by_name["456"]["assay_feedback"] is None

    # And the skip is loud, naming both the source file and the reason.
    skips = [w for w in res["sidecar_warnings"] if "unusable identifier" in w["error"]]
    assert len(skips) == 1, f"expected exactly one skip warning, got {res['sidecar_warnings']}"
    assert skips[0]["file"] == "assay_results.json"
    assert "candidate_id" in skips[0]["error"]
    assert "dict" in skips[0]["error"]


def test_record_with_no_identifier_at_all_still_warns(tmp_path: Path):
    """A record carrying no id field used to vanish without trace; it must now be reported."""
    tdir = _make_assay_dir(
        tmp_path,
        [
            {"candidate_id": 123, "kd_nm": 14.2, "assay_status": "PASS"},
            {"plate": "P1", "well": "B2", "kd_nm": 7.0, "assay_status": "PASS"},
        ],
    )

    res = triage_folder(tdir)
    skips = [w for w in res["sidecar_warnings"] if "unusable identifier" in w["error"]]
    assert len(skips) == 1, f"expected a warning for the id-less record, got {res['sidecar_warnings']}"
    assert skips[0]["file"] == "assay_results.json"
    assert "no candidate id field present" in skips[0]["error"]
