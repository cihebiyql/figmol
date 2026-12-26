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


def _figdock_dir(tmp_path: Path, complexes: list[dict], poses: list[dict], *, decoy: str | None = None) -> Path:
    """Folder with a `figdock_triage_bundle.v2` Shape B bundle (top-level `ranked_poses`)."""
    tdir = tmp_path / "figdock_shape_b"
    tdir.mkdir()
    shutil.copy(BENCH / "1M17.cif", tdir / "rank01_erlotinib.cif")
    shutil.copy(BENCH / "5O45.cif", tdir / "rank02_cyc57.cif")
    if decoy:
        shutil.copy(BENCH / "6M0J.cif", tdir / decoy)
    (tdir / "figdock_scores.json").write_text(
        json.dumps(
            {
                "schema": "figdock_triage_bundle.v2",
                "figdock_version": "0.1.0",
                "complexes": complexes,
                "ranked_poses": poses,
            }
        ),
        encoding="utf-8",
    )
    return tdir


def test_integer_ligand_id_keeps_its_complex_cif_pairing(tmp_path: Path):
    """An integral `ligand_id` must still pair each pose to the `complex_cif` FigDock declared."""
    tdir = _figdock_dir(
        tmp_path,
        [
            {"rank": 1, "ligand_id": 7, "complex_cif": "rank01_erlotinib.cif"},
            {"rank": 2, "ligand_id": 8, "complex_cif": "rank02_cyc57.cif"},
        ],
        [
            {"ligand_id": 7, "engine": "vina", "vina_kcal_mol": -9.42},
            {"ligand_id": 8, "engine": "vina", "vina_kcal_mol": -8.15},
        ],
    )

    res = triage_folder(tdir)
    by_name = {c["name"]: c for c in res["candidates"]}
    assert by_name["rank01_erlotinib"]["vina_kcal_mol"] == -9.42, "integer ligand_id lost its pairing"
    assert by_name["rank02_cyc57"]["vina_kcal_mol"] == -8.15


def test_integer_ligand_id_does_not_attach_scores_to_an_unrelated_structure(tmp_path: Path):
    """The misattribution case: a decoy `7.cif` must not absorb ligand_id 7's docking score."""
    tdir = _figdock_dir(
        tmp_path,
        [{"rank": 1, "ligand_id": 7, "complex_cif": "rank01_erlotinib.cif"}],
        [{"ligand_id": 7, "engine": "vina", "vina_kcal_mol": -9.42}],
        decoy="7.cif",
    )

    res = triage_folder(tdir)
    by_name = {c["name"]: c for c in res["candidates"]}
    assert by_name["rank01_erlotinib"]["vina_kcal_mol"] == -9.42
    assert by_name["7"]["vina_kcal_mol"] is None, "docking score was attached to the wrong structure"
    assert by_name["rank02_cyc57"]["vina_kcal_mol"] is None


def test_duplicate_integer_ligand_id_is_guarded_and_warned(tmp_path: Path):
    """An ambiguous integral `ligand_id` must hit the duplicate guard, not slip past it unnoticed."""
    tdir = _figdock_dir(
        tmp_path,
        [
            {"rank": 1, "ligand_id": 7, "complex_cif": "rank01_erlotinib.cif"},
            {"rank": 2, "ligand_id": 7, "complex_cif": "rank02_cyc57.cif"},
        ],
        [{"ligand_id": 7, "engine": "vina", "vina_kcal_mol": -9.42}],
        decoy="7.cif",
    )

    res = triage_folder(tdir)
    by_name = {c["name"]: c for c in res["candidates"]}
    # Ambiguous -> the score must land nowhere at all, least of all on the decoy.
    assert by_name["rank01_erlotinib"]["vina_kcal_mol"] is None
    assert by_name["rank02_cyc57"]["vina_kcal_mol"] is None
    assert by_name["7"]["vina_kcal_mol"] is None

    dups = [w for w in res["sidecar_warnings"] if "duplicate ligand_id" in w["error"]]
    assert len(dups) == 1, f"duplicate integer ligand_id was not reported: {res['sidecar_warnings']}"
    assert "'7'" in dups[0]["error"]


def test_numeric_zero_in_a_path_field_does_not_shadow_a_valid_candidate_id(tmp_path: Path):
    """`rel_path: 0` is not a path; it must not win precedence over a usable `candidate_id`."""
    tdir = tmp_path / "zero_shadow"
    tdir.mkdir()
    shutil.copy(BENCH / "1M17.cif", tdir / "rank01_erlotinib.cif")
    (tdir / "assay_results.json").write_text(
        json.dumps(
            {
                "schema": "assaylink.figmol_sidecar.v1",
                "assays": [
                    {"rel_path": 0, "candidate_id": "rank01_erlotinib", "kd_nm": 14.2, "assay_status": "PASS"},
                ],
            }
        ),
        encoding="utf-8",
    )

    res = triage_folder(tdir)
    by_name = {c["name"]: c for c in res["candidates"]}
    af = by_name["rank01_erlotinib"]["assay_feedback"]
    assert af is not None, "numeric 0 in rel_path shadowed a valid candidate_id"
    assert af["kd_nm"] == 14.2

    fallbacks = [w for w in res["sidecar_warnings"] if "fell back to" in w["error"]]
    assert len(fallbacks) == 1, f"the junk rel_path was not reported: {res['sidecar_warnings']}"
    assert "rel_path" in fallbacks[0]["error"]


def test_warning_cap_reports_the_true_total_and_how_many_are_hidden(tmp_path: Path):
    """Hitting the retention cap must never imply the kept warnings are all the problems."""
    tdir = tmp_path / "cap"
    tdir.mkdir()
    shutil.copy(BENCH / "1M17.cif", tdir / "rank01_erlotinib.cif")
    (tdir / "assay_results.json").write_text(
        json.dumps(
            {
                "schema": "assaylink.figmol_sidecar.v1",
                "assays": [{"candidate_id": {"bad": i}, "kd_nm": float(i)} for i in range(40)],
            }
        ),
        encoding="utf-8",
    )

    res = triage_folder(tdir)
    assert res["sidecar_warning_count"] == 40, "the reported count was truncated to the retention cap"
    assert res["sidecar_warnings_shown"] == 24
    assert res["sidecar_warnings_suppressed"] == 16
    # The list itself carries an explicit notice, so a list-only consumer is not misled either.
    notice = res["sidecar_warnings"][-1]
    assert "16 more sidecar warning(s) not shown" in notice["error"]
    assert "40 total" in notice["error"]


# --- Round-3 invariants ------------------------------------------------------------------
# 1. A record that matches no structure must always produce a warning, whichever field or code
#    path got it there.
# 2. A rejected or skipped field value must always produce a warning naming field, value, reason.
# 3. Whether a warning fires must never depend on a key merely *existing* -- only on whether a
#    skip or a non-match actually happened.


def _bundle_dir(tmp_path: Path, bundle: dict, name: str) -> Path:
    tdir = tmp_path / name
    tdir.mkdir()
    shutil.copy(BENCH / "1M17.cif", tdir / "erlotinib.cif")
    shutil.copy(BENCH / "5O45.cif", tdir / "cyc57.cif")
    (tdir / "figdock_scores.json").write_text(json.dumps(bundle), encoding="utf-8")
    return tdir


def test_unresolvable_path_id_falls_back_to_alias_and_says_the_path_is_broken(tmp_path: Path):
    """A `rel_path` that names no existing file must not cost the record its only other match."""
    tdir = _bundle_dir(
        tmp_path,
        {
            "schema": "figdock.triage_sidecar.v1",
            "rel_path": "poses/does_not_exist.cif",
            "ligand_id": "erlotinib",
            "engine": "vina",
            "vina_kcal_mol": -9.42,
        },
        "broken_path",
    )

    res = triage_folder(tdir)
    by_name = {c["name"]: c for c in res["candidates"]}
    assert by_name["erlotinib"]["vina_kcal_mol"] == -9.42, "broken rel_path suppressed the ligand_id fallback"

    broken = [w for w in res["sidecar_warnings"] if "does not resolve" in w["error"]]
    assert len(broken) == 1, f"the unresolvable path was not reported: {res['sidecar_warnings']}"
    assert "does_not_exist.cif" in broken[0]["error"]
    assert "rel_path" in broken[0]["error"]


def test_unpaired_pose_warns_even_when_rel_path_key_exists_but_is_empty(tmp_path: Path):
    """Invariant 3: an empty-string `rel_path` is a key that carries no path, so it must not mute."""
    tdir = _bundle_dir(
        tmp_path,
        {
            "schema": "figdock_triage_bundle.v2",
            "complexes": [{"ligand_id": "other", "complex_cif": "cyc57.cif"}],
            "ranked_poses": [
                {"ligand_id": "nosuchligand", "rel_path": "", "engine": "vina", "vina_kcal_mol": -9.42}
            ],
        },
        "empty_rel_path",
    )

    res = triage_folder(tdir)
    assert res["sidecar_warning_count"] > 0, "an unpaired, unmatched pose produced no warning at all"
    unpaired = [w for w in res["sidecar_warnings"] if "matches no complex_cif" in w["error"]]
    assert len(unpaired) == 1, f"the no-pairing warning was muted by the bare key: {res['sidecar_warnings']}"
    # Invariant 1: it also matched nothing, which is reported independently of why.
    unmatched = [w for w in res["sidecar_warnings"] if "matched no structure" in w["error"]]
    assert len(unmatched) == 1, f"the unmatched record was not reported: {res['sidecar_warnings']}"


def test_shape_a_non_string_complex_cif_is_reported_not_silently_dropped(tmp_path: Path):
    """Invariant 2: dropping a nested complex for an unusable `complex_cif` must be said out loud."""
    tdir = _bundle_dir(
        tmp_path,
        {
            "schema": "figdock_triage_bundle.v2",
            "complexes": [
                {
                    "ligand_id": "erlotinib",
                    "complex_cif": "erlotinib.cif",
                    "ranked_poses": [{"pose_rank": 1, "engine": "vina", "vina_kcal_mol": -9.42}],
                },
                {
                    "ligand_id": "cyc57",
                    "complex_cif": 12345,
                    "ranked_poses": [{"pose_rank": 1, "engine": "vina", "vina_kcal_mol": -8.15}],
                },
            ],
        },
        "shape_a_bad_cif",
    )

    res = triage_folder(tdir)
    by_name = {c["name"]: c for c in res["candidates"]}
    assert by_name["erlotinib"]["vina_kcal_mol"] == -9.42
    assert by_name["cyc57"]["vina_kcal_mol"] is None

    dropped = [w for w in res["sidecar_warnings"] if "unusable complex_cif" in w["error"]]
    assert len(dropped) == 1, f"the dropped Shape A complex was not reported: {res['sidecar_warnings']}"
    assert "12345" in dropped[0]["error"]
    assert "complexes[1]" in dropped[0]["error"]
