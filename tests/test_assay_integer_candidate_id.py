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

from figmol.science.batch_triage import (
    _SIDECAR_WARNING_LIMIT,
    _resolve_sidecar_path,
    triage_folder,
)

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
    # One of the shown slots is reserved for the trailing notice, so the real warnings shown plus
    # the suppressed ones must still account for every problem found.
    assert res["sidecar_warnings_shown"] == _SIDECAR_WARNING_LIMIT
    real_shown = res["sidecar_warnings_shown"] - 1
    assert real_shown + res["sidecar_warnings_suppressed"] == 40
    # The list itself carries an explicit notice, so a list-only consumer is not misled either.
    notice = res["sidecar_warnings"][-1]
    assert f"{res['sidecar_warnings_suppressed']} more sidecar warning(s) not shown" in notice["error"]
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


def test_unresolvable_path_id_yields_no_value_and_names_both_sides(tmp_path: Path):
    """Identity undecided: a declared path that resolves to nothing must NOT be replaced by a guess.

    Round 3 let the `ligand_id` alias stand in here, which turned missing data into data attached to
    the wrong structure. An undecided identity now yields no value at all, and the warning states
    both sides so a human can adjudicate.
    """
    tdir = tmp_path / "undecided"
    tdir.mkdir()
    shutil.copy(BENCH / "1M17.cif", tdir / "erlotinib.cif")
    shutil.copy(BENCH / "5O45.cif", tdir / "cyc57.cif")
    (tdir / "assay_results.json").write_text(
        json.dumps(
            {
                "schema": "assaylink.figmol_sidecar.v1",
                "assays": [
                    {"rel_path": "erlotinib_v2.cif", "ligand_id": "cyc57", "kd_nm": 5.0, "assay_status": "PASS"}
                ],
            }
        ),
        encoding="utf-8",
    )

    res = triage_folder(tdir)
    by_name = {c["name"]: c for c in res["candidates"]}
    assert by_name["cyc57"]["assay_feedback"] is None, "the alias guess was applied to an unmeasured structure"
    assert by_name["erlotinib"]["assay_feedback"] is None

    undecided = [w for w in res["sidecar_warnings"] if "identity undecided" in w["error"]]
    assert len(undecided) == 1, f"the undecided identity was not reported: {res['sidecar_warnings']}"
    msg = undecided[0]["error"]
    assert "erlotinib_v2.cif" in msg, "the declared path is missing from the warning"
    assert "cyc57" in msg, "the alias target is missing from the warning"
    assert "NOT used as a substitute" in msg


def test_stem_only_id_with_several_extension_candidates_is_undecided(tmp_path: Path):
    """One declared stem answered by both `.cif` and `.pdb` is ambiguous, so it must yield no value."""
    tdir = tmp_path / "multi_glob"
    tdir.mkdir()
    shutil.copy(BENCH / "1M17.cif", tdir / "erlotinib.cif")
    shutil.copy(BENCH / "1M17.cif", tdir / "erlotinib.pdb")
    (tdir / "assay_results.json").write_text(
        json.dumps({"schema": "assaylink.figmol_sidecar.v1", "assays": [{"rel_path": "erlotinib", "kd_nm": 5.0}]}),
        encoding="utf-8",
    )

    res = triage_folder(tdir)
    assert all(c["assay_feedback"] is None for c in res["candidates"]), "an ambiguous stem id still produced a value"
    undecided = [w for w in res["sidecar_warnings"] if "identity undecided" in w["error"]]
    assert len(undecided) == 1
    assert "erlotinib.cif" in undecided[0]["error"] and "erlotinib.pdb" in undecided[0]["error"]


def test_path_resolution_ignores_filesystem_case_folding(tmp_path: Path):
    """A wrong-case path must reach the same verdict on Windows/macOS as it does on Linux."""
    tdir = tmp_path / "case_fold"
    tdir.mkdir()
    shutil.copy(BENCH / "1M17.cif", tdir / "erlotinib.cif")
    # Proves the resolver is not merely relying on `Path.exists()`, which case-folds on this host.
    case_insensitive_fs = (tdir / "Erlotinib.cif").exists()
    assert _resolve_sidecar_path("Erlotinib.cif", tdir, tdir)[0] == "none"
    assert _resolve_sidecar_path("erlotinib.cif", tdir, tdir) == ("unique", ["erlotinib.cif"])

    (tdir / "assay_results.json").write_text(
        json.dumps({"schema": "assaylink.figmol_sidecar.v1", "assays": [{"rel_path": "Erlotinib.cif", "kd_nm": 5.0}]}),
        encoding="utf-8",
    )
    res = triage_folder(tdir)
    assert res["candidates"][0]["assay_feedback"] is None, (
        f"a case-mismatched path produced a value (case-insensitive fs={case_insensitive_fs})"
    )
    assert any("identity undecided" in w["error"] for w in res["sidecar_warnings"])


def test_identical_duplicate_records_are_not_reported_as_unused(tmp_path: Path):
    """Two byte-identical rows are one datum stated twice, not a conflict and not an unused record."""
    tdir = tmp_path / "identical_dupes"
    tdir.mkdir()
    shutil.copy(BENCH / "1M17.cif", tdir / "erlotinib.cif")
    (tdir / "assay_results.json").write_text(
        json.dumps(
            {
                "schema": "assaylink.figmol_sidecar.v1",
                "assays": [{"candidate_id": "erlotinib", "kd_nm": 5.0}, {"candidate_id": "erlotinib", "kd_nm": 5.0}],
            }
        ),
        encoding="utf-8",
    )

    res = triage_folder(tdir)
    assert res["candidates"][0]["assay_feedback"]["kd_nm"] == 5.0
    assert res["sidecar_warning_count"] == 0, f"identical duplicates produced a false warning: {res['sidecar_warnings']}"


def test_trailing_notice_is_inside_the_cap_and_accounting_adds_up(tmp_path: Path):
    """The "N more not shown" line must survive any consumer that re-applies the same cap."""
    tdir = tmp_path / "cap_notice"
    tdir.mkdir()
    shutil.copy(BENCH / "1M17.cif", tdir / "erlotinib.cif")
    (tdir / "assay_results.json").write_text(
        json.dumps(
            {
                "schema": "assaylink.figmol_sidecar.v1",
                "assays": [{"candidate_id": {"bad": i}, "kd_nm": float(i)} for i in range(43)],
            }
        ),
        encoding="utf-8",
    )

    res = triage_folder(tdir)
    shown = res["sidecar_warnings"]
    assert len(shown) <= _SIDECAR_WARNING_LIMIT, "the payload exceeds the cap, so re-capping would cut the notice"
    assert "more sidecar warning(s) not shown" in shown[-1]["error"]
    # Re-applying the cap is a no-op: the notice is still the last entry.
    assert shown[:_SIDECAR_WARNING_LIMIT][-1] is shown[-1]
    real_shown = len(shown) - 1
    assert real_shown + res["sidecar_warnings_suppressed"] == res["sidecar_warning_count"] == 43


def test_max_files_truncation_is_not_reported_as_unmatched_rows(tmp_path: Path):
    """Rows whose structure was never scanned must not be described as matching nothing."""
    tdir = tmp_path / "truncated"
    tdir.mkdir()
    for i in range(8):
        shutil.copy(BENCH / "1M17.cif", tdir / f"cand{i:02d}.cif")
    (tdir / "assay_results.json").write_text(
        json.dumps(
            {
                "schema": "assaylink.figmol_sidecar.v1",
                "assays": [{"candidate_id": f"cand{i:02d}", "kd_nm": float(i)} for i in range(8)],
            }
        ),
        encoding="utf-8",
    )

    res = triage_folder(tdir, max_files=3)
    assert res["scanned_count"] == 3
    assert not any("matched no structure" in w["error"] for w in res["sidecar_warnings"]), (
        f"truncated rows were blamed on the data: {res['sidecar_warnings']}"
    )
    trunc = [w for w in res["sidecar_warnings"] if "truncated at max_files" in w["error"]]
    assert len(trunc) == 1, f"the truncation was not explained: {res['sidecar_warnings']}"
    assert "5 row(s) unmatched" in trunc[0]["error"]
    assert "never scanned" in trunc[0]["error"]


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


def test_no_field_combination_can_turn_an_undecided_identity_back_into_a_value(tmp_path: Path):
    """The structural guarantee behind "undecided identity yields no value".

    Enumerates every path-like identifier as the winning key crossed with every other identifier
    field that could tempt a fallback. If any branch is ever added that guesses an object when the
    declared path does not resolve, one of these combinations starts producing a value and fails.
    """
    path_keys = ["rel_path", "complex_cif", "filename"]
    alias_keys = ["ligand_id", "candidate_id", "construct_id", "name", "stem", "design", "pose_id"]
    checked = 0
    for p_key in path_keys:
        for a_key in alias_keys:
            tdir = tmp_path / f"undecided_{p_key}_{a_key}"
            tdir.mkdir()
            shutil.copy(BENCH / "1M17.cif", tdir / "erlotinib.cif")
            shutil.copy(BENCH / "5O45.cif", tdir / "cyc57.cif")
            # The path-like key points nowhere; the alias names a real, different structure.
            record = {p_key: "erlotinib_v2.cif", a_key: "cyc57", "kd_nm": 5.0}
            (tdir / "assay_results.json").write_text(
                json.dumps({"schema": "assaylink.figmol_sidecar.v1", "assays": [record]}), encoding="utf-8"
            )
            res = triage_folder(tdir)
            if p_key == "filename" and a_key in ("candidate_id", "construct_id", "name", "stem"):
                # These outrank `filename`, so the broken path is never the winning identifier and
                # the alias is the record's real, unambiguous id -- a value here is correct.
                assert any(c["assay_feedback"] for c in res["candidates"])
                continue
            checked += 1
            assert all(c["assay_feedback"] is None for c in res["candidates"]), (
                f"{p_key}+{a_key}: an undecided identity produced a value on "
                f"{[c['name'] for c in res['candidates'] if c['assay_feedback']]}"
            )
            assert any("identity undecided" in w["error"] for w in res["sidecar_warnings"]), (
                f"{p_key}+{a_key}: undecided identity was not reported"
            )
    # rel_path x7 + complex_cif x7 + filename x3 (design/pose_id/ligand_id rank below it).
    assert checked == 17, f"expected 17 undecided combinations, exercised {checked}"
