"""Regression suite for integer-typed AssayLink `candidate_id` silently dropping a whole assay file.

Before the fix, `_load_bundle_and_assay_sidecars` required every sidecar identifier to already be a
`str`; a JSON/CSV export writing `"candidate_id": 123` instead of `"candidate_id": "123"` had every
record `continue`d without a single warning, so an entire assay file vanished while `triage_folder`
still reported success and downstream dry/wet concordance silently fell back to "unmeasured".
"""

from __future__ import annotations

import inspect
import json
import shutil
from pathlib import Path

from figmol.science.batch_triage import (
    _SIDECAR_WARNING_LIMIT,
    _resolve_sidecar_path,
    _ScannedStructures,
    _SidecarLayerIndex,
    _SidecarWarnings,
    detect_model_provenance_and_metrics,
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

    fallbacks = [w for w in res["sidecar_warnings"] if "identified by candidate_id=" in w["error"]]
    assert len(fallbacks) == 1, f"the junk rel_path was not reported: {res['sidecar_warnings']}"
    assert "rel_path" in fallbacks[0]["error"]
    assert "numeric value 0" in fallbacks[0]["error"], "the reason for rejecting rel_path is not stated"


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
    assert "ligand_id='cyc57' -> cyc57.cif" in msg, "the warning must say where the alias points"
    assert "NOT used as substitutes" in msg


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
    # Each affected row must be individually explained as truncation-caused rather than blamed on
    # the data, and must NOT have borrowed a same-named structure that happened to be scanned.
    trunc = [w for w in res["sidecar_warnings"] if "never scanned" in w["error"]]
    assert len(trunc) == 5, f"the truncation was not explained per row: {res['sidecar_warnings']}"
    assert all("max_files=3" in w["error"] for w in trunc)
    assert all("identity undecided" in w["error"] for w in trunc)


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
    # Invariant 1: it also matched nothing, which is reported independently of why. The uniqueness
    # gate now rejects it at ingest ("matches no scanned structure"); before that it was reported
    # after the scan ("matched no structure"). Either phrasing satisfies the invariant, but one of
    # them must be present.
    unmatched = [
        w
        for w in res["sidecar_warnings"]
        if "matched no structure" in w["error"] or "matches no scanned structure" in w["error"]
    ]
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


def _value_carriers(res: dict, tdir: Path) -> list[str]:
    """Relative paths of every scanned structure that ended up carrying an assay value."""
    out = []
    for c in res["candidates"]:
        af = c.get("assay_feedback")
        if isinstance(af, dict) and any(
            af.get(k) is not None for k in ("kd_nm", "kd_nm_upper_bound", "ki_nm", "ic50_nm", "ec50_nm")
        ):
            out.append(Path(c["path"]).relative_to(tdir).as_posix())
    return sorted(out)


def _dry_value_carriers(res: dict, tdir: Path) -> list[str]:
    """Relative paths of every scanned structure that received a FigDock dry-side docking score."""
    out = []
    for c in res["candidates"]:
        if c.get("vina_kcal_mol") is not None:
            out.append(Path(c["path"]).relative_to(tdir).as_posix())
    return sorted(out)


def _single_bundle_folder(tmp_path: Path, name: str, files: dict[str, str], record: dict) -> Path:
    tdir = tmp_path / name
    for rel, src in files.items():
        dest = tdir / rel
        dest.parent.mkdir(parents=True, exist_ok=True)
        shutil.copy(BENCH / src, dest)
    (tdir / "triage_bundle.json").write_text(
        json.dumps({"schema": "figdock.triage_sidecar.v1", "candidates": [record]}), encoding="utf-8"
    )
    return tdir


def _single_record_folder(tmp_path: Path, name: str, files: dict[str, str], record: dict) -> Path:
    tdir = tmp_path / name
    for rel, src in files.items():
        dest = tdir / rel
        dest.parent.mkdir(parents=True, exist_ok=True)
        shutil.copy(BENCH / src, dest)
    (tdir / "assay_results.json").write_text(
        json.dumps({"schema": "assaylink.figmol_sidecar.v1", "assays": [record]}), encoding="utf-8"
    )
    return tdir


def test_bare_name_matching_several_structures_is_undecided(tmp_path: Path):
    """A non-path identifier must face the same uniqueness test as a path one."""
    tdir = _single_record_folder(
        tmp_path, "bare_ambiguous", {"x.cif": "1M17.cif", "x.mmcif": "5O45.cif"}, {"candidate_id": "x", "kd_nm": 5.0}
    )
    res = triage_folder(tdir)
    assert _value_carriers(res, tdir) == [], "one value was pasted onto several structures"
    undecided = [w for w in res["sidecar_warnings"] if "identity undecided" in w["error"]]
    assert len(undecided) == 1, f"the ambiguous bare name was not reported: {res['sidecar_warnings']}"
    assert "candidate_id='x'" in undecided[0]["error"]
    assert "2 scanned structures" in undecided[0]["error"]


def test_path_and_non_path_identifiers_reach_the_same_verdict(tmp_path: Path):
    """The same ambiguity must not be caught on one key and waved through on another."""
    files = {"x.cif": "1M17.cif", "x.mmcif": "5O45.cif"}
    verdicts = {}
    for key in ("rel_path", "candidate_id", "name", "construct_id", "ligand_id", "pose_id"):
        tdir = _single_record_folder(tmp_path, f"same_verdict_{key}", files, {key: "x", "kd_nm": 5.0})
        res = triage_folder(tdir)
        verdicts[key] = (
            tuple(_value_carriers(res, tdir)),
            sum("identity undecided" in w["error"] for w in res["sidecar_warnings"]),
        )
    assert set(verdicts.values()) == {((), 1)}, f"identifier kinds disagree: {verdicts}"


def test_resolved_path_does_not_leak_to_a_same_named_sibling_extension(tmp_path: Path):
    """`x.cif` must stay on `x.cif` and never reach `x.mmcif` via an extension-stripped alias."""
    tdir = _single_record_folder(
        tmp_path, "sibling_ext", {"x.cif": "1M17.cif", "x.mmcif": "5O45.cif"}, {"rel_path": "x.cif", "kd_nm": 5.0}
    )
    res = triage_folder(tdir)
    assert _value_carriers(res, tdir) == ["x.cif"], "the value leaked to the sibling extension"


def test_resolved_subdirectory_path_does_not_leak_to_the_root(tmp_path: Path):
    """A uniquely resolving `sub/x.cif` must not also land on a root `x.cif` via the stem map."""
    tdir = _single_record_folder(
        tmp_path, "subdir_leak", {"sub/x.cif": "1M17.cif", "x.cif": "5O45.cif"}, {"rel_path": "sub/x.cif", "kd_nm": 5.0}
    )
    res = triage_folder(tdir)
    assert _value_carriers(res, tdir) == ["sub/x.cif"], "the value leaked out of the declared directory"


def test_declared_file_excluded_by_max_files_is_not_swapped_for_a_namesake(tmp_path: Path):
    """The declared structure was never scanned, so no same-named structure may stand in for it."""
    tdir = _single_record_folder(
        tmp_path, "trunc_swap", {"a/x.cif": "1M17.cif", "b/x.cif": "5O45.cif"}, {"rel_path": "b/x.cif", "kd_nm": 5.0}
    )
    res = triage_folder(tdir, max_files=1)
    assert _value_carriers(res, tdir) == [], "the value was attached to a namesake that was scanned instead"
    undecided = [w for w in res["sidecar_warnings"] if "identity undecided" in w["error"]]
    assert len(undecided) == 1, f"the truncation-caused non-match was not reported: {res['sidecar_warnings']}"
    assert "never scanned" in undecided[0]["error"]
    assert "max_files=1" in undecided[0]["error"]


def test_no_field_combination_can_turn_an_undecided_identity_back_into_a_value(tmp_path: Path):
    """The structural guarantee behind "undecided identity yields no value".

    Enumerates every path-like identifier as the winning key crossed with every other identifier
    field that could tempt a fallback. If any branch is ever added that guesses an object when the
    declared path does not resolve, one of these combinations starts producing a value and fails.
    """
    # Every identifier key, path-shaped or not, crossed with every kind of undecided identity.
    id_keys = ["rel_path", "complex_cif", "filename", "candidate_id", "construct_id", "name", "stem", "pose_id"]
    # (folder layout, identifier value, max_files) -> the identity cannot be pinned to one structure
    undecided_kinds = {
        "missing": ({"erlotinib.cif": "1M17.cif", "cyc57.cif": "5O45.cif"}, "erlotinib_v2.cif", None),
        "ambiguous_stem": ({"x.cif": "1M17.cif", "x.mmcif": "5O45.cif"}, "x", None),
        "ambiguous_named": ({"x.cif": "1M17.cif", "x.mmcif": "5O45.cif"}, "x", None),
        "unscanned": ({"a/x.cif": "1M17.cif", "b/x.cif": "5O45.cif"}, "b/x.cif", 1),
    }
    for kind, (files, ident, max_files) in undecided_kinds.items():
        for id_key in id_keys:
            tdir = _single_record_folder(
                tmp_path, f"kind_{kind}_{id_key}", files, {id_key: ident, "kd_nm": 5.0}
            )
            res = triage_folder(tdir) if max_files is None else triage_folder(tdir, max_files=max_files)
            assert _value_carriers(res, tdir) == [], (
                f"{kind}/{id_key}: an undecided identity produced a value on {_value_carriers(res, tdir)}"
            )
            assert any("identity undecided" in w["error"] for w in res["sidecar_warnings"]), (
                f"{kind}/{id_key}: undecided identity was not reported: {res['sidecar_warnings']}"
            )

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


# --- Round-6: no inert switches, and semantic collapses must explain themselves ----------


def test_lookup_has_no_inert_allow_bare_stem_switch():
    """Bare-name resolution moved to ingest, so a `allow_bare_stem` knob would be a lie.

    A parameter that is still accepted but no longer does anything is worse than none: the next
    reader assumes it still gates something.
    """
    assert "allow_bare_stem" not in inspect.signature(_SidecarLayerIndex.lookup).parameters
    assert "allow_bare_stem" not in inspect.signature(detect_model_provenance_and_metrics).parameters


def test_sidecar_layer_index_requires_the_scanned_structure_set():
    """There must be no construction that skips the uniqueness gate."""
    param = inspect.signature(_SidecarLayerIndex.__init__).parameters["scan"]
    assert param.default is inspect.Parameter.empty, "scan is optional again, which re-opens the bypass"


def test_truncation_cannot_promote_an_ambiguous_identifier_to_a_value(tmp_path: Path):
    """Cutting the scan short must lower certainty, never raise it.

    `x` is ambiguous across the full file list. Truncating the scan so only `x.cif` survives must
    NOT turn that into a confident single match -- the ambiguity is judged on the full list.
    """
    tdir = _single_record_folder(
        tmp_path, "namesake_unscanned", {"x.cif": "1M17.cif", "x.mmcif": "5O45.cif"}, {"candidate_id": "x", "kd_nm": 5.0}
    )
    res = triage_folder(tdir, max_files=1)
    assert _value_carriers(res, tdir) == [], "truncation promoted an ambiguous identifier to a value"
    undecided = [w for w in res["sidecar_warnings"] if "identity undecided" in w["error"]]
    assert len(undecided) == 1, f"the truncated ambiguity was not reported: {res['sidecar_warnings']}"
    msg = undecided[0]["error"]
    assert "matches 2 structure files" in msg
    assert "survived the truncated scan" in msg and "max_files=1" in msg


def test_extension_mismatch_is_named_rather_than_reported_as_a_missing_file(tmp_path: Path):
    """`x.cif` declared while only `x.mmcif` was scanned is an extension problem, and must read so."""
    tdir = _single_record_folder(
        tmp_path, "ext_mismatch", {"x.mmcif": "5O45.cif"}, {"rel_path": "x.cif", "kd_nm": 5.0}
    )
    res = triage_folder(tdir)
    assert _value_carriers(res, tdir) == []
    undecided = [w for w in res["sidecar_warnings"] if "identity undecided" in w["error"]]
    assert len(undecided) == 1
    msg = undecided[0]["error"]
    assert "declared extension '.cif' does not match" in msg, f"read as a missing file instead: {msg}"
    assert "x.mmcif" in msg, "the scanned file that does share the name is not named"
    assert "matches no scanned structure" not in msg


# --- Round-6 invariants ------------------------------------------------------------------
# A. An identifier that declares a directory resolves ONLY inside it; folder-wide completion is
#    reserved for a bare name with no separator.
# B. Truncating the scan can only lower certainty: ambiguity is judged on the full discovered
#    list, so a competitor removed by `max_files` cannot promote a match to "unique".
# C. The reason printed in a warning is the reason that actually applied.


def test_declared_directory_is_never_escaped_by_global_name_completion(tmp_path: Path):
    """Invariant A: a nonexistent declared directory is undecided, not a folder-wide guess."""
    for ident, declared in (("no/cyc57", "no"), ("sub/x", "sub"), ("deep/nested/cyc57", "deep/nested")):
        tdir = _single_record_folder(
            tmp_path,
            f"declared_dir_{declared.replace('/', '_')}",
            {"cyc57.cif": "5O45.cif", "x.cif": "1M17.cif"},
            {"rel_path": ident, "kd_nm": 5.0},
        )
        res = triage_folder(tdir)
        assert _value_carriers(res, tdir) == [], f"{ident}: completed across directories to a namesake"
        undecided = [w for w in res["sidecar_warnings"] if "identity undecided" in w["error"]]
        assert len(undecided) == 1, f"{ident}: not reported: {res['sidecar_warnings']}"
        assert f"declared directory '{declared}' is not in the scanned set" in undecided[0]["error"]
        assert "NOT substituted" in undecided[0]["error"]


def test_bare_name_without_a_separator_still_resolves_folder_wide(tmp_path: Path):
    """Invariant A, other half: dry-side bare names resolve folder-wide, while wet-lab bare names refuse cross-dir."""
    dry_dir = _single_bundle_folder(
        tmp_path,
        "bare_still_global_dry",
        {"sub/only.cif": "1M17.cif"},
        {"candidate_id": "only", "generator": "figdock:vina", "vina_kcal_mol": -9.4},
    )
    dry_res = triage_folder(dry_dir)
    assert _dry_value_carriers(dry_res, dry_dir) == ["sub/only.cif"]

    # Wet-lab layers enforce the stricter refusal: root bare stem must never attach across directories.
    wet_dir = _single_record_folder(
        tmp_path, "bare_wet_refused", {"sub/only.cif": "1M17.cif"}, {"candidate_id": "only", "kd_nm": 5.0}
    )
    wet_res = triage_folder(wet_dir)
    assert _value_carriers(wet_res, wet_dir) == []
    assert wet_res["candidates"][0]["assay_identity_rejected"] == "wetlab_bare_stem_match_rejected"


def test_empty_path_field_is_not_reported_as_a_missing_field(tmp_path: Path):
    """Invariant C: `rel_path: ""` is present and empty, not absent."""
    tdir = _single_record_folder(tmp_path, "empty_path_key", {"x.cif": "1M17.cif"}, {"rel_path": "", "kd_nm": 5.0})
    res = triage_folder(tdir)
    skips = [w for w in res["sidecar_warnings"] if "unusable identifier" in w["error"]]
    assert len(skips) == 1
    assert "rel_path present but empty" in skips[0]["error"]
    assert "no candidate id field present" not in skips[0]["error"]


def test_conflicting_duplicate_is_not_also_blamed_for_matching_nothing(tmp_path: Path):
    """Invariant C: the conflict is the reason; "matched no structure" would be a second, wrong one."""
    tdir = tmp_path / "conflict_once"
    tdir.mkdir()
    shutil.copy(BENCH / "1M17.cif", tdir / "x.cif")
    (tdir / "assay_results.json").write_text(
        json.dumps(
            {
                "schema": "assaylink.figmol_sidecar.v1",
                "assays": [{"candidate_id": "x", "kd_nm": 5.0}, {"candidate_id": "x", "kd_nm": 9.9}],
            }
        ),
        encoding="utf-8",
    )
    res = triage_folder(tdir)
    assert _value_carriers(res, tdir) == []
    assert not any("matched no structure" in w["error"] for w in res["sidecar_warnings"]), (
        f"the conflict was also blamed on a non-match: {res['sidecar_warnings']}"
    )
    assert sum("ambiguous duplicate record" in w["error"] for w in res["sidecar_warnings"]) == 1


def test_ambiguity_says_when_a_candidate_could_not_be_parsed(tmp_path: Path):
    """Invariant C: an unreadable candidate is why the ambiguity cannot be cleared by hand."""
    tdir = tmp_path / "unparsable_sibling"
    tdir.mkdir()
    shutil.copy(BENCH / "1M17.cif", tdir / "x.cif")
    (tdir / "x.mmcif").write_bytes(b"")
    (tdir / "assay_results.json").write_text(
        json.dumps({"schema": "assaylink.figmol_sidecar.v1", "assays": [{"candidate_id": "x", "kd_nm": 5.0}]}),
        encoding="utf-8",
    )
    res = triage_folder(tdir)
    assert _value_carriers(res, tdir) == []
    notes = [w for w in res["sidecar_warnings"] if "could not be parsed as structures" in w["error"]]
    assert len(notes) == 1, f"the unparsable candidate was not named: {res['sidecar_warnings']}"
    assert "x.mmcif" in notes[0]["error"]


def test_a_junk_identifier_field_outranked_by_a_good_one_is_still_reported(tmp_path: Path):
    """Invariant C: being outranked is not a reason to say nothing about a malformed field."""
    tdir = _single_record_folder(
        tmp_path, "outranked_junk", {"x.cif": "1M17.cif"}, {"candidate_id": "x", "filename": {"oops": 1}, "kd_nm": 5.0}
    )
    res = triage_folder(tdir)
    assert _value_carriers(res, tdir) == ["x.cif"], "the good identifier should still apply"
    reported = [w for w in res["sidecar_warnings"] if "filename" in w["error"]]
    assert len(reported) == 1, f"the junk filename was silently ignored: {res['sidecar_warnings']}"
    assert "unsupported id type dict" in reported[0]["error"]


# --- Round-7: information that must always be visible cannot depend on list position ------


def test_unparsable_candidate_note_rides_inside_the_ambiguity_warning(tmp_path: Path):
    """The explanation must live in the ambiguity warning itself, not in a droppable extra entry.

    With 61 warnings against a 24-entry retention cap, a separately appended note lands past the
    cap and disappears. Folded into the ambiguity warning it survives exactly as long as the
    verdict it explains.
    """
    tdir = tmp_path / "noisy_unparsable"
    tdir.mkdir()
    shutil.copy(BENCH / "1M17.cif", tdir / "x.cif")
    (tdir / "x.mmcif").write_bytes(b"")  # discovered, but unparsable
    records = [{"candidate_id": "x", "kd_nm": 5.0}]
    records += [{"candidate_id": {"junk": i}, "kd_nm": 1.0} for i in range(60)]
    (tdir / "assay_results.json").write_text(
        json.dumps({"schema": "assaylink.figmol_sidecar.v1", "assays": records}), encoding="utf-8"
    )

    res = triage_folder(tdir)
    assert res["sidecar_warning_count"] > _SIDECAR_WARNING_LIMIT, "the cap must actually be under pressure"
    assert res["sidecar_warnings_suppressed"] > 0

    ambiguity = [w for w in res["sidecar_warnings"] if "identity undecided" in w["error"]]
    assert len(ambiguity) == 1, f"the ambiguity verdict itself was lost: {res['sidecar_warnings'][:3]}"
    assert "could not be parsed as structures" in ambiguity[0]["error"], (
        "the explanation was separated from the verdict and dropped by the cap"
    )
    assert "x.mmcif" in ambiguity[0]["error"]
    # And it must not ALSO exist as a standalone entry that could drift away from the verdict.
    standalone = [w for w in res["sidecar_warnings"] if w["error"].startswith("identifier '")]
    assert standalone == [], f"the note is still appended separately: {standalone}"


def test_wrong_export_root_is_named_as_such_not_as_a_missing_file(tmp_path: Path):
    """A declared directory outside the scan is most often a wrong export root; say so."""
    tdir = _single_record_folder(
        tmp_path, "wrong_root", {"cyc57.cif": "5O45.cif"}, {"rel_path": "exports/run12/cyc57", "kd_nm": 5.0}
    )
    res = triage_folder(tdir)
    assert _value_carriers(res, tdir) == []
    undecided = [w for w in res["sidecar_warnings"] if "identity undecided" in w["error"]]
    assert len(undecided) == 1
    msg = undecided[0]["error"]
    assert "declared directory 'exports/run12' is not in the scanned set" in msg
    assert "root directory probably differs from the scanned folder" in msg, (
        "a wrong export root reads as a missing file"
    )


def test_every_truncation_caused_undecided_verdict_names_the_truncation(tmp_path: Path):
    """Invariant B's visibility half: if truncation is why, the warning has to say max_files."""
    cases = {
        # identifier -> folder layout; each is undecided only because max_files cut the scan short
        "ambiguous_across_full_list": ({"x.cif": "1M17.cif", "x.mmcif": "5O45.cif"}, "x"),
        "declared_file_truncated_away": ({"a/x.cif": "1M17.cif", "b/x.cif": "5O45.cif"}, "b/x.cif"),
        "declared_dir_truncated_away": ({"a/x.cif": "1M17.cif", "b/y.cif": "5O45.cif"}, "b/nothere"),
        "bare_name_truncated_away": ({"a.cif": "1M17.cif", "zz.cif": "5O45.cif"}, "zz"),
    }
    for label, (files, ident) in cases.items():
        tdir = _single_record_folder(tmp_path, f"trunc_{label}", files, {"rel_path": ident, "kd_nm": 5.0})
        res = triage_folder(tdir, max_files=1)
        assert _value_carriers(res, tdir) == [], f"{label}: produced a value"
        undecided = [w for w in res["sidecar_warnings"] if "identity undecided" in w["error"]]
        assert len(undecided) == 1, f"{label}: not reported: {res['sidecar_warnings']}"
        assert "max_files=1" in undecided[0]["error"], (
            f"{label}: truncation is the cause but is not named: {undecided[0]['error']}"
        )


# --- Round-8 -----------------------------------------------------------------------------
# Identity is a function of the FULL file list alone. `max_files` may withhold a value, never
# redirect it to a different structure.


def test_a_bare_name_lands_on_the_same_structure_whatever_max_files_is(tmp_path: Path):
    """The silent swap: `x` meant root `x.cif`, but truncation made it mean `a/x.cif` instead.

    The property pinned here is stronger than "it no longer swaps": whatever max_files is, the set
    of structures carrying the value must be a SUBSET of what an untruncated run produced. Values
    may be withheld; they may never move.
    """
    files = {"a/x.cif": "1M17.cif", "x.cif": "5O45.cif"}
    baseline_dir = _single_record_folder(tmp_path, "bare_baseline", files, {"candidate_id": "x", "kd_nm": 5.0})
    baseline = _value_carriers(triage_folder(baseline_dir), baseline_dir)
    assert baseline == ["x.cif"], f"unexpected baseline landing: {baseline}"

    for cap in (1, 2, 3):
        tdir = _single_record_folder(tmp_path, f"bare_cap_{cap}", files, {"candidate_id": "x", "kd_nm": 5.0})
        res = triage_folder(tdir, max_files=cap)
        carriers = _value_carriers(res, tdir)
        assert set(carriers) <= set(baseline), (
            f"max_files={cap} moved the value to a different structure: {carriers} vs baseline {baseline}"
        )
        if carriers != baseline:
            # Withholding is allowed, but only with an explanation naming the truncation.
            undecided = [w for w in res["sidecar_warnings"] if "identity undecided" in w["error"]]
            assert len(undecided) == 1, f"max_files={cap} withheld silently: {res['sidecar_warnings']}"
            assert "never scanned" in undecided[0]["error"]
            assert "NOT substituted" in undecided[0]["error"]


def test_identity_is_decided_on_the_full_list_for_every_identifier_shape(tmp_path: Path):
    """Same subset property across identifier shapes, so no single shape keeps a private rule."""
    files = {"a/x.cif": "1M17.cif", "x.cif": "5O45.cif"}
    for key in ("candidate_id", "rel_path", "name", "stem", "ligand_id", "pose_id"):
        base_dir = _single_record_folder(tmp_path, f"shape_base_{key}", files, {key: "x", "kd_nm": 5.0})
        baseline = set(_value_carriers(triage_folder(base_dir), base_dir))
        tdir = _single_record_folder(tmp_path, f"shape_cap_{key}", files, {key: "x", "kd_nm": 5.0})
        carriers = set(_value_carriers(triage_folder(tdir, max_files=1), tdir))
        assert carriers <= baseline, f"{key}: truncation redirected the value {carriers} vs {baseline}"


def test_the_dead_lookup_maps_are_really_gone(tmp_path: Path):
    """Dead code kept "just in case" is read as usable by the next person."""
    scan = _ScannedStructures(tmp_path, [], None)
    idx = _SidecarLayerIndex("assay_base", _SidecarWarnings(), scan)
    for attr in ("dir_map", "stem_map", "ambiguous_dir", "ambiguous_stem", "_put_dir", "_put_stem"):
        assert not hasattr(idx, attr), f"{attr} still exists as dead code"


def test_warning_sink_offers_no_way_to_append_an_unattached_note():
    """Structural guard: the mistake must be unwriteable, not merely caught by a test.

    An explanation appended as its own warning can be dropped by the cap while the finding it
    explains survives. There is therefore no `append`: a caller can only state a finding or amend
    one it holds a handle to.
    """
    sink = _SidecarWarnings()
    assert not isinstance(sink, list), "a list subclass would expose append/extend/insert again"
    for forbidden in ("append", "extend", "insert", "__setitem__"):
        assert not hasattr(sink, forbidden), f"{forbidden} re-opens out-of-band appending"
    assert sorted(m for m in dir(sink) if not m.startswith("_")) == [
        "amend",
        "entries",
        "suppressed",
        "total",
        "warn",
    ]
    # A dropped handle makes amend a no-op rather than a second, detached warning.
    for i in range(_SIDECAR_WARNING_LIMIT + 5):
        handle = sink.warn("f.json", f"finding {i}")
        if handle is None:
            sink.amend(handle, " [extra]")  # must not raise, must not add an entry
    assert len(sink) == _SIDECAR_WARNING_LIMIT - 1
    assert sink.total == _SIDECAR_WARNING_LIMIT + 5


def test_total_stays_truthful_when_the_cap_drops_an_ambiguity_verdict(tmp_path: Path):
    """If the cap hides the verdict, the count must still tell the user something is hidden."""
    tdir = tmp_path / "verdict_dropped"
    tdir.mkdir()
    shutil.copy(BENCH / "1M17.cif", tdir / "x.cif")
    (tdir / "x.mmcif").write_bytes(b"")
    # 60 junk records FIRST, so the ambiguity verdict lands past the retention cap.
    records = [{"candidate_id": {"junk": i}, "kd_nm": 1.0} for i in range(60)]
    records.append({"candidate_id": "x", "kd_nm": 5.0})
    (tdir / "assay_results.json").write_text(
        json.dumps({"schema": "assaylink.figmol_sidecar.v1", "assays": records}), encoding="utf-8"
    )

    res = triage_folder(tdir)
    assert _value_carriers(res, tdir) == [], "the ambiguous record still produced a value"
    # The verdict itself was dropped by the cap -- by design -- but the accounting must not lie.
    assert not any("identity undecided" in w["error"] for w in res["sidecar_warnings"])
    assert res["sidecar_warning_count"] == 61
    assert res["sidecar_warnings_suppressed"] >= 1
    notice = res["sidecar_warnings"][-1]
    assert "more sidecar warning(s) not shown" in notice["error"] and "61 total" in notice["error"]


# --- Round-9 -----------------------------------------------------------------------------
# Scope (where we look) is set by the path separator; strictness (whether the extension must
# match) is set by the extension. They are orthogonal.


def test_match_rule_separates_scope_from_strictness(tmp_path: Path):
    """The decision itself is explicit, so the two axes cannot be conflated again by accident."""
    assert _ScannedStructures.match_rule("cyc57", False) == ("directory+folder", "stem")
    assert _ScannedStructures.match_rule("cyc57.cif", False) == ("directory+folder", "filename")
    assert _ScannedStructures.match_rule("sub/cyc57", True) == ("directory", "stem")
    assert _ScannedStructures.match_rule("sub/cyc57.cif", True) == ("directory", "filename")


def test_all_four_separator_by_extension_combinations(tmp_path: Path):
    """The same target file must be reachable whether or not the identifier spells the extension.

    separator x extension, all four (exercised on dry-side FigDock metadata, where folder-wide
    bare completion is permitted; wet-lab layers additionally enforce same-directory/path refusal):
      no sep  + no ext  -> folder-wide, stem match
      no sep  + ext     -> folder-wide, filename match   (the case that used to fail)
      sep     + no ext  -> that directory only, stem match
      sep     + ext     -> that directory only, filename match
    """
    files = {"sub/deep/cyc57.cif": "5O45.cif"}
    cases = {
        "bare_no_ext": "cyc57",
        "bare_with_ext": "cyc57.cif",
        "path_no_ext": "sub/deep/cyc57",
        "path_with_ext": "sub/deep/cyc57.cif",
    }
    for label, ident in cases.items():
        tdir = _single_bundle_folder(
            tmp_path,
            f"combo_{label}",
            files,
            {"candidate_id": ident, "generator": "figdock:vina", "vina_kcal_mol": -9.1},
        )
        res = triage_folder(tdir)
        assert _dry_value_carriers(res, tdir) == ["sub/deep/cyc57.cif"], (
            f"{label} ({ident!r}) did not reach the file: {res['sidecar_warnings']}"
        )


def test_extension_blame_only_when_the_extension_really_differs(tmp_path: Path):
    """A failure must never be blamed on an extension that in fact matches."""
    # Genuinely different extension -> blame is correct.
    tdir = _single_record_folder(
        tmp_path, "real_ext_mismatch", {"x.mmcif": "5O45.cif"}, {"rel_path": "x.cif", "kd_nm": 5.0}
    )
    res = triage_folder(tdir)
    undecided = [w for w in res["sidecar_warnings"] if "identity undecided" in w["error"]]
    assert len(undecided) == 1
    assert "declared extension '.cif' does not match" in undecided[0]["error"]

    # Matching extension in a nested directory -> must resolve on dry-side, so nothing to blame.
    tdir2 = _single_bundle_folder(
        tmp_path,
        "ext_actually_matches",
        {"sub/deep/cyc57.cif": "5O45.cif"},
        {"candidate_id": "cyc57.cif", "generator": "figdock:vina", "vina_kcal_mol": -8.8},
    )
    res2 = triage_folder(tdir2)
    assert _dry_value_carriers(res2, tdir2) == ["sub/deep/cyc57.cif"]
    assert not any("declared extension" in w["error"] for w in res2["sidecar_warnings"]), (
        "an extension that matches was blamed anyway"
    )


def test_per_directory_sidecars_still_bind_to_their_own_directory(tmp_path: Path):
    """Folder-wide completion must not make `a/`'s sidecar compete with `b/`'s same-named file."""
    tdir = tmp_path / "per_dir"
    for sub in ("a", "b"):
        (tdir / sub).mkdir(parents=True)
        shutil.copy(BENCH / "1M17.cif", tdir / sub / "pose.cif")
        (tdir / sub / "assay_link.json").write_text(
            json.dumps({"name": "pose.cif", "kd_nm": 5.5 if sub == "a" else 99.0}), encoding="utf-8"
        )
    res = triage_folder(tdir)
    by_dir = {Path(c["path"]).parent.name: c for c in res["candidates"]}
    assert by_dir["a"]["assay_feedback"]["kd_nm"] == 5.5
    assert by_dir["b"]["assay_feedback"]["kd_nm"] == 99.0


def test_alias_note_inspects_every_identifier_field_not_only_ligand_id(tmp_path: Path):
    """Saying "no alternative identifier" while a usable `candidate_id` sits there is simply false."""
    tdir = _single_record_folder(
        tmp_path,
        "alias_all_fields",
        {"cyc57.cif": "5O45.cif"},
        {"rel_path": "nope/missing.cif", "candidate_id": "cyc57", "kd_nm": 5.0},
    )
    res = triage_folder(tdir)
    assert _value_carriers(res, tdir) == []
    undecided = [w for w in res["sidecar_warnings"] if "identity undecided" in w["error"]]
    assert len(undecided) == 1
    msg = undecided[0]["error"]
    assert "no alternative identifier on this record" not in msg, "the note denied an identifier that exists"
    assert "candidate_id='cyc57' -> cyc57.cif" in msg
    assert "NOT used as substitutes" in msg


def test_sole_candidate_that_cannot_be_parsed_says_so(tmp_path: Path):
    """The single-candidate half of the unreadable-file note: the file exists, it just will not read."""
    tdir = tmp_path / "sole_unparsable"
    tdir.mkdir()
    (tdir / "x.cif").write_bytes(b"")
    shutil.copy(BENCH / "1M17.cif", tdir / "other.cif")
    (tdir / "assay_results.json").write_text(
        json.dumps({"schema": "assaylink.figmol_sidecar.v1", "assays": [{"candidate_id": "x", "kd_nm": 5.0}]}),
        encoding="utf-8",
    )
    res = triage_folder(tdir)
    notes = [w for w in res["sidecar_warnings"] if "could not be parsed as a structure" in w["error"]]
    assert len(notes) == 1, f"the unreadable sole candidate was not named: {res['sidecar_warnings']}"
    assert "x.cif" in notes[0]["error"]
    assert "unreadable, not missing" in notes[0]["error"]
    assert not any("matched no structure in the scanned folder" in w["error"] for w in res["sidecar_warnings"]), (
        "reported as a missing file instead of an unreadable one"
    )
