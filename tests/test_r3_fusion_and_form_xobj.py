"""Round-3 Regression & Benchmark Suite:
  1. Cross-suite real-contract read-only interop with AssayLink v0.2.0 (`assaylink.figmol_sidecar.v1` +
     `assaylink.figmol_wetlab_overlay.v1`) and FigDock (`figdock.triage_sidecar.v1` + `figdock_triage_bundle.v2`).
  2. CSV formula-injection neutralization (= + - @ \\t \\r) preserving genuine negative numeric docking scores (-9.42).
  3. True subprocess cross-PYTHONHASHSEED determinism verification (seeds 1, 42, 98765 -> byte-identical JSON & CSV).
  4. Nested PDF Form XObject (`/Subtype /Form` via `Do` + `/Matrix` & CTM propagation), cyclic Form DoS guard,
     and quantified complex multi-column + figure-caption + mixed-font structural claim recall & false-positive benchmark.
"""

from __future__ import annotations

import csv
import io
import json
import os
import shutil
import subprocess
import sys
import time
import zlib
from pathlib import Path

from figmol.engine import StudioEngine
from figmol.science.batch_triage import (
    _composite_triage_score,
    _safe_bool,
    _SidecarLayerIndex,
    export_triage_csv,
    sanitize_csv_cell,
    triage_folder,
)
from figmol.science.paper_companion import extract_pdf_text
from figmol.science.peptide_cofold import PeptideDesignSpec, compile_peptide_cofold

BENCH = Path(__file__).resolve().parents[1] / "benchmarks"


def test_cross_suite_assaylink_and_figdock_contracts_and_csv_security(tmp_path: Path):
    """Verify exact AssayLink v0.2.0 + FigDock v0.1.x real export schemas, honest N/A, concordance & CSV formula neutralization."""
    tdir = tmp_path / "suite_bundle"
    tdir.mkdir()
    shutil.copy(BENCH / "1M17.cif", tdir / "rank01_erlotinib.cif")
    shutil.copy(BENCH / "5O45.cif", tdir / "rank02_cyc57.cif")
    shutil.copy(BENCH / "6M0J.cif", tdir / "rank03_unmeasured.cif")

    # Real FigDock `figdock_scores.json` (`figdock_triage_bundle.v2`) + per-pose `figdock.triage_sidecar.v1`
    (tdir / "rank01_erlotinib_metrics.json").write_text(
        json.dumps(
            {
                "schema": "figdock.triage_sidecar.v1",
                "generator": "figdock:vina",
                "ligand_id": "erlotinib",
                "vina_kcal_mol": -9.42,
                "vinardo_kcal_mol": -8.75,
                "pb_valid": True,
                "pb_status": "PASS",
                "pb_pass_ratio": 1.0,
                "pb_failed_checks": [],
                "figdock_consensus_rank_score": 0.94,
                "dual_paradigm_consensus": True,
            }
        ),
        encoding="utf-8",
    )
    (tdir / "figdock_scores.json").write_text(
        json.dumps(
            {
                "schema": "figdock_triage_bundle.v2",
                "figdock_version": "0.1.0",
                "complexes": [
                    {"rank": 1, "ligand_id": "erlotinib", "complex_cif": "rank01_erlotinib.cif"},
                    {"rank": 2, "ligand_id": "cyc57", "complex_cif": "rank02_cyc57.cif"},
                ],
                "ranked_poses": [
                    {"ligand_id": "erlotinib", "engine": "vina", "vina_kcal_mol": -9.42, "pb_valid": True, "pb_pass_ratio": 1.0},
                    {
                        "ligand_id": "cyc57",
                        "engine": "vina",
                        "vina_kcal_mol": -8.15,
                        "pb_valid": False,
                        "pb_pass_ratio": 0.85,
                        "pb_failed_checks": ["=HYPERLINK(\"http://evil.example\")"],
                    },
                ],
            }
        ),
        encoding="utf-8",
    )

    # Real AssayLink v0.2.0 `assay_link.json` (`assaylink.figmol_sidecar.v1`) + `*_wetlab_overlay.json`
    # Includes uncensored Kd, censored kd_nm_upper_bound, Tm, monomer_pct, QC PASS/WARN, and malicious formula payloads!
    (tdir / "assay_link.json").write_text(
        json.dumps(
            {
                "schema": "assaylink.figmol_sidecar.v1",
                "assaylink_version": "0.2.0",
                "plate_name": "Plate_R3",
                "assays": [
                    {
                        "candidate_id": "rank01_erlotinib",
                        "plate": "Plate_R3",
                        "well": "A1",
                        "kd_nm": 14.2,
                        "kd_nm_upper_bound": None,
                        "ic50_nm": 28.5,
                        "ec50_nm": None,
                        "tm_c": 66.4,
                        "monomer_pct": 98.7,
                        "spr_model": "1:1_langmuir",
                        "assay_status": "PASS",
                        "assay_note": "=CMD|' /C calc'!A0",
                    },
                    {
                        "candidate_id": "rank02_cyc57",
                        "plate": "Plate_R3",
                        "well": "A2",
                        "kd_nm": None,
                        "kd_nm_upper_bound": 0.8,
                        "ic50_nm": None,
                        "ec50_nm": None,
                        "tm_c": 71.2,
                        "monomer_pct": 95.1,
                        "spr_model": "mtl",
                        "assay_status": "WARN",
                        "assay_note": "+2+3+cmd|' /C calc'!A0",
                    },
                ],
            }
        ),
        encoding="utf-8",
    )
    # Ledger with formula-injection attempt in note
    (tdir / ".figmol_triage_ledger.json").write_text(
        json.dumps(
            {
                "entries": {
                    "rank01_erlotinib.cif": {
                        "decision": "accept",
                        "reasons": ["@SUM(1+1)"],
                        "note": "-1+1+cmd|' /C calc'!A0",
                        "starred": True,
                    }
                }
            }
        ),
        encoding="utf-8",
    )

    res = triage_folder(tdir)
    assert res["succeeded_count"] == 3
    by_name = {c["name"]: c for c in res["candidates"]}

    c1 = by_name["rank01_erlotinib"]
    assert c1["model_family"] == "figdock"
    assert c1["vina_kcal_mol"] == -9.42 and c1["pb_valid"] is True and c1["dual_paradigm_consensus"] is True
    assert c1["assay_feedback"]["kd_nm"] == 14.2 and c1["assay_feedback"]["tm_c"] == 66.4
    assert c1["assay_feedback"]["monomer_pct"] == 98.7 and c1["assay_feedback"]["assay_status"] == "PASS"
    assert c1["dry_wet_concordance"] == "concordant_hit"

    c2 = by_name["rank02_cyc57"]
    assert c2["vina_kcal_mol"] == -8.15 and c2["pb_valid"] is False
    # Censored Kd must NEVER be fabricated into point kd_nm; preserved strictly in kd_nm_upper_bound!
    assert c2["assay_feedback"]["kd_nm"] is None and c2["assay_feedback"]["kd_nm_upper_bound"] == 0.8
    assert c2["assay_feedback"]["assay_status"] == "WARN"
    # PoseBusters failure MUST suppress `concordant_hit` and flag `dry_pose_fail`!
    assert c2["dry_wet_concordance"] == "dry_pose_fail"

    c3 = by_name["rank03_unmeasured"]
    assert c3["assay_feedback"] is None and c3["dry_wet_concordance"] == "unpaired"
    assert c3["vina_kcal_mol"] is None and c3["pb_valid"] is None

    # CSV formula-injection neutralization: neutralizes all formula prefixes while preserving negative floats (-9.42, -8.15)!
    csv_text = export_triage_csv(res)
    parsed = list(csv.DictReader(io.StringIO(csv_text)))
    rows_by_name = {r["name"]: r for r in parsed}
    assert rows_by_name["rank01_erlotinib"]["vina_kcal_mol"] == "-9.42"
    assert rows_by_name["rank02_cyc57"]["vina_kcal_mol"] == "-8.15"
    assert rows_by_name["rank01_erlotinib"]["assay_note"].startswith("'=")
    assert rows_by_name["rank02_cyc57"]["assay_note"].startswith("'+")
    assert rows_by_name["rank02_cyc57"]["pb_failed_checks"].startswith("'=")
    assert rows_by_name["rank01_erlotinib"]["veto_reasons"].startswith("'@")
    assert rows_by_name["rank01_erlotinib"]["note"].startswith("'-1+1")
    assert rows_by_name["rank01_erlotinib"]["assay_tm_c"] == "66.4"
    assert rows_by_name["rank02_cyc57"]["assay_kd_upper_bound_nm"] == "0.8"

    # Unit checks for hardened sanitize_csv_cell (controls, BOM, pipe, NFKC, multiline, inf/nan)
    assert sanitize_csv_cell(-7.42) == -7.42
    assert sanitize_csv_cell("-7.42") == "-7.42"
    assert sanitize_csv_cell("\t=1+1") == "'\t=1+1"
    r_safe = sanitize_csv_cell("\r=1+1")
    assert r_safe.startswith("'") and "'=1+1" in r_safe
    assert sanitize_csv_cell("  =SUM(A1:A2)") == "'  =SUM(A1:A2)"
    assert sanitize_csv_cell("\x0b=1+1").startswith("'")
    assert sanitize_csv_cell("\ufeff=1+1").startswith("'")
    assert sanitize_csv_cell("|=1+1").startswith("'")
    assert sanitize_csv_cell("\uff1d1+1").startswith("'")
    assert sanitize_csv_cell("-inf").startswith("'")
    ml_safe = sanitize_csv_cell("x\n=HYPERLINK(\"https://evil.example\",1)")
    assert "\n'=" in ml_safe


def test_adversarial_sidecar_collisions_overlay_merge_qc_fdr_and_csv_exporters(tmp_path: Path):
    """Regression suite for Codex R3 P0/P1 findings: identity collisions, overlay merge, QC/FDR/PB gating & all CSV exporters."""
    tdir = tmp_path / "adv_fusion"
    (tdir / "a").mkdir(parents=True)
    (tdir / "b").mkdir(parents=True)
    shutil.copy(BENCH / "1M17.cif", tdir / "a" / "pose.cif")
    shutil.copy(BENCH / "1M17.cif", tdir / "b" / "pose.cif")
    shutil.copy(BENCH / "5O45.cif", tdir / "reject_pose.cif")
    shutil.copy(BENCH / "5O45.cif", tdir / "fdr_fail_pose.cif")
    shutil.copy(BENCH / "6M0J.cif", tdir / "dup_pose.cif")

    # Separate a/ and b/ sidecars with identical bare stem `pose`: MUST NEVER cross-contaminate!
    # Plus complementary `a_wetlab_overlay.json` (tm_c + overall_qc) merged cleanly with `a/assay_link.json` (kd_nm)!
    (tdir / "a" / "a_wetlab_overlay.json").write_text(
        json.dumps({"schema": "assaylink.figmol_wetlab_overlay.v1", "constructs": [{"construct_id": "pose", "tm_c": 71.5, "overall_qc": "PASS", "qc_alarms": ["minor_drift"]}]}),
        encoding="utf-8",
    )
    (tdir / "a" / "assay_link.json").write_text(
        json.dumps({"schema": "assaylink.figmol_sidecar.v1", "assays": [{"candidate_id": "pose", "kd_nm": 1.2}]}),
        encoding="utf-8",
    )
    (tdir / "b" / "assay_link.json").write_text(
        json.dumps({"schema": "assaylink.figmol_sidecar.v1", "assays": [{"candidate_id": "pose", "kd_nm": 99.0, "assay_status": "PASS"}]}),
        encoding="utf-8",
    )
    # Root assay_link tests: REJECT alias, FDR fail gating on direct ic50_nm, unknown xc50_metric, traversal ID, duplicate conflict!
    (tdir / "assay_link.json").write_text(
        json.dumps(
            {
                "schema": "assaylink.figmol_sidecar.v1",
                "assays": [
                    {"candidate_id": "reject_pose", "kd_nm": 5.0, "assay_status": "REJECT"},
                    {"candidate_id": "fdr_fail_pose", "ic50_nm": 1.0, "xc50_nm": 2.0, "xc50_metric": "WEIRD", "fdr_pass": False},
                    {"candidate_id": "../pose.cif", "kd_nm": 0.01},
                    {"candidate_id": "dup_pose", "kd_nm": 2.0},
                    {"candidate_id": "dup_pose", "kd_nm": 888.0},
                ],
            }
        ),
        encoding="utf-8",
    )
    # Malformed sidecar JSON must NOT crash and MUST emit bounded `sidecar_warnings`
    (tdir / "assay_results.json").write_text("{ malformed json", encoding="utf-8")

    res = triage_folder(tdir)
    assert res["succeeded_count"] == 5
    assert res["sidecar_warning_count"] >= 3  # malformed JSON + traversal ID + duplicate conflict

    by_rel = {Path(c["path"]).relative_to(tdir.resolve()).as_posix(): c for c in res["candidates"]}
    ca = by_rel["a/pose.cif"]
    cb = by_rel["b/pose.cif"]
    # Zero cross-contamination AND complementary overlay tm_c preserved alongside base kd_nm!
    assert ca["assay_feedback"]["kd_nm"] == 1.2
    assert ca["assay_feedback"]["tm_c"] == 71.5
    assert ca["assay_feedback"]["qc_status"] == "PASS"
    assert "minor_drift" in ca["assay_feedback"]["qc_alarms"]
    assert cb["assay_feedback"]["kd_nm"] == 99.0
    assert cb["assay_feedback"]["tm_c"] is None

    # REJECT status MUST be qc_pass=False & assay_qc_fail (never concordant_hit!)
    c_rej = by_rel["reject_pose.cif"]
    assert c_rej["assay_feedback"]["qc_status"] == "FAIL"
    assert c_rej["assay_feedback"]["qc_pass"] is False
    assert c_rej["dry_wet_concordance"] == "assay_qc_fail"

    # FDR failure MUST suppress direct ic50_nm & flag assay_qc_fail; unknown xc50_metric flagged as alarm!
    c_fdr = by_rel["fdr_fail_pose.cif"]
    assert c_fdr["assay_feedback"]["ic50_nm"] is None
    assert c_fdr["assay_feedback"]["fdr_pass"] is False
    assert "unknown_xc50_metric:WEIRD" in c_fdr["assay_feedback"]["qc_alarms"]
    assert c_fdr["dry_wet_concordance"] == "assay_qc_fail"

    # Conflicting duplicate `dup_pose` MUST be dropped rather than silently attaching wrong Kd!
    c_dup = by_rel["dup_pose.cif"]
    assert c_dup["assay_feedback"] is None

    # Claude Final Sign-Off P1-A: identical sidecar rows carrying NaN floats MUST NOT trigger false ambiguity drops!
    nan_warnings: list[dict[str, str]] = []
    nan_idx = _SidecarLayerIndex("assay_base", nan_warnings)
    nan_rec_1 = {"candidate_id": "nan_hit", "kd_nm": float("nan"), "ic50_nm": 14.2}
    nan_rec_2 = {"candidate_id": "nan_hit", "kd_nm": float("nan"), "ic50_nm": 14.2}
    nan_idx.add_record("nan_hit", nan_rec_1, tmp_path, tmp_path, "a.json")
    nan_idx.add_record("nan_hit", nan_rec_2, tmp_path, tmp_path, "b.json")
    assert nan_idx.ambiguous_rel == set() and nan_idx.ambiguous_dir == set() and nan_idx.ambiguous_stem == set()
    assert not nan_warnings
    assert nan_idx.rel_map["nan_hit"]["ic50_nm"] == 14.2

    # Finite-safe scoring & boolean coercion (Codex #13)
    assert _safe_bool(float("nan")) is None
    assert _safe_bool(float("inf")) is None
    assert _composite_triage_score({"ipsae": "oops", "buried_area_a2": float("nan"), "hbonds": "bad"}) == 0.0

    # Set-order byte determinism in CSV (Codex #15)
    csv_set = export_triage_csv({"candidates": [{"name": "x", "pb_failed_checks": {"gamma", "alpha", "beta"}}]})
    assert "alpha;beta;gamma" in csv_set

    # Formula injection protection in CRO synthesis CSV AND engine contacts CSV/TSV (Codex #3)
    cro_res = compile_peptide_cofold(PeptideDesignSpec(name='=HYPERLINK("https://evil.example",1)', sequence="ACD"))
    cro_rows = list(csv.reader(io.StringIO(cro_res["cro_synthesis_csv"])))
    assert cro_rows[1][0].startswith("'=")

    eng = StudioEngine(cache_dir=tmp_path / "cache_csv")
    eng.open_structure(str(BENCH / "1M17.cif"))
    assert eng._active_complex is not None
    rep = eng._compute_interactions(eng.spec, eng._active_complex)
    assert len(rep.contacts) > 0
    rep.contacts[0].partner_resname = "=1+1"
    c_csv = eng.export_contacts_table("csv")
    c_tsv = eng.export_contacts_table("tsv")
    assert "'=1+1" in c_csv and "'=1+1" in c_tsv


def test_triage_determinism_across_pythonhashseed(tmp_path: Path):
    """Assert 100% byte-identical JSON & CSV outputs across distinct PYTHONHASHSEED subprocesses."""
    tdir = tmp_path / "det_triage"
    tdir.mkdir()
    # Two identical complexes (identical scores/sasa/clashes -> exercises tie-breaking & Pareto/cluster ordering!)
    shutil.copy(BENCH / "1M17.cif", tdir / "b_clone.cif")
    shutil.copy(BENCH / "1M17.cif", tdir / "a_clone.cif")
    shutil.copy(BENCH / "5O45.cif", tdir / "c_cyclic.cif")

    script = (
        "import json; from pathlib import Path; "
        "from figmol.science.batch_triage import triage_folder, export_triage_csv; "
        f"r = triage_folder(Path(r'{tdir}')); "
        "out = {'rank_order': [c['name'] for c in r['candidates']], 'pareto': r['pareto_frontier_paths'], "
        "'families': list(r['model_families'].items()), 'hotspots': r['hotspots'], 'csv': export_triage_csv(r)}; "
        "print(json.dumps(out, sort_keys=True))"
    )
    outputs = []
    for seed in ("1", "42", "98765"):
        env = dict(os.environ)
        env["PYTHONHASHSEED"] = seed
        cp = subprocess.run([sys.executable, "-c", script], capture_output=True, text=True, env=env, check=True, timeout=60)
        outputs.append(cp.stdout.strip())

    assert outputs[0] == outputs[1] == outputs[2], "triage_folder output varied across PYTHONHASHSEED!"
    parsed = json.loads(outputs[0])
    assert parsed["rank_order"] == ["c_cyclic", "a_clone", "b_clone"] or parsed["rank_order"] == ["a_clone", "b_clone", "c_cyclic"]
    assert parsed["rank_order"].index("a_clone") < parsed["rank_order"].index("b_clone")


def test_nested_form_xobject_pdf_cycle_guard_and_recall_benchmark(tmp_path: Path):
    """Verify nested Form XObject (`Do` + CTM + `/Matrix`), cycle DoS guard, and multi-column/caption recall & precision."""
    # 1. Nested Form XObjects: Page ONLY invokes `/FmBody Do` and `/FmFig2 Do` (ZERO top-level BT blocks!)
    #    `/FmBody` itself invokes `/FmRightCol Do` with a CTM translation to x=318!
    #    Includes mixed Type0 CID /ToUnicode CMap, figure caption, 2-column body, mutations, AND noise/false claims!
    cmap_raw = (
        b"/CIDInit /ProcSet findresource begin 12 dict begin begincmap\n"
        b"1 begincodespacerange <0000> <FFFF> endcodespacerange\n"
        b"2 beginbfchar <0041> <00C5> <0042> <0394> endbfchar\n"
        b"endcmap end end\n"
    )
    cmap_flate = zlib.compress(cmap_raw)

    # Inner right-column Form XObject (positioned locally at x=0, shifted to x=318 by outer CTM + /Matrix [1 0 0 1 0 -10])
    fm_right = (
        b"BT /F2 10 Tf 1 0 0 1 0 710 Tm (Resistance mutations T790M and L858R alter gatekeeper) Tj ET\n"
        b"BT /F2 10 Tf 1 0 0 1 0 694 Tm [(packing around Thr766 and Leu834 with ) <0042> (SASA 404 ) <0041> (2.)] TJ ET\n"
        b"BT /F2 10 Tf 1 0 0 1 0 678 Tm (Study conducted in 2020 at 300K using 1H2O buffer in PDB 1M17.) Tj ET\n"
        b"BT /F2 10 Tf 1 0 0 1 0 662 Tm (Met769 and Thr766 form a hydrogen bond to each other.) Tj ET\n"
    )
    # Outer body Form XObject: Left column prose + calls `/FmRightCol Do` at translated x=318
    fm_body = (
        b"BT /F1 14 Tf 1 0 0 1 54 760 Tm (Structural Basis of EGFR Inhibition by Erlotinib) Tj ET\n"
        b"BT /F1 10 Tf 1 0 0 1 54 700 Tm [(In PDB 1M17, Met769 forms a hinge hydrogen bond with erlotinib at 2.70 ) <0041> (.)] TJ ET\n"
        b"BT /F1 10 Tf 1 0 0 1 54 684 Tm [(Thr766 forms a water bridge with erlotinib at 2.78 ) <0041> ( near Lys721.)] TJ ET\n"
        b"BT /F1 10 Tf 1 0 0 1 54 668 Tm (Hydrophobic contacts involve Leu694, Ala719, Leu764, and Leu768.) Tj ET\n"
        b"q 1 0 0 1 318 0 cm /FmRightCol Do Q\n"
    )
    # Separate Figure 2 Caption Form XObject
    fm_fig2 = (
        b"BT /F1 9 Tf 1 0 0 1 54 540 Tm [(Figure 2. Active-site cleft of EGFR showing Met769 at 9.99 ) <0041> ( error control.)] TJ ET\n"
    )
    page_contents = b"q /FmBody Do Q\nq /FmFig2 Do Q\n"

    pdf_nested = (
        b"%PDF-1.4\n"
        b"1 0 obj << /Type /Catalog /Pages 2 0 R >> endobj\n"
        b"2 0 obj << /Type /Pages /Kids [3 0 R] /Count 1 >> endobj\n"
        b"3 0 obj << /Type /Page /Parent 2 0 R /Resources << /Font << /F1 10 0 R >> /XObject << /FmBody 5 0 R /FmFig2 7 0 R >> >> /Contents 4 0 R >> endobj\n"
        b"4 0 obj << /Length " + str(len(page_contents)).encode("ascii") + b" >>\nstream\n" + page_contents + b"\nendstream\nendobj\n"
        b"5 0 obj << /Type /XObject /Subtype /Form /Resources << /Font << /F1 10 0 R >> /XObject << /FmRightCol 6 0 R >> >> /Length "
        + str(len(fm_body)).encode("ascii") + b" >>\nstream\n" + fm_body + b"\nendstream\nendobj\n"
        b"6 0 obj << /Type /XObject /Subtype /Form /Matrix [1 0 0 1 0 -10] /Resources << /Font << /F2 10 0 R >> >> /Length "
        + str(len(fm_right)).encode("ascii") + b" >>\nstream\n" + fm_right + b"\nendstream\nendobj\n"
        b"7 0 obj << /Type /XObject /Subtype /Form /Resources << /Font << /F1 10 0 R >> /Length "
        + str(len(fm_fig2)).encode("ascii") + b" >>\nstream\n" + fm_fig2 + b"\nendstream\nendobj\n"
        b"10 0 obj << /Type /Font /Subtype /Type0 /BaseFont /F1 /ToUnicode 11 0 R >> endobj\n"
        b"11 0 obj << /Filter /FlateDecode /Length " + str(len(cmap_flate)).encode("ascii") + b" >>\nstream\n" + cmap_flate + b"\nendstream\nendobj\n"
        b"%%EOF\n"
    )

    ext = extract_pdf_text(pdf_nested, fallback_title="NestedFormTest")
    assert ext.status == "ok" and len(ext.pages) == 1
    txt = ext.pages[0]
    assert "Met769" in txt and "T790M" in txt and "L858R" in txt and "ΔSASA 404 Å2" in txt and "Figure 2." in txt
    # Verify natural 2-column reading order across nested Form XObjects!
    assert txt.index("Structural Basis") < txt.index("Hydrophobic contacts") < txt.index("Resistance mutations T790M")

    # Quantified recall & false-positive rejection benchmark against real 1M17.cif
    eng = StudioEngine(cache_dir=tmp_path / "cache_bench")
    eng.open_structure(str(BENCH / "1M17.cif"))
    analysis = eng.analyze_paper_pdf(pdf_nested, filename="nested_egfr_paper.pdf")

    expected_entities = {"Met769", "Thr766", "Lys721", "Leu694", "Ala719", "Leu764", "Leu768", "T790M", "L858R", "Leu834"}
    found_entities = {r["key"] for r in analysis["residues"]}
    recall = len(expected_entities & found_entities) / len(expected_entities)
    assert recall == 1.0, f"Entity recall {recall:.2f} < 1.0; missed {expected_entities - found_entities}"

    # Zero PDB false positives on years (2020) / units (300K, 1H2O)
    found_pdbs = {p["pdb_id"] for p in analysis["pdb_ids"]}
    assert found_pdbs == {"1M17"}, f"Unexpected PDB noise: {found_pdbs}"

    # Bogus mutual claim (`Met769 and Thr766 ... to each other`) strictly rejected; real Met769 & Thr766 claims confirmed!
    claims_by_text = {c["sentence"]: c for c in analysis["claims"]}
    mutual_claim = next(v for k, v in claims_by_text.items() if "to each other" in k)
    assert mutual_claim["verdict"] == "unverified"
    assert analysis["summary"]["claims_confirmed"] >= 2
    assert analysis["detected_offset"] is not None and analysis["detected_offset"]["delta"] == -24

    # 2. Cyclic Form XObject DoS guard: /FmA -> /FmB -> /FmA terminates safely in milliseconds!
    cyc_a = b"BT /F1 10 Tf 1 0 0 1 54 700 Tm (Met769 forms a hydrogen bond inside cyclic FormA safely.) Tj ET /FmB Do"
    cyc_b = b"BT /F1 10 Tf 1 0 0 1 54 680 Tm (Thr766 forms a water bridge inside cyclic FormB safely.) Tj ET /FmA Do"
    cyc_page = b"/FmA Do"
    pdf_cyc = (
        b"%PDF-1.4\n"
        b"1 0 obj << /Type /Catalog /Pages 2 0 R >> endobj\n"
        b"2 0 obj << /Type /Pages /Kids [3 0 R] /Count 1 >> endobj\n"
        b"3 0 obj << /Type /Page /Parent 2 0 R /Resources << /XObject << /FmA 5 0 R /FmB 6 0 R >> >> /Contents 4 0 R >> endobj\n"
        b"4 0 obj << /Length " + str(len(cyc_page)).encode("ascii") + b" >>\nstream\n" + cyc_page + b"\nendstream\nendobj\n"
        b"5 0 obj << /Type /XObject /Subtype /Form /Resources << /XObject << /FmB 6 0 R >> >> /Length " + str(len(cyc_a)).encode("ascii") + b" >>\nstream\n" + cyc_a + b"\nendstream\nendobj\n"
        b"6 0 obj << /Type /XObject /Subtype /Form /Resources << /XObject << /FmA 5 0 R >> >> /Length " + str(len(cyc_b)).encode("ascii") + b" >>\nstream\n" + cyc_b + b"\nendstream\nendobj\n%%EOF\n"
    )
    t0 = time.perf_counter()
    ext_cyc = extract_pdf_text(pdf_cyc, fallback_title="CyclicForm")
    elapsed_cyc = time.perf_counter() - t0
    assert elapsed_cyc < 1.0, f"Cyclic Form XObject took too long ({elapsed_cyc:.3f}s)"
    assert ext_cyc.status == "ok" and "Met769" in ext_cyc.pages[0] and "Thr766" in ext_cyc.pages[0]


def test_adversarial_pdf_et_in_string_indirect_length_and_deep_resources():
    """Regression tests for Codex R3 P1 #5, #6, #7: literal `ET`, indirect `/Length`, and 1,250-deep `/Resources` chain."""
    # 1. Literal string containing standalone `ET` (`The ET domain ...`) MUST NOT truncate BT..ET extraction!
    s_et = b"BT /F1 10 Tf 1 0 0 1 54 700 Tm (The ET domain includes T790M and L858R mutations near Met769.) Tj ET"
    pdf_et = (
        b"%PDF-1.4\n"
        b"1 0 obj << /Type /Catalog /Pages 2 0 R >> endobj\n"
        b"2 0 obj << /Type /Pages /Kids [3 0 R] /Count 1 >> endobj\n"
        b"3 0 obj << /Type /Page /Parent 2 0 R /Contents 4 0 R >> endobj\n"
        b"4 0 obj << /Length " + str(len(s_et)).encode("ascii") + b" >>\nstream\n" + s_et + b"\nendstream\nendobj\n%%EOF\n"
    )
    ext_et = extract_pdf_text(pdf_et, fallback_title="ETInString")
    assert ext_et.status == "ok"
    assert "The ET domain includes T790M and L858R mutations near Met769." in ext_et.pages[0]

    # 2. Indirect `/Length 20 0 R` with literal `endstream` inside content stream MUST NOT truncate stream!
    s_ind = b"BT /F1 10 Tf 1 0 0 1 54 700 Tm (prefix endstream suffix describing T790M L858R and Met769 hinge binding.) Tj ET"
    pdf_ind = (
        b"%PDF-1.4\n"
        b"1 0 obj << /Type /Catalog /Pages 2 0 R >> endobj\n"
        b"2 0 obj << /Type /Pages /Kids [3 0 R] /Count 1 >> endobj\n"
        b"3 0 obj << /Type /Page /Parent 2 0 R /Contents 4 0 R >> endobj\n"
        b"4 0 obj << /Length 20 0 R >>\nstream\n" + s_ind + b"\nendstream\nendobj\n"
        b"20 0 obj " + str(len(s_ind)).encode("ascii") + b" endobj\n%%EOF\n"
    )
    ext_ind = extract_pdf_text(pdf_ind, fallback_title="IndirectLen")
    assert ext_ind.status == "ok"
    assert "T790M L858R and Met769 hinge binding" in ext_ind.pages[0]

    # 3. 1,250-deep indirect `/Resources` chain MUST NOT raise RecursionError!
    deep_stream = b"BT /F1 10 Tf 1 0 0 1 54 700 Tm (Met769 hinge hydrogen bond preserved safely under deep Resources chain.) Tj ET"
    chunks = [
        b"%PDF-1.4\n",
        b"1 0 obj << /Type /Catalog /Pages 2 0 R >> endobj\n",
        b"2 0 obj << /Type /Pages /Kids [3 0 R] /Count 1 >> endobj\n",
        b"3 0 obj << /Type /Page /Parent 2 0 R /Resources 10 0 R /Contents 4 0 R >> endobj\n",
        b"4 0 obj << /Length " + str(len(deep_stream)).encode("ascii") + b" >>\nstream\n" + deep_stream + b"\nendstream\nendobj\n",
    ]
    for oid in range(10, 1260):
        chunks.append(f"{oid} 0 obj << /Resources {oid + 1} 0 R >> endobj\n".encode("ascii"))
    chunks.append(b"1260 0 obj << >> endobj\n%%EOF\n")
    t1 = time.perf_counter()
    ext_deep = extract_pdf_text(b"".join(chunks), fallback_title="DeepResources")
    assert (time.perf_counter() - t1) < 2.0
    assert ext_deep.status == "ok" and "Met769 hinge hydrogen bond preserved safely" in ext_deep.pages[0]


# --------------------------------------------------------------------------------------------------
# Assay sidecar match-strength regression: a weak (fuzzy) identity match must never override a strong one.
# --------------------------------------------------------------------------------------------------

_OV_SCHEMA = "assaylink.figmol_wetlab_overlay.v1"
_BS_SCHEMA = "assaylink.figmol_sidecar.v1"


def _build_strength_folder(tdir: Path, *, strong_layer: str) -> None:
    """Lay out one candidate `a/pose.cif` seen by a STRONG (dir-scoped) and a WEAK (bare-stem) assay match.

    `strong_layer="overlay"` puts the trustworthy record in `*_wetlab_overlay.json`, `"base"` in `assay_link.json`.
    A sidecar beside the candidate resolves via its full relative path; a root sidecar naming only `pose`
    can match `a/pose.cif` solely through the last-resort bare filename-stem fallback.
    """
    (tdir / "a").mkdir(parents=True)
    shutil.copy(BENCH / "1M17.cif", tdir / "a" / "pose.cif")
    strong = {"kd_nm": 1.2, "tm_c": 71.5, "assay_status": "PASS"}
    weak = {"kd_nm": 999.0, "assay_status": "WARN"}
    ov_rec, bs_rec = (strong, weak) if strong_layer == "overlay" else (weak, strong)
    ov_dir = tdir / "a" if strong_layer == "overlay" else tdir
    bs_dir = tdir if strong_layer == "overlay" else tdir / "a"
    (ov_dir / "a_wetlab_overlay.json").write_text(
        json.dumps({"schema": _OV_SCHEMA, "constructs": [{"construct_id": "pose", **ov_rec}]}), encoding="utf-8"
    )
    (bs_dir / "assay_link.json").write_text(
        json.dumps({"schema": _BS_SCHEMA, "assays": [{"candidate_id": "pose", **bs_rec}]}), encoding="utf-8"
    )


def test_weak_sidecar_match_never_overrides_strong_match(tmp_path: Path):
    """A bare-stem (fuzzy) assay match MUST NOT silently override a path-scoped (exact) one, in either layer."""
    for strong_layer in ("overlay", "base"):
        tdir = tmp_path / f"strength_{strong_layer}"
        _build_strength_folder(tdir, strong_layer=strong_layer)
        res = triage_folder(tdir)
        assert res["succeeded_count"] == 1
        fb = res["candidates"][0]["assay_feedback"]
        assert fb["kd_nm"] == 1.2, f"weak bare-stem match overrode the strong one (strong in {strong_layer})"
        # Complementary fields from the strong record survive, and the weak status never wins.
        assert fb["tm_c"] == 71.5
        assert fb["qc_status"] == "PASS"


def test_assay_merge_is_independent_of_which_layer_holds_the_strong_match(tmp_path: Path):
    """Swapping which sidecar layer carries the strong match MUST NOT change the merged assay feedback."""
    feedbacks = []
    for strong_layer in ("overlay", "base"):
        tdir = tmp_path / f"order_{strong_layer}"
        _build_strength_folder(tdir, strong_layer=strong_layer)
        fb = triage_folder(tdir)["candidates"][0]["assay_feedback"]
        feedbacks.append({k: fb[k] for k in ("kd_nm", "tm_c", "qc_status", "qc_pass")})
    assert feedbacks[0] == feedbacks[1], f"merged assay feedback depended on layer/traversal order: {feedbacks}"

    # Index-level: reversing sidecar ingestion order must not change the resolved tier or record.
    resolved = []
    for order in ((("a/pose", {"kd_nm": 1.2}), ("pose", {"kd_nm": 999.0})), (("pose", {"kd_nm": 999.0}), ("a/pose", {"kd_nm": 1.2}))):
        idx = _SidecarLayerIndex("assay_base", [])
        for raw_id, rec in order:
            idx.add_record(raw_id, rec, tmp_path, tmp_path, "assay_link.json")
        m = idx.lookup_match(tmp_path / "a" / "pose.cif", tmp_path, allow_bare_stem=True)
        resolved.append((m.rec, m.strength))
    assert resolved[0] == resolved[1], f"sidecar resolution depended on ingestion order: {resolved}"
    assert resolved[0][0] == {"kd_nm": 1.2}


def test_equal_strength_assay_conflict_emits_visible_warning(tmp_path: Path):
    """Two equally-strong conflicting records MUST NOT be resolved silently: warn with candidate, sources & values."""
    tdir = tmp_path / "equal_strength"
    (tdir / "a").mkdir(parents=True)
    shutil.copy(BENCH / "1M17.cif", tdir / "a" / "pose.cif")
    # Both sidecars sit beside the candidate -> both resolve `a/pose` at the same match-strength tier.
    (tdir / "a" / "a_wetlab_overlay.json").write_text(
        json.dumps({"schema": _OV_SCHEMA, "constructs": [{"construct_id": "pose", "kd_nm": 1.2}]}), encoding="utf-8"
    )
    (tdir / "a" / "assay_link.json").write_text(
        json.dumps({"schema": _BS_SCHEMA, "assays": [{"candidate_id": "pose", "kd_nm": 7.5}]}), encoding="utf-8"
    )

    res = triage_folder(tdir)
    assert res["succeeded_count"] == 1
    conflict = [w for w in res["sidecar_warnings"] if "conflict" in w["error"] and "kd_nm" in w["error"]]
    assert conflict, f"equal-strength conflict was resolved silently: {res['sidecar_warnings']}"
    msg = conflict[0]["error"]
    assert "a/pose.cif" in msg  # candidate identity
    assert "a/a_wetlab_overlay.json" in msg and "a/assay_link.json" in msg  # both sources
    assert "1.2" in msg and "7.5" in msg  # both conflicting values
    # Resolution itself stays deterministic (base layer remains authoritative at equal strength).
    assert res["candidates"][0]["assay_feedback"]["kd_nm"] == 7.5
