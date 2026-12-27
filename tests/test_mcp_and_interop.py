"""Round-2 End-to-End Regression Tests:
  1. All 19 MCP tools end-to-end (including concurrency, LRU eviction & path-traversal rejection).
  2. Multi-column academic journal PDF reading order, mixed 1/2-byte CMap, beginbfrange arrays & inherited /Pages fonts.
  3. Cohesive Obsidian Dark 2D SVG/PDF + One-Click Print-Ready White export override + Bold AFM metrics.
  4. Automatic Paper Companion re-grounding across open_structure, BioAssembly, numbering changes & Undo/Redo.
  5. FigDock triage_bundle & AssayLink wet-lab writeback dirty-input resilience (zero crashes on malformed JSON).
"""

from __future__ import annotations

import base64
import concurrent.futures
import io
import json
import shutil
import zlib
from pathlib import Path
from typing import Any

import pytest
from fastapi.testclient import TestClient
from PIL import Image

from figmol.engine import StudioEngine
from figmol.mcp_server.server import build_mcp_server
from figmol.science.batch_triage import TriageLedger, triage_folder
from figmol.science.paper_companion import extract_pdf_text
from figmol.server.app import create_app
from figmol.spec.models import SpecPatch

BENCH = Path(__file__).resolve().parents[1] / "benchmarks"


def _make_dummy_png_bytes(w: int = 240, h: int = 160) -> bytes:
    buf = io.BytesIO()
    Image.new("RGBA", (w, h), (30, 90, 150, 255)).save(buf, format="PNG")
    return buf.getvalue()


def test_all_19_mcp_tools_end_to_end_and_concurrency(tmp_path: Path, monkeypatch: pytest.MonkeyPatch):
    """Exercise every single one of the 19 MCP tools end-to-end plus multi-thread lock safety & error guards."""
    eng = StudioEngine(cache_dir=tmp_path / "cache", user_templates_dir=tmp_path / "user_tpls")
    mcp = build_mcp_server(default_engine=eng)
    tools = {name: obj.fn for name, obj in mcp._tool_manager._tools.items()}

    expected_19 = {
        "inspect_structure",
        "list_templates",
        "get_state",
        "undo",
        "apply_template",
        "write_template",
        "analyze_interactions",
        "export_contacts_table",
        "natural_language_edit",
        "query_modifications",
        "render_figure",
        "triage_folder",
        "export_interactive_html",
        "lint_structure",
        "compare_interactions",
        "assess_developability",
        "compile_peptide_cofold",
        "export_pptx_slide",
        "export_publication_pdf",
    }
    assert expected_19.issubset(set(tools.keys()))

    # Mock only headless Chromium capture inside HeadlessRenderer so render/pptx/pdf tools run fast & hermetically
    from figmol.adapters.headless_renderer import HeadlessRenderer

    def _fake_render(
        self: Any,
        out_dir: Path,
        stem: str = "figure",
        dpi_override: int | None = None,
        include_escape_hatches: bool = False,
        generate_preview: bool = True,
        include_pdf: bool = False,
        include_sheet_pdf: bool = False,
        background_override: str | None = None,
        transparent_bg: bool | None = None,
    ) -> dict[str, Any]:
        out_dir.mkdir(parents=True, exist_ok=True)
        png_bytes = _make_dummy_png_bytes()
        comp_png = out_dir / f"{stem}_composite.png"
        layer_png = out_dir / f"{stem}_3d.png"
        comp_png.write_bytes(png_bytes)
        layer_png.write_bytes(png_bytes)
        svg, _ = self.engine.compose_svg_from_projections(projected_primary={})
        svg_path = out_dir / f"{stem}_annotations.svg"
        svg_path.write_text(svg, encoding="utf-8")
        res: dict[str, Any] = {
            "composite_png": str(comp_png),
            "layer_3d_png": str(layer_png),
            "annotations_svg": str(svg_path),
            "width_px": 240,
            "height_px": 160,
            "dpi": dpi_override or 300,
        }
        if include_pdf:
            p = out_dir / f"{stem}_vector.pdf"
            self.engine.export_publication_pdf(png_bytes, svg, include_sheet=False, out_path=p)
            res["publication_pdf"] = str(p)
        if include_sheet_pdf:
            p = out_dir / f"{stem}_manuscript_sheet.pdf"
            self.engine.export_publication_pdf(png_bytes, svg, include_sheet=True, out_path=p)
            res["manuscript_sheet_pdf"] = str(p)
        return res

    monkeypatch.setattr(HeadlessRenderer, "render_figure_bundle", _fake_render)

    p_1m17 = str(BENCH / "1M17.cif")
    p_5o45 = str(BENCH / "5O45.cif")
    out_dir = str(tmp_path / "mcp_out")

    # 1..19 tool invocations
    info = tools["inspect_structure"](p_1m17)
    assert info["default_partner_resname"] == "AQ4"

    tpls = tools["list_templates"]()
    assert len(tpls) >= 8

    applied = tools["apply_template"](p_1m17, "T2_pocket_2d_split")
    assert applied["template_id"] == "T2_pocket_2d_split"

    st = tools["get_state"]()
    assert st["loaded"] is True

    nl = tools["natural_language_edit"]("隐藏水分子")
    assert nl["can_undo"] is True and "equivalent_cli" in nl

    undone = tools["undo"]()
    assert undone["can_redo"] is True

    wtpl = tools["write_template"](recipe_id="mcp_custom_r2", name="MCP Custom R2")
    assert Path(wtpl["saved_path"]).exists()

    ix = tools["analyze_interactions"](p_1m17)
    assert ix["summary_counts"].get("HBond", 0) >= 1

    tbl = tools["export_contacts_table"](fmt="markdown")
    assert "Met769" in tbl["table"]

    mods = tools["query_modifications"](chain="A", auth_seq_id=769)
    assert "residue" in mods

    lint = tools["lint_structure"](p_1m17)
    assert lint["grade"] in ("A", "B", "C", "D")

    dev = tools["assess_developability"](p_5o45)
    assert dev["overall_status"] in ("GREEN", "AMBER", "RED")

    # Re-open 1M17 and compare_interactions with overlay_3d=True + undo verification
    tools["apply_template"](p_1m17, "T2_pocket_2d_split")
    diff = tools["compare_interactions"](p_1m17, p_1m17, overlay_3d=True, svg_out_dir=out_dir, stem="diff_mcp")
    assert diff["overlay_3d_active"] is True and Path(diff["svg_path"]).exists()

    cof = tools["compile_peptide_cofold"](sequence="ACDEFGHC", name="r2_cyc")
    assert "boltz2_yaml" in cof

    rend = tools["render_figure"](out_dir=out_dir, stem="mcp_fig")
    assert Path(rend["composite_png"]).exists()

    html_res = tools["export_interactive_html"](out_dir=out_dir, stem="mcp_share")
    assert Path(html_res["html_path"]).exists()

    pptx_res = tools["export_pptx_slide"](out_dir=out_dir, stem="mcp_deck")
    assert Path(pptx_res["pptx_path"]).exists() and pptx_res["has_diff_slide"] is True

    pdf_res = tools["export_publication_pdf"](out_dir=out_dir, stem="mcp_sheet", include_sheet=True)
    assert Path(pdf_res["pdf_path"]).exists()

    triage_dir = tmp_path / "triage_in"
    triage_dir.mkdir()
    shutil.copy(BENCH / "1M17.cif", triage_dir / "1M17.cif")
    tr = tools["triage_folder"](str(triage_dir))
    assert tr["succeeded_count"] == 1

    # Path-traversal rejection & unloaded-session error guard
    with pytest.raises(ValueError):
        tools["export_publication_pdf"](out_dir=out_dir, stem="../../escape")
    with pytest.raises(RuntimeError):
        tools["export_publication_pdf"](out_dir=out_dir, stem="empty_fail", session_id="fresh_empty")

    # Concurrent multi-session execution (verifies per-session RLocks & zero race exceptions)
    def _worker(idx: int) -> bool:
        sid = f"worker_{idx}"
        tools["apply_template"](p_1m17, "T2_pocket_2d_split", session_id=sid)
        r = tools["export_pptx_slide"](out_dir=out_dir, stem=f"conc_{idx}", session_id=sid)
        return Path(r["pptx_path"]).exists()

    with concurrent.futures.ThreadPoolExecutor(max_workers=4) as ex:
        assert all(ex.map(_worker, range(6)))


def test_multicolumn_pdf_mixed_cmap_and_inherited_pages_resources():
    """Verify 2-column academic journal PDF reading order, mixed 1/2-byte CMap, beginbfrange arrays & inherited /Pages fonts."""
    # Mixed 1-byte + 2-byte /ToUnicode CMap including beginbfrange array ligature (<005F> -> "fi")
    cmap_txt = (
        b"/CIDInit /ProcSet findresource begin 12 dict begin begincmap\n"
        b"2 begincodespacerange\n<00> <7F>\n<8000> <FFFF>\nendcodespacerange\n"
        b"2 beginbfchar\n<01> <004D>\n<8001> <00C5>\nendbfchar\n"
        b"1 beginbfrange\n<8002> <8004> [<00660069> <0394> <03BA>]\nendbfrange\n"
        b"endcmap end end\n"
    )
    cmap_flate = zlib.compress(cmap_txt)

    # Deliberately emit INTERLEAVED left-column (x=54) and right-column (x=318) lines across same Y coordinates
    # plus a full-width top title banner (y=760) to verify natural journal reading-order reconstruction!
    content_ops = (
        b"BT /F1 14 Tf 1 0 0 1 54 760 Tm (Crystal Structure of EGFR Kinase Domain) Tj ET\n"
        # Interleaved Y=700: Left col line 1, then Right col line 1
        b"BT /F1 10 Tf 1 0 0 1 54 700 Tm (<01>et769 accepts a direct hinge hydrogen bond from) Tj ET\n"
        b"BT /F1 10 Tf 1 0 0 1 318 700 Tm (Resistance mutation T790M maps to gatekeeper) Tj ET\n"
        # Interleaved Y=684: Left col line 2, then Right col line 2
        b"BT /F1 10 Tf 1 0 0 1 54 684 Tm (erlotinib quinazoline N1 at 2.70 <8001> in PDB 1M17.) Tj ET\n"
        b"BT /F1 10 Tf 1 0 0 1 318 684 Tm (Thr766 and disrupts water-mediated af<8002>nity <8003>G.) Tj ET\n"
        # Interleaved Y=668: Left col line 3, then Right col line 3
        b"BT /F1 10 Tf 1 0 0 1 54 668 Tm (This left-column sentence finishes before right column.) Tj ET\n"
        b"BT /F1 10 Tf 1 0 0 1 318 668 Tm (NF-<8004>B control text stays cleanly in right column.) Tj ET\n"
    )
    # Replace hex codes inside literal strings cleanly using TJ hex items
    content_ops = (
        b"BT /F1 14 Tf 1 0 0 1 54 760 Tm (Crystal Structure of EGFR Kinase Domain) Tj ET\n"
        b"BT /F1 10 Tf 1 0 0 1 54 700 Tm [<01> (et769 accepts a direct hinge hydrogen bond from)] TJ ET\n"
        b"BT /F1 10 Tf 1 0 0 1 318 700 Tm (Resistance mutation T790M maps to gatekeeper) Tj ET\n"
        b"BT /F1 10 Tf 1 0 0 1 54 684 Tm [(erlotinib quinazoline N1 at 2.70 ) <8001> ( in PDB 1M17.)] TJ ET\n"
        b"BT /F1 10 Tf 1 0 0 1 318 684 Tm [(Thr766 and disrupts water-mediated af) <8002> (nity ) <8003> (G.)] TJ ET\n"
        b"BT /F1 10 Tf 1 0 0 1 54 668 Tm (This left-column sentence finishes before right column.) Tj ET\n"
        b"BT /F1 10 Tf 1 0 0 1 318 668 Tm [(NF-) <8004> (B control text stays cleanly in right column.)] TJ ET\n"
    )

    # Note: /Resources << /Font << /F1 5 0 R >> >> is attached to PARENT /Pages (obj 2), NOT child /Page (obj 3)!
    pdf_raw = (
        b"%PDF-1.4\n"
        b"1 0 obj << /Type /Catalog /Pages 2 0 R >> endobj\n"
        b"2 0 obj << /Type /Pages /Kids [3 0 R] /Count 1 /Resources << /Font << /F1 5 0 R >> >> >> endobj\n"
        b"3 0 obj << /Type /Page /Parent 2 0 R /Contents 4 0 R >> endobj\n"
        b"4 0 obj << /Length " + str(len(content_ops)).encode("ascii") + b" >>\nstream\n"
        + content_ops
        + b"\nendstream\nendobj\n"
        b"5 0 obj << /Type /Font /Subtype /Type0 /BaseFont /F1 /ToUnicode 6 0 R >> endobj\n"
        b"6 0 obj << /Filter /FlateDecode /Length " + str(len(cmap_flate)).encode("ascii") + b" >>\nstream\n"
        + cmap_flate
        + b"\nendstream\nendobj\n%%EOF\n"
    )

    ext = extract_pdf_text(pdf_raw, fallback_title="TwoCol")
    assert ext.status == "ok" and len(ext.pages) == 1
    txt = ext.pages[0]
    # Verify inherited font + mixed 1/2-byte CMap + beginbfrange array ligature decoding
    assert "Met769" in txt and "2.70 Å" in txt and "affinity" in txt and "ΔG" in txt and "NF-κB" in txt
    # Verify 2-column reading order: top banner first -> ALL of left column -> ALL of right column!
    idx_banner = txt.index("Crystal Structure")
    idx_left_end = txt.index("left-column sentence finishes")
    idx_right_start = txt.index("Resistance mutation T790M")
    assert idx_banner < idx_left_end < idx_right_start, f"Two-column reading order scrambled:\n{txt}"


def test_obsidian_dark_2d_print_white_override_and_paper_auto_reground(tmp_path: Path):
    """Verify cohesive Obsidian Dark 2D SVG/PDF, Print-Ready White background_override, and auto paper_analysis sync."""
    eng = StudioEngine(cache_dir=tmp_path / "cache_r2")
    eng.open_structure(str(BENCH / "1M17.cif"), template_id="T2_pocket_2d_split")
    eng.apply_patch(SpecPatch(reason="Obsidian dark", updates={"postprocessing": {"background": "#0F172A"}}))

    # 1. Cohesive Obsidian Dark 2D SVG uses dark #0B1220 card instead of jarring light #FAFBFD card!
    svg_dark, _ = eng.compose_svg_from_projections(projected_primary={})
    assert 'fill="#0B1220"' in svg_dark
    assert 'fill="#FAFBFD"' not in svg_dark

    # 2. One-Click Print-Ready White override (#FFFFFF) switches SVG & PDF to pure-white journal theme WITHOUT mutating dark UI spec!
    svg_white, _ = eng.compose_svg_from_projections(projected_primary={}, background_override="#FFFFFF")
    assert 'fill="#FAFBFD"' in svg_white
    assert eng.spec.postprocessing.background == "#0F172A"  # user's dark workspace untouched!

    app = create_app(engine=eng, session_token="r2-tok")
    client = TestClient(app)
    hdr = {"X-FigMOL-Token": "r2-tok"}
    png_b64 = base64.b64encode(_make_dummy_png_bytes()).decode("ascii")

    r_ov = client.post(
        "/api/overlay-svg",
        json={"projected_primary": {}, "background_override": "#FFFFFF"},
        headers=hdr,
    )
    assert r_ov.status_code == 200 and 'fill="#FAFBFD"' in r_ov.json()["svg"]

    # Reject invalid hex background_override cleanly
    r_bad_bg = client.post(
        "/api/overlay-svg",
        json={"projected_primary": {}, "background_override": "javascript:alert(1)"},
        headers=hdr,
    )
    assert r_bad_bg.status_code == 400

    r_pdf_w = client.post(
        "/api/export-pdf",
        json={"layer_3d_png_base64": png_b64, "svg": svg_white, "background_override": "#FFFFFF", "transparent_bg": False},
        headers=hdr,
    )
    assert r_pdf_w.status_code == 200 and r_pdf_w.content.startswith(b"%PDF-1.4\n")

    # 3. Paper Companion auto-sync in StudioStatePayload across numbering switch, open_structure & undo!
    eng.analyze_paper_text("Met769 forms a hydrogen bond with erlotinib at 2.70 Å. Lys417 forms a salt bridge with Asp30.", title="SyncTest")
    p1 = eng.build_view_payload()
    assert p1["paper_analysis"] is not None
    assert p1["paper_analysis"]["active_structure_name"] == "1M17.cif"
    assert p1["paper_analysis"]["active_numbering"] == "auth"

    # Switch numbering -> paper_analysis immediately reflects 'label'
    p_lbl = eng.apply_patch(SpecPatch(reason="Label num", updates={"numbering": "label"}))
    assert p_lbl["paper_analysis"]["active_numbering"] == "label"

    # Switch structure to 6M0J -> user-pasted paper stays open and immediately re-grounds onto 6M0J (confirming Lys417<->Asp30!)
    p_6m0j = eng.open_structure(str(BENCH / "6M0J.cif"))
    assert p_6m0j["paper_analysis"] is not None
    assert p_6m0j["paper_analysis"]["active_structure_name"] == "6M0J.cif"
    assert p_6m0j["paper_analysis"]["summary"]["claims_confirmed_kind_only"] >= 1

    # Undo back to 1M17 -> paper_analysis automatically re-grounds back to 1M17!
    p_undo = eng.undo()
    assert p_undo["paper_analysis"]["active_structure_name"] == "1M17.cif"

    # Curated paper clears automatically when opening an unrelated structure directly
    eng.open_curated_paper("1M17", open_structure=True)
    assert eng.build_view_payload()["paper_analysis"]["paper_id"] == "1M17"
    p_other = eng.open_structure(str(BENCH / "5O45.cif"))
    assert p_other["paper_analysis"] is None


def test_figdock_bundle_and_assaylink_dirty_input_resilience(tmp_path: Path):
    """Ensure FigDock triage_bundle/sidecars, AssayLink wet-lab writeback, and TriageLedger survive malformed/dirty inputs without crashing."""
    tdir = tmp_path / "dirty_triage"
    tdir.mkdir()
    shutil.copy(BENCH / "1M17.cif", tdir / "pose_good.cif")
    shutil.copy(BENCH / "5O45.cif", tdir / "pose_dirty.cif")

    # 1. Valid FigDock sidecar + dirty string pb_failed_checks (must NOT split into ['c','l','a','s','h']!) + NaN/bool fields
    (tdir / "confidence_pose_good.json").write_text(
        json.dumps(
            {
                "schema": "figdock.triage_sidecar.v1",
                "vina_kcal_mol": -9.4,
                "vinardo_kcal_mol": "NaN",
                "pb_valid": True,
                "pb_failed_checks": "bond_length_warning",
                "figdock_consensus_rank_score": 0.91,
                "dual_paradigm_consensus": True,
            }
        ),
        encoding="utf-8",
    )
    # 2. Completely broken / non-dict JSON sidecar for pose_dirty
    (tdir / "confidence_pose_dirty.json").write_text("{corrupt json!!!", encoding="utf-8")
    (tdir / "triage_bundle.json").write_text(
        json.dumps(
            {
                "candidates": [
                    {"name": "pose_dirty.cif", "generator": "figdock:v1", "vina_kcal_mol": -7.8, "pb_valid": "not-a-bool", "pb_failed_checks": 12345},
                    "junk_non_dict_item",
                    {"name": 999, "vina_kcal_mol": "inf"},
                ]
            }
        ),
        encoding="utf-8",
    )
    # 3. AssayLink wet-lab feedback JSON with mixed clean + dirty values
    (tdir / "assay_link.json").write_text(
        json.dumps(
            {
                "assays": [
                    {"candidate_id": "pose_good", "kd_nm": 12.5, "ic50_nm": 28.0, "assay_status": "confirmed_hit", "assay_note": "SPR verified"},
                    {"candidate_id": "pose_dirty", "kd_nm": "N/A", "ic50_nm": float("nan") if False else "inf", "assay_status": "weak"},
                ]
            }
        ),
        encoding="utf-8",
    )
    # 4. Corrupt / non-dict ledger entry mixed with valid entry
    (tdir / ".figmol_triage_ledger.json").write_text(
        json.dumps(
            {
                "entries": {
                    "pose_good.cif": {"decision": "accept", "reasons": "not_a_list_string", "starred": True},
                    "pose_dirty.cif": "corrupt_non_dict_entry",
                }
            }
        ),
        encoding="utf-8",
    )

    res = triage_folder(tdir)
    assert res["succeeded_count"] == 2
    by_name = {r["name"]: r for r in res["candidates"]}
    g = by_name["pose_good"]
    assert g["model_family"] == "figdock"
    assert g["vina_kcal_mol"] == -9.4 and g["vinardo_kcal_mol"] is None
    assert g["pb_failed_checks"] == ["bond_length_warning"]  # NOT split into chars!
    assert g["veto_reasons"] == ["not_a_list_string"]
    assert g["assay_feedback"] is not None and g["assay_feedback"]["kd_nm"] == 12.5 and g["assay_feedback"]["assay_status"] == "confirmed_hit"

    d = by_name["pose_dirty"]
    assert d["model_family"] == "figdock" and d["vina_kcal_mol"] == -7.8
    assert d["pb_valid"] is None and d["pb_failed_checks"] == []
    assert d["assay_feedback"]["kd_nm"] is None and d["assay_feedback"]["assay_status"] == "weak"

    # Ledger load ignores corrupt entries cleanly
    loaded_ledger = TriageLedger(tdir / ".figmol_triage_ledger.json").load()
    assert "pose_good.cif" in loaded_ledger and "pose_dirty.cif" not in loaded_ledger


def test_r2_audit_remediations_table_ctm_ocg_pool_and_dup_stems(tmp_path: Path):
    """Regression suite locking in every Round 2 Codex & UI/Typography audit fix."""
    from figmol.mcp_server.server import _SessionPool
    from figmol.science.batch_triage import export_triage_csv
    from figmol.science.paper_companion import _decode_pdf_literal

    # 1. CMap takes precedence over UTF-16BE BOM shortcut
    assert _decode_pdf_literal(b"\xfe\xff\x00A", {b"\xfe\xff": "X", b"\x00A": "Y"}, {}) == "XY"

    # 2. 4-column table stays strictly row-major + indirect /Kids + nested /Resources->/Font + cross-stream CTM!
    st_a = b"q 1 0 0 1 0 0 cm\n"
    st_b = (
        b"BT /F1 10 Tf 1 0 0 1 54 700 Tm (Row1Col1) Tj 1 0 0 1 180 700 Tm (Row1Col2) Tj 1 0 0 1 318 700 Tm (Row1Col3) Tj 1 0 0 1 430 700 Tm (Row1Col4) Tj ET\n"
        b"BT /F1 10 Tf 1 0 0 1 54 684 Tm (Row2Col1) Tj 1 0 0 1 180 684 Tm (Row2Col2) Tj 1 0 0 1 318 684 Tm (Row2Col3) Tj 1 0 0 1 430 684 Tm (Row2Col4) Tj ET\n"
        b"BT /F1 10 Tf 1 0 0 1 54 668 Tm (Row3Col1) Tj 1 0 0 1 180 668 Tm (Row3Col2) Tj 1 0 0 1 318 668 Tm (Row3Col3) Tj 1 0 0 1 430 668 Tm (Row3Col4) Tj ET\n"
    )
    pdf_tbl = (
        b"%PDF-1.4\n"
        b"1 0 obj << /Type /Catalog /Pages 2 0 R >> endobj\n"
        b"2 0 obj << /Type /Pages /Kids 9 0 R /Count 1 /Resources 7 0 R >> endobj\n"
        b"9 0 obj [3 0 R] endobj\n"
        b"7 0 obj << /Font 8 0 R >> endobj\n"
        b"8 0 obj << /F1 6 0 R >> endobj\n"
        b"6 0 obj << /Type /Font /Subtype /Type1 /BaseFont /Helvetica >> endobj\n"
        b"3 0 obj << /Type /Page /Parent 2 0 R /Contents [4 0 R 5 0 R] >> endobj\n"
        b"4 0 obj << /Length " + str(len(st_a)).encode("ascii") + b" >>\nstream\n" + st_a + b"\nendstream\nendobj\n"
        b"5 0 obj << /Length " + str(len(st_b)).encode("ascii") + b" >>\nstream\n" + st_b + b"\nendstream\nendobj\n%%EOF\n"
    )
    ext_tbl = extract_pdf_text(pdf_tbl, fallback_title="TblTest")
    assert ext_tbl.status == "ok"
    t_txt = ext_tbl.pages[0]
    assert t_txt.index("Row1Col1") < t_txt.index("Row1Col4") < t_txt.index("Row2Col1") < t_txt.index("Row3Col4")

    # 3. Dark Superposition (T4) card uses Obsidian dark #0B1220 + A4 Sheet registers /OCProperties cleanly!
    eng = StudioEngine(cache_dir=tmp_path / "cache_t4")
    eng.open_structure(str(BENCH / "6M0J.cif"), template_id="T4_epitope_superposition")
    eng.apply_patch(SpecPatch(reason="Obsidian", updates={"postprocessing": {"background": "#0F172A"}}))
    svg_t4, _ = eng.compose_svg_from_projections(projected_primary={})
    assert 'fill="#0B1220"' in svg_t4 and 'fill="#FAFBFD"' not in svg_t4

    sheet_pdf = eng.export_publication_pdf(_make_dummy_png_bytes(), svg_t4, include_sheet=True)
    assert b"/OCProperties" in sheet_pdf and b"/Properties <<" in sheet_pdf

    # 4. External open_structure clears curated paper even when local file has identical stem (`1M17.cif`)!
    eng.open_curated_paper("1M17", open_structure=True)
    assert eng.build_view_payload()["paper_analysis"] is not None
    fake_1m17 = tmp_path / "1M17.cif"
    shutil.copy(BENCH / "5O45.cif", fake_1m17)
    assert eng.open_structure(str(fake_1m17))["paper_analysis"] is None

    # 5. _SessionPool never evicts a session whose lock is actively held!
    pool = _SessionPool(max_sessions=2)
    with pool.lock("a"):
        pool.engine("a")
        with pool.lock("b"):
            pool.engine("b")
        with pool.lock("c"):
            pool.engine("c")
        assert "a" in pool._session_locks and "a" in pool._engines

    # 6. Duplicate stems in subdirectories (`a/pose.cif` vs `b/pose.cif`) do NOT collide in AssayLink/FigDock writeback & CSV exports wet-lab columns!
    dup_root = tmp_path / "dup_triage"
    (dup_root / "a").mkdir(parents=True)
    (dup_root / "b").mkdir(parents=True)
    shutil.copy(BENCH / "1M17.cif", dup_root / "a" / "pose.cif")
    shutil.copy(BENCH / "1M17.cif", dup_root / "b" / "pose.cif")
    (dup_root / "a" / "assay_link.json").write_text(json.dumps({"name": "pose.cif", "kd_nm": 5.5, "assay_status": "potency_a"}), encoding="utf-8")
    (dup_root / "b" / "assay_link.json").write_text(json.dumps({"name": "pose.cif", "kd_nm": 99.0, "assay_status": "potency_b"}), encoding="utf-8")
    (dup_root / "a" / "confidence_pose.json").write_text(
        json.dumps({"schema": "figdock.triage_sidecar.v1", "pb_valid": "false", "dual_paradigm_consensus": "false", "pb_failed_checks": ["ring_flatness"]}),
        encoding="utf-8",
    )
    res_dup = triage_folder(dup_root, max_files=None, anchor_residues=[None, "Met769"])  # type: ignore[arg-type,list-item]
    by_rel = {Path(c["path"]).parent.name: c for c in res_dup["candidates"]}
    assert by_rel["a"]["assay_feedback"]["kd_nm"] == 5.5
    assert by_rel["b"]["assay_feedback"]["kd_nm"] == 99.0
    assert by_rel["a"]["pb_valid"] is False and by_rel["a"]["dual_paradigm_consensus"] is False
    csv_out = export_triage_csv(res_dup)
    assert "assay_kd_nm" in csv_out and "pb_valid" in csv_out and "ring_flatness" in csv_out and "5.5" in csv_out and "99.0" in csv_out

