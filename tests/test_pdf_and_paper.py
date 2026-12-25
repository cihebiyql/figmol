"""Regression tests for Zero-GPL Publication Vector PDF, Paper PDF Companion & v0.5 scientific hardening."""

from __future__ import annotations

import base64
import io
import re
import zlib
from pathlib import Path

import gemmi
from fastapi.testclient import TestClient
from PIL import Image

from figmol.compiler.pdf_exporter import compose_vector_pdf_bytes
from figmol.engine import StudioEngine
from figmol.science.paper_companion import extract_pdf_text
from figmol.server.app import create_app

BENCH = Path(__file__).resolve().parents[1] / "benchmarks"


def _decompress_pdf_streams(pdf_bytes: bytes) -> list[bytes]:
    out: list[bytes] = []
    for m in re.finditer(rb"stream\r?\n(.*?)\r?\nendstream", pdf_bytes, re.DOTALL):
        raw = m.group(1)
        try:
            out.append(zlib.decompress(raw))
        except zlib.error:
            out.append(raw)
    return out


def test_publication_vector_pdf_and_manuscript_sheet(tmp_path: Path):
    """Verify exact journal mm->pt MediaBox, /ToUnicode Symbol CMap, zero mojibake, and 2+-page A4 sheet."""
    eng = StudioEngine(cache_dir=tmp_path / "cache")
    eng.open_structure(str(BENCH / "1M17.cif"), template_id="T2_pocket_2d_split")

    svg, _ = eng.compose_svg_from_projections(projected_primary={"res:A:769": [320.0, 260.0], "bond:hb_0": [340.0, 280.0]})
    # Inject rotated text, subscripts/superscripts, Greek/math symbols & hydrophobic arc to stress every PDF primitive
    svg_rich = svg.replace(
        "</svg>",
        '<text x="120" y="120" font-size="14" font-weight="700" text-anchor="middle" fill="#0F172A">ΔSASA 404 Å² · π–π · H₂O · NH₃⁺ · Met769 → Thr766 (−0.3 Å)</text>'
        '<text x="40" y="200" font-size="11" transform="rotate(-90 40 200)" fill="#334155">Aligned Residue</text>'
        '<path d="M 100,100 A 25,25 0 0 1 140,120" fill="none" stroke="#94A3B8" stroke-width="1.4" />'
        "</svg>",
    )

    im_buf = io.BytesIO()
    im = Image.new("RGBA", (960, 540), (0, 0, 0, 0))
    # Put a crisp opaque region on left half (simulates 3D layer in T2 split)
    for y in range(60, 480):
        for x in range(40, 460):
            im.putpixel((x, y), (30, 120, 180, 255))
    im.save(im_buf, format="PNG")
    png_bytes = im_buf.getvalue()

    # 1. Exact physical journal-size Vector PDF (175 x 98 mm -> 496.063 x 277.795 pt)
    pdf_fig = compose_vector_pdf_bytes(png_bytes, svg_rich, width_mm=175.0, height_mm=98.0, title="1M17 Pocket")
    assert pdf_fig.startswith(b"%PDF-1.4\n")
    assert b"%%EOF" in pdf_fig[-32:]
    assert b"/MediaBox [0 0 496.063 277.795]" in pdf_fig
    assert b"/BaseFont /Symbol /ToUnicode" in pdf_fig
    assert b"/Filter /FlateDecode" in pdf_fig

    streams = _decompress_pdf_streams(pdf_fig)
    joined_text_streams = b"\n".join(s for s in streams if b"BT" in s or b"begincmap" in s)
    # Zero raw non-ASCII UTF-8 bytes allowed in PDF text streams (all mapped via WinAnsi octal or Symbol /F3!)
    for s in streams:
        if b"BT" in s:
            assert all(b < 128 for b in s), "Found raw non-ASCII byte inside PDF content stream!"
    assert b"/F3" in joined_text_streams and b"Ts" in joined_text_streams
    assert b"<0394>" in joined_text_streams  # Δ in /ToUnicode CMap
    assert b"<03C0>" in joined_text_streams  # π in /ToUnicode CMap

    # 2. Multi-page A4 Manuscript Review Sheet PDF via engine
    pdf_sheet = eng.export_publication_pdf(png_bytes, svg, include_sheet=True, out_path=tmp_path / "1m17_sheet.pdf")
    assert pdf_sheet.startswith(b"%PDF-1.4\n")
    assert b"/MediaBox [0 0 595.276 841.890]" in pdf_sheet
    assert b"/Count 2" in pdf_sheet or b"/Count 3" in pdf_sheet

    # 3. Round-trip pure-Python PDF text extractor directly on our generated compressed PDF!
    ext = extract_pdf_text(pdf_sheet, fallback_title="1M17 Sheet")
    assert ext.status == "ok"
    assert len(ext.pages) >= 2
    full_txt = "\n".join(ext.pages)
    assert "Met769" in full_txt and "Supplementary Table S1" in full_txt


def test_paper_companion_extraction_grounding_and_curated_cards(tmp_path: Path):
    """Verify encrypted/noise guards, consensus EGFR Δ-24 offset, all 5 curated classic papers, and HTTP routes."""
    # Encrypted PDF guard
    fake_enc = b"%PDF-1.5\n1 0 obj << /Encrypt 2 0 R >> endobj\n%%EOF"
    assert extract_pdf_text(fake_enc).status == "encrypted"

    eng = StudioEngine(cache_dir=tmp_path / "cache")

    # 1. Curated 1M17: confirms Met769 HBond + Thr766 WaterBridge + automatic Δ-24 offset for clinical T790M & L858R!
    p_1m17 = eng.open_curated_paper("1M17", open_structure=True)
    assert p_1m17["summary"]["verified_contact"] >= 3
    assert p_1m17["summary"]["claims_confirmed"] >= 2
    assert p_1m17["detected_offset"] is not None and p_1m17["detected_offset"]["delta"] == -24
    res_map = {r["key"]: r for r in p_1m17["residues"]}
    assert res_map["Met769"]["status"] == "verified_contact"
    assert res_map["T790M"]["auth_seq_id"] == 766 and res_map["T790M"]["offset_delta"] == -24
    assert res_map["L858R"]["auth_seq_id"] == 834 and res_map["L858R"]["offset_delta"] == -24

    # 2. Curated 6M0J: confirms Lys417 <-> Asp30 SaltBridge
    p_6m0j = eng.open_curated_paper("6M0J", open_structure=True)
    assert p_6m0j["summary"]["claims_confirmed"] >= 3
    r6 = {r["key"]: r for r in p_6m0j["residues"]}
    assert r6["Lys417"]["status"] == "verified_contact" and r6["Asp30"]["status"] == "verified_contact"

    # 3. Curated 5O45, 1CWA, 7C8V all ground cleanly offline
    for pid in ("5O45", "1CWA", "7C8V"):
        p_res = eng.open_curated_paper(pid, open_structure=True)
        assert p_res["summary"]["verified_contact"] >= 3, f"Curated paper {pid} failed grounding"

    # 4. PDB noise filter rejects years (2020) and physical units (300K, 1H2O) while keeping genuine PDB IDs
    noisy = eng.analyze_paper_text(
        "Published in 2020 at 300K with 1H2O buffer. Crystal structure PDB 1M17 shows Met769 forming a hydrogen bond at 2.70 Å.",
        title="Noise Test",
    )
    found_pdbs = {x["pdb_id"] for x in noisy["pdb_ids"]}
    assert "1M17" in found_pdbs
    assert not ({"2020", "300K", "1H2O"} & found_pdbs)

    # 5. Token-protected HTTP endpoints (/api/export-pdf + /api/paper/*)
    eng.open_structure(str(BENCH / "1M17.cif"), template_id="T2_pocket_2d_split")
    app = create_app(engine=eng, session_token="v05-tok")
    client = TestClient(app)
    hdr = {"X-FigMOL-Token": "v05-tok"}

    assert client.get("/api/paper/curated").status_code == 403
    assert client.post("/api/paper/analyze-text", json={"text": "Met769 H-bond"}).status_code == 403
    assert client.post("/api/export-pdf", json={"layer_3d_png_base64": "", "svg": "<svg/>"}).status_code == 403

    r_list = client.get("/api/paper/curated", headers=hdr)
    assert r_list.status_code == 200 and len(r_list.json()["papers"]) == 5

    r_open = client.post("/api/paper/curated/1M17", json={"open_structure": True}, headers=hdr)
    assert r_open.status_code == 200 and r_open.json()["paper"]["summary"]["claims_confirmed"] >= 2

    im_buf = io.BytesIO()
    Image.new("RGBA", (320, 200), (255, 255, 255, 255)).save(im_buf, format="PNG")
    b64_png = base64.b64encode(im_buf.getvalue()).decode("ascii")
    svg, _ = eng.compose_svg_from_projections(projected_primary={})
    r_pdf = client.post(
        "/api/export-pdf",
        json={"layer_3d_png_base64": b64_png, "svg": svg, "stem": "egfr_fig2", "include_sheet": True},
        headers=hdr,
    )
    assert r_pdf.status_code == 200 and r_pdf.content.startswith(b"%PDF-1.4\n")


def test_v05_scientific_hardening_and_undo_consistency(tmp_path: Path):
    """Verify StructLint metal/H-bond clash fixes, undo() rollback of BioAssembly & Δ-Diff, and 19 MCP tools."""
    eng = StudioEngine(cache_dir=tmp_path / "cache")

    # 1. StructLint SL009 no longer flags normal polar H-bonds (1M17) or catalytic Zn2+ coordination (6M0J) as clashes!
    eng.open_structure(str(BENCH / "1M17.cif"))
    lint_1m17 = eng.lint_active_structure()
    assert lint_1m17["stats"]["steric_clashes"] <= 3, f"1M17 false H-bond clashes remain: {lint_1m17['stats']['steric_clashes']}"

    eng.open_structure(str(BENCH / "6M0J.cif"))
    lint_6m0j = eng.lint_active_structure()
    zn_clash_errors = [d for d in lint_6m0j["diagnostics"] if d["rule_id"] == "SL009" and ("ZN" in d["message"] or d["resname"] == "ZN")]
    assert len(zn_clash_errors) == 0, f"Catalytic Zn2+ coordination falsely flagged as clash: {zn_clash_errors}"

    # 2. Undo/Redo cleanly rolls back both BioAssembly AND 3D Δ-Diff state!
    st_dim = gemmi.read_structure(str(BENCH / "1M17.cif"))
    st_dim.assemblies.clear()
    asm = gemmi.Assembly("1")
    gen = gemmi.Assembly.Gen()
    gen.chains = ["A"]
    op1, op2 = gemmi.Assembly.Operator(), gemmi.Assembly.Operator()
    op1.name, op1.transform = "1", gemmi.Transform()
    op2.name, op2.transform = "2", gemmi.Transform(gemmi.Mat33([[-1, 0, 0], [0, 1, 0], [0, 0, -1]]), gemmi.Vec3(80.0, 0.0, 0.0))
    gen.operators.append(op1)
    gen.operators.append(op2)
    asm.generators.append(gen)
    st_dim.assemblies.append(asm)
    dim_cif = tmp_path / "dimer_undo.cif"
    st_dim.make_mmcif_document().write_file(str(dim_cif))

    eng.open_structure(str(dim_cif))
    assert eng.active_complex is not None and eng.active_complex.active_assembly_mode == "asu"
    eng.switch_assembly_mode("bioassembly")
    assert eng.active_complex.active_assembly_mode == "bioassembly"
    eng.undo()
    assert eng.active_complex.active_assembly_mode == "asu", "undo() failed to restore ASU assembly_mode!"

    # Δ-Diff undo rollback
    eng.open_structure(str(BENCH / "1M17.cif"))
    st_var = gemmi.read_structure(str(BENCH / "1M17.cif"))
    for ch in st_var[0]:
        for res in ch:
            if res.name == "AQ4":
                for atom in res:
                    atom.pos = gemmi.Position(atom.pos.x + 1.0, atom.pos.y - 0.5, atom.pos.z)
    var_cif = tmp_path / "1m17_var_undo.cif"
    st_var.make_mmcif_document().write_file(str(var_cif))
    eng.apply_diff_3d_overlay(str(var_cif))
    assert eng._active_diff is not None
    eng.undo()
    assert eng._active_diff is None, "undo() failed to clear active_diff!"

    # 3. 19 MCP tools registered (including export_publication_pdf) with per-session RLocks
    from figmol.mcp_server.server import build_mcp_server

    mcp = build_mcp_server(default_engine=eng)
    tool_names = set(mcp._tool_manager._tools.keys())
    assert len(tool_names) >= 19
    assert "export_publication_pdf" in tool_names

    # 4. Undo all the way to empty initial spec clears active_complex/diff/superposition
    eng_empty = StudioEngine(cache_dir=tmp_path / "cache_empty")
    eng_empty.open_structure(str(BENCH / "1M17.cif"))
    assert eng_empty.active_complex is not None
    eng_empty.undo()
    assert eng_empty.active_complex is None and eng_empty._active_diff is None


def test_pdf_parser_adversarial_security_and_raw_streaming(tmp_path: Path):
    """Guard against crafted PNG predictor /Columns OOM, uncompressed stream amplification, and zero-disk streaming."""
    from figmol.science.paper_companion import MAX_TOTAL_DECOMPRESSED, _decode_pdf_stream, _unfilter_png_predictor

    # 1. Malicious /Columns 2147483647 must return safely without allocating 2 GB
    sample = b"\x00abcd"
    assert _unfilter_png_predictor(sample, 2_147_483_647, 12) == sample
    assert _unfilter_png_predictor(sample, 100, 12) == sample

    # 2. Uncompressed stream decoding strictly debits the shared decompression budget
    budget = [1024]
    first = _decode_pdf_stream(b"<< /Length 800 >>", b"A" * 800, budget)
    assert first is not None and len(first) == 800 and budget[0] == 224
    second = _decode_pdf_stream(b"<< /Length 800 >>", b"B" * 800, budget)
    assert second is not None and len(second) == 224 and budget[0] == 0
    third = _decode_pdf_stream(b"<< /Length 100 >>", b"C" * 100, budget)
    assert third is None

    # 3. Repeated /Contents reference amplification on a single page is deduplicated & bounded
    big_uncompressed = (
        b"BT /F1 10 Tf (Met769 forms a key hydrogen bond with Erlotinib quinazoline N1 while Thr766 bridges water.) Tj ET\n"
        + (b" " * 200_000)
    )
    refs = b" ".join([b"4 0 R"] * 200)
    malicious_pdf = (
        b"%PDF-1.4\n"
        b"1 0 obj << /Type /Catalog /Pages 2 0 R >> endobj\n"
        b"2 0 obj << /Type /Pages /Kids [3 0 R] /Count 1 >> endobj\n"
        b"3 0 obj << /Type /Page /Parent 2 0 R /Contents [" + refs + b"] >> endobj\n"
        b"4 0 obj << /Length " + str(len(big_uncompressed)).encode("ascii") + b" >> stream\n"
        + big_uncompressed
        + b"\nendstream endobj\n%%EOF\n"
    )
    ext = extract_pdf_text(malicious_pdf, fallback_title="AmplificationTest")
    assert ext.status == "ok"
    assert sum(len(p) for p in ext.pages) < MAX_TOTAL_DECOMPRESSED
    assert ext.pages[0].count("Met769") == 1

    # 3b. Empty contacts Table S1 says "Showing 0 of 0" and long CLI wraps without truncation
    from figmol.compiler.pdf_exporter import compose_manuscript_sheet_pdf_bytes

    im_empty_buf = io.BytesIO()
    Image.new("RGBA", (240, 180), (255, 255, 255, 255)).save(im_empty_buf, format="PNG")
    long_cli = "figmol render 1M17.cif --template T2_pocket_2d_split --receptor A --partner A --ligand AQ4 --dpi 600 --pdf-sheet -o ./figures"
    empty_sheet = compose_manuscript_sheet_pdf_bytes(
        im_empty_buf.getvalue(),
        '<svg xmlns="http://www.w3.org/2000/svg" viewBox="0 0 240 180"></svg>',
        width_mm=175.0,
        height_mm=98.0,
        background_hex="#FFFFFF",
        title="EmptyTest",
        subtitle="Sub",
        caption_text="Caption.",
        methods_text="Methods.",
        equivalent_cli=long_cli,
        contacts_rows=[],
    )
    ext_empty = extract_pdf_text(empty_sheet, fallback_title="EmptyTest")
    empty_txt = "\n".join(ext_empty.pages)
    assert "Showing 0 of 0" in empty_txt
    assert "--ligand AQ4" in empty_txt

    # 4. Raw application/pdf streaming upload to /api/paper/analyze-pdf works with zero multipart temp spooling
    eng = StudioEngine(cache_dir=tmp_path / "cache_raw")
    eng.open_structure(str(BENCH / "1M17.cif"), template_id="T2_pocket_2d_split")
    im_buf = io.BytesIO()
    Image.new("RGBA", (240, 180), (255, 255, 255, 255)).save(im_buf, format="PNG")
    svg, _ = eng.compose_svg_from_projections(projected_primary={})
    sheet_bytes = eng.export_publication_pdf(im_buf.getvalue(), svg, include_sheet=True)

    app = create_app(engine=eng, session_token="raw-tok")
    client = TestClient(app)
    r_raw = client.post(
        "/api/paper/analyze-pdf",
        content=sheet_bytes,
        headers={
            "X-FigMOL-Token": "raw-tok",
            "Content-Type": "application/pdf",
            "X-FigMOL-Filename": "1m17%20review%20sheet.pdf",
        },
    )
    assert r_raw.status_code == 200
    body = r_raw.json()
    assert body["extraction_status"] == "ok" and body["summary"]["verified_contact"] >= 3
    assert body["filename"] == "1m17 review sheet.pdf"
