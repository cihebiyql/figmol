"""Regression tests for Zero-GPL Publication Vector PDF, Paper PDF Companion & v0.5 scientific hardening."""

from __future__ import annotations

import base64
import io
import re
import zlib
from pathlib import Path
from unittest.mock import patch

import gemmi
import pytest
from fastapi.testclient import TestClient
from PIL import Image

from figmol.compiler.pdf_exporter import compose_vector_pdf_bytes
from figmol.engine import StudioEngine
from figmol.science import paper_companion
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
    assert p_1m17["summary"]["claims_confirmed_with_distance"] >= 2
    assert p_1m17["detected_offset"] is not None and p_1m17["detected_offset"]["delta"] == -24
    res_map = {r["key"]: r for r in p_1m17["residues"]}
    assert res_map["Met769"]["status"] == "verified_contact"
    assert res_map["T790M"]["auth_seq_id"] == 766 and res_map["T790M"]["offset_delta"] == -24
    assert res_map["L858R"]["auth_seq_id"] == 834 and res_map["L858R"]["offset_delta"] == -24

    # 2. Curated 6M0J: confirms Lys417 <-> Asp30 SaltBridge
    p_6m0j = eng.open_curated_paper("6M0J", open_structure=True)
    assert p_6m0j["summary"]["claims_confirmed_with_distance"] >= 1 and p_6m0j["summary"]["claims_confirmed_kind_only"] >= 1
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
    assert r_open.status_code == 200 and r_open.json()["paper"]["summary"]["claims_confirmed_with_distance"] >= 2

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


@pytest.mark.parametrize("reverse", [False, True], ids=["1M17-first", "2ABC-first"])
@pytest.mark.parametrize("with_claims", [False, True], ids=["ids-only", "claims"])
def test_paper_follows_renamed_structure(tmp_path: Path, reverse: bool, with_claims: bool):
    first, second = tmp_path / "1M17.cif", tmp_path / "2ABC.cif"
    first.write_bytes((BENCH / "1M17.cif").read_bytes())
    second.write_bytes(first.read_bytes())
    if reverse:
        first, second = second, first
    text = "Structure PDB 1M17 with counterpart PDB 2ABC."
    if with_claims:
        for code in ("1M17", "2ABC"):
            text += f" In PDB {code}, Met769 forms a hydrogen bond with erlotinib at 2.7 angstrom."

    expected = {}
    for path in (first, second):
        cold = StudioEngine(cache_dir=tmp_path / path.stem)
        cold.open_structure(str(path))
        paper = cold.analyze_paper_text(text)
        assert paper["active_structure_name"] == path.name
        assert {h["pdb_id"]: h["is_active"] for h in paper["pdb_ids"]} == {
            "1M17": path.stem == "1M17",
            "2ABC": path.stem == "2ABC",
        }
        if with_claims:
            confirmed, unchecked = paper["claims"]
            assert confirmed["verdict"] == "confirmed" and path.stem in confirmed["sentence"]
            assert confirmed["matched_contacts"] and not unchecked["matched_contacts"]
            assert unchecked["verdict"] == "not_checked" and unchecked["unread_quantities"]
        expected[path] = paper

    engine = StudioEngine(cache_dir=tmp_path / "warm")
    engine.open_structure(str(first))
    original = engine.active_complex
    assert original is not None
    assert engine.analyze_paper_text(text) == expected[first]
    for path in (second, first):
        view = engine.open_structure(str(path))
        assert view["inspect"]["source_name"] == path.name
        assert engine.active_complex is not None and engine.active_complex.residues is original.residues
        assert view["paper_analysis"] == expected[path]
        assert engine.reground_active_paper() == expected[path]
        assert engine.build_view_payload()["paper_analysis"] == expected[path]


def test_paper_cache_tracks_full_path_and_reuses_unchanged_analysis(tmp_path: Path):
    first = BENCH / "1M17.cif"
    copy = tmp_path / first.name
    copy.write_bytes(first.read_bytes())
    other = BENCH / "1CWA.cif"
    text = "In PDB 1M17, Met769 forms a hydrogen bond with erlotinib at 2.7 angstrom."
    cold = StudioEngine(cache_dir=tmp_path / "cold")
    cold.open_structure(str(other))
    other_paper = cold.analyze_paper_text(text)

    engine = StudioEngine(cache_dir=tmp_path / "warm")
    engine.open_structure(str(first))
    paper = engine.analyze_paper_text(text)
    with patch.object(paper_companion, "ground_paper_on_complex", wraps=paper_companion.ground_paper_on_complex) as ground:
        view = engine.open_structure(str(copy))
        assert view["inspect"]["source_path"] == str(copy.resolve())
        assert view["paper_analysis"] == paper
        ground.assert_called_once()
        assert engine.open_structure(str(copy))["paper_analysis"] == paper
        assert engine.reground_active_paper() == paper
        ground.assert_called_once()
    assert engine.open_structure(str(other))["paper_analysis"] == other_paper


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


def _assert_valid_pdf_binary(pdf_bytes: bytes) -> None:
    """Strict ISO 32000-1 PDF 1.4 binary validator: exact 20-byte xref entries, matching object headers, exact /Length."""
    assert pdf_bytes.startswith(b"%PDF-1.4\n")
    m_sx = re.search(rb"startxref\r?\n(\d+)\r?\n%%EOF", pdf_bytes)
    assert m_sx is not None, "Missing startxref / %%EOF"
    xref_off = int(m_sx.group(1))
    assert pdf_bytes[xref_off : xref_off + 4] == b"xref"
    trailer_pos = pdf_bytes.index(b"trailer", xref_off)
    xref_block = pdf_bytes[xref_off:trailer_pos].splitlines(keepends=True)
    # Header: xref\n, 0 N\n, then N entries each strictly 20 bytes!
    entries = xref_block[2:]
    assert len(entries) >= 4
    for idx, ent in enumerate(entries):
        assert len(ent) == 20, f"xref entry {idx} has {len(ent)} bytes instead of 20: {ent!r}"
        if idx == 0:
            assert ent.startswith(b"0000000000 65535 f")
        else:
            off = int(ent[:10])
            expected_hdr = f"{idx} 0 obj\n".encode("ascii")
            assert pdf_bytes[off : off + len(expected_hdr)] == expected_hdr, f"Obj {idx} offset {off} mismatch"

    # Verify every stream's /Length equals exact byte count between stream\n and \nendstream
    for sm in re.finditer(rb"/Length\s+(\d+)\s*>>\nstream\n", pdf_bytes):
        decl_len = int(sm.group(1))
        st_start = sm.end()
        assert pdf_bytes[st_start + decl_len : st_start + decl_len + 10] == b"\nendstream"


def test_pdf_binary_validator_transforms_unicode_and_bombs(tmp_path: Path):
    """Verify ISO xref offsets, OCG layers, SVG S/T/arcs/transforms/rx!=ry, dark-bg fill, cp1252/Greek, alpha crop & bombs."""
    import pytest

    from figmol.compiler.pdf_exporter import compose_vector_pdf_bytes

    # 1. Alpha-only crop: transparent border contains non-zero RGB (255,0,0,0), opaque center is 20x20
    im = Image.new("RGBA", (200, 120), (255, 0, 0, 0))
    for y in range(40, 60):
        for x in range(80, 100):
            im.putpixel((x, y), (20, 90, 180, 255))
    buf = io.BytesIO()
    im.save(buf, format="PNG")
    png_bytes = buf.getvalue()

    svg = (
        '<svg xmlns="http://www.w3.org/2000/svg" width="200" height="120" viewBox="0 0 200 120">'
        '<g id="panel-primary-3d" transform="translate(10,15) scale(1.1) rotate(5)">'
        '<rect x="5" y="5" width="40" height="24" rx="3" ry="9" fill="#FFFFFF" stroke="#0B6BCB" stroke-width="0.05" />'
        '<ellipse cx="70" cy="30" rx="12" ry="6" fill="none" stroke="#10B981" stroke-width="1" />'
        '<polygon points="10,60 30,60 20,80" fill="#7C3AED" fill-opacity="0.4" />'
        '<path d="M 10 90 C 20 70 30 70 40 90 S 60 110 70 90 Q 80 70 90 90 T 110 90 a5,5 0 0110,0 Z" stroke="#0F172A" stroke-width="1" fill="none" />'
        "</g>"
        '<g id="panel-secondary">'
        '<text x="100" y="105" font-size="11" fill="#F1F5F9">NF-κB · Förster · χ η ζ Φ Σ · 中</text>'
        "</g></svg>"
    )

    # Dark canvas keeps opaque background fill so light text stays visible; /Title uses UTF-16BE
    pdf_dark = compose_vector_pdf_bytes(
        png_bytes, svg, width_mm=85.0, height_mm=51.0, background_hex="#0F172A", transparent_bg=False, title="NF-κB Förster 测试"
    )
    _assert_valid_pdf_binary(pdf_dark)
    assert b"/OCProperties" in pdf_dark
    assert b"/Title <FEFF" in pdf_dark
    assert b"/Width 20 /Height 20" in pdf_dark, "Alpha-only crop failed to ignore non-zero RGB inside alpha=0 border!"

    streams = _decompress_pdf_streams(pdf_dark)
    page_stream = next(s for s in streams if b"/Im3D Do" in s)
    assert b"/OC /OC1 BDC" in page_stream
    assert b"0.0588 0.0902 0.1647 rg 0 0" in page_stream  # dark background painted!
    assert b"0.250 w" in page_stream  # print-safe 0.25 pt hairline floor enforced!
    assert b"?" in page_stream  # unrepresentable CJK visibly marked rather than silently erased!
    assert b"\\366" in page_stream  # cp1252 'ö' (0xF6 = 0o366) preserved in Förster!

    # Engine dark-canvas default never strips dark background even when spec.postprocessing.transparent_3d=True
    from figmol.spec.models import SpecPatch

    eng = StudioEngine(cache_dir=tmp_path / "cache_dark")
    eng.open_structure(str(BENCH / "1M17.cif"))
    eng.apply_patch(SpecPatch(reason="Dark bg", updates={"postprocessing": {"background": "#0F172A", "transparent_3d": True}}))
    eng_pdf = eng.export_publication_pdf(png_bytes, svg, include_sheet=False)
    _assert_valid_pdf_binary(eng_pdf)
    eng_stream = next(s for s in _decompress_pdf_streams(eng_pdf) if b"/Im3D Do" in s)
    assert b"0.0588 0.0902 0.1647 rg 0 0" in eng_stream

    # 2. PNG decompression bomb (>12000 px dimension) & SVG <!ENTITY bomb rejected loudly
    bomb_im = Image.new("1", (13000, 13000), 0)
    bomb_buf = io.BytesIO()
    bomb_im.save(bomb_buf, format="PNG")
    with pytest.raises(ValueError, match="ceiling|pixel"):
        compose_vector_pdf_bytes(bomb_buf.getvalue(), svg)

    entity_svg = '<!DOCTYPE svg [<!ENTITY x "AAAA">]><svg width="100" height="100">&x;</svg>'
    with pytest.raises(ValueError, match="DTD/ENTITY"):
        compose_vector_pdf_bytes(png_bytes, entity_svg)


def test_a4_manuscript_sheet_full_pagination_and_diff_table(tmp_path: Path):
    """Verify 61 contacts, long caption, long methods, active Δ-Diff Table S2, full CLI & Page X of N survive zero-truncation."""
    from figmol.compiler.pdf_exporter import compose_manuscript_sheet_pdf_bytes

    im_buf = io.BytesIO()
    Image.new("RGBA", (320, 200), (40, 120, 190, 255)).save(im_buf, format="PNG")
    contacts_61 = [
        ["HBond", f"B:Res{i}", "N", f"A:Met{700 + i}", "O", f"{2.60 + (i % 5) * 0.08:.2f}", "D:155", "18.4", "Geometry"]
        for i in range(1, 62)
    ]
    diff_rows = [
        ["GAINED", "HBond", "B:Tyr10.OH", "A:Asp30.OD1", "2.75 Å"],
        ["LOST", "SaltBridge", "B:Lys417.NZ", "A:Asp30.OD2", "2.91 Å"],
        ["MUTATED", "PiStacking", "B:Phe501.RING", "A:Tyr41.RING", "+0.42 Å"],
    ]
    long_methods = " ".join(f"MethodSentence{i} verifies strict threshold parity at 3.5 A." for i in range(1, 55)) + " FINAL_METHOD_TOKEN_OK."
    long_caption = " ".join(f"CaptionClause{i} describes interface burial." for i in range(1, 45)) + " FINAL_CAPTION_TOKEN_OK."
    long_cli = "figmol render very_long_structure_filename_2026_final_v2.cif --template T8_pocket_single_col --receptor A --partner B --ligand AQ4 --assembly bioassembly --dpi 600 --pdf-sheet -o ./figures_out"

    pdf_bytes = compose_manuscript_sheet_pdf_bytes(
        im_buf.getvalue(),
        '<svg xmlns="http://www.w3.org/2000/svg" width="320" height="200"></svg>',
        width_mm=85.0,
        height_mm=72.0,
        background_hex="#FFFFFF",
        title="very_long_structure_filename_2026_final_v2 — Interface Figure",
        subtitle="X-RAY DIFFRACTION · T8_pocket_single_col",
        caption_text=long_caption,
        methods_text=long_methods,
        equivalent_cli=long_cli,
        contacts_rows=contacts_61,
        diff_summary={"reference_name": "WT", "variant_name": "Mut", "delta_buried_area_a2": -42.5, "status_counts": {"gained": 1, "lost": 1, "mutated": 1, "strengthened": 0, "weakened": 0}},
        diff_rows=diff_rows,
    )
    _assert_valid_pdf_binary(pdf_bytes)
    ext = extract_pdf_text(pdf_bytes, fallback_title="LongSheet")
    assert ext.status == "ok" and len(ext.pages) >= 4
    full_txt = "\n".join(ext.pages)
    norm_txt = " ".join(full_txt.split())
    assert "FINAL_CAPTION_TOKEN_OK" in full_txt
    assert "FINAL_METHOD_TOKEN_OK" in full_txt
    assert "Supplementary Table S2" in full_txt and "GAINED" in full_txt and "B:Tyr10.OH" in full_txt
    assert "A:Met761" in full_txt  # 61st contact present on second Table S1 page!
    assert "--assembly bioassembly" in norm_txt and "./figures_out" in norm_txt
    assert f"Page {len(ext.pages)} of {len(ext.pages)}" in full_txt


def test_paper_companion_scientific_truthfulness_and_lexer_hardening(tmp_path: Path):
    """Verify Codex P0/P1 fixes: no false-positive pairwise confirmation, distance mismatch verdict, stream-aware lexer, ASCII85, offset & spans."""
    eng = StudioEngine(cache_dir=tmp_path / "cache_truth")
    eng.open_structure(str(BENCH / "1M17.cif"))

    # 1. Codex P0 #1: Unrelated receptor-ligand contacts MUST NOT certify a claimed Met769<->Thr766 bond!
    false_pair = eng.analyze_paper_text("Met769 and Thr766 form a hydrogen bond to each other.", title="FalsePair")
    assert len(false_pair["claims"]) == 1
    assert false_pair["claims"][0]["verdict"] == "unverified"
    assert false_pair["summary"]["claims_confirmed_with_distance"] == 0

    # 2. Codex P0 #2: Grossly wrong distance (3.90 A vs 2.70 A) MUST downgrade to distance_mismatch!
    bad_dist = eng.analyze_paper_text("Met769 forms a hydrogen bond with erlotinib at 3.90 Å.", title="BadDist")
    assert bad_dist["claims"][0]["verdict"] == "distance_mismatch"
    assert bad_dist["claims"][0]["distance_check"]["within_tolerance"] is False
    assert bad_dist["summary"]["claims_confirmed_with_distance"] == 0 and bad_dist["summary"]["claims_mismatch"] == 1

    # 3. Claude P1: WaterBridge compares against nearest leg (2.78 A matches leg 1 of 2.78/3.10 A -> delta 0.0!)
    wb_ok = eng.analyze_paper_text("Thr766 forms a water bridge with erlotinib at 2.78 Å.", title="WaterLeg")
    assert wb_ok["claims"][0]["verdict"] == "confirmed"
    assert abs(wb_ok["claims"][0]["distance_check"]["delta_a"]) <= 0.05

    # 4. Codex P1 #5: Long >360 char sentence keeps all inline_spans strictly inside len(sentence)
    long_sent = ("X" * 345) + " Met769 and Thr766 form a hydrogen bond with erlotinib at 2.70 Å in the hinge pocket."
    res_long = eng.analyze_paper_text(long_sent, title="LongSpan")
    for cl in res_long["claims"]:
        for sp in cl["inline_spans"]:
            assert 0 <= sp["start"] < sp["end"] <= len(cl["sentence"])

    # 5. Codex P0 #1 on PPI (6M0J): Lys417<->Tyr41 has NO direct contact (even though each contacts another partner!)
    eng.open_structure(str(BENCH / "6M0J.cif"))
    false_ppi = eng.analyze_paper_text("Lys417 forms a salt bridge with Tyr41.", title="FalsePPI")
    assert false_ppi["claims"][0]["verdict"] == "unverified"

    # 6. Codex P1 #1–#3: Embedded `endobj` & `/Encrypt 2 0 R` inside stream + `<~...~>` ASCII85 framing
    a85_src = b"BT /F1 10 Tf (Met769 forms a key hydrogen bond with erlotinib endobj /Encrypt 2 0 R while Thr766 bridges water.) Tj ET"
    a85_enc = base64.a85encode(a85_src, adobe=True)
    tricky_pdf = (
        b"%PDF-1.4\n"
        b"1 0 obj << /Type /Catalog /Pages 2 0 R >> endobj\n"
        b"2 0 obj << /Type /Pages /Kids [3 0 R] /Count 1 >> endobj\n"
        b"3 0 obj << /Type /Page /Parent 2 0 R /Contents 4 0 R >> endobj\n"
        b"4 0 obj << /Filter /ASCII85Decode /Length " + str(len(a85_enc)).encode("ascii") + b" >>\nstream\n"
        + a85_enc
        + b"\nendstream\nendobj\n%%EOF\n"
    )
    ext = extract_pdf_text(tricky_pdf, fallback_title="TrickyStream")
    assert ext.status == "ok" and "Met769" in ext.pages[0] and "Thr766" in ext.pages[0]

    # 7. Codex P1 #4: Homodimer duplicate chain NEVER invents consensus offset from 1 single paper mention!
    st_dim = gemmi.read_structure(str(BENCH / "1M17.cif"))
    ch_copy = st_dim[0][0].clone()
    ch_copy.name = "B"
    st_dim[0].add_chain(ch_copy)
    hom_cif = tmp_path / "homodimer_offset.cif"
    st_dim.make_mmcif_document().write_file(str(hom_cif))
    eng.open_structure(str(hom_cif))
    one_mention = eng.analyze_paper_text("Met771 is discussed in the kinase fold.", title="OneMention")
    assert one_mention["detected_offset"] is None, f"Duplicate chain fabricated fake offset: {one_mention['detected_offset']}"


def test_multi_system_end_to_end_pdf_export_and_hardening(tmp_path: Path):
    """End-to-end PDF export + multipart in-memory companion round-trip across VHH (7C8V), Zn-enzyme (6M0J), and macrocycles (5O45, 1CWA), plus StructLint/Metrics/MCP/API hardening."""
    import pytest

    from figmol.mcp_server.server import _SessionPool
    from figmol.science.metrics import compute_ipsae_and_pdockq2

    eng = StudioEngine(cache_dir=tmp_path / "cache_e2e")
    app = create_app(engine=eng, session_token="e2e-tok")
    client = TestClient(app)
    hdr = {"X-FigMOL-Token": "e2e-tok"}

    im_buf = io.BytesIO()
    Image.new("RGBA", (320, 200), (240, 244, 248, 255)).save(im_buf, format="PNG")
    png_bytes = im_buf.getvalue()

    # 1. Multi-system A4 PDF export -> pure-RAM multipart upload -> verified 3D grounding across 4 distinct structural classes
    for pdb_id, tpl, expected_token in [
        ("7C8V", "T1_overview_inset", "Arg59"),
        ("6M0J", "T1_overview_inset", "Lys417"),
        ("5O45", "T6_cyclic_modification", "CCS13"),
        ("1CWA", "T6_cyclic_modification", "MLE3"),
    ]:
        eng.open_structure(str(BENCH / f"{pdb_id}.cif"), template_id=tpl)
        svg, _ = eng.compose_svg_from_projections(projected_primary={})
        sheet_pdf = eng.export_publication_pdf(png_bytes, svg, include_sheet=True)
        _assert_valid_pdf_binary(sheet_pdf)
        r_mp = client.post(
            "/api/paper/analyze-pdf",
            files={"file": (f"{pdb_id}_sheet.pdf", sheet_pdf, "application/pdf")},
            headers=hdr,
        )
        assert r_mp.status_code == 200, f"{pdb_id} multipart PDF failed: {r_mp.text}"
        js = r_mp.json()
        assert js["extraction_status"] == "ok"
        assert js["summary"]["verified_contact"] >= 3, f"{pdb_id} round-trip lost contacts: {js['summary']}"
        all_keys = " ".join(r["key"] for r in js["residues"])
        assert expected_token in all_keys, f"{pdb_id} expected {expected_token} in {all_keys}"

    # 2. StructLint catches synthetic real N...N (2.38 A) and ZN...C (1.90 A) clashes while keeping 6M0J Zn coordination clean
    st_clash = gemmi.Structure()
    mdl = gemmi.Model("1")
    ch_a = gemmi.Chain("A")
    for seq, rname, aname, el, pos in [
        (1, "ALA", "N", "N", (0.0, 0.0, 0.0)),
        (2, "ALA", "CA", "C", (30.0, 0.0, 0.0)),  # spacer residue so res 1 & res 5 are non-adjacent in polymer order
        (5, "ALA", "N", "N", (2.38, 0.0, 0.0)),  # backbone N...N clash (cannot H-bond!)
        (10, "ZN", "ZN", "Zn", (10.0, 0.0, 0.0)),
        (12, "ALA", "CB", "C", (11.90, 0.0, 0.0)),  # non-coordinating ZN...C clash!
    ]:
        res = gemmi.Residue()
        res.name = rname
        res.seqid = gemmi.SeqId(str(seq))
        atom = gemmi.Atom()
        atom.name = aname
        atom.element = gemmi.Element(el)
        atom.pos = gemmi.Position(*pos)
        res.add_atom(atom)
        ch_a.add_residue(res)
    mdl.add_chain(ch_a)
    st_clash.add_model(mdl)
    clash_cif = tmp_path / "synth_clash.cif"
    st_clash.make_mmcif_document().write_file(str(clash_cif))
    eng.open_structure(str(clash_cif))
    lint_syn = eng.lint_active_structure()
    assert lint_syn["stats"]["steric_clashes"] == 2, f"Expected both N..N and ZN..C real clashes: {lint_syn['diagnostics']}"

    # 3. Metrics rejects non-square PAE matrix cleanly
    eng.open_structure(str(BENCH / "6M0J.cif"))
    assert eng.active_complex is not None
    eng.active_complex.pae_matrix = [[1.0, 2.0, 3.0], [1.0, 2.0, 3.0]]  # non-square 2x3
    assert compute_ipsae_and_pdockq2(eng.active_complex) == {}

    # 4. MCP SessionPool enforces valid session_id and bounded LRU eviction (never unbounded RAM)
    pool = _SessionPool(max_sessions=3)
    with pytest.raises(ValueError, match="Invalid session_id"):
        pool.lock("../../evil session")
    for idx in range(8):
        pool.engine(f"sess_{idx}")
    assert len(pool._engines) <= 3

    # 5. API error responses redact local absolute filesystem paths
    r_bad = client.post("/api/open", json={"path_or_id": r"D:\secret\nonexistent_99999.cif"}, headers=hdr)
    assert r_bad.status_code == 400
    assert r"D:\secret" not in r_bad.json()["detail"]
