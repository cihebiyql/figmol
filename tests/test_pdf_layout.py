"""Regression tests for layout-aware pure-Python PDF text extraction:
double-column, mixed single+double layout, cross-column & cross-page continuations with hyphenation,
figure captions, tables, running headers/footers, margin line numbers, rotated watermarks,
CTM/Tm scaling, and Nature positive-Tc justification.
"""

from __future__ import annotations

from pathlib import Path

import pytest

from figmol.engine import StudioEngine
from figmol.science.paper_claims import segment_pages
from figmol.science.paper_companion import extract_pdf_text

BENCH = Path(__file__).resolve().parents[1] / "benchmarks"


def _build_pdf(page_streams: list[bytes], *, media_box: str = "0 0 612 792") -> bytes:
    """Build a minimal, compact, valid multi-page PDF 1.4 in memory."""
    objs: list[bytes] = []
    # Obj 1: Catalog, Obj 2: Pages, Obj 3: Helvetica Font, Obj 4: Helvetica-Oblique Font
    n_pages = len(page_streams)
    page_ids = [5 + 2 * i for i in range(n_pages)]
    kids = " ".join(f"{pid} 0 R" for pid in page_ids).encode("ascii")

    objs.append(b"1 0 obj << /Type /Catalog /Pages 2 0 R >> endobj\n")
    objs.append(f"2 0 obj << /Type /Pages /Kids [{kids.decode()}] /Count {n_pages} >> endobj\n".encode("ascii"))
    objs.append(b"3 0 obj << /Type /Font /Subtype /Type1 /BaseFont /Helvetica >> endobj\n")
    objs.append(b"4 0 obj << /Type /Font /Subtype /Type1 /BaseFont /Helvetica-Oblique >> endobj\n")

    for i, stream in enumerate(page_streams):
        pid = 5 + 2 * i
        cid = pid + 1
        objs.append(
            (
                f"{pid} 0 obj << /Type /Page /Parent 2 0 R /MediaBox [{media_box}] "
                f"/Resources << /Font << /F1 3 0 R /F2 4 0 R >> >> /Contents {cid} 0 R >> endobj\n"
            ).encode("ascii")
        )
        objs.append(
            f"{cid} 0 obj << /Length {len(stream)} >>\nstream\n".encode("ascii")
            + stream
            + b"\nendstream\nendobj\n"
        )

    return b"%PDF-1.4\n" + b"".join(objs) + b"%%EOF\n"


@pytest.fixture(scope="module")
def egfr(tmp_path_factory: pytest.TempPathFactory) -> StudioEngine:
    eng = StudioEngine(cache_dir=tmp_path_factory.mktemp("egfr_layout"))
    eng.open_structure(str(BENCH / "1M17.cif"))
    return eng


def test_two_column_with_inline_font_switches_and_tm_scaling(egfr: StudioEngine):
    """2-column Nature-style PDF (`/F1 1 Tf` + `9 0 0 9 x y Tm`, inline italic switches & superscript citations)
    must read Left Column -> Right Column without cross-column interleaving."""
    left_lines = [
        (700, [(54, "/F1", 9, "In the crystal structure of EGFR kinase"), (215, "/F2", 9, "domain")]),
        (686, [(54, "/F1", 9, "complexed with erlotinib, residue"), (190, "/F2", 9, "Met769")]),
        (672, [(54, "/F1", 9, "forms a direct hinge hydrogen bond with")]),
        (658, [(54, "/F1", 9, "erlotinib at 2.70 angstrom.")]),
        (644, [(54, "/F1", 9, "This interaction anchors the inhibitor tightly")]),
        (630, [(54, "/F1", 9, "within the ATP-binding cleft of the kinase.")]),
    ]
    right_lines = [
        (700, [(320, "/F1", 9, "Additionally, gatekeeper residue"), (455, "/F2", 9, "Thr766")]),
        (686, [(320, "/F1", 9, "forms a water bridge with erlotinib at")]),
        (672, [(320, "/F1", 9, "2.78 angstrom near the back pocket.")]),
        (658, [(320, "/F1", 9, "A control statement claims that Met769")]),
        (644, [(320, "/F1", 9, "forms a hydrogen bond with erlotinib at")]),
        (630, [(320, "/F1", 9, "3.90 angstrom in an alternate model.")]),
    ]
    ops: list[str] = []
    # Interleave left and right column lines in emission order (worst case for raw-stream extractors!)
    for (ly, lsegs), (ry, rsegs) in zip(left_lines, right_lines, strict=True):
        for x, fnt, fs, txt in lsegs:
            ops.append(f"BT {fnt} 1 Tf {fs} 0 0 {fs} {x} {ly} Tm ({txt}) Tj ET")
        # Add superscript citation `34` after `erlotinib at 2.70 angstrom.` on left y=658
        if ly == 658:
            ops.append("BT /F1 1 Tf 5.5 0 0 5.5 162 661.2 Tm (34) Tj ET")
        for x, fnt, fs, txt in rsegs:
            ops.append(f"BT {fnt} 1 Tf {fs} 0 0 {fs} {x} {ry} Tm ({txt}) Tj ET")

    pdf = _build_pdf(["\n".join(ops).encode("ascii")])
    ext = extract_pdf_text(pdf, fallback_title="TwoCol")
    assert ext.status == "ok" and len(ext.pages) == 1
    page = ext.pages[0]

    # Left column completes before right column starts (zero cross-column splicing)
    assert page.index("Met769") < page.index("ATP-binding cleft") < page.index("Thr766")
    sents = [s.text for s in segment_pages(ext.pages)]
    assert any("Met769 forms a direct hinge hydrogen bond with erlotinib at 2.70 angstrom [34]." in s for s in sents), sents
    assert any("Thr766 forms a water bridge with erlotinib at 2.78 angstrom near the back pocket." in s for s in sents), sents

    # Downstream verification: both true claims confirmed; wrong value (3.90) is NOT confirmed
    res = egfr.analyze_paper_pdf(pdf, filename="two_col.pdf")
    assert res["summary"]["claims_confirmed_with_distance"] == 2, res["claims"]
    wrong_claims = [c for c in res["claims"] if "3.90" in c["sentence"]]
    assert len(wrong_claims) == 1 and wrong_claims[0]["verdict"] in ("distance_mismatch", "not_checked")


def test_mixed_layout_full_width_banner_two_col_cross_col_hyphen_caption_and_table(egfr: StudioEngine):
    """Single page mixing full-width title/abstract, 2-column body with cross-column hyphenation,
    a floating Figure caption, and a 4-column Table."""
    ops: list[str] = [
        # Top full-width Title + Abstract (spans across central gutter x=295)
        "BT /F1 14 Tf 1 0 0 1 54 750 Tm (Structural Basis of EGFR Kinase Inhibition by Erlotinib) Tj ET",
        "BT /F1 10 Tf 1 0 0 1 54 726 Tm (Abstract) Tj ET",
        "BT /F1 9.5 Tf 1 0 0 1 54 710 Tm (We solved the crystal structure of the EGFR kinase domain bound to erlotinib at high resolution across the entire binding cleft.) Tj ET",
        "BT /F1 9.5 Tf 1 0 0 1 54 696 Tm (Our structural analysis reveals key polar contacts at the hinge and gatekeeper positions in the ATP site.) Tj ET",
        # Floating full-width Figure 1 caption sitting between abstract and 2-column body
        "BT /F1 8.5 Tf 1 0 0 1 54 650 Tm (Figure 1. Overall architecture of the kinase fold showing active-site residues and bound erlotinib molecule in ribbon view.) Tj ET",
        "BT /F1 8.5 Tf 1 0 0 1 54 638 Tm (Dashed lines indicate polar contacts observed in the refined crystallographic model.) Tj ET",
        # 2-column Results body below Figure 1, with sentence + hyphenated word crossing from Left bottom to Right top!
        "BT /F1 9.5 Tf 1 0 0 1 54 580 Tm (Results) Tj ET",
        "BT /F1 9.5 Tf 1 0 0 1 54 564 Tm (The inhibitor occupies the ATP cleft cleanly) Tj ET",
        "BT /F1 9.5 Tf 1 0 0 1 54 550 Tm (and makes direct contacts with the hinge.) Tj ET",
        "BT /F1 9.5 Tf 1 0 0 1 54 536 Tm (In particular, residue Met769 forms a direct) Tj ET",
        "BT /F1 9.5 Tf 1 0 0 1 54 522 Tm (backbone amide hydro-) Tj ET",
        "BT /F1 9.5 Tf 1 0 0 1 320 580 Tm (gen bond with erlotinib at 2.70 angstrom.) Tj ET",
        "BT /F1 9.5 Tf 1 0 0 1 320 564 Tm (Adjacent residue Thr766 forms a water bridge) Tj ET",
        "BT /F1 9.5 Tf 1 0 0 1 320 550 Tm (with erlotinib at 2.78 angstrom in the cleft.) Tj ET",
        "BT /F1 9.5 Tf 1 0 0 1 320 536 Tm (Additional apolar contacts stabilize the ring) Tj ET",
        "BT /F1 9.5 Tf 1 0 0 1 320 522 Tm (within the hydrophobic pocket of the kinase.) Tj ET",
        # 4-column Table at bottom of page (must stay row-major and NOT splice into body sentences)
        "BT /F1 8.5 Tf 1 0 0 1 54 460 Tm (Table 1. Data collection and refinement statistics.) Tj ET",
        "BT /F1 8.5 Tf 1 0 0 1 54 446 Tm (Parameter) Tj 120 0 Td (Value) Tj 120 0 Td (Shell) Tj 120 0 Td (Note) Tj ET",
        "BT /F1 8.5 Tf 1 0 0 1 54 434 Tm (Resolution) Tj 120 0 Td (2.60) Tj 120 0 Td (2.69) Tj 120 0 Td (High) Tj ET",
        "BT /F1 8.5 Tf 1 0 0 1 54 422 Tm (Rwork) Tj 120 0 Td (0.21) Tj 120 0 Td (0.29) Tj 120 0 Td (OK) Tj ET",
    ]
    pdf = _build_pdf(["\n".join(ops).encode("ascii")])
    ext = extract_pdf_text(pdf, fallback_title="MixedLayout")
    assert ext.status == "ok"
    txt = ext.pages[0]

    # Title -> Abstract -> Body Left -> Body Right, and floating Figure 1 / Table 1 do NOT break body sentences
    assert txt.index("Structural Basis") < txt.index("Abstract") < txt.index("The inhibitor occupies") < txt.index("Thr766 forms a water bridge")
    sents = segment_pages(ext.pages)
    sent_texts = [s.text for s in sents]
    assert any("Met769 forms a direct backbone amide hydrogen bond with erlotinib at 2.70 angstrom." in s for s in sent_texts), sent_texts
    assert any(s.section == "figure_caption" and "Figure 1." in s.text for s in sents), [(s.section, s.text) for s in sents]
    # Table rows stay intact and never bleed into the Met769 claim sentence
    met_sent = next(s.text for s in sents if "Met769" in s.text)
    assert "Resolution" not in met_sent and "Figure 1" not in met_sent

    res = egfr.analyze_paper_pdf(pdf, filename="mixed_layout.pdf")
    assert res["summary"]["claims_confirmed_with_distance"] == 2, res["claims"]


def test_multipage_headers_footers_line_numbers_watermarks_and_cross_page_continuation(egfr: StudioEngine):
    """Multi-page bioRxiv/journal style PDF with running headers/footers, standalone page numbers,
    left-margin line numbers, 90-degree rotated watermark, floating Figure 2 on page 2,
    and both a true cross-page hyphenated claim AND a cross-page negated statement."""

    def _page_chrome(page_no: int, line_ys: list[int], start_ln: int) -> list[str]:
        ops = [
            # Running header & running footer (repeat across all 3 pages)
            "BT /F1 8 Tf 1 0 0 1 72 764 Tm (Journal of Structural Biology | Vol 42 | Article) Tj ET",
            f"BT /F1 8 Tf 1 0 0 1 72 32 Tm (J. Struct. Biol. (2025) 42:100   Page {page_no} of 3) Tj ET",
            # 90-degree rotated vertical side watermark (bioRxiv style)
            "BT /F1 8 Tf 0 1 -1 0 18 200 Tm (bioRxiv preprint doi: 10.1101/2025.01.01 not certified by peer review) Tj ET",
        ]
        # Left-margin sequential line numbers outside body margin (x=36 vs body x=72)
        for k, y in enumerate(line_ys):
            ops.append(f"BT /F1 8 Tf 1 0 0 1 36 {y} Tm ({start_ln + k}) Tj ET")
        return ops

    p1_lines = [
        (700, "Results"),
        (680, "Crystal structure analysis reveals the binding geometry of erlotinib in the kinase cleft."),
        (660, "The quinazoline N1 atom accepts a direct backbone amide hydro-"),
    ]
    p1_ops = _page_chrome(1, [y for y, _ in p1_lines], 1) + [
        f"BT /F1 10 Tf 1 0 0 1 72 {y} Tm ({t}) Tj ET" for y, t in p1_lines
    ]

    p2_ops = _page_chrome(2, [650, 630, 610], 4) + [
        "BT /F1 8.5 Tf 1 0 0 1 72 710 Tm (Figure 2. Electron density map of the EGFR hinge pocket contoured at 1.5 sigma.) Tj ET",
        "BT /F1 10 Tf 1 0 0 1 72 650 Tm (gen bond from Met769 at 2.70 angstrom.) Tj ET",
        "BT /F1 10 Tf 1 0 0 1 72 630 Tm (Additional hydrophobic residues line the pocket around the aniline ring.) Tj ET",
        "BT /F1 10 Tf 1 0 0 1 72 610 Tm (There is no evidence that) Tj ET",
    ]

    p3_lines = [
        (700, "Thr766 forms a water bridge with erlotinib at 2.78 angstrom in the mutant."),
        (680, "This concludes our structural analysis of the hinge interactions."),
    ]
    p3_ops = _page_chrome(3, [700, 680, 660], 7) + [
        f"BT /F1 10 Tf 1 0 0 1 72 {y} Tm ({t}) Tj ET" for y, t in p3_lines
    ]

    pdf = _build_pdf(
        [
            "\n".join(p1_ops).encode("ascii"),
            "\n".join(p2_ops).encode("ascii"),
            "\n".join(p3_ops).encode("ascii"),
        ]
    )
    ext = extract_pdf_text(pdf, fallback_title="MultiPage")
    assert ext.status == "ok" and len(ext.pages) == 3
    joined = "\n".join(ext.pages)

    # Headers, footers, watermarks, and margin line numbers must not appear in extracted text
    assert "Journal of Structural Biology" not in joined
    assert "J. Struct. Biol." not in joined
    assert "bioRxiv preprint" not in joined

    sents = segment_pages(ext.pages)
    sent_texts = [s.text for s in sents]
    # Page 1 -> Page 2 hyphenated continuation recovered across header/footer/Figure 2
    assert any("backbone amide hydrogen bond from Met769 at 2.70 angstrom." in s for s in sent_texts), sent_texts

    res = egfr.analyze_paper_pdf(pdf, filename="multipage_clean.pdf")
    # Met769 claim confirmed; cross-page negated Thr766 claim MUST NEVER be confirmed (stays not_checked)!
    assert res["summary"]["claims_confirmed_with_distance"] == 1, res["claims"]
    assert res["summary"]["claims_confirmed_kind_only"] == 0, res["claims"]
    thr_claims = [c for c in res["claims"] if "Thr766" in c["sentence"]]
    assert len(thr_claims) == 1 and thr_claims[0]["verdict"] == "not_checked", thr_claims


def test_ctm_scaled_acs_and_positive_tc_nature_spacing_and_double_spaced_manuscript(egfr: StudioEngine):
    """Verify ACS CTM-scaled `10 0 0 10 x y cm` + `Td`, Nature positive-Tc justified TJ arrays,
    and double-spaced single-column manuscripts do not glue words or fragment sentences."""
    # Page 1: ACS CTM scaling + Nature positive-Tc justified line
    p1_stream = (
        b"q 10 0 0 10 54 700 cm\n"
        b"BT /F1 1 Tf 0 0 Td (Met769) Tj 4.0 0 Td (forms) Tj 3.0 0 Td (a) Tj 0.9 0 Td (hydrogen) Tj 4.8 0 Td (bond) Tj "
        b"-12.7 -1.2 Td (with) Tj 2.4 0 Td (erlotinib) Tj 4.4 0 Td (at) Tj 1.3 0 Td (2.70) Tj 2.4 0 Td (angstrom.) Tj ET\nQ\n"
        b"BT /F1 1 Tf 9 0 0 9 54 640 Tm -0.016 Tc [(Phosphoni)] TJ 4.35 0 TD 0.2484 Tc "
        b"[(ca)262(c)266(i)268(do)268(ft)266(h)261(e)0.5(i)268(n)265(hibitor.)] TJ ET\n"
    )
    # Page 2: Double-spaced manuscript (12pt font, 24pt line spacing -> must NOT insert blank lines between lines!)
    p2_ops = [
        "BT /F1 1 Tf 12 0 0 12 72 720 Tm (Abstract) Tj ET",
        "BT /F1 1 Tf 12 0 0 12 72 680 Tm (Gatekeeper residue Thr766 forms a conserved) Tj ET",
        "BT /F1 1 Tf 12 0 0 12 72 656 Tm (water bridge with erlotinib at 2.78 angstrom) Tj ET",
        "BT /F1 1 Tf 12 0 0 12 72 632 Tm (in the kinase active site.) Tj ET",
    ]
    pdf = _build_pdf([p1_stream, "\n".join(p2_ops).encode("ascii")])
    ext = extract_pdf_text(pdf, fallback_title="SpacingAndDoubleSpace")
    assert ext.status == "ok" and len(ext.pages) == 2

    assert "Met769 forms a hydrogen bond" in ext.pages[0]
    assert "Phosphonic acid of the inhibitor." in ext.pages[0]
    p2_sents = [s for s in segment_pages([ext.pages[1]]) if "Thr766" in s.text]
    assert len(p2_sents) == 1 and p2_sents[0].complete is True

    res = egfr.analyze_paper_pdf(pdf, filename="spacing_test.pdf")
    assert res["summary"]["claims_confirmed_with_distance"] == 2, res["claims"]


def test_p0_1_two_page_and_odd_even_header_never_turns_wrong_value_into_confirmed(egfr: StudioEngine):
    """P0-1 regression: running headers on 2-page PDFs or non-repeating odd/even headers must never
    stitch onto a previous page's incomplete sentence to fabricate a period and hide a 5.90 Å wrong value."""
    # Case A: 2-page PDF with identical running header on both pages
    p1_a = (
        b"BT /F1 8 Tf 1 0 0 1 54 764 Tm (Smith et al., 2025.) Tj ET\n"
        b"BT /F1 10 Tf 1 0 0 1 54 680 Tm (Results) Tj ET\n"
        b"BT /F1 10 Tf 1 0 0 1 54 660 Tm (The binding geometry was examined in detail.) Tj ET\n"
        b"BT /F1 10 Tf 1 0 0 1 54 640 Tm (Met769 forms a hydrogen bond with erlotinib in) Tj ET\n"
    )
    p2_a = (
        b"BT /F1 8 Tf 1 0 0 1 54 764 Tm (Smith et al., 2025.) Tj ET\n"
        b"BT /F1 10 Tf 1 0 0 1 54 680 Tm (the crystal structure at 5.90 angstrom.) Tj ET\n"
        b"BT /F1 10 Tf 1 0 0 1 54 660 Tm (No additional polar contacts were observed.) Tj ET\n"
    )
    pdf_a = _build_pdf([p1_a, p2_a])
    res_a = egfr.analyze_paper_pdf(pdf_a, filename="two_page_header_wrong_dist.pdf")
    assert res_a["summary"]["claims_confirmed_with_distance"] == 0, res_a["claims"]
    assert res_a["summary"]["claims_confirmed_kind_only"] == 0, res_a["claims"]
    assert any("5.90" in c["sentence"] and c["verdict"] in ("out_of_scope", "not_checked") for c in res_a["claims"]), res_a["claims"]

    # Case B: 3-page PDF with unique non-repeating odd/even headers (cannot be caught solely by repeat count)
    p1_b = (
        b"BT /F1 10 Tf 1 0 0 1 54 680 Tm (Results) Tj ET\n"
        b"BT /F1 10 Tf 1 0 0 1 54 660 Tm (Met769 forms a hydrogen bond with erlotinib in) Tj ET\n"
    )
    p2_b = (
        b"BT /F1 8 Tf 1 0 0 1 54 764 Tm (Smith et al., 2025.) Tj ET\n"
        b"BT /F1 10 Tf 1 0 0 1 54 680 Tm (the crystal structure at 5.90 angstrom.) Tj ET\n"
    )
    p3_b = (
        b"BT /F1 8 Tf 1 0 0 1 54 764 Tm (Structural Biology Journal.) Tj ET\n"
        b"BT /F1 10 Tf 1 0 0 1 54 680 Tm (Further experiments confirmed these observations.) Tj ET\n"
    )
    pdf_b = _build_pdf([p1_b, p2_b, p3_b])
    res_b = egfr.analyze_paper_pdf(pdf_b, filename="odd_even_header_wrong_dist.pdf")
    assert res_b["summary"]["claims_confirmed_with_distance"] == 0, res_b["claims"]
    assert res_b["summary"]["claims_confirmed_kind_only"] == 0, res_b["claims"]

    # Case C: adversarial unstripped same-font-size (10pt) header right above body text (cannot be stripped by margin/font)
    # Fail-closed cross-page stitching must refuse uppercase stitching so 5.90 angstrom is never hidden!
    p2_c = (
        b"BT /F1 10 Tf 1 0 0 1 54 700 Tm (Smith et al., 2025.) Tj ET\n"
        b"BT /F1 10 Tf 1 0 0 1 54 680 Tm (the crystal structure at 5.90 angstrom.) Tj ET\n"
    )
    pdf_c = _build_pdf([p1_b, p2_c])
    res_c = egfr.analyze_paper_pdf(pdf_c, filename="unstripped_header_fail_closed.pdf")
    assert res_c["summary"]["claims_confirmed_with_distance"] == 0, res_c["claims"]
    assert res_c["summary"]["claims_confirmed_kind_only"] == 0, res_c["claims"]


def test_p0_2_midpage_full_width_figure_preserves_column_order_and_methods_isolation(egfr: StudioEngine):
    """P0-2 regression: a mid-page full-width Figure caption must NOT slice a 2-column page into
    top-left -> top-right -> bottom-left -> bottom-right, leaking right-column Methods claims into Results
    or leaking the 2nd sentence of a floating Figure caption into Methods."""
    ops = [
        # Top-left column (y=700..656): Results prose broken across mid-page Figure 1
        "BT /F1 9.5 Tf 1 0 0 1 54 700 Tm (Results) Tj ET",
        "BT /F1 9.5 Tf 1 0 0 1 54 684 Tm (The inhibitor occupies the ATP cleft cleanly) Tj ET",
        "BT /F1 9.5 Tf 1 0 0 1 54 670 Tm (and engages the kinase hinge region.) Tj ET",
        "BT /F1 9.5 Tf 1 0 0 1 54 656 Tm (In particular, residue Met769 forms a direct) Tj ET",
        # Mid-page full-width floating Figure 1 caption (2 sentences!)
        "BT /F1 8.5 Tf 1 0 0 1 54 590 Tm (Figure 1. Overall architecture of the kinase fold showing active-site residues across both columns in full detail.) Tj ET",
        "BT /F1 8.5 Tf 1 0 0 1 54 576 Tm (Secondary overview panel highlights the quinazoline pocket orientation and bound solvent molecules in the crystal.) Tj ET",
        # Bottom-left column (y=510..468): continues Met769 sentence, THEN opens Methods!
        "BT /F1 9.5 Tf 1 0 0 1 54 510 Tm (hydrogen bond with erlotinib at 2.70 angstrom.) Tj ET",
        "BT /F1 9.5 Tf 1 0 0 1 54 486 Tm (Methods) Tj ET",
        "BT /F1 9.5 Tf 1 0 0 1 54 470 Tm (Crystals were grown by vapor diffusion and) Tj ET",
        # Top-right column (y=700..656): continuation of Methods! Must NOT appear before Methods heading!
        "BT /F1 9.5 Tf 1 0 0 1 320 700 Tm (diffraction data were processed as follows.) Tj ET",
        "BT /F1 9.5 Tf 1 0 0 1 320 684 Tm (Thr766 forms a water bridge with erlotinib at) Tj ET",
        "BT /F1 9.5 Tf 1 0 0 1 320 670 Tm (2.78 angstrom in our benchmark protocol.) Tj ET",
        "BT /F1 9.5 Tf 1 0 0 1 320 656 Tm (All coordinates were refined cleanly.) Tj ET",
        # Bottom-right column (y=510..486): continues Methods below mid-page Figure 1
        "BT /F1 9.5 Tf 1 0 0 1 320 510 Tm (Structure validation statistics were checked) Tj ET",
        "BT /F1 9.5 Tf 1 0 0 1 320 496 Tm (prior to deposition in the archive.) Tj ET",
    ]
    pdf = _build_pdf(["\n".join(ops).encode("ascii")])
    ext = extract_pdf_text(pdf, fallback_title="MidPageFigure")
    assert ext.status == "ok"
    sents = segment_pages(ext.pages)

    # 1. Left column continues cleanly across mid-page Figure 1 (top-left -> bottom-left)
    met_sents = [s for s in sents if "Met769 forms a direct hydrogen bond with erlotinib at 2.70 angstrom." in s.text]
    assert len(met_sents) == 1 and met_sents[0].section == "results", [(s.section, s.text) for s in sents]

    # 2. Top-right Methods sentence MUST stay in Methods (NEVER leaked into Results!)
    thr_sents = [s for s in sents if "Thr766" in s.text]
    assert len(thr_sents) == 1 and thr_sents[0].section == "methods", [(s.section, s.text) for s in sents]

    # 3. Floating Figure 1's 2nd sentence MUST stay figure_caption (NOT leaked into methods!)
    cap2_sents = [s for s in sents if "Secondary overview panel" in s.text]
    assert len(cap2_sents) == 1 and cap2_sents[0].section == "figure_caption", [(s.section, s.text) for s in sents]

    # 4. Downstream verification: ONLY the Results Met769 claim is confirmed; Methods Thr766 is excluded as definition!
    res = egfr.analyze_paper_pdf(pdf, filename="midpage_figure_methods.pdf")
    assert res["summary"]["claims_confirmed_with_distance"] == 1, res["claims"]
    assert all("Thr766" not in c["sentence"] for c in res["claims"]), res["claims"]
    assert any("Thr766" in e["sentence"] for e in res["excluded_sentences"]), res["excluded_sentences"]


def test_p0_3_superscript_2_stays_on_angstrom_not_preceding_number(egfr: StudioEngine):
    """P0-3 regression: an overestimated wide preceding span must NOT steal superscript `2` from an
    adjacent `Å` symbol span, turning area `2.7 Å²` into false distance `2.72Å`."""
    ops = [
        "BT /F1 10 Tf 1 0 0 1 54 700 Tm (MWMWMWmodel shows Met769 forms a hydrogen bond with erlotinib at 2.7) Tj ET",
        "BT /F2 10 Tf 1 0 0 1 350 700 Tm (\\305) Tj ET",
        "BT /F1 6.5 Tf 1 0 0 1 356 703.5 Tm (2) Tj ET",
        "BT /F1 10 Tf 1 0 0 1 360 700 Tm (.) Tj ET",
    ]
    pdf = _build_pdf(["\n".join(ops).encode("ascii")])
    ext = extract_pdf_text(pdf, fallback_title="AreaSuperscript")
    assert ext.status == "ok"
    assert "2.72" not in ext.pages[0], ext.pages[0]
    assert "Å2" in ext.pages[0], ext.pages[0]

    res = egfr.analyze_paper_pdf(pdf, filename="area_superscript.pdf")
    assert res["summary"]["claims_confirmed_with_distance"] == 0, res["claims"]
    assert res["claims"] and res["claims"][0]["verdict"] == "not_checked", res["claims"]


def test_p1_1_full_width_abstract_with_inline_italic_and_split_decimal_not_torn(egfr: StudioEngine):
    """P1-1 regression: non-overlapping adjacent spans in unmetricized fonts must NOT be shrunk by 14pt
    to tear a full-width Abstract with inline italics into fake columns or split `2.78` into `2. 78`."""
    ops = [
        # Full-width Abstract with inline /F2 italic spans right around x=290..310 (near the 2-col gutter!)
        "BT /F1 10 Tf 1 0 0 1 54 740 Tm (Abstract) Tj ET",
        "BT /F1 9.5 Tf 1 0 0 1 54 722 Tm (We determined the crystal structure of) Tj ET",
        "BT /F2 9.5 Tf 1 0 0 1 232 722 Tm (human EGFR) Tj ET",
        "BT /F1 9.5 Tf 1 0 0 1 296 722 Tm (bound to erlotinib at high resolution across the site.) Tj ET",
        "BT /F1 9.5 Tf 1 0 0 1 54 708 Tm (Structural analysis revealed that Met769 forms) Tj ET",
        "BT /F2 9.5 Tf 1 0 0 1 278 708 Tm (directly) Tj ET",
        "BT /F1 9.5 Tf 1 0 0 1 314 708 Tm (a hydrogen bond with erlotinib at 2.70 angstrom.) Tj ET",
        "BT /F1 9.5 Tf 1 0 0 1 54 694 Tm (Biochemical potency was validated cleanly) Tj ET",
        "BT /F2 9.5 Tf 1 0 0 1 258 694 Tm (in vitro) Tj ET",
        "BT /F1 9.5 Tf 1 0 0 1 296 694 Tm (across kinase assays with high reproducibility.) Tj ET",
        # 2-column Results below, with a split-span decimal `2.` + `78 angstrom.` in the right column
        "BT /F1 9.5 Tf 1 0 0 1 54 650 Tm (Results) Tj ET",
        "BT /F1 9.5 Tf 1 0 0 1 54 636 Tm (The quinazoline core sits in the hinge cleft) Tj ET",
        "BT /F1 9.5 Tf 1 0 0 1 54 622 Tm (surrounded by conserved hydrophobic side chains.) Tj ET",
        "BT /F1 9.5 Tf 1 0 0 1 54 608 Tm (Backbone atoms align tightly across chains.) Tj ET",
        "BT /F1 9.5 Tf 1 0 0 1 54 594 Tm (Solvent channels remain well ordered here.) Tj ET",
        "BT /F1 9.5 Tf 1 0 0 1 320 650 Tm (Additionally, Thr766 forms a water bridge with) Tj ET",
        "BT /F1 9.5 Tf 1 0 0 1 320 636 Tm (erlotinib in the gatekeeper site at 2.) Tj 139 0 Td (78 angstrom.) Tj ET",
        "BT /F1 9.5 Tf 1 0 0 1 320 622 Tm (Water density is unambiguous in the omit map.) Tj ET",
        "BT /F1 9.5 Tf 1 0 0 1 320 608 Tm (No alternate conformers were modeled here.) Tj ET",
        "BT /F1 9.5 Tf 1 0 0 1 320 594 Tm (This explains gatekeeper mutation sensitivity.) Tj ET",
    ]
    pdf = _build_pdf(["\n".join(ops).encode("ascii")])
    ext = extract_pdf_text(pdf, fallback_title="InlineItalicAbstract")
    assert ext.status == "ok"
    txt = ext.pages[0]

    # Abstract stays intact before Results, and `2.78` is NOT split into `2. 78`
    assert txt.index("human EGFR bound to erlotinib") < txt.index("Results")
    assert "2.78 angstrom." in txt and "2. 78" not in txt, txt
    res = egfr.analyze_paper_pdf(pdf, filename="inline_italic_abstract.pdf")
    assert res["summary"]["claims_confirmed_with_distance"] == 2, res["claims"]


def test_p1_2_staggered_single_column_figures_preserve_two_columns_and_filter_callouts_before_stitch(egfr: StudioEngine):
    """P1-2 regression: when left-bottom and right-top contain staggered single-column figures
    (so left prose and right prose do not overlap on >=3 identical Y rows), 2-column splitting must
    still succeed and figure callout labels (a/b/c/d) must be filtered before cross-column stitching."""
    ops = [
        # Left column top: prose ending with hyphenated cross-column sentence (bottom left is empty for a figure)
        "BT /F1 9.5 Tf 1 0 0 1 54 710 Tm (Results) Tj ET",
        "BT /F1 9.5 Tf 1 0 0 1 54 696 Tm (The inhibitor occupies the ATP cleft cleanly) Tj ET",
        "BT /F1 9.5 Tf 1 0 0 1 54 682 Tm (and makes direct contacts with the hinge.) Tj ET",
        "BT /F1 9.5 Tf 1 0 0 1 54 668 Tm (In particular, residue Met769 forms a direct) Tj ET",
        "BT /F1 9.5 Tf 1 0 0 1 54 654 Tm (backbone amide hydro-) Tj ET",
        # Right column top: figure panel callouts (a, b, c, d) + Figure 2 caption
        "BT /F1 9.0 Tf 1 0 0 1 340 710 Tm (a) Tj ET",
        "BT /F1 9.0 Tf 1 0 0 1 340 696 Tm (b) Tj ET",
        "BT /F1 9.0 Tf 1 0 0 1 340 682 Tm (c) Tj ET",
        "BT /F1 9.0 Tf 1 0 0 1 340 668 Tm (d) Tj ET",
        "BT /F1 8.5 Tf 1 0 0 1 320 638 Tm (Figure 2. Active site panel overview.) Tj ET",
        # Right column bottom (below left prose Y range!): continues the hyphenated left-column sentence!
        "BT /F1 9.5 Tf 1 0 0 1 320 610 Tm (gen bond with erlotinib at 2.70 angstrom.) Tj ET",
        "BT /F1 9.5 Tf 1 0 0 1 320 596 Tm (Gatekeeper residue Thr766 forms a water bridge) Tj ET",
        "BT /F1 9.5 Tf 1 0 0 1 320 582 Tm (with erlotinib at 2.78 angstrom in the cleft.) Tj ET",
        "BT /F1 9.5 Tf 1 0 0 1 320 568 Tm (Hydrophobic contacts surround the aniline ring.) Tj ET",
    ]
    pdf = _build_pdf(["\n".join(ops).encode("ascii")])
    ext = extract_pdf_text(pdf, fallback_title="StaggeredFigures")
    assert ext.status == "ok"
    sents = [s.text for s in segment_pages(ext.pages)]
    assert any("Met769 forms a direct backbone amide hydrogen bond with erlotinib at 2.70 angstrom." in s for s in sents), sents
    assert any("Thr766 forms a water bridge with erlotinib at 2.78 angstrom in the cleft." in s for s in sents), sents

    res = egfr.analyze_paper_pdf(pdf, filename="staggered_figures.pdf")
    assert res["summary"]["claims_confirmed_with_distance"] == 2, res["claims"]


def test_large_bt_stream_linear_time_no_quadratic_slicing():
    """Perf regression: a large ~250 KB BT..ET stream with ~20,000 tokens must tokenize in linear time (<1.5s)."""
    import time

    chunks = [b"BT /F1 10 Tf 1 0 0 1 54 760 Tm\n"]
    for idx in range(5000):
        chunks.append(f"0 -12 Td (Token{idx} Met769 hinge binding) Tj\n".encode("ascii"))
    chunks.append(b"ET\n")
    big_stream = b"".join(chunks)
    assert len(big_stream) > 180_000
    pdf = _build_pdf([big_stream])
    t0 = time.perf_counter()
    ext = extract_pdf_text(pdf, fallback_title="LargeBTStream")
    elapsed = time.perf_counter() - t0
    assert ext.status == "ok" and "Token4999" in ext.pages[0]
    assert elapsed < 2.0, f"Large BT stream took {elapsed:.2f}s (possible O(N^2) regression)"


def test_r3_p0_superscript_2_before_tight_comma_clause_stays_area(egfr: StudioEngine):
    """R3 P0 regression: a tightly kerned comma/period clause immediately to the right of superscript `2`
    (`2.7 Å², in the hinge pocket.`) must NOT block `Å` from attaching `2` or turn area `2.7 Å²`
    into a false `2.7 Å` confirmed distance with trailing `[2]`."""
    s_v1 = (
        b"BT /F1 10 Tf 1 0 0 1 54 700 Tm (Met769 forms a hydrogen bond with erlotinib at 2.7) Tj ET\n"
        b"BT /F2 10 Tf 1 0 0 1 286 700 Tm (\\305) Tj ET\n"
        b"BT /F1 6.0 Tf 1 0 0 1 292.0 703.5 Tm (2) Tj ET\n"
        b"BT /F1 10 Tf 1 0 0 1 293.2 700 Tm (, in the hinge pocket of the crystal.) Tj ET\n"
    )
    pdf = _build_pdf([s_v1])
    ext = extract_pdf_text(pdf, fallback_title="AreaCommaSuperscript")
    assert ext.status == "ok"
    assert "Å2," in ext.pages[0] and "[2]" not in ext.pages[0], ext.pages[0]

    res = egfr.analyze_paper_pdf(pdf, filename="area_comma_superscript.pdf")
    assert res["summary"]["claims_confirmed_with_distance"] == 0, res["claims"]
    assert res["summary"]["claims_confirmed_kind_only"] == 0, res["claims"]
    assert res["claims"] and res["claims"][0]["verdict"] == "not_checked", res["claims"]

    # Variant B: tightly kerned period immediately after superscript `2` (`2.7 Å².`)
    s_v2 = (
        b"BT /F1 10 Tf 1 0 0 1 54 700 Tm (Met769 forms a hydrogen bond with erlotinib at 2.7) Tj ET\n"
        b"BT /F2 10 Tf 1 0 0 1 286 700 Tm (\\305) Tj ET\n"
        b"BT /F1 6.0 Tf 1 0 0 1 292.0 703.5 Tm (2) Tj ET\n"
        b"BT /F1 10 Tf 1 0 0 1 293.0 700 Tm (. Further analysis confirmed the fold.) Tj ET\n"
    )
    pdf_v2 = _build_pdf([s_v2])
    ext_v2 = extract_pdf_text(pdf_v2, fallback_title="AreaPeriodSuperscript")
    assert ext_v2.status == "ok" and "Å2." in ext_v2.pages[0] and "[2]" not in ext_v2.pages[0], ext_v2.pages[0]
    res_v2 = egfr.analyze_paper_pdf(pdf_v2, filename="area_period_superscript.pdf")
    assert res_v2["summary"]["claims_confirmed_with_distance"] == 0, res_v2["claims"]
    assert res_v2["summary"]["claims_confirmed_kind_only"] == 0, res_v2["claims"]


def test_r3_p1_zero_gap_abstract_inline_italic_near_right_col_margin(egfr: StudioEngine):
    """R3 P1 regression: a full-width Abstract line whose unmetricized inline italic switch sits at x=318
    (just left of right_col_x0=320 with ~0 pt physical gap and well past left_col_x1≈265) must stay
    full-width and must NOT be torn into fake left/right columns."""
    ops = [
        "BT /F1 10 Tf 1 0 0 1 54 750 Tm (Abstract) Tj ET",
        "BT /F1 9.5 Tf 1 0 0 1 54 734 Tm (Here we report the high-resolution crystal structure of human EGFR ) Tj "
        "/F2 9.5 Tf 1 0 0 1 318 734 Tm (in vitro) Tj "
        "/F1 9.5 Tf 1 0 0 1 352 734 Tm ( bound to erlotinib.) Tj ET",
        "BT /F1 9.5 Tf 1 0 0 1 54 720 Tm (Biochemical assays demonstrate potent kinase inhibition across all ) Tj "
        "/F2 9.5 Tf 1 0 0 1 318 720 Tm (de novo) Tj "
        "/F1 9.5 Tf 1 0 0 1 355 720 Tm ( mutant variants.) Tj ET",
        "BT /F1 9.5 Tf 1 0 0 1 54 706 Tm (Structural analysis shows that hinge residue Met769 directly forms ) Tj "
        "/F2 9.5 Tf 1 0 0 1 318 706 Tm (strong) Tj "
        "/F1 9.5 Tf 1 0 0 1 348 706 Tm ( hydrogen bonds with erlotinib at 2.70 angstrom.) Tj ET",
        # 2-column Results below (left x=54..~265, right x=320..~520)
        "BT /F1 9.5 Tf 1 0 0 1 54 660 Tm (Results) Tj ET",
        "BT /F1 9.5 Tf 1 0 0 1 54 646 Tm (The quinazoline core sits in the cleft) Tj ET",
        "BT /F1 9.5 Tf 1 0 0 1 54 632 Tm (surrounded by hydrophobic side chains.) Tj ET",
        "BT /F1 9.5 Tf 1 0 0 1 54 618 Tm (Backbone atoms align tightly across all) Tj ET",
        "BT /F1 9.5 Tf 1 0 0 1 54 604 Tm (crystallographic chains in the lattice.) Tj ET",
        "BT /F1 9.5 Tf 1 0 0 1 320 660 Tm (Additionally, Thr766 forms a water bridge) Tj ET",
        "BT /F1 9.5 Tf 1 0 0 1 320 646 Tm (with erlotinib at 2.78 angstrom.) Tj ET",
        "BT /F1 9.5 Tf 1 0 0 1 320 632 Tm (Water density is unambiguous in maps.) Tj ET",
        "BT /F1 9.5 Tf 1 0 0 1 320 618 Tm (No alternate conformers were modeled.) Tj ET",
        "BT /F1 9.5 Tf 1 0 0 1 320 604 Tm (This explains gatekeeper sensitivity.) Tj ET",
    ]
    pdf = _build_pdf(["\n".join(ops).encode("ascii")])
    ext = extract_pdf_text(pdf, fallback_title="ZeroGapAbstractItalic")
    assert ext.status == "ok"
    txt = ext.pages[0]

    assert txt.index("human EGFR in vitro bound to erlotinib.") < txt.index("Results"), txt
    assert txt.index("Met769 directly forms strong hydrogen bonds with erlotinib at 2.70 angstrom.") < txt.index("Results"), txt

    res = egfr.analyze_paper_pdf(pdf, filename="zero_gap_abstract_italic.pdf")
    assert res["summary"]["claims_confirmed_with_distance"] == 2, res["claims"]


def test_r3_p1_horizontal_large_bt_stream_and_dense_scripts_linear_time():
    """R3 P1 perf regression:
    1) Horizontal single-BT stream (25k / 50k spans on one Y row -> 341 KB / 683 KB) must run in linear time
       (no O(N^2) row Y re-summing).
    2) Dense superscripts + baselines on one page must run in near-linear time (no O(S*B^2) nested scan)."""
    import time

    def _run_horiz(n: int) -> float:
        stream = b"BT /F1 10 Tf " + (b"1 0 Td (a) Tj " * n) + b"ET"
        pdf = _build_pdf([stream])
        t0 = time.perf_counter()
        ext = extract_pdf_text(pdf, fallback_title=f"Horiz{n}")
        elapsed = time.perf_counter() - t0
        assert ext.status == "ok"
        return elapsed

    t25 = _run_horiz(25_000)
    t50 = _run_horiz(50_000)
    assert t50 < 6.0, f"50k horizontal single-BT stream took {t50:.2f}s (25k took {t25:.2f}s; O(N^2) hotspot)"
    assert t50 / max(t25, 0.05) < 3.0, f"Non-linear scaling: t25={t25:.2f}s, t50={t50:.2f}s"

    # Dense scripts + baselines stress test (800 baselines + 400 superscripts on 40 lines)
    ops: list[str] = []
    for row_idx in range(40):
        y = 750 - row_idx * 14
        for col_idx in range(20):
            x = 50 + col_idx * 24
            ops.append(f"BT /F1 10 Tf 1 0 0 1 {x} {y} Tm (w{col_idx}) Tj ET")
            if col_idx % 2 == 0:
                ops.append(f"BT /F1 6 Tf 1 0 0 1 {x + 14} {y + 3.5} Tm ({col_idx}) Tj ET")
    pdf_scripts = _build_pdf(["\n".join(ops).encode("ascii")])
    t0 = time.perf_counter()
    ext_s = extract_pdf_text(pdf_scripts, fallback_title="DenseScripts")
    elapsed_s = time.perf_counter() - t0
    assert ext_s.status == "ok"
    assert elapsed_s < 1.0, f"Dense scripts (800 baselines x 400 scripts) took {elapsed_s:.2f}s (O(S*B^2) hotspot)"
