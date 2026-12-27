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
    # Page 2 -> Page 3 negated continuation recovered as a single negated sentence!
    assert any("There is no evidence that Thr766 forms a water bridge with erlotinib at 2.78 angstrom" in s for s in sent_texts), sent_texts

    res = egfr.analyze_paper_pdf(pdf, filename="multipage_clean.pdf")
    # Met769 claim confirmed; negated Thr766 claim stays not_checked (NEVER confirmed!)
    assert res["summary"]["claims_confirmed_with_distance"] == 1, res["claims"]
    thr_claims = [c for c in res["claims"] if "Thr766" in c["sentence"]]
    assert len(thr_claims) == 1 and thr_claims[0]["sentence_class"] == "negation" and thr_claims[0]["verdict"] == "not_checked"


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
