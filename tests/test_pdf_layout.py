"""Regression tests for layout-aware pure-Python PDF text extraction:
double-column, mixed single+double layout, cross-column & cross-page continuations with hyphenation,
figure captions, tables, running headers/footers, margin line numbers, rotated watermarks,
CTM/Tm scaling, and Nature positive-Tc justification.
"""

from __future__ import annotations

from itertools import product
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


def test_negation_across_tightly_spaced_pdf_words(egfr: StudioEngine):
    pdf = _build_pdf([
        b"BT /F1 10 Tf 1 0 0 1 54 700 Tm [(Met769 is unable) -15 (to form a hydrogen bond with erlotinib at 2.7 angstrom.)] TJ ET"
    ])
    assert "unableto" in extract_pdf_text(pdf).pages[0]
    (claim,) = egfr.analyze_paper_pdf(pdf, filename="tight_words.pdf")["claims"]
    assert claim["verdict"] == "not_checked" and claim["sentence_class"] == "negation"
    assert not claim["claimed_distances"] and not claim["matched_contacts"]


@pytest.mark.parametrize(("words", "extracted", "verdict"), [
    ("(Met769 contacts erlotinib with) -220 (out a hydrogen bond at 2.7 angstrom.)", "with out", "not_checked"),
    ("(Met769 contacts erlotinib without) -15 (a hydrogen bond at 2.7 angstrom.)", "withouta", "not_checked"),
    ("(Met769 could) -15 (not form a hydrogen bond with erlotinib at 3.8 angstrom.)", "couldnot", "not_checked"),
    ("(It is) -220 (noteworthy that Met769 forms a hydrogen bond with erlotinib at 2.7 angstrom.)", "is noteworthy", "confirmed"),
    ("(Met769 forms an amino) -220 (hydrogen bond with erlotinib at 2.7 angstrom.)", "amino hydrogen", "confirmed"),
])
def test_pdf_kerning_preserves_contact_polarity(egfr: StudioEngine, words: str, extracted: str, verdict: str):
    pdf = _build_pdf([f"BT /F1 10 Tf 1 0 0 1 54 700 Tm [{words}] TJ ET".encode("ascii")])
    assert extracted in extract_pdf_text(pdf).pages[0]
    (card,) = egfr.analyze_paper_pdf(pdf, filename="kerning.pdf")["claims"]
    assert card["verdict"] == verdict
    assert card["claimed_distances"] == ([2.7] if verdict == "confirmed" else [])


def test_pdf_negation_over_two_coordinated_clauses(egfr: StudioEngine):
    pdf = _build_pdf([
        b"BT /F1 10 Tf 1 0 0 1 54 700 Tm (We could not confirm that Arg100 contacts erlotinib, and that) Tj ET\n"
        b"BT /F1 10 Tf 1 0 0 1 54 686 Tm (Met769 forms a hydrogen bond with erlotinib at 2.7 angstrom.) Tj ET"
    ])
    (card,) = egfr.analyze_paper_pdf(pdf, filename="shared_negation.pdf")["claims"]
    assert card["residue_keys"] == ["Arg100", "Met769"]
    assert card["verdict"] == "not_checked" and not card["claimed_distances"]


@pytest.mark.parametrize("length", ["", " at 2.7 angstrom", " at 3.8 angstrom", " at 2.7 +/- 0.7 angstrom"])
@pytest.mark.parametrize(("words", "fragment"), [
    ("(Met769 does) -15 (not) -15 (donate a hydrogen bond to erlotinib", "doesnotdonate"),
    ("(Met769 does) -15 (n) -220 (ot form a hydrogen bond with erlotinib", "doesn ot"),
    ("(Met769 did) -15 (not) -15 (retain a hydrogen bond with erlotinib", "didnotretain"),
    ("(Met769 does) -15 (not) -15 (share a hydrogen bond with erlotinib", "doesnotshare"),
    ("(Met769 did) -15 (not) -15 (contribute a hydrogen bond to erlotinib", "didnotcontribute"),
    ("(We tested whether Met769 forms a hydrogen bond with erlotinib", "tested whether"),
])
def test_pdf_unasserted_contact_has_no_evidence(egfr: StudioEngine, words: str, fragment: str, length: str):
    pdf = _build_pdf([
        b"BT /F1 10 Tf 1 0 0 1 54 716 Tm (We studied the inhibitor in the crystal structure.) Tj ET\n"
        + f"BT /F1 10 Tf 1 0 0 1 54 700 Tm [{words}{length}.)] TJ ET".encode("ascii")
    ])
    ext = extract_pdf_text(pdf)
    assert ext.status == "ok" and fragment in ext.pages[0]
    (card,) = egfr.analyze_paper_pdf(pdf)["claims"]
    assert card["verdict"] == "not_checked" and card["distance_check"] is None
    assert not card["claimed_distances"] and not card["matched_contacts"]


@pytest.mark.parametrize(("prefix", "verdict"), [
    ("(We con) <01> (rmed", "confirmed"),
    ("(We could not con) <01> (rm", "not_checked"),
    ("(We found insuf) <01> (cient evidence for", "not_checked"),
])
def test_pdf_evidence_word_with_ligature(egfr: StudioEngine, prefix: str, verdict: str):
    words = f"{prefix} a hydrogen bond between Met769 and erlotinib at 2.7 angstrom.)"
    pdf = _build_pdf([f"BT /F1 10 Tf 1 0 0 1 54 700 Tm [{words}] TJ ET".encode("ascii")])
    cmap = b"begincmap\n1 begincodespacerange\n<00> <FF>\nendcodespacerange\n1 beginbfchar\n<01> <FB01>\nendbfchar\nendcmap\n"
    pdf = pdf.replace(b"/BaseFont /Helvetica >>", b"/BaseFont /Helvetica /ToUnicode 7 0 R >>")
    pdf = pdf.replace(b"%%EOF", f"7 0 obj << /Length {len(cmap)} >>\nstream\n".encode() + cmap + b"\nendstream\nendobj\n%%EOF")
    result = egfr.analyze_paper_pdf(pdf)
    assert result["extraction_status"] == "ok"
    (card,) = result["claims"]
    assert "fi" in card["sentence"] and card["verdict"] == verdict
    assert card["claimed_distances"] == ([2.7] if verdict == "confirmed" else [])


@pytest.mark.parametrize(("first", "second", "independent"), [
    ("Thr766 does not form a hydro-", "gen bond, but Met769 forms a hydrogen bond with erlotinib at 2.7 angstrom.", True),
    ("Met769 directly forms a hydro-", "gen bond with erlotinib at 2.7 angstrom, yet Thr766 makes no contacts.", True),
    ("Thr766 makes no contacts, yet Met769 forms a hydrogen bond", "with erlotinib at 2.7 angstrom, as confirmed by the electron density.", True),
    ("Met769 forms a hydrogen bond with erlotinib at 2.7 angstrom, but Thr766", "lacks a water bridge and the former interaction was not observed.", False),
    ("Thr766 makes no contacts in solution, yet Met769 forms a hydro-", "gen bond with erlotinib in the crystal at 3.8 angstrom.", False),
])
def test_pdf_mixed_statement_keeps_negation_scope(egfr: StudioEngine, first: str, second: str, independent: bool):
    pdf = _build_pdf([(
        f"BT /F1 10 Tf 1 0 0 1 54 700 Tm ({first}) Tj ET\n"
        f"BT /F1 10 Tf 1 0 0 1 54 686 Tm ({second}) Tj ET"
    ).encode("ascii")])
    result = egfr.analyze_paper_pdf(pdf)
    assert result["extraction_status"] == "ok"
    for card in result["claims"]:
        for span in card["inline_spans"]:
            assert card["sentence"][span["start"]:span["end"]] == span["raw"]
    if independent:
        yes, no = result["claims"]
        assert (yes["verdict"], yes["residue_keys"], yes["claimed_distances"]) == ("confirmed", ["Met769"], [2.7])
        assert yes["matched_contacts"][0]["kind"] == "HBond" and no["residue_keys"] == ["Thr766"]
    else:
        (no,) = result["claims"]
    assert no["verdict"] == "not_checked" and not no["claimed_distances"] and not no["matched_contacts"]


@pytest.mark.parametrize("distance", ["", " at 2.7 angstrom", " at 3.8 angstrom", " at 2.7 +/- 0.7 angstrom"])
@pytest.mark.parametrize(("words", "fragment"), [
    ("(We found no) -15 (evidence for a hydrogen bond between Met769 and erlotinib", "noevidence"),
    ("(We found no) -15 (support for a hydrogen bond between Met769 and erlotinib", "nosupport"),
    ("(We saw no) -15 (sign of a hydrogen bond between Met769 and erlotinib", "nosign"),
    ("(We saw n) -220 (o evidence of a hydrogen bond between Met769 and erlotinib", "n o evidence"),
    ("(We found no) -15 (convincing evidence for a hydrogen bond between Met769 and erlotinib", "noconvincing"),
    ("(Met769 is not) -15 (able to make a hydrogen bond with erlotinib", "is notable to"),
    ("(Met769 is) -15 (not) -15 (able to make a hydrogen bond with erlotinib", "isnotable to"),
    ("(Met769 was) -15 (unable to form a hydrogen bond with erlotinib", "wasunable"),
    ("(Met769 never) -15 (donates a hydrogen bond to erlotinib", "neverdonates"),
    ("(We found insuf) <01> (cient) -15 (evidence for a hydrogen bond between Met769 and erlotinib", "insufficientevidence"),
])
def test_pdf_applicability_word_boundaries(egfr: StudioEngine, words: str, fragment: str, distance: str):
    pdf = _build_pdf([
        b"BT /F1 10 Tf 1 0 0 1 54 716 Tm (The crystal structure was examined at high resolution.) Tj ET\n"
        + f"BT /F1 10 Tf 1 0 0 1 54 700 Tm [{words}{distance}.)] TJ ET".encode("ascii")
    ])
    if "<01>" in words:
        cmap = b"begincmap\n1 begincodespacerange\n<00> <FF>\nendcodespacerange\n1 beginbfchar\n<01> <FB01>\nendbfchar\nendcmap\n"
        pdf = pdf.replace(b"/BaseFont /Helvetica >>", b"/BaseFont /Helvetica /ToUnicode 7 0 R >>")
        pdf = pdf.replace(b"%%EOF", f"7 0 obj << /Length {len(cmap)} >>\nstream\n".encode() + cmap + b"endstream\nendobj\n%%EOF")
    result = egfr.analyze_paper_pdf(pdf)
    assert result["extraction_status"] == "ok"
    (card,) = result["claims"]
    assert fragment in card["sentence"]
    assert card["verdict"] == "not_checked" and not card["claimed_distances"] and not card["claimed_uncertainties"]
    assert not card["matched_contacts"] and card["distance_check"] is None
    (span,) = card["inline_spans"]
    assert card["sentence"][span["start"]:span["end"]] == span["raw"] == "Met769"


@pytest.mark.parametrize("words", [
    "(It is) -15 (notable that Met769 forms a hydrogen bond with erlotinib at 2.7 angstrom.)",
    "(A notable hydrogen bond is observed between Met769 and erlotinib at 2.7 angstrom.)",
    "(The inhibitor in question forms a hydrogen bond with Met769 at 2.7 angstrom.)",
    "(Thr766 makes no contacts, yet Met769 forms a hydrogen bond with erlotinib at the hinge at 2.7 angstrom.)",
])
def test_pdf_applicability_affirmative_controls(egfr: StudioEngine, words: str):
    pdf = _build_pdf([f"BT /F1 10 Tf 1 0 0 1 54 700 Tm [{words}] TJ ET".encode("ascii")])
    result = egfr.analyze_paper_pdf(pdf)
    assert result["extraction_status"] == "ok"
    yes = result["claims"][0]
    assert (yes["verdict"], yes["residue_keys"], yes["claimed_distances"]) == ("confirmed", ["Met769"], [2.7])
    assert yes["matched_contacts"][0]["kind"] == "HBond"


def test_pdf_applicability_hyphenated_residue_keeps_its_number(egfr: StudioEngine):
    pdf = _build_pdf([
        b"BT /F1 10 Tf 1 0 0 1 54 700 Tm (Thr766 makes no contacts, yet Met-) Tj ET\n"
        b"BT /F1 10 Tf 1 0 0 1 54 686 Tm (769 forms a hydrogen bond with erlotinib at 2.7 angstrom.) Tj ET"
    ])
    result = egfr.analyze_paper_pdf(pdf)
    assert result["extraction_status"] == "ok"
    yes, no = result["claims"]
    assert yes["verdict"] == "confirmed" and yes["residue_keys"] == ["Met769"] and no["residue_keys"] == ["Thr766"]
    (span,) = yes["inline_spans"]
    assert yes["sentence"][span["start"]:span["end"]] == span["raw"] == "Met- 769"


@pytest.mark.parametrize("length", ["", " at 2.7 angstrom", " at 3.8 angstrom", " at 2.7 +/- 0.7 angstrom"])
@pytest.mark.parametrize("prefix", [
    "(We found) -15 (no evidence for",
    "(We found no) -15 (evidence) -15 (for",
    "(We observed) -15 (no) -15 (direct evidence) -15 (of",
    "(We found no) -15 (basis for",
    "(The observations argue) -15 (against",
    "(The maps argue strongly) -15 (against",
])
def test_pdf_assertion_scope_word_seams(egfr: StudioEngine, prefix: str, length: str):
    pdf = _build_pdf([
        b"BT /F1 9 Tf 1 0 0 1 54 724 Tm (We examined the structure of the complex at high resolution.) Tj ET\n"
        + f"BT /F1 9 Tf 1 0 0 1 54 700 Tm [{prefix} a hydrogen bond between Met769 and erlotinib{length}.)] TJ ET".encode("ascii")
    ])
    result = egfr.analyze_paper_pdf(pdf)
    assert result["extraction_status"] == "ok"
    (card,) = result["claims"]
    assert card["verdict"] == "not_checked"
    assert not card["claimed_distances"] and not card["claimed_uncertainties"] and not card["matched_contacts"]
    assert card["distance_check"] is None


@pytest.mark.parametrize(("first", "second", "expected"), [
    ("(Thr766 makes no contacts, yet Met-)", "(769 forms a hydrogen bond at the ligand-binding interface at 2.7 angstrom.)", "partial"),
    ("(Thr766 makes no contacts, yet Met-)", "(769 forms a hydrogen bond with AQ4 at the ligand-binding interface at 2.7 angstrom.)", "confirmed"),
    ("(Met769 forms a hydrogen bond in the AQ4-)", "(binding pocket at 3.8 angstrom.)", "partial"),
    ("(Met769 forms a hydrogen bond in the erlotinib bind-)", "(ing site at 2.7 angstrom.)", "partial"),
    ("(Met769 forms a hydrogen bond with the inhibitor at the ATP bind-)", "(ing site at 3.8 angstrom.)", "distance_mismatch"),
    ("(Met769 forms a hydrogen bond with erlotinib in the ATP-)", "(binding site at 2.7 angstrom.)", "confirmed"),
    ("(It is) -15 (notable to structural biologists that Met769)", "(forms a hydrogen bond with erlotinib at 2.7 angstrom.)", "confirmed"),
    ("(Met769 is not) -15 (able to make a hydrogen bond with)", "(erlotinib in the ATP binding site at 2.7 angstrom.)", "not_checked"),
    ("(The evidence for a hydrogen bond between Met769 and erlotinib)", "(in the ATP-binding site at 2.7 angstrom is insufficient.)", "not_checked"),
])
def test_pdf_contact_endpoints_and_status(egfr: StudioEngine, first: str, second: str, expected: str):
    pdf = _build_pdf([(
        f"BT /F1 9 Tf 1 0 0 1 54 700 Tm [{first}] TJ ET\n"
        f"BT /F1 9 Tf 1 0 0 1 54 686 Tm [{second}] TJ ET"
    ).encode("ascii")])
    result = egfr.analyze_paper_pdf(pdf)
    assert result["extraction_status"] == "ok"
    card = next(c for c in result["claims"] if c["residue_keys"] == ["Met769"])
    assert card["verdict"] == expected
    (span,) = card["inline_spans"]
    assert card["sentence"][span["start"]:span["end"]] == span["raw"]
    if expected in ("confirmed", "distance_mismatch"):
        assert card["distance_check"]["claimed_a"] == (2.7 if expected == "confirmed" else 3.8)
        assert any("AQ4" in c["pair_label"] and c["kind"] == "HBond" for c in card["matched_contacts"])
    else:
        assert not card["matched_contacts"] and card["distance_check"] is None
        if expected == "not_checked":
            assert not card["claimed_distances"]


@pytest.mark.parametrize("length", ["", " at 2.7 angstrom", " at 3.8 angstrom", " at 2.7 +/- 0.7 angstrom"])
@pytest.mark.parametrize(("words", "seam"), [
    ("(The data argue) -15 (strongly against a hydrogen bond between Met769 and erlotinib", "arguestrongly against"),
    ("(The data argue strongly) -15 (against a hydrogen bond between Met769 and erlotinib", "stronglyagainst"),
    ("(The data argue) -15 (strongly) -15 (against a hydrogen bond between Met769 and erlotinib", "arguestronglyagainst"),
    ("(We detected) -15 (no) -15 (hydrogen bond between Met769 and erlotinib", "detectednohydrogen"),
    ("(We observed) -15 (no) -15 (direct hydrogen bond between Met769 and erlotinib", "observednodirect"),
    ("(We found) -15 (no) -15 (polar contact between Met769 and erlotinib", "foundnopolar"),
])
def test_pdf_pending_findings_survive_multiple_gaps(egfr: StudioEngine, length: str, words: str, seam: str):
    pdf = _build_pdf([
        b"BT /F1 9 Tf 1 0 0 1 54 730 Tm (The final structure was examined at high resolution.) Tj ET\n"
        + f"BT /F1 8 Tf 1 0 0 1 54 700 Tm [{words}{length}.)] TJ ET".encode("ascii")
    ])
    result = egfr.analyze_paper_pdf(pdf)
    assert result["extraction_status"] == "ok"
    (card,) = result["claims"]
    assert seam in card["sentence"] and card["verdict"] == "not_checked"
    assert not card["claimed_distances"] and not card["claimed_uncertainties"]
    assert not card["matched_contacts"] and card["distance_check"] is None and card["scope_check"] is None
    (span,) = card["inline_spans"]
    assert card["sentence"][span["start"]:span["end"]] == span["raw"] == "Met769"


@pytest.mark.parametrize("length", ["", " at 2.7 angstrom", " at 3.8 angstrom", " at 2.7 +/- 0.7 angstrom"])
@pytest.mark.parametrize(("words", "seam"), [
    ("(We have yet) -15 (to confirm", "yetto confirm"),
    ("(We have) -15 (yet) -15 (to) -15 (confirm", "haveyettoconfirm"),
    ("(We have) -15 (yet to verify", "haveyet to verify"),
    ("(We have yet to) -15 (observe", "yet toobserve"),
    ("(We have yet to find", "yet to find"),
])
def test_pdf_unresolved_whole_statement_with_word_gaps(egfr: StudioEngine, words: str, seam: str, length: str):
    pdf = _build_pdf([
        b"BT /F1 9 Tf 1 0 0 1 54 730 Tm (The final structure was examined at high resolution.) Tj ET\n"
        + f"BT /F1 8 Tf 1 0 0 1 54 700 Tm [{words} a hydrogen bond between Met769 and erlotinib{length}.)] TJ ET".encode("ascii")
    ])
    result = egfr.analyze_paper_pdf(pdf)
    assert result["extraction_status"] == "ok"
    (card,) = result["claims"]
    assert seam in card["sentence"] and card["verdict"] == "not_checked"
    assert not card["claimed_distances"] and not card["claimed_uncertainties"]
    assert not card["matched_contacts"] and card["distance_check"] is None and card["scope_check"] is None
    (span,) = card["inline_spans"]
    assert card["sentence"][span["start"]:span["end"]] == span["raw"] == "Met769"


@pytest.mark.parametrize(("subject", "verdict"), [
    ("Erlotinib", "confirmed"),
    ("The inhibitor", "confirmed"),
    ("A water molecule bound to erlotinib", "partial"),
    ("A water molecule contacting the inhibitor", "partial"),
])
def test_pdf_original_subject_survives_site_and_line_break(egfr: StudioEngine, subject: str, verdict: str):
    pdf = _build_pdf([(
        f"BT /F1 9 Tf 1 0 0 1 54 700 Tm ({subject} in the ATP-binding pocket forms a hydro-) Tj ET\n"
        "BT /F1 9 Tf 1 0 0 1 54 686 Tm (gen bond with Met769 at 2.7 angstrom.) Tj ET"
    ).encode("ascii")])
    result = egfr.analyze_paper_pdf(pdf)
    assert result["extraction_status"] == "ok"
    (card,) = result["claims"]
    assert card["verdict"] == verdict and card["sentence"].startswith(subject)
    assert bool(card["matched_contacts"]) == (verdict == "confirmed")
    assert bool(card["distance_check"]) == (verdict == "confirmed")


@pytest.mark.parametrize("length", ["", " at 2.7 angstrom", " at 3.8 angstrom", " at 2.7 +/- 0.7 angstrom"])
@pytest.mark.parametrize(("prefix", "seam"), [
    ("(We) -15 (have) -15 (yet) -15 (to) -15 (confirm", "Wehaveyettoconfirm"),
    ("(We have y) -220 (et to confirm", "y et to confirm"),
    ("(We have yet t) -220 (o establish", "yet t o establish"),
    ("(The maps fall) -15 (short of proving", "fallshort"),
    ("(The maps fall s) -220 (hort of proving", "s hort"),
])
def test_pdf_complete_result_respects_word_breaks(egfr: StudioEngine, prefix: str, seam: str, length: str):
    words = f"{prefix} a hydrogen bond between Met769 and erlotinib{length}.)"
    pdf = _build_pdf([
        b"BT /F1 9 Tf 1 0 0 1 54 730 Tm (The complex was studied at high resolution.) Tj ET\n"
        + f"BT /F1 8 Tf 1 0 0 1 54 700 Tm [{words}] TJ ET".encode("ascii")
    ])
    result = egfr.analyze_paper_pdf(pdf)
    assert result["extraction_status"] == "ok"
    (card,) = result["claims"]
    assert seam in card["sentence"] and card["verdict"] == "not_checked"
    assert not card["claimed_distances"] and not card["claimed_uncertainties"] and not card["matched_contacts"]
    assert card["distance_check"] is None and card["scope_check"] is None


@pytest.mark.parametrize("length", ["", " at 2.7 angstrom", " at 3.8 angstrom", " at 2.7 +/- 0.7 angstrom"])
@pytest.mark.parametrize("prefix", [
    "We still|need|to|confirm", "We|still|need to confirm", "They|still|need|to|verify",
    "The maps fall|well|short|of proving", "The data fell|well|short of establishing",
    "The evidence falls|well|short|of demonstrating", "The maps|fall|well|short of proving",
    "The maps fall|well|short|of|proving",
])
def test_pdf_incomplete_validation_with_or_without_spaces(egfr: StudioEngine, prefix: str, length: str):
    for gap, extracted in ((" ", " "), (") -15 (", "")):
        words = f"{prefix.replace('|', gap)} a hydrogen bond between Met769 and erlotinib{length}."
        pdf = _build_pdf([
            b"BT /F1 9 Tf 1 0 0 1 54 730 Tm (The complex was studied at high resolution.) Tj ET\n"
            + f"BT /F1 8 Tf 1 0 0 1 54 700 Tm [({words})] TJ ET".encode("ascii")
        ])
        result = egfr.analyze_paper_pdf(pdf)
        assert result["extraction_status"] == "ok"
        (card,) = result["claims"]
        assert card["sentence"].startswith(prefix.replace("|", extracted)) and card["verdict"] == "not_checked"
        assert not card["claimed_distances"] and not card["claimed_uncertainties"] and not card["matched_contacts"]
        assert card["distance_check"] is None and card["scope_check"] is None
        (span,) = card["inline_spans"]
        assert card["sentence"][span["start"]:span["end"]] == span["raw"] == "Met769"


@pytest.mark.parametrize(("length", "expected"), [
    ("", "confirmed_kind_only"), (" at 2.7 angstrom", "confirmed"),
    (" at 3.8 angstrom", "distance_mismatch"), (" at 2.7 +/- 0.7 angstrom", "confirmed_wide_tolerance"),
])
def test_pdf_confirmation_and_finding_across_lines(egfr: StudioEngine, length: str, expected: str):
    for subject, result, verdict in (
        ("Confirmation) -15 (of", "is) -15 (still) -15 (needed", "not_checked"),
        ("Confirmation of", "is still needed", "not_checked"),
        ("We looked for", "and found it at the hinge", expected),
        ("We looked for", "and found it in the active site", expected),
        ("We looked for", "and found it only in the mutant", "not_checked"),
    ):
        pdf = _build_pdf([(
            f"BT /F1 8 Tf 1 0 0 1 54 700 Tm [({subject} a hydrogen bond between Met769 and erlotinib{length})] TJ ET\n"
            f"BT /F1 8 Tf 1 0 0 1 54 686 Tm [({result}.)] TJ ET"
        ).encode("ascii")])
        paper = egfr.analyze_paper_pdf(pdf)
        assert paper["extraction_status"] == "ok"
        (card,) = paper["claims"]
        assert card["verdict"] == verdict and card["sentence"].startswith(subject.replace(") -15 (", ""))
        assert card["sentence"].endswith(result.replace(") -15 (", "") + ".")
        (span,) = card["inline_spans"]
        assert card["sentence"][span["start"]:span["end"]] == span["raw"] == "Met769"
        if verdict == "not_checked":
            assert card["sentence_class"] == "other"
            assert not card["claimed_distances"] and not card["claimed_uncertainties"] and not card["matched_contacts"]
            assert card["scope_check"] is None and card["distance_check"] is None
        else:
            assert card["matched_contacts"] and "AQ4" in card["matched_contacts"][0]["pair_label"]
            assert bool(card["distance_check"]) == bool(length)


@pytest.fixture(scope="module", params=["1M17", "6M0J"])
def confirmation_engine(request: pytest.FixtureRequest, tmp_path_factory: pytest.TempPathFactory) -> tuple[str, StudioEngine]:
    engine = StudioEngine(cache_dir=tmp_path_factory.mktemp("confirmation"))
    engine.open_structure(str(BENCH / f"{request.param}.cif"))
    return request.param, engine


@pytest.mark.parametrize("tier", range(4))
@pytest.mark.parametrize(("template", "pending"), [
    ("Confirmation|of|{}|is|still|needed.", True),
    ("Independent|verification|of|{}|is|required.", True),
    ("Further|evidence|for|{}|is|needed.", True),
    ("Confirmation|that|{}|is|still|required.", True),
    ("We|need|confirmation|of|{}.", True),
    ("We|require|confirmation|that|{}.", True),
    ("We|obtained|confirmation|of|{}.", False),
    ("We|obtained|confirmation|that|{}.", False),
])
def test_pdf_confirmation_word_boundaries(confirmation_engine: tuple[str, StudioEngine], template: str, pending: bool, tier: int):
    """Move each TJ gap independently, including those immediately next to the contact."""
    _check_pdf_confirmation_gaps(confirmation_engine, template, "other" if pending else "claim", tier)


@pytest.mark.parametrize("tier", range(4))
@pytest.mark.parametrize(("prefix", "status"), [
    ("We|found|insufficient|evidence|that", "other"),
    ("We|found|no|confirmation|that", "negation"),
    ("There is inadequate|verification|that", "other"),
    ("We obtained no|independent|validation|that", "negation"),
    ("We|have|no|proof|that", "negation"),
    ("We|lack|evidence|that", "negation"),
    ("We|have|not|obtained confirmation|that", "negation"),
    ("We|failed|to|obtain confirmation|that", "negation"),
    ("We found no|convincing|evidence|that", "negation"),
    ("We found no|further|confirmation|that", "negation"),
    ("We found unconvincing|evidence|that", "other"),
    ("We found inconclusive|evidence|that", "other"),
    ("We found weak|evidence|for", "other"),
    ("We found no|confirmation|of", "negation"),
    ("We|found|convincing|evidence|that", "claim"),
    ("We obtained independent|confirmation|that", "claim"),
])
def test_pdf_evidence_status_survives_residue_recovery(confirmation_engine: tuple[str, StudioEngine], prefix: str, status: str, tier: int):
    _check_pdf_confirmation_gaps(confirmation_engine, prefix + "|{}.", status, tier)


def _check_pdf_confirmation_gaps(confirmation_engine: tuple[str, StudioEngine], template: str, status: str, tier: int):
    pdb, engine = confirmation_engine
    if pdb == "1M17":
        left, right, bond, kind, value = "Met769", "erlotinib", "hydrogen bond", "HBond", 2.7
    else:
        left, right, bond, kind, value = "Lys417", "Asp30", "salt bridge", "SaltBridge", 2.9
    phrase = f"{left} forms a {bond} with {right}" if "|that|" in template else f"a {bond} between {left} and {right}"
    distance = ("", f" ({value} angstrom)", " (3.8 angstrom)", f" ({value} +/- 0.7 angstrom)")[tier]
    parts = template.format(phrase + distance).split("|")
    for gaps in product((" ", "|"), repeat=len(parts) - 1):
        raw = parts[0] + "".join(g + p for g, p in zip(gaps, parts[1:], strict=True))
        sentence = raw.replace("|", "")
        words = raw.replace("(", r"\(").replace(")", r"\)").replace("|", ") -15 (")
        pdf = _build_pdf([
            b"BT /F1 8 Tf 1 0 0 1 54 730 Tm (The structure was examined at high resolution.) Tj ET\n"
            + f"BT /F1 7 Tf 1 0 0 1 54 700 Tm [({words})] TJ ET".encode("ascii")
        ])
        result = engine.analyze_paper_pdf(pdf)
        assert result["extraction_status"] == "ok" and len(result["claims"]) == 1, sentence
        card = result["claims"][0]
        assert card["sentence"] == sentence
        assert card["residue_keys"] == ([left] if pdb == "1M17" else [left, right]), sentence
        assert [s["raw"] for s in card["inline_spans"]] == card["residue_keys"]
        assert all(sentence[s["start"]:s["end"]] == s["raw"] == s["residue_key"] for s in card["inline_spans"])
        if status != "claim":
            assert card["verdict"] == "not_checked" and card["sentence_class"] == status, sentence
            assert not card["claimed_distances"] and not card["claimed_uncertainties"] and not card["matched_contacts"]
            assert card["distance_check"] is None and card["scope_check"] is None
        else:
            assert card["verdict"] == ("confirmed_kind_only", "confirmed", "distance_mismatch", "confirmed_wide_tolerance")[tier], sentence
            assert card["claimed_distances"] == ([], [value], [3.8], [value])[tier]
            assert card["claimed_uncertainties"] == ([], [None], [None], [0.7])[tier]
            partner = "AQ4" if pdb == "1M17" else right
            assert any(m["kind"] == kind and left in m["pair_label"] and partner in m["pair_label"] for m in card["matched_contacts"])
            if tier:
                assert card["distance_check"]["measured_a"] == value
                assert card["distance_check"]["within_tolerance"] == (tier != 2)


@pytest.mark.parametrize("tier", range(4))
@pytest.mark.parametrize(("template", "meaning"), [
    ("{left} forms|no|{bond} with {right}", "contact"),
    ("{left} makes|no|{bond} with {right}", "contact"),
    ("{left} exhibits|no|{bond} with {right}", "contact"),
    ("{left} formed|no|direct|{bond} with {right}", "contact"),
    ("{left} makes|no|conventional|{bond} with {right}", "contact"),
    ("{left} forms|no|transient|{bond} with {right}", "contact"),
    ("{left} makes|no|temporary|{bond} with {right}", "contact"),
    ("We identified|no|{bond} between {left} and {right}", "contact"),
    ("We report|no|{bond} between {left} and {right}", "contact"),
    ("The structure contains|no|{bond} between {left} and {right}", "contact"),
    ("We observed|no|stable|{bond} between {left} and {right}", "contact"),
    ("Our analysis revealed|no|direct|{bond} between {left} and {right}", "contact"),
    ("We found no|conclusive|evidence|that|{claim}", "evidence"),
    ("We have no|crystallographic|evidence|that|{claim}", "evidence"),
    ("We found noncrystallographic|evidence|that|{claim}", "positive"),
    ("We found non-crystallographic|evidence|that|{claim}", "positive"),
    ("We found nonbiochemical|evidence|that|{claim}", "positive"),
    ("We found nonenzymatic|evidence|that|{claim}", "positive"),
    ("We found nonuniform|evidence|that|{claim}", "positive"),
    ("We found no|statistically|significant|evidence|that|{claim}", "evidence"),
    ("We found no|tangible|evidence|that|{claim}", "evidence"),
    ("We found no|time-resolved|evidence|that|{claim}", "evidence"),
    ("We found no|titration|evidence|that|{claim}", "evidence"),
    ("We found no|thermodynamic|evidence|that|{claim}", "evidence"),
    ("We have no|technical|evidence|that|{claim}", "evidence"),
    ("We noted no|direct|evidence|that|{claim}", "evidence"),
    ("We found no|NMR|evidence|that|{claim}", "evidence"),
    ("There is no|NOESY|evidence|that|{claim}", "evidence"),
    ("We have no|NMR-based|evidence|that|{claim}", "evidence"),
    ("We found no|FRET|evidence|that|{claim}", "evidence"),
    ("We noted|no|conclusive|evidence|that|{claim}", "evidence"),
    ("We also noted|no|tangible evidence that|{claim}", "evidence"),
    ("The investigators previously noted|no|NMR evidence that|{claim}", "evidence"),
    ("We also noted|clear evidence that|{claim}", "positive"),
    ("We also note|conclusive evidence that|{claim}", "positive"),
    ("The authors additionally note|crystallographic evidence that|{claim}", "positive"),
    ("We also noticed|clear evidence that|{claim}", "positive"),
    ("The study noted|clear evidence that|{claim}", "positive"),
    ("The investigators independently noted|experimental|evidence|that|{claim}", "positive"),
    ("We note evidence|that|{claim}", "positive"),
    ("We noted|clear|evidence|that|{claim}", "positive"),
    ("We noted conclusive evidence|that|{claim}", "positive"),
    ("We note|tangible|evidence|that|{claim}", "positive"),
    ("We noted|time-resolved|evidence|that|{claim}", "positive"),
    ("We noticed|convincing|evidence|that|{claim}", "positive"),
    ("The report notes|clear|evidence|that|{claim}", "positive"),
    ("We are noting evidence|that|{claim}", "positive"),
    ("We found noncanonical|evidence|that|{claim}", "positive"),
    ("We found nonredundant|evidence|that|{claim}", "positive"),
    ("We found no|nuclear|evidence|that|{claim}", "evidence"),
    ("We found no|numerical|evidence|that|{claim}", "evidence"),
    ("We found no|natural|evidence|that|{claim}", "evidence"),
    ("We found no|neutral|evidence|that|{claim}", "evidence"),
    ("We found no|negative|evidence|that|{claim}", "evidence"),
    ("We found no|noticeable|evidence|that|{claim}", "evidence"),
    ("We found no|nucleic|evidence|that|{claim}", "evidence"),
    ("We found no|neighboring|evidence|that|{claim}", "evidence"),
    ("We found notable|evidence|that|{claim}", "positive"),
    ("We found time-resolved|evidence|that|{claim}", "positive"),
    ("We noted|NOESY|evidence|that|{claim}", "positive"),
    ("We found clear evidence|that|{claim}", "positive"),
    ("We identified|a {bond} between {left} and {right}", "positive"),
    ("We report|a {bond} between {left} and {right}", "positive"),
    ("We found NMR|evidence|that|{claim}", "positive"),
    ("We found NOESY|evidence|that|{claim}", "positive"),
    ("We found nonlinear|evidence|that|{claim}", "positive"),
    ("We identified an amino|{bond} between {left} and {right}", "positive"),
    ("We found convincing|evidence|that|{claim}", "positive"),
    ("We found novel|evidence|that|{claim}", "positive"),
    ("We found nontrivial|evidence|that|{claim}", "positive"),
    ("{left} forms an amino|{bond} with {right}", "positive"),
])
def test_contact_and_evidence_negation_at_pdf_spacing_boundary(
    confirmation_engine: tuple[str, StudioEngine], template: str, meaning: str, tier: int,
):
    pdb, engine = confirmation_engine
    if pdb == "1M17":
        left, right, bond, value = "Met769", "erlotinib", "hydrogen bond", 2.7
    else:
        left, right, bond, value = "Lys417", "Asp30", "salt bridge", 2.9
    distance = ("", f" at {value} angstrom", " at 3.3 +/- 0.8 angstrom", " at 3.8 angstrom")[tier]
    claim = f"{left} forms a {bond} with {right}"
    parts = (template.format(left=left, right=right, bond=bond, claim=claim) + distance + ".").split("|")
    # Include ordinary spaces, the two sides of the 0.125 em cutoff, and combinations of missing gaps.
    for gaps in [(" ",) * (len(parts) - 1), *product(("-125", "-120"), repeat=len(parts) - 1)]:
        pairs = list(zip(gaps, parts[1:], strict=True))
        words = parts[0] + "".join((" " if gap == " " else f") {gap} (") + part for gap, part in pairs)
        sentence = parts[0] + "".join(("" if gap == "-120" else " ") + part for gap, part in pairs)
        pdf = _build_pdf([
            b"BT /F1 10 Tf 40 730 Td (We examined direct contacts in the refined structure.) Tj ET\n"
            + f"BT /F1 10 Tf 40 710 Td [({words})] TJ ET".encode("ascii")
        ])
        for result in (engine.analyze_paper_pdf(pdf), engine.analyze_paper_text(sentence)):
            summary = result["summary"]
            assert result["extraction_status"] == "ok" and summary["claims_beyond_limit"] == 0
            assert summary["claims_total"] == 1, sentence
            (card,) = result["claims"]
            assert card["sentence"] == sentence
            assert card["residue_keys"] == ([left] if pdb == "1M17" else [left, right])
            assert [s["raw"] for s in card["inline_spans"]] == card["residue_keys"]
            assert all(sentence[s["start"]:s["end"]] == s["raw"] == s["residue_key"] for s in card["inline_spans"])
            if meaning == "positive":
                assert card["verdict"] == ("confirmed_kind_only", "confirmed", "confirmed_wide_tolerance", "distance_mismatch")[tier], sentence
                assert card["matched_contacts"][0]["distance"] == value
            else:
                assert card["verdict"] == "not_checked" and card["sentence_class"] == "negation", sentence
                assert ("evidence" in card["class_evidence"][0]) == (meaning == "evidence")
                assert not card["claimed_distances"] and not card["claimed_uncertainties"] and not card["matched_contacts"]
                assert card["distance_check"] is None and card["scope_check"] is None
                assert summary["claims_not_checked"] == 1
            for field, active in (("confirmed_rate", tier == 1), ("confirmed_rate_including_kind_only", tier in (0, 1))):
                assert summary[field]["of"] == 1 and summary[field]["n"] == int(meaning == "positive" and active)


@pytest.mark.parametrize("tier", range(4))
@pytest.mark.parametrize("method", ["NMR", "NOESY"])
def test_uppercase_method_evidence_is_not_an_assertion_when_no_is_joined(
    confirmation_engine: tuple[str, StudioEngine], tier: int, method: str,
):
    pdb, engine = confirmation_engine
    if pdb == "1M17":
        contact, keys, value = "Met769 forms a hydrogen bond with erlotinib", ["Met769"], 2.7
    else:
        contact, keys, value = "Lys417 forms a salt bridge with Asp30", ["Lys417", "Asp30"], 2.9
    distance = ("", f" at {value} angstrom", " at 3.8 angstrom", f" at {value} +/- 0.7 angstrom")[tier]
    for gaps in product((" ", ") -120 ("), repeat=4):
        a, b, c, d = gaps
        words = f"We found NO{a}{method}{b}evidence{c}that{d}{contact}{distance}."
        sentence = words.replace(") -120 (", "")
        pdf = _build_pdf([
            b"BT /F1 8 Tf 1 0 0 1 54 730 Tm (The structure was examined at high resolution.) Tj ET\n"
            + f"BT /F1 7 Tf 1 0 0 1 54 700 Tm [({words})] TJ ET".encode("ascii")
        ])
        assert extract_pdf_text(pdf).pages[0].splitlines()[-1] == sentence
        for result in (engine.analyze_paper_pdf(pdf), engine.analyze_paper_text(sentence)):
            assert result["extraction_status"] == "ok" and result["summary"]["claims_beyond_limit"] == 0
            (card,) = result["claims"]
            assert card["sentence"] == sentence and card["verdict"] == "not_checked", sentence
            assert card["residue_keys"] == keys == [s["raw"] for s in card["inline_spans"]]
            assert all(sentence[s["start"]:s["end"]] == s["residue_key"] for s in card["inline_spans"])
            assert not card["claimed_distances"] and not card["claimed_uncertainties"] and not card["matched_contacts"]
            assert card["distance_check"] is None and card["scope_check"] is None
            if a != " " and result["source_kind"] == "text":
                assert card["sentence_class"] == "other"
            for field in ("confirmed_rate", "confirmed_rate_including_kind_only"):
                assert result["summary"][field] == {"n": 0, "of": 1, "rate": 0.0}


def test_method_gap_origin_survives_identical_extracted_sentences(egfr: StudioEngine):
    text = "We found NONMR evidence that Met769 forms a hydrogen bond with erlotinib at 2.7 angstrom."
    for source, split in (("NONMR", False), ("NO) -120 (NMR", True)):
        pdf = _build_pdf([f"BT /F1 9 Tf 40 710 Td [({text.replace('NONMR', source)})] TJ ET".encode("ascii")])
        extracted = extract_pdf_text(pdf)
        assert extracted.pages == [text]
        assert extracted.method_gaps == ({1: (text.index("NMR"),)} if split else {})
        result = egfr.analyze_paper_pdf(pdf)
        assert result["claims"] == egfr.analyze_paper_text(text)["claims"]
        (card,) = result["claims"]
        assert card["sentence_class"] == "other" and card["verdict"] == "not_checked"


def _method_line(text: str, y: int = 640, x: int = 48) -> bytes:
    words = text.replace("|", ") -120 (")
    return f"BT /F1 8 Tf 1 0 0 1 {x} {y} Tm [({words})] TJ ET\n".encode("ascii")


@pytest.mark.parametrize("prefix", ["NO", "N) 0 (O"])
@pytest.mark.parametrize(("tc", "adjustments", "gap"), [
    ("0", "0", "none"),
    ("0", "-120 120", "none"),
    ("0", "120 -120", "none"),
    ("0", "-120 () 120", "none"),
    ("0", "-125 <> 125", "none"),
    ("0", "-1500 1500", "none"),
    ("0", "-0.1 -0.2 0.3", "none"),
    ("0", "-120", "narrow"),
    ("0", "-200 () 80", "narrow"),
    ("0", "75 -195", "narrow"),
    ("0", "-124.999", "narrow"),
    ("0", "-125", "space"),
    ("0", "-60 <> -65", "space"),
    ("0", "-125.001", "space"),
    ("0.07", "7", "none"),
    ("0.5", "", "narrow"),
    ("0.5", "0", "narrow"),
    ("0.5", "() <>", "narrow"),
    ("0.5", "20 () 30", "none"),
    ("0.5", "-30 -40", "narrow"),
    ("0.82", "-43", "space"),
    ("0.82", "-21.5 -21.5", "space"),
    ("0.82", "-42.9999", "narrow"),
    ("0.82", "-43.0001", "space"),
])
def test_method_gap_uses_net_tj_displacement(egfr: StudioEngine, prefix: str, tc: str, adjustments: str, gap: str):
    suffix = "NLINEAR" if gap == "none" else "NMRD"
    tail = f"{suffix} evidence that Met769 forms a hydrogen bond with erlotinib at 3.8 angstrom."
    pdf = _build_pdf([f"BT /F1 10 Tf {tc} Tc 48 640 Td [(We found {prefix}) {adjustments} ({tail})] TJ ET".encode("ascii")])
    ext = extract_pdf_text(pdf)
    sentence = "We found NO" + (" " if gap == "space" else "") + tail
    assert ext.status == "ok" and ext.pages == [sentence]
    assert ext.method_gaps == ({1: (11,)} if gap == "narrow" else {})
    result = egfr.analyze_paper_pdf(pdf, filename="same.pdf")
    (card,) = result["claims"]
    assert card["sentence"] == sentence
    (span,) = card["inline_spans"]
    assert sentence[span["start"]:span["end"]] == span["raw"] == span["residue_key"] == "Met769"
    if gap == "none":
        assert card["verdict"] == "distance_mismatch" and card["claimed_distances"] == [3.8]
        assert card["distance_check"]["measured_a"] == 2.7
    else:
        assert card["verdict"] == "not_checked"
        assert not any(card[k] for k in ("claimed_distances", "claimed_uncertainties", "matched_contacts", "scope_check", "distance_check"))


@pytest.mark.parametrize("ops", [
    "[(We found NO) -120] TJ [120 (NLINEAR",
    "[(We found N) 0 (O) 120] TJ () Tj [-100 <> -20 (NLINEAR",
    "[(We found NO) -120 () 120 (NLINEAR",
])
def test_net_tj_adjustment_waits_for_the_next_glyph(egfr: StudioEngine, ops: str):
    tail = " evidence that Met769 forms a hydrogen bond with erlotinib at 2.7 angstrom."
    pdf = _build_pdf([f"BT /F1 10 Tf 48 640 Td {ops}{tail})] TJ ET".encode("ascii")])
    ext = extract_pdf_text(pdf)
    assert ext.pages == ["We found NONLINEAR" + tail] and not ext.method_gaps
    assert egfr.analyze_paper_pdf(pdf)["claims"][0]["verdict"] == "confirmed"


def test_net_tj_adjustment_does_not_cross_positions_or_pages(egfr: StudioEngine):
    text = "We found NONLINEAR evidence that Met769 forms a hydrogen bond with erlotinib at 2.7 angstrom."
    pdf = _build_pdf([
        b"BT /F1 10 Tf 48 710 Td [(The label NO) -120] TJ 0 -20 Td "
        + f"[(NMRD is the next label.) -120] TJ 0 -20 Td [({text}) -120] TJ ET".encode("ascii"),
        _method_line(text.replace("NONLINEAR", "NO|NMRD")),
    ])
    ext = extract_pdf_text(pdf)
    assert ext.method_gaps == {2: (11,)}
    cards = egfr.analyze_paper_pdf(pdf)["claims"]
    assert [(c["page"], c["verdict"]) for c in cards] == [(1, "confirmed"), (2, "not_checked")]


@pytest.mark.parametrize("state", [
    "0 Tc", "0 Tw", "0 g", "0 0 1 rg", "0 Tr", "12 TL", "100 Tz", "0 Tr 12 TL 100 Tz 0 Ts /F1 8 Tf",
])
@pytest.mark.parametrize("gap", [120, 278])
def test_tj_gap_survives_nonpositioning_operators(confirmation_engine: tuple[str, StudioEngine], state: str, gap: int):
    pdb, engine = confirmation_engine
    if pdb == "1M17":
        contact, value, keys = "Met769 forms a hydrogen bond with erlotinib", 2.7, ["Met769"]
    else:
        contact, value, keys = "Lys417 forms a salt bridge with Asp30", 2.9, ["Lys417", "Asp30"]
    for length in ("", f" at {value} angstrom", " at 3.3 +/- 0.8 angstrom", " at 3.8 angstrom"):
        tail = f"NMRD evidence that {contact}{length}."
        sentence = "We found NO" + (" " if gap == 278 else "") + tail
        control = _build_pdf([_method_line(sentence if gap == 278 else sentence.replace("NONMRD", "NO|NMRD"))])
        expected = engine.analyze_paper_pdf(control, filename="same.pdf")
        for left, right in (("NO", f"[({tail})] TJ"), ("N) 0 (O", f"({tail}) Tj")):
            ops = f"BT /F1 8 Tf 0 Tc 0 Tw 48 640 Td [(We found {left}) -{gap}] TJ {state} {right} ET"
            pdf = _build_pdf([ops.encode("ascii")])
            ext = extract_pdf_text(pdf)
            assert ext.status == "ok" and ext.pages == [sentence]
            assert ext.method_gaps == ({1: (11,)} if gap == 120 else {})
            result = engine.analyze_paper_pdf(pdf, filename="same.pdf")
            assert result["claims"] == expected["claims"] and result["summary"] == expected["summary"]
            (card,) = result["claims"]
            assert card["sentence"] == sentence and card["verdict"] == "not_checked"
            assert [sentence[s["start"]:s["end"]] for s in card["inline_spans"]] == keys == card["residue_keys"]
            assert not card["claimed_distances"] and not card["claimed_uncertainties"] and not card["matched_contacts"]
            assert card["scope_check"] is None and card["distance_check"] is None
            for field in ("confirmed_rate", "confirmed_rate_including_kind_only"):
                assert result["summary"][field] == {"n": 0, "of": 1, "rate": 0.0}


@pytest.mark.parametrize(("tc", "boundary", "gap"), [
    ("0", "-398] TJ 0 Tc [120", "space"),
    ("0", "-150] TJ 0 Tw 0 g [-128", "space"),
    ("0", "120] TJ 0 g [-120", "none"),
    ("0", "-120] TJ 0 Tw () Tj 0 Tc [120", "none"),
    ("0", "-1520] TJ 0 g [500 ()] TJ 9 TL [900", "narrow"),
    ("0", "-150] TJ 0 g [25", "space"),
    # Tc belongs to the preceding glyph, even across a reset or an empty show.
    ("0.5", "] TJ 0 Tc [", "narrow"),
    ("0.5", "50] TJ 0 Tc [0", "none"),
    ("0.5", "-75] TJ 0 Tc [", "space"),
    ("0", "] TJ 1 Tc [0", "none"),
    ("0", "-120] TJ 1 Tc [0", "narrow"),
    ("0.5", "-75] TJ 1 Tc () Tj 0 g [0.0001", "narrow"),
    # Each displacement uses its own horizontal scale and font size.
    ("0", "-120] TJ 50 Tz [240", "none"),
    ("0", "-185] TJ 50 Tz [120", "space"),
    ("0", "-106.6] TJ 53.3 Tz [200", "none"),
    ("0", "-18.4] TJ 53.3 Tz [-200", "space"),
    ("0", "-120] TJ /F2 5 Tf [240", "none"),
    ("0", "-180] TJ /F2 5 Tf [120", "narrow"),
    ("0", "-110] TJ /F1 5 Tf [-30] TJ /F1 10 Tf [", "space"),
    ("0", "-120] TJ 2 Ts 0 Ts [", "narrow"),
])
def test_intervening_state_uses_physical_net_gap(egfr: StudioEngine, tc: str, boundary: str, gap: str):
    method = "NLINEAR" if gap == "none" else "NMRD"
    tail = f"{method} evidence that Met769 forms a hydrogen bond with erlotinib at 3.8 angstrom."
    pdf = _build_pdf([f"BT /F1 10 Tf {tc} Tc 48 640 Td [(We found NO) {boundary} ({tail})] TJ ET".encode("ascii")])
    ext = extract_pdf_text(pdf)
    assert ext.pages == ["We found NO" + (" " if gap == "space" else "") + tail]
    assert ext.method_gaps == ({1: (11,)} if gap == "narrow" else {})
    (card,) = egfr.analyze_paper_pdf(pdf)["claims"]
    if gap == "none":
        assert card["verdict"] == "distance_mismatch" and card["distance_check"]["measured_a"] == 2.7
    else:
        assert card["verdict"] == "not_checked" and not card["matched_contacts"]


@pytest.mark.parametrize("show", ["[({})] TJ", "({}) Tj"])
def test_character_spacing_between_shows_matches_a_single_array(egfr: StudioEngine, show: str):
    left = "We found NO"
    right = "NMRD evidence that Met769 forms a hydrogen bond with erlotinib at 2.7 angstrom."
    for body in (f"[({left}) ({right})] TJ", f"{show.format(left)} {show.format(right)}"):
        pdf = _build_pdf([f"BT /F1 10 Tf 0.5 Tc 48 640 Td {body} ET".encode("ascii")])
        ext = extract_pdf_text(pdf)
        assert ext.pages == [left + right] and ext.method_gaps == {1: (11,)}
        (card,) = egfr.analyze_paper_pdf(pdf)["claims"]
        assert card["verdict"] == "not_checked" and not card["matched_contacts"]


@pytest.mark.parametrize("method", ["NONLINEAR", "NOTABLE", "NONCOVALENT", "NOESY"])
@pytest.mark.parametrize("tc", ["0.008", "0.16", "0.4"])
@pytest.mark.parametrize("drawing", ["split", "word", "each", "arrays", "array", "cancel", "color", "empty"])
def test_uniform_tracking_keeps_whole_word_evidence(
    confirmation_engine: tuple[str, StudioEngine], method: str, tc: str, drawing: str,
):
    pdb, engine = confirmation_engine
    if pdb == "1M17":
        contact, value = "Met769 forms a hydrogen bond with erlotinib", 2.7
        kind, pair = "HBond", "A:AQ4999 ↔ A:Met769"
    else:
        contact, value = "Lys417 forms a salt bridge with Asp30", 2.9
        kind, pair = "SaltBridge", "E:Lys417 ↔ A:Asp30"
    for tier, length in enumerate(("", f" at {value} angstrom", " at 3.3 +/- 0.8 angstrom", " at 3.8 angstrom")):
        tail = f" evidence that {contact}{length}."
        sentence = f"We found {method}{tail}"
        left, right = "We found NO", method[2:] + tail
        ops = {
            "split": f"({left}) Tj ({right}) Tj",
            "word": "(We found ) Tj " + " ".join(f"({c}) Tj" for c in method) + f" ({tail}) Tj",
            "each": " ".join(f"({c}) Tj" for c in sentence),
            "arrays": " ".join(f"[({c})] TJ" for c in sentence),
            "array": "[" + " ".join(f"({c})" for c in sentence) + "] TJ",
            "cancel": f"[({left}) -120] TJ {tc} Tc [120 ({right})] TJ",
            "color": f"[({left}) -120] TJ 0 g [120 ({right})] TJ",
            "empty": f"[({left}) -145] TJ 0 g () Tj {tc} Tc [45 <> 100 ({right})] TJ",
        }[drawing]
        prefix = f"BT /F1 8 Tf 48 640 Td {tc} Tc "
        reference = engine.analyze_paper_pdf(_build_pdf([f"{prefix}({sentence}) Tj ET".encode("ascii")]))
        pdf = _build_pdf([f"{prefix}{ops} ET".encode("ascii")])
        ext = extract_pdf_text(pdf)
        assert ext.status == "ok" and ext.pages == [sentence] and not ext.method_gaps
        result = engine.analyze_paper_pdf(pdf)
        (card,) = result["claims"]
        assert card["verdict"] == ("confirmed_kind_only", "confirmed", "confirmed_wide_tolerance", "distance_mismatch")[tier]
        assert card["claimed_distances"] == ([], [value], [3.3], [3.8])[tier]
        assert card["claimed_uncertainties"] == ([], [None], [0.8], [None])[tier]
        (match,) = card["matched_contacts"]
        assert (match["kind"], match["pair_label"], match["distance"]) == (kind, pair, value)
        assert result["claims"] == reference["claims"] and result["summary"] == reference["summary"]
        assert all(sentence[s["start"]:s["end"]] == s["raw"] == s["residue_key"] for s in card["inline_spans"])


@pytest.mark.parametrize("ops", [
    "0.16 Tc (We found N) Tj 0.64 Tc (O) Tj 0.16 Tc ({tail}) Tj",
    "0.16 Tc [(We found NO) -110] TJ 0 Tw [50 ({tail})] TJ",
    "0.16 Tc [(We found N) 20 (O) 0 (N) 20 ({rest})] TJ",
])
@pytest.mark.parametrize("suffix", ["NMRD", "NLINEAR"])
def test_local_gap_above_tracking_survives(egfr: StudioEngine, ops: str, suffix: str):
    tail = f"{suffix} evidence that Met769 forms a hydrogen bond with erlotinib at 2.7 angstrom."
    body = ops.format(tail=tail, rest=tail[1:])
    pdf = _build_pdf([f"BT /F1 8 Tf 48 640 Td {body} ET".encode("ascii")])
    ext = extract_pdf_text(pdf)
    assert ext.pages == ["We found NO" + tail] and ext.method_gaps == {1: (11,)}
    (card,) = egfr.analyze_paper_pdf(pdf)["claims"]
    assert card["verdict"] == "not_checked" and not card["matched_contacts"] and not card["claimed_distances"]


@pytest.mark.parametrize("word", ["NONLINEAR", "NONMRD"])
def test_equal_glyph_spacing_has_the_same_source_across_encodings(egfr: StudioEngine, word: str):
    sentence = f"We found {word} evidence that Met769 forms a hydrogen bond with erlotinib at 2.7 angstrom."
    # Tc and repeated TJ moves give identical half-point advances at 10 pt.
    bodies = [
        f"0.5 Tc ({sentence}) Tj",
        f"0.5 Tc (We found NO) Tj ({sentence[11:]}) Tj",
        "[" + " -50 ".join(f"({c})" for c in sentence) + "] TJ",
    ]
    for body in bodies:
        pdf = _build_pdf([f"BT /F1 10 Tf 48 640 Td {body} ET".encode("ascii")])
        ext = extract_pdf_text(pdf)
        assert ext.pages == [sentence]
        assert ext.method_gaps == ({1: (11,)} if word == "NONMRD" else {})
        (card,) = egfr.analyze_paper_pdf(pdf)["claims"]
        assert card["verdict"] == ("not_checked" if word == "NONMRD" else "confirmed")


@pytest.mark.parametrize(("label", "show", "candidate"), [
    ("NONMRD", "[(We found NO)] TJ [(NMRD)] TJ", True),
    ("NONMRD", "(We found NO) Tj (NMRD) Tj", True),
    ("NONMRD", "[(We found NO) (NMRD)] TJ", True),
    ("NONMRD", "(We found NONMRD) Tj", True),
    ("NONMRD", "[(We found NO) -50 (NMRD)] TJ", True),
    ("NO NMRD", "(We found NO NMRD) Tj", False),
    ("NONMR", "[(We found NO) (NMR)] TJ", True),
    ("NOTABLE", "(We found NO) Tj (TABLE) Tj", False),
    ("NONLINEAR", "[(We found NO)] TJ [(NLINEAR)] TJ", False),
    ("NOESY", "(We found NO) Tj (ESY) Tj", False),
])
def test_method_tail_space_encoding_preserves_evidence(
    confirmation_engine: tuple[str, StudioEngine], label: str, show: str, candidate: bool,
):
    pdb, engine = confirmation_engine
    if pdb == "1M17":
        contact, value = "Met769 forms a hydrogen bond with erlotinib", 2.7
    else:
        contact, value = "Lys417 forms a salt bridge with Asp30", 2.9
    for tier, length in enumerate(("", f" at {value} angstrom", " at 3.3 +/- 0.8 angstrom", " at 3.8 angstrom")):
        tail = f"evidence that {contact}{length}."
        sentence = f"We found {label} {tail}"
        reference = None
        # A Helvetica space at 10 pt plus 0.5 pt tracking advances 3.28 pt.
        for space in ("( ) Tj", "[-328] TJ", "[-448] TJ 0 Tw () Tj [120] TJ"):
            ops = f"BT /F1 10 Tf 0.5 Tc 48 650 Td {show} {space} ({tail}) Tj ET"
            pdf = _build_pdf([ops.encode("ascii")])
            ext = extract_pdf_text(pdf)
            assert ext.pages == [sentence] and ext.method_gaps == ({1: (11,)} if candidate else {})
            result = engine.analyze_paper_pdf(pdf, filename="same.pdf")
            (card,) = result["claims"]
            assert card["sentence"] == sentence
            assert [sentence[s["start"]:s["end"]] for s in card["inline_spans"]] == card["residue_keys"]
            if candidate or label == "NO NMRD":
                assert card["verdict"] == "not_checked"
                assert not card["claimed_distances"] and not card["claimed_uncertainties"] and not card["matched_contacts"]
                assert card["distance_check"] is None and card["scope_check"] is None
                for field in ("confirmed_rate", "confirmed_rate_including_kind_only"):
                    assert result["summary"][field] == {"n": 0, "of": 1, "rate": 0.0}
            else:
                expected = ("confirmed_kind_only", "confirmed", "confirmed_wide_tolerance", "distance_mismatch")[tier]
                assert card["verdict"] == expected and card["matched_contacts"][0]["distance"] == value
            if reference is None:
                reference = result
            assert result == reference


@pytest.mark.parametrize("first", [True, False])
def test_restored_method_boundaries_follow_repeated_lines_after_reordering(egfr: StudioEngine, first: bool):
    def line(y: int, tracked: bool) -> bytes:
        prefix = "[(We) -328 (found) -328 (NO) -120] TJ 0 g [120 (NMRD) -328" if tracked else "[(We found NONMRD) -278"
        tail = "evidence that Met769 forms a hydrogen bond with erlotinib at 2.7 angstrom."
        return f"BT /F1 10 Tf {0.5 if tracked else 0} Tc 48 {y} Td {prefix} ({tail})] TJ ET\n".encode("ascii")

    sentence = "We found NONMRD evidence that Met769 forms a hydrogen bond with erlotinib at 2.7 angstrom."
    pdf = _build_pdf([line(600, not first) + line(650, first)])
    ext = extract_pdf_text(pdf)
    assert ext.pages == [sentence + "\n\n" + sentence]
    assert ext.method_gaps == {1: (11 if first else len(sentence) + 13,)}
    result = egfr.analyze_paper_pdf(pdf)
    assert [c["verdict"] for c in result["claims"]] == ["not_checked", "not_checked"]
    assert [c["sentence_class"] for c in result["claims"]] == ["other", "other"]
    assert result["summary"]["confirmed_rate"] == {"n": 0, "of": 2, "rate": 0.0}
    assert result["summary"]["confirmed_rate_including_kind_only"] == {"n": 0, "of": 2, "rate": 0.0}


@pytest.mark.parametrize("tier", range(4))
def test_ambiguous_nonmrd_without_spacing_source_stays_neutral_unchecked(
    confirmation_engine: tuple[str, StudioEngine], tier: int,
):
    pdb, engine = confirmation_engine
    if pdb == "1M17":
        contact, keys, value = "Met769 forms a hydrogen bond with erlotinib", ["Met769"], 2.7
    else:
        contact, keys, value = "Lys417 forms a salt bridge with Asp30", ["Lys417", "Asp30"], 2.9
    distance = ("", f" at {value} angstrom", " at 3.3 +/- 0.8 angstrom", " at 3.8 angstrom")[tier]
    tail = f"evidence that {contact}{distance}."
    sentence = f"We found NONMRD {tail}"

    def _assert_neutral_unchecked(result: dict, expected_sentence: str, expected_token: str = "NONMRD") -> None:
        assert result["extraction_status"] == "ok"
        summary = result["summary"]
        assert summary["claims_total"] == 1 and summary["claims_beyond_limit"] == 0
        assert summary["claims_not_checked"] == 1 and summary["claims_mismatch"] == 0
        assert summary["claims_confirmed_with_distance"] == 0 and summary["claims_confirmed_kind_only"] == 0
        assert summary["claims_confirmed_wide_tolerance"] == 0
        assert summary["confirmed_rate"] == {"n": 0, "of": 1, "rate": 0.0}
        assert summary["confirmed_rate_including_kind_only"] == {"n": 0, "of": 1, "rate": 0.0}
        (card,) = result["claims"]
        assert card["page"] == 1 and card["sentence"] == expected_sentence
        assert card["sentence_class"] == "other" and card["verdict"] == "not_checked"
        assert card["verdict_badge"] == "– Not checked"
        assert card["class_evidence"] == [f"method qualifier '{expected_token}' does not establish affirmative evidence"]
        assert "negation" not in card["verdict_reason"].lower()
        assert card["residue_keys"] == keys == [s["raw"] for s in card["inline_spans"]]
        assert all(expected_sentence[s["start"]:s["end"]] == s["raw"] == s["residue_key"] for s in card["inline_spans"])
        assert not any(card[k] for k in ("claimed_distances", "claimed_uncertainties", "matched_contacts", "distance_check", "scope_check"))

    # 1. Plain pasted text (no glyph-spacing source)
    pasted = engine.analyze_paper_text(sentence)
    _assert_neutral_unchecked(pasted, sentence)
    assert engine.reground_active_paper() == pasted

    # 2. Zero-net-spacing PDFs (0 Tc whole string, cancelled TJ, cancelled across state, TJ cancelling Tc)
    zero_pdfs = [
        f"BT /F1 10 Tf 0 Tc 48 640 Td ({sentence}) Tj ET",
        f"BT /F1 10 Tf 0 Tc 48 640 Td [(We found NO) -120 120 (NMRD {tail})] TJ ET",
        f"BT /F1 10 Tf 0 Tc 48 640 Td [(We found NO) -120] TJ 0 g [120 (NMRD {tail})] TJ ET",
        f"BT /F1 10 Tf 0.5 Tc 48 640 Td [(We found NO) 50 (NMRD {tail})] TJ ET",
    ]
    for ops in zero_pdfs:
        pdf = _build_pdf([ops.encode("ascii")])
        ext = extract_pdf_text(pdf)
        assert ext.status == "ok" and ext.pages == [sentence] and not ext.method_gaps
        res = engine.analyze_paper_pdf(pdf, filename="same.pdf")
        _assert_neutral_unchecked(res, sentence)
        assert engine.reground_active_paper() == res

    # 3. Uniform positive tracking & local narrow gap PDFs retain method_gaps provenance
    for ops in (
        f"BT /F1 10 Tf 0.5 Tc 48 640 Td ({sentence}) Tj ET",
        f"BT /F1 10 Tf 0.5 Tc 48 640 Td [(We found NO) (NMRD {tail})] TJ ET",
        f"BT /F1 10 Tf 0 Tc 48 640 Td [(We found NO) -120 (NMRD {tail})] TJ ET",
    ):
        pdf = _build_pdf([ops.encode("ascii")])
        ext = extract_pdf_text(pdf)
        assert ext.status == "ok" and ext.pages == [sentence] and ext.method_gaps == {1: (11,)}
        res = engine.analyze_paper_pdf(pdf, filename="same.pdf")
        _assert_neutral_unchecked(res, sentence)

    # 4. Real local word spacing NO NMRD remains explicit lack-of-evidence negation
    explicit_sentence = f"We found NO NMRD {tail}"
    for ops in (
        f"BT /F1 10 Tf 0 Tc 48 640 Td ({explicit_sentence}) Tj ET",
        f"BT /F1 10 Tf 0 Tc 48 640 Td [(We found NO) -278 (NMRD {tail})] TJ ET",
    ):
        pdf = _build_pdf([ops.encode("ascii")])
        ext = extract_pdf_text(pdf)
        assert ext.status == "ok" and ext.pages == [explicit_sentence] and not ext.method_gaps
        for res in (engine.analyze_paper_pdf(pdf, filename="same.pdf"), engine.analyze_paper_text(explicit_sentence)):
            (card,) = res["claims"]
            assert card["sentence"] == explicit_sentence
            assert card["sentence_class"] == "negation" and card["verdict"] == "not_checked"
            assert card["verdict_badge"] == "– Negated statement"
            assert "no supporting evidence" in card["class_evidence"][0]
            assert not any(card[k] for k in ("claimed_distances", "claimed_uncertainties", "matched_contacts", "distance_check", "scope_check"))
            assert res["summary"]["confirmed_rate"] == {"n": 0, "of": 1, "rate": 0.0}

    # 5. Glued evidence noun, hyphenated qualifier suffix, and sibling consonant-only acronyms
    for variant, tok in (
        (f"We found NONMRD{tail}", "NONMRD"),
        (f"We found NONMRD-based {tail}", "NONMRD"),
        (f"We found NONMRD confirmation that {contact}{distance}.", "NONMRD"),
        (f"We found NONMRS {tail}", "NONMRS"),
        (f"We found NONXRD {tail}", "NONXRD"),
    ):
        _assert_neutral_unchecked(engine.analyze_paper_text(variant), variant, expected_token=tok)


@pytest.mark.parametrize("tier", range(4))
@pytest.mark.parametrize("qualifier", [
    "NMRD", "NOE", "NOESY",
    "NOTABLE", "NONLINEAR", "NONCOVALENT", "NONPOLAR", "NONCANONICAL", "NONREDUNDANT", "NONCYCLIC",
    "non-NMRD", "NON-NMRD",
])
def test_affirmative_methods_and_ordinary_words_keep_all_tiers_and_true_mismatches(
    confirmation_engine: tuple[str, StudioEngine], tier: int, qualifier: str,
):
    pdb, engine = confirmation_engine
    if pdb == "1M17":
        contact, keys, value = "Met769 forms a hydrogen bond with erlotinib", ["Met769"], 2.7
    else:
        contact, keys, value = "Lys417 forms a salt bridge with Asp30", ["Lys417", "Asp30"], 2.9
    distance = ("", f" at {value} angstrom", " at 3.3 +/- 0.8 angstrom", " at 3.8 angstrom")[tier]
    expected_verdict = ("confirmed_kind_only", "confirmed", "confirmed_wide_tolerance", "distance_mismatch")[tier]
    sentence = f"We found {qualifier} evidence that {contact}{distance}."

    zero_pdf = _build_pdf([f"BT /F1 10 Tf 0 Tc 48 640 Td ({sentence}) Tj ET".encode("ascii")])
    tracked_pdf = _build_pdf([f"BT /F1 10 Tf 0.5 Tc 48 640 Td ({sentence}) Tj ET".encode("ascii")])
    for pdf in (zero_pdf, tracked_pdf):
        ext = extract_pdf_text(pdf)
        assert ext.status == "ok" and ext.pages == [sentence] and not ext.method_gaps
    for run in (
        lambda: engine.analyze_paper_text(sentence),
        lambda: engine.analyze_paper_pdf(zero_pdf, filename="same.pdf"),
        lambda: engine.analyze_paper_pdf(tracked_pdf, filename="same.pdf"),
    ):
        res = run()
        (card,) = res["claims"]
        assert card["sentence"] == sentence and card["verdict"] == expected_verdict
        assert card["residue_keys"] == keys == [s["raw"] for s in card["inline_spans"]]
        assert card["matched_contacts"][0]["distance"] == value
        if tier == 3:
            assert card["claimed_distances"] == [3.8]
            assert card["distance_check"]["measured_a"] == value and card["distance_check"]["within_tolerance"] is False
            assert res["summary"]["claims_mismatch"] == 1
        assert res["summary"]["confirmed_rate"] == {"n": int(tier == 1), "of": 1, "rate": float(tier == 1)}
        assert res["summary"]["confirmed_rate_including_kind_only"] == {"n": int(tier in (0, 1)), "of": 1, "rate": float(tier in (0, 1))}
        assert engine.reground_active_paper() == res


def test_nonmrd_switch_and_reground_across_structures(tmp_path: Path):
    engine = StudioEngine(cache_dir=tmp_path)
    sent_1m17 = "We found NONMRD evidence that Met769 forms a hydrogen bond with erlotinib at 2.7 angstrom."
    sent_6m0j = "We found NONMRD evidence that Lys417 forms a salt bridge with Asp30 at 2.9 angstrom."
    both = f"{sent_1m17} {sent_6m0j}"
    pdf = _build_pdf([
        f"BT /F1 10 Tf 0 Tc 48 700 Td ({sent_1m17}) Tj ET\nBT /F1 10 Tf 0 Tc 48 680 Td ({sent_6m0j}) Tj ET".encode("ascii")
    ])
    for source in ("text", "pdf"):
        engine.open_structure(str(BENCH / "1M17.cif"))
        first = engine.analyze_paper_text(both) if source == "text" else engine.analyze_paper_pdf(pdf)
        assert [c["verdict"] for c in first["claims"]] == ["not_checked", "not_checked"]
        assert [c["sentence_class"] for c in first["claims"]] == ["other", "other"]
        assert first["summary"]["confirmed_rate"] == {"n": 0, "of": 2, "rate": 0.0}
        switched = engine.open_structure(str(BENCH / "6M0J.cif"))["paper_analysis"]
        assert switched == engine.reground_active_paper()
        assert [c["verdict"] for c in switched["claims"]] == ["not_checked", "not_checked"]
        assert [c["sentence_class"] for c in switched["claims"]] == ["other", "other"]
        assert switched["summary"]["confirmed_rate"] == {"n": 0, "of": 2, "rate": 0.0}
        back = engine.open_structure(str(BENCH / "1M17.cif"))["paper_analysis"]
        assert back == first and engine.reground_active_paper() == first


@pytest.mark.parametrize("tc", ["0.9999", "1", "1.12"])
def test_uniform_tracking_near_word_threshold_preserves_literal_spaces(egfr: StudioEngine, tc: str):
    sentence = "We found NONLINEAR evidence that Met769 forms a hydrogen bond with erlotinib at 2.7 angstrom."
    for body in (
        f"({sentence}) Tj",
        f"({sentence[:11]}) Tj ({sentence[11:]}) Tj",
        " ".join(f"({c}) Tj" for c in sentence),
        "[" + " ".join(f"({c})" for c in sentence) + "] TJ",
    ):
        pdf = _build_pdf([f"BT /F1 8 Tf {tc} Tc 48 640 Td {body} ET".encode("ascii")])
        ext = extract_pdf_text(pdf)
        assert ext.pages == [sentence] and not ext.method_gaps
        (card,) = egfr.analyze_paper_pdf(pdf)["claims"]
        assert card["verdict"] == "confirmed"


@pytest.mark.parametrize("tc", ["0.4", "1"])
def test_local_word_space_survives_per_letter_tracking(egfr: StudioEngine, tc: str):
    sentence = "We found NO NMRD evidence that Met769 forms a hydrogen bond with erlotinib at 2.7 angstrom."
    left, right = sentence.split("NO ")
    ops = " ".join(f"({c}) Tj" for c in left + "NO") + " [-125] TJ " + " ".join(f"({c}) Tj" for c in right)
    pdf = _build_pdf([f"BT /F1 8 Tf {tc} Tc 48 640 Td {ops} ET".encode("ascii")])
    ext = extract_pdf_text(pdf)
    assert ext.pages == [sentence] and not ext.method_gaps
    (card,) = egfr.analyze_paper_pdf(pdf)["claims"]
    assert card["verdict"] == "not_checked" and not card["matched_contacts"]


@pytest.mark.parametrize("move", ["0 -20 Td", "0 -20 TD", "1 0 0 1 48 620 Tm", "20 TL T*", "ET BT /F1 10 Tf 48 620 Td"])
def test_tj_gap_ends_at_a_new_position(move: str):
    pdf = _build_pdf([(
        f"BT /F1 10 Tf 48 640 Td [(Prior label NO) -120] TJ 0 g {move} 0 Tc "
        "[(NMRD is a separate label. We found NO) -120 (NMRD evidence for the contact.)] TJ ET"
    ).encode("ascii")])
    ext = extract_pdf_text(pdf)
    assert ext.method_gaps == {1: (ext.pages[0].rindex("NMRD"),)}


@pytest.mark.parametrize("adjustments", ["-120 120", "-120 () 120", "120 -120"])
def test_cancelled_tj_gap_keeps_all_contact_tiers(confirmation_engine: tuple[str, StudioEngine], adjustments: str):
    pdb, engine = confirmation_engine
    if pdb == "1M17":
        contact, value = "Met769 forms a hydrogen bond with erlotinib", 2.7
    else:
        contact, value = "Lys417 forms a salt bridge with Asp30", 2.9
    for tier, distance in enumerate(("", f" at {value} angstrom", " at 3.3 +/- 0.8 angstrom", " at 3.8 angstrom")):
        sentence = f"We found NONLINEAR evidence that {contact}{distance}."
        reference = engine.analyze_paper_text(sentence)
        assert reference["claims"][0]["verdict"] == ("confirmed_kind_only", "confirmed", "confirmed_wide_tolerance", "distance_mismatch")[tier]
        for source in ("NO", "N) 0 (O"):
            words = sentence.replace("NONLINEAR", f"{source}) {adjustments} (NLINEAR")
            result = engine.analyze_paper_pdf(_build_pdf([_method_line(words)]), filename="same.pdf")
            assert result["claims"] == reference["claims"]
            assert result["summary"] == reference["summary"]
            assert engine.reground_active_paper() == result


@pytest.mark.parametrize("tier", range(4))
def test_removed_header_cannot_supply_body_method_gap(confirmation_engine: tuple[str, StudioEngine], tier: int):
    pdb, engine = confirmation_engine
    if pdb == "1M17":
        contact, value = "Met769 forms a hydrogen bond with erlotinib", 2.7
    else:
        contact, value = "Lys417 forms a salt bridge with Asp30", 2.9
    distance = ("", f" at {value} angstrom", " at 3.3 +/- 0.8 angstrom", " at 3.8 angstrom")[tier]
    sentence = f"We found NONLINEAR evidence that {contact}{distance}."
    control = engine.analyze_paper_text(sentence)
    assert control["claims"][0]["verdict"] == ("confirmed_kind_only", "confirmed", "confirmed_wide_tolerance", "distance_mismatch")[tier]
    for title in ("NONLINEAR", "NO|NLINEAR", "NONLINEAR"):
        header = _method_line(title, 760)
        pdf = _build_pdf([header + _method_line(sentence), header + _method_line("Refinement parameters are listed below.")])
        ext = extract_pdf_text(pdf)
        assert ext.status == "ok" and ext.pages[0] == sentence and not ext.method_gaps
        result = engine.analyze_paper_pdf(pdf, filename="same.pdf")
        assert result["claims"] == control["claims"] and result["summary"] == control["summary"]


@pytest.mark.parametrize("prefix", ["We found ", " We found ", "We  found ", "We found  "])
@pytest.mark.parametrize("split", [(True,), (True, True), (True, False), (False, True)])
def test_method_gap_tracks_its_own_occurrence(egfr: StudioEngine, prefix: str, split: tuple[bool, ...]):
    tail = "NLINEAR evidence that Met769 forms a hydrogen bond with erlotinib at 2.7 angstrom."
    sentence = "We found NO" + tail
    lines = [_method_line(prefix + ("NO|" if has_gap else "NO") + tail, 650 - 50 * i) for i, has_gap in enumerate(split)]
    pdf = _build_pdf([b"".join(reversed(lines))])
    ext = extract_pdf_text(pdf)
    assert ext.status == "ok" and ext.pages == ["\n\n".join([sentence] * len(split))]
    expected = tuple(i * (len(sentence) + 2) + sentence.index("NLINEAR") for i, gap in enumerate(split) if gap)
    assert ext.method_gaps == {1: expected}
    result = egfr.analyze_paper_pdf(pdf, filename="same.pdf")
    assert result["summary"]["claims_not_checked"] == sum(split)
    assert result["summary"]["claims_confirmed_with_distance"] == len(split) - sum(split)
    assert result["summary"]["confirmed_rate"]["of"] == len(split)
    for c in result["claims"]:
        assert c["sentence"] == sentence and c["residue_keys"] == ["Met769"]
        (span,) = c["inline_spans"]
        assert sentence[span["start"]:span["end"]] == span["raw"] == "Met769"
        if c["verdict"] == "not_checked":
            assert not any(c[k] for k in ("claimed_distances", "claimed_uncertainties", "matched_contacts", "scope_check", "distance_check"))
    assert egfr.reground_active_paper() == result
    pasted = egfr.analyze_paper_text(ext.pages[0])
    assert pasted["summary"]["claims_confirmed_with_distance"] == len(split)


def test_method_gap_moves_with_page_completion_and_not_with_remainder(egfr: StudioEngine):
    prefix = "In the refined complex, the investigators"
    head = "found NO|NMRD evidence that Met769 forms a hydrogen bond with erlotinib at 2.7 angstrom."
    rest = "We found NO|NMRD evidence that Met769 forms a hydrogen bond with erlotinib at 3.8 angstrom."
    pdf = _build_pdf([_method_line(prefix), _method_line(head + " " + rest)])
    ext = extract_pdf_text(pdf)
    assert ext.pages == [prefix + "\n" + head.replace("|", ""), rest.replace("|", "")]
    assert ext.method_gaps == {i: (page.index("NMRD"),) for i, page in enumerate(ext.pages, 1)}
    assert egfr.analyze_paper_pdf(pdf)["summary"]["claims_not_checked"] == 2


def test_method_gap_after_ligature_expansion_and_fragmented_no(egfr: StudioEngine):
    pdf = _build_pdf([
        b"BT /F1 8 Tf 48 640 Td [(In the re) <01> (ned model we  found N) 0 (O) -120 "
        b"(NMRD evidence that Met769 forms a hydrogen bond with erlotinib at 3.8 angstrom.)] TJ ET"
    ])
    cmap = b"begincmap\n1 begincodespacerange\n<00> <FF>\nendcodespacerange\n1 beginbfchar\n<01> <FB01>\nendbfchar\nendcmap\n"
    pdf = pdf.replace(b"/BaseFont /Helvetica >>", b"/BaseFont /Helvetica /ToUnicode 7 0 R >>")
    pdf = pdf.replace(b"%%EOF", f"7 0 obj << /Length {len(cmap)} >>\nstream\n".encode() + cmap + b"endstream\nendobj\n%%EOF")
    ext = extract_pdf_text(pdf)
    assert ext.pages[0].startswith("In the refined model we found NONMRD evidence")
    assert ext.method_gaps == {1: (ext.pages[0].index("NMRD"),)}
    (card,) = egfr.analyze_paper_pdf(pdf)["claims"]
    assert card["verdict"] == "not_checked" and not card["claimed_distances"]


def test_joined_method_gap_follows_the_right_column_after_reordering(egfr: StudioEngine):
    def column(x: int, method: str, distance: str) -> bytes:
        lines = [
            f"We found {method} evidence that Met769",
            "forms a hydrogen bond with erlotinib",
            f"at {distance} angstrom in the active site.",
            "Measurements of the refined structure",
            "and surrounding solvent were repeated",
            "under the same experimental conditions.",
        ]
        return b"".join(_method_line(t, 700 - i * 12, x) for i, t in enumerate(lines))

    pdf = _build_pdf([column(325, "NO|NLINEAR", "3.8") + column(48, "NONLINEAR", "2.7")])
    ext = extract_pdf_text(pdf)
    (page,) = ext.pages
    assert page.index("2.7") < page.rindex("NLINEAR") < page.index("3.8")
    assert ext.method_gaps == {1: (page.rindex("NLINEAR"),)}
    yes, no = egfr.analyze_paper_pdf(pdf)["claims"]
    assert yes["verdict"] == "confirmed" and yes["claimed_distances"] == [2.7]
    assert no["verdict"] == "not_checked" and not no["claimed_distances"] and not no["matched_contacts"]


def test_joined_note_does_not_undo_a_historical_qualification(egfr: StudioEngine):
    for gap in (" ", ""):
        text = f"The investigators previously noted{gap}experimental evidence that Met769 forms a hydrogen bond with erlotinib."
        (card,) = egfr.analyze_paper_text(text)["claims"]
        assert card["verdict"] == "not_checked" and not card["matched_contacts"]
        assert "previously" in card["verdict_reason"]


@pytest.mark.parametrize("negative_first", [True, False])
def test_glued_contact_denial_preserves_the_other_clause(egfr: StudioEngine, negative_first: bool):
    positive = "Met769 forms a hydrogen bond with erlotinib at 2.7 angstrom"
    for predicate in ("makes no contacts", "makesnocontacts", "formsnohydrogenbond with erlotinib"):
        negative = f"Thr766 {predicate} at 3.8 angstrom"
        text = ", whereas ".join((negative, positive) if negative_first else (positive, negative)) + "."
        result = egfr.analyze_paper_text(text)
        yes, no = result["claims"]
        assert yes["verdict"] == "confirmed" and yes["residue_keys"] == ["Met769"] and yes["claimed_distances"] == [2.7]
        assert no["verdict"] == "not_checked" and no["residue_keys"] == ["Thr766"] and not no["claimed_distances"]
        assert result["summary"]["confirmed_rate"] == {"n": 1, "of": 2, "rate": 0.5}


@pytest.mark.parametrize(("first", "second", "expected"), [
    ("A hydrogen bond with Met769 is formed by the erlotinib-", "bound water molecule at 2.7 angstrom.", "partial"),
    ("A hydrogen bond is donated to Met769 by the ligand-", "bound water molecule at 3.8 angstrom.", "partial"),
    ("A hydrogen bond is donated to Met769 by the bound", "inhibitor at 3.8 angstrom.", "distance_mismatch"),
    ("A water molecule stabilizes erlotinib, which forms a hydro-", "gen bond with Met769 at 2.7 angstrom.", "confirmed"),
    ("We looked for a hydrogen bond between Met769 and erlotinib", "and found it at 2.7 angstrom.", "confirmed"),
    ("We looked for evidence of a hydrogen bond between Met769 and erlotinib", "and found it insufficient.", "not_checked"),
])
def test_pdf_complete_endpoint_and_result_across_lines(egfr: StudioEngine, first: str, second: str, expected: str):
    pdf = _build_pdf([(
        f"BT /F1 9 Tf 1 0 0 1 54 700 Tm ({first}) Tj ET\n"
        f"BT /F1 9 Tf 1 0 0 1 54 686 Tm ({second}) Tj ET"
    ).encode("ascii")])
    result = egfr.analyze_paper_pdf(pdf)
    assert result["extraction_status"] == "ok"
    (card,) = result["claims"]
    assert card["verdict"] == expected
    assert bool(card["matched_contacts"]) == (expected in ("confirmed", "distance_mismatch"))
    assert bool(card["distance_check"]) == bool(card["matched_contacts"])
    (span,) = card["inline_spans"]
    assert card["sentence"][span["start"]:span["end"]] == span["raw"] == "Met769"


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


@pytest.mark.parametrize("tier", range(4))
@pytest.mark.parametrize(
    ("template", "control_word"),
    [
        ("We|{verb}|confirmation|of|a {bond} between {left} and {right}", "obtained"),
        ("We|{verb}|confirmation|that|{left} forms a {bond} with {right}", "obtained"),
        ("We|{verb}|a {bond} between {left} and {right}", "observed"),
        ("We|{verb}|that|{left} forms a {bond} with {right}", "observed"),
        ("Herein|{verb}|structure shows that {left} forms a {bond} with {right}", "observed"),
        ("The|{verb}|complex reveals a {bond} between {left} and {right}", "observed"),
        ("As|{verb}|here, {left} forms a {bond} with {right}", "observed"),
        ("As|{verb}|in|the|present|complex, {left} forms a {bond} with {right}", "observed"),
        ("As|{verb}|in|our|crystal|structure, {left} forms a {bond} with {right}", "observed"),
        ("As|{verb}|for|this|complex, {left} forms a {bond} with {right}", "observed"),
        ("As|{verb}|in|the|Results, {left} forms a {bond} with {right}", "observed"),
    ],
)
def test_pdf_present_study_reported_parity_with_spaced_and_word_control(
    confirmation_engine: tuple[str, StudioEngine], template: str, control_word: str, tier: int,
):
    """Present-study `reported` claims must behave identically across ordinary spaces,
    PDF-glued TJ gaps, and word-substituted (`obtained` / `observed`) controls."""
    pdb, engine = confirmation_engine
    if pdb == "1M17":
        left, right, bond, kind, value = "Met769", "erlotinib", "hydrogen bond", "HBond", 2.7
    else:
        left, right, bond, kind, value = "Lys417", "Asp30", "salt bridge", "SaltBridge", 2.9
    distance = ("", f" at {value} angstrom", " at 3.8 angstrom", f" at {value} +/- 0.7 angstrom")[tier]
    expected_verdict = ("confirmed_kind_only", "confirmed", "distance_mismatch", "confirmed_wide_tolerance")[tier]

    rep_parts = (template.format(verb="reported", left=left, right=right, bond=bond) + distance + ".").split("|")
    ctl_parts = (template.format(verb=control_word, left=left, right=right, bond=bond) + distance + ".").split("|")
    for gaps in product((" ", "|"), repeat=len(rep_parts) - 1):
        rep_raw = rep_parts[0] + "".join(g + p for g, p in zip(gaps, rep_parts[1:], strict=True))
        ctl_raw = ctl_parts[0] + "".join(g + p for g, p in zip(gaps, ctl_parts[1:], strict=True))
        rep_sentence = rep_raw.replace("|", "")
        ctl_sentence = ctl_raw.replace("|", "")
        rep_words = rep_raw.replace("(", r"\(").replace(")", r"\)").replace("|", ") -120 (")
        pdf = _build_pdf([
            b"BT /F1 8 Tf 1 0 0 1 54 730 Tm (The structure was examined at high resolution.) Tj ET\n"
            + f"BT /F1 7 Tf 1 0 0 1 54 700 Tm [({rep_words})] TJ ET".encode("ascii")
        ])
        res_txt = engine.analyze_paper_text(rep_sentence)
        res_ctl = engine.analyze_paper_text(ctl_sentence)
        res_pdf = engine.analyze_paper_pdf(pdf)
        assert res_pdf["extraction_status"] == "ok"
        assert res_pdf["claims"] == res_txt["claims"] and res_pdf["summary"] == res_txt["summary"]
        assert engine.reground_active_paper() == res_pdf
        (card,) = res_pdf["claims"]
        (ctl_card,) = res_ctl["claims"]
        assert card["sentence"] == rep_sentence
        assert card["sentence_class"] == ctl_card["sentence_class"] == "claim"
        assert card["verdict"] == ctl_card["verdict"] == expected_verdict
        assert card["claimed_distances"] == ctl_card["claimed_distances"]
        assert card["distance_check"] == ctl_card["distance_check"]
        partner = "AQ4" if pdb == "1M17" else right
        assert any(m["kind"] == kind and left in m["pair_label"] and partner in m["pair_label"] for m in card["matched_contacts"])


@pytest.mark.parametrize("tier", range(4))
@pytest.mark.parametrize(
    ("template", "expected_class"),
    [
        ("{left} was|previously|reported|to form a {bond} with {right}", "other"),
        ("As|previously|reported, {left} forms a {bond} with {right}", "other"),
        ("{left} was|earlier|reported|to form a {bond} with {right}", "other"),
        ("{left} was|formerly|reported|to form a {bond} with {right}", "other"),
        ("A {bond} between {left} and {right} was|reported|in a|prior|study", "other"),
        ("As|reported|by|Smith et al., {left} forms a {bond} with {right}", "other"),
        ("Smith et al.|reported|a {bond} between {left} and {right}", "other"),
        ("A {bond} between {left} and {right} was|reported|in|PDB 7DF4", "other"),
        ("A {bond} between {left} and {right} was|reported|in|another|structure", "other"),
        ("In the|apo|form, we|reported|a {bond} between {left} and {right}", "other"),
        ("A {bond} between {left} and {right} was|not|reported", "negation"),
        ("A {bond} between {left} and {right} was also|not|reported", "negation"),
        ("The {bond} between {left} and {right} remained|unreported", "negation"),
        ("We|did|not|report|a {bond} between {left} and {right}", "negation"),
        ("We|never|reported|a {bond} between {left} and {right}", "negation"),
        ("We|reported|no|{bond} between {left} and {right}", "negation"),
        ("We|reported|no|evidence|that|{left} forms a {bond} with {right}", "negation"),
        ("We|reported|insufficient|evidence|that|{left} forms a {bond} with {right}", "other"),
        ("Smith et al. [12] reported|that|{left} forms a {bond} with {right}", "other"),
        ("A {bond} between {left} and {right} was reported|by|the|authors", "other"),
        ("A {bond} between {left} and {right} was reported|by|another|group", "other"),
        ("A {bond} between {left} and {right} was reported (Smith et|al., 2021)", "other"),
        ("{left} was|reported|to|form a {bond} with {right}", "other"),
        ("{left} had|been|reported|to|form a {bond} with {right}", "other"),
        ("{left} has|also|been|reported|to|form a {bond} with {right}", "other"),
        ("{left} was|reported|as|forming a {bond} with {right}", "other"),
        ("A {bond} between {left} and {right} was|never|reported", "negation"),
        ("A {bond} between {left} and {right} has|never|been reported", "negation"),
        ("The {bond} between {left} and {right} has|been|unreported", "negation"),
        ("A {bond} between {left} and {right} was reported|in|our|previous|work", "other"),
        ("A {bond} between {left} and {right} was reported in our|prior study", "other"),
        ("A {bond} between {left} and {right} was reported in our|earlier work", "other"),
        ("The|literature-reported {bond} between {left} and {right} is conserved", "other"),
        ("In the|mutant, we reported a {bond} between {left} and {right}", "other"),
        ("In the|T790M|mutant, we reported a {bond} between {left} and {right}", "other"),
        ("In the R9Q|mutant, we reported a {bond} between {left} and {right}", "other"),
        ("In the|unliganded|structure, we reported a {bond} between {left} and {right}", "other"),
    ],
)
def test_pdf_glued_prior_external_negated_reported_never_confirm(
    confirmation_engine: tuple[str, StudioEngine], template: str, expected_class: str, tier: int,
):
    """Prior-study, external-attribution, other-structure, negated and insufficient-evidence
    `reported` statements must stay `not_checked` across every ordinary-space and PDF-glued gap combination."""
    pdb, engine = confirmation_engine
    if pdb == "1M17":
        left, right, bond, value = "Met769", "erlotinib", "hydrogen bond", 2.7
    else:
        left, right, bond, value = "Lys417", "Asp30", "salt bridge", 2.9
    distance = ("", f" at {value} angstrom", " at 3.8 angstrom", f" at {value} +/- 0.7 angstrom")[tier]
    parts = (template.format(left=left, right=right, bond=bond) + distance + ".").split("|")
    for gaps in product((" ", "|"), repeat=len(parts) - 1):
        raw = parts[0] + "".join(g + p for g, p in zip(gaps, parts[1:], strict=True))
        sentence = raw.replace("|", "")
        words = raw.replace("(", r"\(").replace(")", r"\)").replace("|", ") -120 (")
        pdf = _build_pdf([
            b"BT /F1 8 Tf 1 0 0 1 54 730 Tm (The structure was examined at high resolution.) Tj ET\n"
            + f"BT /F1 7 Tf 1 0 0 1 54 700 Tm [({words})] TJ ET".encode("ascii")
        ])
        res_pdf = engine.analyze_paper_pdf(pdf)
        res_txt = engine.analyze_paper_text(sentence)
        assert res_pdf["extraction_status"] == "ok"
        assert res_pdf["claims"] == res_txt["claims"] and res_pdf["summary"] == res_txt["summary"]
        (card,) = res_pdf["claims"]
        assert card["sentence"] == sentence
        assert card["verdict"] == "not_checked", (sentence, card["verdict_reason"])
        assert card["sentence_class"] == expected_class, (sentence, card["class_evidence"])
        assert not card["claimed_distances"] and not card["claimed_uncertainties"] and not card["matched_contacts"]
        assert card["distance_check"] is None and card["scope_check"] is None


@pytest.mark.parametrize("tier", range(4))
@pytest.mark.parametrize("verb", ["retained", "maintained", "preserved", "sustained", "kept", "formed", "established"])
@pytest.mark.parametrize(
    "template",
    [
        "Erlotinib|{verb}|a|water|bridge|with|Thr766",
        "Thr766|{verb}|a|water|bridge|with|erlotinib",
        "Erlotinib|{verb}|a|water-mediated|hydrogen|bond|with|Thr766",
        "Thr766|{verb}|a|water-mediated|hydrogen|bond|with|erlotinib",
        "The|inhibitor|{verb}|a|water|bridge|with|Thr766",
        "A|water|bridge|with|Thr766|was|{verb}|by|erlotinib",
        "A|water|bridge|with|erlotinib|was|{verb}|by|Thr766",
        "A|water|bridge|between|erlotinib|and|Thr766|was|{verb}",
    ],
)
def test_pdf_water_bridge_verbs_both_orders_spaced_and_glued(
    egfr: StudioEngine, template: str, verb: str, tier: int,
):
    """Water-bridge claims with stability/formation verbs must verify identically across both partner orders,
    ordinary spaces, and PDF-glued TJ word seams without degrading to partial or losing span offsets."""
    distance = ("", " at 2.78 angstrom", " at 3.80 angstrom", " at 3.3 +/- 0.8 angstrom")[tier]
    expected_verdict = ("confirmed_kind_only", "confirmed", "distance_mismatch", "confirmed_wide_tolerance")[tier]
    parts = (template.format(verb=verb) + distance + ".").split("|")
    n_gaps = len(parts) - 1
    # Cover ordinary spaces, every single glued seam, adjacent double-glued seams, and fully glued text.
    gap_vectors = [
        (" ",) * n_gaps,
        ("|",) * n_gaps,
        *(tuple("|" if j == i else " " for j in range(n_gaps)) for i in range(n_gaps)),
    ]
    for gaps in gap_vectors:
        raw = parts[0] + "".join(g + p for g, p in zip(gaps, parts[1:], strict=True))
        sentence = raw.replace("|", "")
        words = raw.replace("|", ") -120 (")
        pdf = _build_pdf([
            b"BT /F1 8 Tf 1 0 0 1 54 730 Tm (The structure was examined at high resolution.) Tj ET\n"
            + f"BT /F1 7 Tf 1 0 0 1 54 700 Tm [({words})] TJ ET".encode("ascii")
        ])
        res_txt = egfr.analyze_paper_text(sentence)
        res_pdf = egfr.analyze_paper_pdf(pdf)
        assert res_pdf["extraction_status"] == "ok"
        assert res_pdf["claims"] == res_txt["claims"] and res_pdf["summary"] == res_txt["summary"]
        assert egfr.reground_active_paper() == res_pdf
        (card,) = res_pdf["claims"]
        assert card["sentence"] == sentence
        assert card["sentence_class"] == "claim"
        assert card["verdict"] == expected_verdict, (sentence, card["verdict_reason"])
        assert card["claimed_kinds"] == ["WaterBridge"]
        assert card["residue_keys"] == ["Thr766"]
        (span,) = card["inline_spans"]
        assert sentence[span["start"]:span["end"]] == span["raw"] == span["residue_key"] == "Thr766"
        assert card["matched_contacts"] and all(
            m["kind"] == "WaterBridge" and "Thr766" in m["pair_label"] and "AQ4" in m["pair_label"]
            for m in card["matched_contacts"]
        )
        if tier == 1:
            assert card["distance_check"]["measured_a"] == 2.78
            assert card["distance_check"]["water_legs"] == [2.78, 3.1]
        elif tier == 2:
            assert card["distance_check"]["claimed_a"] == 3.8
            assert card["distance_check"]["within_tolerance"] is False


@pytest.mark.parametrize("tier", range(4))
@pytest.mark.parametrize(
    ("template", "expected_class", "expected_verdict"),
    [
        ("Erlotinib|did|not|retain|a|water|bridge|with|Thr766", "negation", "not_checked"),
        ("Erlotinib|failed|to|maintain|a|water|bridge|with|Thr766", "negation", "not_checked"),
        ("Erlotinib|retained|no|water|bridge|with|Thr766", "negation", "not_checked"),
        ("Erlotinib|kept|no|water|bridge|with|Thr766", "negation", "not_checked"),
        ("No|water|bridge|between|erlotinib|and|Thr766|was|maintained", "negation", "not_checked"),
        ("The|water|bridge|between|erlotinib|and|Thr766|is|absent", "negation", "not_checked"),
        ("A|water|bridge|with|Thr766|was|not|retained|by|erlotinib", "negation", "not_checked"),
        ("Thr766|did|not|preserve|a|water|bridge|with|erlotinib", "negation", "not_checked"),
        ("The|inhibitor|did|not|retain|a|water|bridge|with|Thr766", "negation", "not_checked"),
        ("The|inhibitor|failed|to|maintain|a|water|bridge|with|Thr766", "negation", "not_checked"),
        ("The|inhibitor|never|retained|a|water|bridge|with|Thr766", "negation", "not_checked"),
        ("The|inhibitor|has|not|retained|a|water|bridge|with|Thr766", "negation", "not_checked"),
        ("Erlotinib|lost|the|water|bridge|with|Thr766", "negation", "not_checked"),
        ("The|inhibitor|lost|its|water|bridge|with|Thr766", "negation", "not_checked"),
        ("A|water|bridge|with|Thr766|was|lost|by|the|inhibitor", "negation", "not_checked"),
        ("Thr766 retained a water bridge with erlotinib, although the|inhibitor|lacks|a direct bond", "negation", "not_checked"),
        ("In a|prior|structure, erlotinib|retained|a|water|bridge|with|Thr766", "other", "not_checked"),
        ("As|previously|reported, erlotinib|maintained|a|water|bridge|with|Thr766", "other", "not_checked"),
        ("In|the|T790M|mutant, erlotinib|sustained|a|water|bridge|with|Thr766", "other", "not_checked"),
        ("Of|the|T790M|mutant, erlotinib|retained|a|water|bridge|with|Thr766", "other", "not_checked"),
        ("In|the|mutant|complex, erlotinib|retained|a|water|bridge|with|Thr766", "other", "not_checked"),
        ("In|the|apo|form, Thr766|retained|a|water|bridge|with|erlotinib", "other", "not_checked"),
        ("For|the|apo|form, Thr766|retained|a|water|bridge|with|erlotinib", "other", "not_checked"),
        ("In|the|unliganded|state, Thr766|retained|a|water|bridge|with|erlotinib", "other", "not_checked"),
        ("In|another|complex, Thr766|preserved|a|water|bridge|with|erlotinib", "other", "not_checked"),
        # Water-bridge wording on direct-HBond-only Met769 must stay partial (WaterBridge), never confirm as HBond.
        ("Erlotinib|maintained|a|water-mediated|hydrogen|bond|with|Met769", "claim", "partial"),
        ("Met769|retained|a|water|bridge|with|erlotinib", "claim", "partial"),
        # Non-contact ligand clauses must never fabricate a ligand partner across subordinate clauses.
        ("Erlotinib retained a planar conformation where Met769 forms a hydrogen bond", "claim", "partial"),
        ("Erlotinib retained a bound conformation with Met769 forming a hydrogen bond", "claim", "partial"),
        ("Met769 forms a hydrogen bond although erlotinib retains a planar conformation", "claim", "partial"),
        ("The erlotinib bound state retains a water bridge with Thr766", "claim", "partial"),
        ("The erlotinib bound pocket retains a water bridge with Thr766", "claim", "partial"),
        ("The erlotinib bound active site retains a water bridge with Thr766", "claim", "partial"),
        # Water-as-subject, passive water-agent, and water-as-object guards remain intact across glued TJ seams.
        ("Erlotinib|and|Met769|retained|hydrogen bonds with the same water molecule", "claim", "not_checked"),
        ("Erlotinib and Met769 preserved|hydrogen bonds with the same water molecule", "claim", "not_checked"),
        ("Erlotinib and Met769 sustained hydrogen bonds with|the same water molecule", "claim", "not_checked"),
        ("Water W101|retained|a hydrogen bond between erlotinib and Met769", "claim", "not_checked"),
        ("A water molecule|mediated|a hydrogen bond between erlotinib and Met769", "claim", "not_checked"),
        ("A water molecule|bridged|a hydrogen bond between erlotinib and Met769", "claim", "not_checked"),
        ("A hydrogen bond between erlotinib and Met769 was|retained|by|a water molecule", "claim", "not_checked"),
        ("A hydrogen bond between erlotinib and Met769 was|mediated|by|a water molecule", "claim", "not_checked"),
    ],
)
def test_pdf_glued_water_bridge_negated_other_and_direct_bond_controls(
    egfr: StudioEngine, template: str, expected_class: str, expected_verdict: str, tier: int,
):
    value = 2.70 if "Met769" in template else 2.78
    distance = ("", f" at {value} angstrom", " at 3.80 angstrom", " at 3.3 +/- 0.8 angstrom")[tier]
    parts = (template + distance + ".").split("|")
    n_gaps = len(parts) - 1
    gap_vectors = [(" ",) * n_gaps] if n_gaps == 0 else [(" ",) * n_gaps, ("|",) * n_gaps]
    for gaps in gap_vectors:
        raw = parts[0] + "".join(g + p for g, p in zip(gaps, parts[1:], strict=True))
        sentence = raw.replace("|", "")
        words = raw.replace("|", ") -120 (")
        pdf = _build_pdf([
            b"BT /F1 8 Tf 1 0 0 1 54 730 Tm (The structure was examined at high resolution.) Tj ET\n"
            + f"BT /F1 7 Tf 1 0 0 1 54 700 Tm [({words})] TJ ET".encode("ascii")
        ])
        res_pdf = egfr.analyze_paper_pdf(pdf)
        res_txt = egfr.analyze_paper_text(sentence)
        assert res_pdf["extraction_status"] == "ok"
        assert res_pdf["claims"] == res_txt["claims"] and res_pdf["summary"] == res_txt["summary"]
        (card,) = res_pdf["claims"]
        assert card["sentence"] == sentence
        assert card["sentence_class"] == expected_class, (sentence, card["class_evidence"])
        assert card["verdict"] == expected_verdict, (sentence, card["verdict_reason"])
        assert card["distance_check"] is None and card["scope_check"] is None
        if expected_verdict == "not_checked":
            assert not card["matched_contacts"]
            if expected_class != "claim":
                assert not card["claimed_distances"] and not card["claimed_uncertainties"]
        elif "water" in template.lower() and "planar" not in template.lower():
            assert card["claimed_kinds"] == ["WaterBridge"]
        for span in card["inline_spans"]:
            assert sentence[span["start"]:span["end"]] == span["raw"] == span["residue_key"]


@pytest.mark.parametrize(
    "template",
    [
        "A water molecule|mediated|a contact between Lys417 and Asp30 at 2.90 angstrom.",
        "A water molecule|bridged|a salt bridge between Lys417 and Asp30 at 2.90 angstrom.",
        "A hydrogen bond between Asn487 and Tyr83 was|maintained|by|a water molecule at 2.80 angstrom.",
        "Asn487 and Tyr83 retained|hydrogen bonds with the same water molecule at 2.80 angstrom.",
        "Asn487 and Tyr83 retained hydrogen bonds with|the same water molecule at 2.80 angstrom.",
    ],
)
def test_pdf_glued_water_guards_residue_pair_6m0j(tmp_path: Path, template: str):
    """PDF-glued water-subject, passive water-agent, and water-object sentences must never confirm direct PPI contacts."""
    engine = StudioEngine(cache_dir=tmp_path)
    engine.open_structure(str(BENCH / "6M0J.cif"))
    parts = template.split("|")
    for gaps in ((" ",) * (len(parts) - 1), ("|",) * (len(parts) - 1)):
        raw = parts[0] + "".join(g + p for g, p in zip(gaps, parts[1:], strict=True))
        sentence = raw.replace("|", "")
        words = raw.replace("|", ") -120 (")
        pdf = _build_pdf([
            b"BT /F1 8 Tf 1 0 0 1 54 730 Tm (The structure was examined at high resolution.) Tj ET\n"
            + f"BT /F1 7 Tf 1 0 0 1 54 700 Tm [({words})] TJ ET".encode("ascii")
        ])
        res_pdf = engine.analyze_paper_pdf(pdf)
        res_txt = engine.analyze_paper_text(sentence)
        assert res_pdf["extraction_status"] == "ok"
        assert res_pdf["claims"] == res_txt["claims"] and res_pdf["summary"] == res_txt["summary"]
        (card,) = res_pdf["claims"]
        assert card["verdict"] == "not_checked" and not card["matched_contacts"] and card["distance_check"] is None
        for span in card["inline_spans"]:
            assert sentence[span["start"]:span["end"]] == span["raw"] == span["residue_key"]


@pytest.mark.parametrize(
    ("sentence", "expected_kind", "residue"),
    [
        ("Erlotinib forms a hydrogen bond with EGFR Met769 at 2.70 angstrom.", "HBond", "Met769"),
        ("Erlotinib retains a water bridge with EGFR Thr766 at 2.78 angstrom.", "WaterBridge", "Thr766"),
        ("Erlotinib retains a water bridge with human Thr766 at 2.78 angstrom.", "WaterBridge", "Thr766"),
        ("Erlotinib forms a hydrogen bond with the kinase domain residue Met769 at 2.70 angstrom.", "HBond", "Met769"),
        ("Erlotinib forms a hydrogen bond as an acceptor with Met769 at 2.70 angstrom.", "HBond", "Met769"),
        ("Erlotinib bound the kinase and retained a water bridge with Thr766 at 2.78 angstrom.", "WaterBridge", "Thr766"),
    ],
)
def test_pdf_ligand_first_protein_modifiers_and_role_phrases(
    egfr: StudioEngine, sentence: str, expected_kind: str, residue: str,
):
    pdf = _build_pdf([
        b"BT /F1 8 Tf 1 0 0 1 54 730 Tm (The structure was examined at high resolution.) Tj ET\n"
        + f"BT /F1 7 Tf 1 0 0 1 54 700 Tm [({sentence})] TJ ET".encode("ascii")
    ])
    res_txt = egfr.analyze_paper_text(sentence)
    res_pdf = egfr.analyze_paper_pdf(pdf)
    assert res_pdf["extraction_status"] == "ok"
    assert res_pdf["claims"] == res_txt["claims"] and res_pdf["summary"] == res_txt["summary"]
    (card,) = res_pdf["claims"]
    assert card["verdict"] == "confirmed" and card["claimed_kinds"] == [expected_kind]
    assert card["matched_contacts"] and card["matched_contacts"][0]["kind"] == expected_kind
    (span,) = card["inline_spans"]
    assert sentence[span["start"]:span["end"]] == span["raw"] == span["residue_key"] == residue


@pytest.mark.parametrize("tier", range(4))
@pytest.mark.parametrize(
    "template",
    [
        "{contact}{d}, with|water|absent|from|the|adjacent|cavity.",
        "{contact}{d}, with|water|missing|from|the|neighboring|pocket.",
        "{contact}{d}, while|ordered|water|is|absent|in|the|adjacent|cavity.",
        "{contact}{d}, despite|water|being|absent|from|the|adjacent|cavity.",
        "{contact}{d}, despite|water|being|missing|from|the|nearby|cleft.",
        "{contact}{d} (water|missing|from|the|adjacent|groove).",
    ],
)
def test_pdf_glued_adjacent_water_absence_preserves_direct_contact_and_mismatches(
    confirmation_engine: tuple[str, StudioEngine], template: str, tier: int,
):
    """Adjacent-cavity water absence must preserve direct-contact confirmation, kind-only, wide tolerance,
    and true distance mismatches across ordinary spaces and PDF TJ-glued word seams with exact offsets."""
    pdb, engine = confirmation_engine
    if pdb == "1M17":
        contact, keys, kind, value = "Met769 forms a direct hydrogen bond with erlotinib", ["Met769"], "HBond", 2.7
    else:
        contact, keys, kind, value = "Lys417 forms a direct salt bridge with Asp30", ["Lys417", "Asp30"], "SaltBridge", 2.9
    distance = ("", f" at {value} angstrom", " at 3.80 angstrom", f" at {value} +/- 0.7 angstrom")[tier]
    expected_verdict = ("confirmed_kind_only", "confirmed", "distance_mismatch", "confirmed_wide_tolerance")[tier]
    parts = template.format(contact=contact, d=distance).split("|")
    n_gaps = len(parts) - 1
    gap_vectors = [
        (" ",) * n_gaps,
        ("|",) * n_gaps,
        *(tuple("|" if j == i else " " for j in range(n_gaps)) for i in range(n_gaps)),
    ]
    for gaps in gap_vectors:
        raw = parts[0] + "".join(g + p for g, p in zip(gaps, parts[1:], strict=True))
        sentence = raw.replace("|", "")
        words = raw.replace("(", r"\(").replace(")", r"\)").replace("|", ") -120 (")
        pdf = _build_pdf([
            b"BT /F1 8 Tf 1 0 0 1 54 730 Tm (The structure was examined at high resolution.) Tj ET\n"
            + f"BT /F1 7 Tf 1 0 0 1 54 700 Tm [({words})] TJ ET".encode("ascii")
        ])
        res_txt = engine.analyze_paper_text(sentence)
        res_pdf = engine.analyze_paper_pdf(pdf)
        assert res_pdf["extraction_status"] == "ok"
        assert res_pdf["claims"] == res_txt["claims"] and res_pdf["summary"] == res_txt["summary"]
        assert engine.reground_active_paper() == res_pdf
        (card,) = res_pdf["claims"]
        assert card["sentence"] == sentence
        assert card["sentence_class"] == "claim"
        assert card["verdict"] == expected_verdict, (sentence, card["verdict_reason"])
        assert card["claimed_kinds"] == [kind]
        assert card["residue_keys"] == keys
        assert [sentence[s["start"]:s["end"]] for s in card["inline_spans"]] == keys
        assert card["matched_contacts"] and card["matched_contacts"][0]["kind"] == kind
        if tier == 1:
            assert card["claimed_distances"] == [value]
            assert card["distance_check"]["measured_a"] == value and card["distance_check"]["within_tolerance"] is True
        elif tier == 2:
            assert card["claimed_distances"] == [3.8]
            assert card["distance_check"]["claimed_a"] == 3.8 and card["distance_check"]["within_tolerance"] is False
            assert res_pdf["summary"]["claims_mismatch"] == 1


@pytest.mark.parametrize("tier", range(4))
@pytest.mark.parametrize(
    ("template", "expected_class"),
    [
        ("The direct hydrogen bond between Met769 and erlotinib is|absent{d}.", "negation"),
        ("The direct hydrogen bond between Met769 and erlotinib is|missing{d}.", "negation"),
        ("The direct hydrogen bond between Met769 and erlotinib is|absent|from|the|adjacent|cavity{d}.", "negation"),
        ("The water|bridge between Thr766 and erlotinib is|absent{d}.", "negation"),
        ("The water|bridge between Thr766 and erlotinib is|missing|from|the|adjacent|cavity{d}.", "negation"),
        ("The bridging|water between Thr766 and erlotinib is|missing|from|the|adjacent|cavity{d}.", "negation"),
        ("Thr766 forms a water-mediated hydrogen bond with erlotinib{d}, with|water|absent|from|the|adjacent|cavity.", "negation"),
        ("Met769 forms a direct hydrogen bond with erlotinib{d}, with|water|absent|from|the|binding|pocket.", "negation"),
        ("Met769 forms a direct hydrogen bond with erlotinib{d}, with|the|water|absent|from|the|binding|pocket.", "negation"),
        ("Met769 forms a direct hydrogen bond with erlotinib{d}, while|the|water|is|absent|from|the|binding|pocket.", "negation"),
        ("Met769 forms a direct hydrogen bond with erlotinib{d}, while|the|bridging|water|is|missing|from|the|neighboring|pocket.", "negation"),
        ("Met769 forms a direct hydrogen bond with erlotinib{d}, while|the|interfacial|water|is|absent|from|the|adjacent|cavity.", "negation"),
        ("Met769 forms a direct hydrogen bond with erlotinib{d}, while|the|structural|water|is|missing|from|the|adjacent|cavity.", "negation"),
        ("Met769 forms a direct hydrogen bond with erlotinib{d}, while|the|hydrogen|bond|is|absent.", "negation"),
        ("Met769 forms a direct hydrogen bond with erlotinib{d}, with|no|water|in|the|binding|pocket.", "negation"),
        ("Met769 forms a direct hydrogen bond with erlotinib{d}, with|no|water|present|in|the|active|site.", "negation"),
        ("Met769 forms a direct hydrogen bond with erlotinib{d}, with|no|water|molecules|in|the|binding|pocket.", "negation"),
        ("Met769 forms a direct hydrogen bond with erlotinib{d}, with|no|waters|in|the|binding|pocket.", "negation"),
        ("Met769 forms a direct hydrogen bond with erlotinib{d}, with|no|solvent|in|the|binding|pocket.", "negation"),
        ("Met769 forms a direct hydrogen bond with erlotinib{d}, while|there|is|no|water|molecule|in|the|binding|pocket.", "negation"),
        ("Met769 forms a direct hydrogen bond with erlotinib{d}, while|there|are|no|waters|in|the|binding|pocket.", "negation"),
        ("Met769 forms a direct hydrogen bond with erlotinib{d}, despite|the|absence|of|water|in|the|binding|pocket.", "negation"),
        ("Met769 forms a direct hydrogen bond with erlotinib{d}, despite|the|lack|of|water|in|the|binding|pocket.", "negation"),
        ("Met769 forms a direct hydrogen bond with erlotinib{d}, with|a|lack|of|water|in|the|binding|pocket.", "negation"),
        ("Met769 forms a direct hydrogen bond with erlotinib{d}, while|the|binding|pocket|is|devoid|of|water.", "negation"),
        ("Met769 forms a direct hydrogen bond with erlotinib{d}, while|the|binding|pocket|lacks|ordered|water.", "negation"),
        ("Met769 forms a direct hydrogen bond with erlotinib{d}, while|the|binding|pocket|lacks|any|water.", "negation"),
        ("Met769 forms a direct hydrogen bond with erlotinib{d}, while HOH43|is|absent|from|the|adjacent|cavity.", "negation"),
        ("Met769 forms a direct hydrogen bond with erlotinib{d}, while W101|is|missing|from|the|adjacent|cavity.", "negation"),
        ("Met769 forms a direct hydrogen bond with erlotinib{d}, with|water|absent|from|binding|pocket.", "negation"),
        ("Met769 forms a direct hydrogen bond with erlotinib{d}, with|ordered|water|absent|from|the|active|site.", "negation"),
        ("Met769 forms a solvent-mediated hydrogen bond with erlotinib{d}, with|water|absent|from|the|adjacent|cavity.", "negation"),
        ("Met769 forms a hydrogen bond with erlotinib bridged by a nearby water molecule{d}, with|water|absent|from|the|adjacent|cavity.", "negation"),
        ("Met769 forms a hydrogen bond with erlotinib bridged by two water molecules{d}, with|water|absent|from|the|adjacent|cavity.", "negation"),
        ("Met769 forms a hydrogen bond with erlotinib via a network of water molecules{d}, with|water|absent|from|the|adjacent|cavity.", "negation"),
        ("Met769 forms a hydrogen bond with erlotinib via a buried water molecule{d}, with|water|absent|from|the|adjacent|cavity.", "negation"),
        ("Met769 forms a hydrogen bond with erlotinib via HOH43{d}, with|water|absent|from|the|adjacent|cavity.", "negation"),
        ("Met769 forms a hydrogen bond with erlotinib that is|mediated|by|water{d}, with|water|absent|from|the|adjacent|cavity.", "negation"),
        ("The hydrogen bond between Met769 and erlotinib{d}, and|water|are|absent|from|the|adjacent|cavity.", "negation"),
        ("The hydrogen bond linking Met769 and erlotinib{d}, and|water|are|absent|from|the|adjacent|cavity.", "negation"),
        ("Met769 forms a direct hydrogen bond with erlotinib{d}, and|water|is|absent|from|the|binding|pocket.", "negation"),
        ("The direct hydrogen bond that Met769 forms with erlotinib{d}, and ordered waters are|absent|from|the|adjacent|cavity.", "negation"),
        ("Met769 does|not form a direct hydrogen bond with erlotinib{d}, with|water|absent|from|the|adjacent|cavity.", "negation"),
        ("In|the|T790M|mutant, Met769 forms a direct hydrogen bond with erlotinib{d}, with|water|absent|from|the|adjacent|cavity.", "other"),
        ("As|previously|reported, Met769 forms a direct hydrogen bond with erlotinib{d}, with|water|absent|from|the|adjacent|cavity.", "other"),
        ("In|the|apo|form, Met769 forms a direct hydrogen bond with erlotinib{d}, with|water|absent|from|the|adjacent|cavity.", "other"),
    ],
)
def test_pdf_glued_adjacent_water_absence_adversarial_controls(
    egfr: StudioEngine, template: str, expected_class: str, tier: int,
):
    value = 2.70 if "Met769" in template else 2.78
    distance = ("", f" at {value} angstrom", " at 3.80 angstrom", f" at {value} +/- 0.7 angstrom")[tier]
    parts = template.format(d=distance).split("|")
    n_gaps = len(parts) - 1
    for gaps in ((" ",) * n_gaps, ("|",) * n_gaps):
        raw = parts[0] + "".join(g + p for g, p in zip(gaps, parts[1:], strict=True))
        sentence = raw.replace("|", "")
        words = raw.replace("|", ") -120 (")
        pdf = _build_pdf([
            b"BT /F1 8 Tf 1 0 0 1 54 730 Tm (The structure was examined at high resolution.) Tj ET\n"
            + f"BT /F1 7 Tf 1 0 0 1 54 700 Tm [({words})] TJ ET".encode("ascii")
        ])
        res_pdf = egfr.analyze_paper_pdf(pdf)
        res_txt = egfr.analyze_paper_text(sentence)
        assert res_pdf["extraction_status"] == "ok"
        assert res_pdf["claims"] == res_txt["claims"] and res_pdf["summary"] == res_txt["summary"]
        (card,) = res_pdf["claims"]
        assert card["sentence"] == sentence
        assert card["sentence_class"] == expected_class, (sentence, card["class_evidence"])
        assert card["verdict"] == "not_checked", (sentence, card["verdict_reason"])
        assert not card["matched_contacts"] and card["distance_check"] is None and card["scope_check"] is None
        assert not card["claimed_distances"] and not card["claimed_uncertainties"]
        for span in card["inline_spans"]:
            assert sentence[span["start"]:span["end"]] == span["raw"] == span["residue_key"]


@pytest.mark.parametrize(
    ("template", "expected_verdict"),
    [
        ("Met769 and erlotinib form a direct hydrogen bond (2.70 angstrom) with|water|absent|from|the|adjacent|cavity.", "confirmed"),
        ("Met769 forms a direct hydrogen bond with erlotinib via O1 at 2.70 angstrom, with|water|absent|from|the|adjacent|cavity.", "confirmed"),
        ("Met769 and erlotinib each form a direct hydrogen bond (2.70 angstrom) with|water|absent|from|the|adjacent|cavity.", "not_checked"),
        ("Met769 and erlotinib form hydrogen bonds (2.70 angstrom) with|water|absent|from|the|adjacent|cavity.", "not_checked"),
        ("Met769 and erlotinib form contacts (2.70 angstrom) with|water|absent|from|the|adjacent|cavity.", "not_checked"),
        ("Met769 and erlotinib form polar interactions (2.70 angstrom) with|water|absent|from|the|adjacent|cavity.", "not_checked"),
    ],
)
def test_pdf_glued_adjacent_water_absence_pair_guards_and_via_ligand_oxygen(
    egfr: StudioEngine, template: str, expected_verdict: str,
):
    """Pair-subject each/plural guards must hold identically across spaced and PDF-glued withwater seams,
    while singular direct bonds and ligand-atom via O1 remain confirmed."""
    parts = template.split("|")
    n_gaps = len(parts) - 1
    for gaps in ((" ",) * n_gaps, ("|",) * n_gaps):
        raw = parts[0] + "".join(g + p for g, p in zip(gaps, parts[1:], strict=True))
        sentence = raw.replace("|", "")
        words = raw.replace("(", r"\(").replace(")", r"\)").replace("|", ") -120 (")
        pdf = _build_pdf([
            b"BT /F1 8 Tf 1 0 0 1 54 730 Tm (The structure was examined at high resolution.) Tj ET\n"
            + f"BT /F1 7 Tf 1 0 0 1 54 700 Tm [({words})] TJ ET".encode("ascii")
        ])
        res_pdf = egfr.analyze_paper_pdf(pdf)
        res_txt = egfr.analyze_paper_text(sentence)
        assert res_pdf["extraction_status"] == "ok"
        assert res_pdf["claims"] == res_txt["claims"] and res_pdf["summary"] == res_txt["summary"]
        (card,) = res_pdf["claims"]
        assert card["sentence"] == sentence and card["verdict"] == expected_verdict, (sentence, card["verdict_reason"])
        if expected_verdict == "not_checked":
            assert not card["matched_contacts"] and card["distance_check"] is None
        else:
            assert card["matched_contacts"] and card["matched_contacts"][0]["kind"] == "HBond"
        for span in card["inline_spans"]:
            assert sentence[span["start"]:span["end"]] == span["raw"] == span["residue_key"]
