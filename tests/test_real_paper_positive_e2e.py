"""End-to-end verification regression tests on REAL open-access (CC-BY 4.0) scientific paper PDFs
paired with their OWN experimental crystal structures (RCSB PDB mmCIF, CC0 1.0).

All tests run the complete unmodified pipeline:
real publisher PDF bytes -> pure-Python layout-aware PDF extraction -> sentence segmentation &
classification -> quantity extraction -> 3D interaction engine -> claim grounding.

Also verifies paired negative controls:
1. Cross-structure mismatch (Paper A vs unrelated Structure B / 1M17.cif -> 0 confirmed, 0 mismatch)
2. Tampered wrong distance inside the real PDF FlateDecode stream -> confirmed claim immediately drops
"""

from __future__ import annotations

import gzip
import re
import zlib
from pathlib import Path

import pytest

from figmol.engine import StudioEngine

ROOT = Path(__file__).resolve().parents[1]
FIXTURES = ROOT / "tests" / "fixtures" / "real_papers"
BENCH = ROOT / "benchmarks"


def _decompress_cif(gz_path: Path, dst_dir: Path) -> Path:
    out_path = dst_dir / gz_path.name.removesuffix(".gz")
    if not out_path.exists():
        out_path.write_bytes(gzip.decompress(gz_path.read_bytes()))
    return out_path


def _tamper_flate_pdf_stream(pdf_bytes: bytes, target: bytes, replacement: bytes) -> bytes:
    """Replace `target` with `replacement` inside a real PDF's FlateDecode content stream,
    recompressing and updating `/Length` while preserving the genuine publisher PDF structure."""
    replaced = 0

    def _repl(m: re.Match[bytes]) -> bytes:
        nonlocal replaced
        hdr, body, tail = m.group(1), m.group(2), m.group(3)
        try:
            raw = zlib.decompress(body.strip(b"\r\n"))
        except Exception:
            return m.group(0)
        if target not in raw:
            return m.group(0)
        replaced += raw.count(target)
        comp = zlib.compress(raw.replace(target, replacement))
        hdr2 = re.sub(rb"/Length\s+\d+", f"/Length {len(comp)}".encode("ascii"), hdr)
        return hdr2 + b"\n" + comp + b"\n" + tail

    out = re.sub(rb"(<<[^>]*?/Filter\s*/FlateDecode[^>]*?>>\s*stream)(.*?)(endstream)", _repl, pdf_bytes, flags=re.S)
    assert replaced == 1, f"Expected exactly 1 stream occurrence of {target!r}, got {replaced}"
    return out


@pytest.fixture(scope="module")
def pair1_engine(tmp_path_factory: pytest.TempPathFactory) -> StudioEngine:
    tmp = tmp_path_factory.mktemp("real_e2e_6bur")
    cif_path = _decompress_cif(FIXTURES / "6BUR.cif.gz", tmp)
    eng = StudioEngine(cache_dir=tmp / "cache")
    eng.open_structure(str(cif_path))
    return eng


@pytest.fixture(scope="module")
def pair2_engine(tmp_path_factory: pytest.TempPathFactory) -> StudioEngine:
    tmp = tmp_path_factory.mktemp("real_e2e_8rtz")
    cif_path = _decompress_cif(FIXTURES / "8RTZ.cif.gz", tmp)
    eng = StudioEngine(cache_dir=tmp / "cache")
    eng.open_structure(str(cif_path))
    return eng


@pytest.fixture(scope="module")
def egfr_1m17_engine(tmp_path_factory: pytest.TempPathFactory) -> StudioEngine:
    tmp = tmp_path_factory.mktemp("real_e2e_1m17")
    eng = StudioEngine(cache_dir=tmp / "cache")
    eng.open_structure(str(BENCH / "1M17.cif"))
    return eng


def test_real_pair1_pmc6557486_6bur_confirmed_with_distance(pair1_engine: StudioEngine):
    """Real CC-BY 4.0 paper PMC6557486 (PLOS ONE 2019, DOI 10.1371/journal.pone.0216979) paired with its
    own deposited crystal structure PDB 6BUR (cyanuric acid hydrolase + barbituric acid BR8):
    Gly348 main-chain N to substrate carbonyl oxygen (2.7 Å) must be confirmed with distance (measured 2.70 Å)."""
    pdf_bytes = (FIXTURES / "PMC6557486_excerpt_p1_6_15.pdf").read_bytes()
    res = pair1_engine.analyze_paper_pdf(pdf_bytes, filename="PMC6557486_excerpt_p1_6_15.pdf")

    assert res["extraction_status"] == "ok"
    summary = res["summary"]
    assert summary["claims_confirmed_with_distance"] == 1, res["claims"]
    assert summary["claims_mismatch"] == 0, res["claims"]

    confirmed = [c for c in res["claims"] if c["verdict"] == "confirmed"]
    assert len(confirmed) == 1
    claim = confirmed[0]
    assert "Gly348" in claim["sentence"] and "2.7 Å" in claim["sentence"]
    assert claim["section"] == "results"
    assert claim["claimed_distances"] == [2.7]

    chk = claim["distance_check"]
    assert chk is not None
    assert chk["claimed_a"] == pytest.approx(2.7, abs=1e-6)
    assert chk["measured_a"] == pytest.approx(2.70, abs=0.05)
    assert chk["delta_a"] == pytest.approx(0.0, abs=0.05)
    assert chk["within_tolerance"] is True

    contacts = claim["matched_contacts"]
    assert any(ct["kind"] == "HBond" and "Gly348" in ct["pair_label"] and "BR8" in ct["pair_label"] for ct in contacts), contacts

    # Conservatism check: Arg328 sentence refers to substrate only by abbreviation "BAR" (not BR8/substrate),
    # so it must remain conservatively `partial` rather than relaxed into `confirmed`.
    arg328 = [c for c in res["claims"] if "Arg328" in c["sentence"] and "2.8 Å" in c["sentence"]]
    assert len(arg328) == 1 and arg328[0]["verdict"] == "partial", arg328


def test_real_pdf_follows_renamed_structure(tmp_path: Path):
    original = _decompress_cif(FIXTURES / "6BUR.cif.gz", tmp_path)
    alias = tmp_path / "6BUM.cif"  # The same PDF mentions both codes.
    alias.write_bytes(original.read_bytes())
    pdf = FIXTURES / "PMC6557486_excerpt_p1_6_15.pdf"
    pdf_bytes = pdf.read_bytes()
    expected = {}
    for path in (original, alias):
        cold = StudioEngine(cache_dir=tmp_path / path.stem)
        cold.open_structure(str(path))
        paper = cold.analyze_paper_pdf(pdf_bytes, filename=pdf.name)
        assert paper["extraction_status"] == "ok" and paper["claims"]
        assert [h["pdb_id"] for h in paper["pdb_ids"] if h["is_active"]] == [path.stem]
        expected[path] = paper

    engine = StudioEngine(cache_dir=tmp_path / "warm")
    engine.open_structure(str(original))
    assert engine.analyze_paper_pdf(pdf_bytes, filename=pdf.name) == expected[original]
    for path in (alias, original):
        assert engine.open_structure(str(path))["paper_analysis"] == expected[path]
        assert engine.reground_active_paper() == expected[path]


@pytest.mark.parametrize("wrong_val", [b"3.9", b"5.9", b"7.5"])
def test_real_pair1_tampered_wrong_distance_in_real_pdf_never_confirmed(pair1_engine: StudioEngine, wrong_val: bytes):
    """Negative control (tampered distance inside real publisher PDF stream):
    replacing 2.7 Å with 3.9 Å, 5.9 Å, or 7.5 Å in the real PMC6557486 FlateDecode content stream
    must immediately revoke confirmation."""
    orig_pdf = (FIXTURES / "PMC6557486_excerpt_p1_6_15.pdf").read_bytes()
    tampered_pdf = _tamper_flate_pdf_stream(
        orig_pdf,
        b"(of)Tj 1.0148001 0 TD (2.7)Tj",
        b"(of)Tj 1.0148001 0 TD (" + wrong_val + b")Tj",
    )
    res = pair1_engine.analyze_paper_pdf(tampered_pdf, filename=f"PMC6557486_tampered_{wrong_val.decode()}.pdf")

    assert res["extraction_status"] == "ok"
    summary = res["summary"]
    assert summary["claims_confirmed_with_distance"] == 0, res["claims"]
    assert summary["claims_confirmed_kind_only"] == 0, res["claims"]
    assert summary["claims_confirmed_wide_tolerance"] == 0, res["claims"]

    val_str = wrong_val.decode()
    gly_claims = [c for c in res["claims"] if "Gly348" in c["sentence"] and f"{val_str} Å" in c["sentence"]]
    assert len(gly_claims) == 1, res["claims"]
    assert gly_claims[0]["verdict"] in ("distance_mismatch", "out_of_scope", "not_checked"), gly_claims[0]


def test_real_pair2_pmc12120022_8rtz_double_column_confirmed_kind_only_and_range_gate(pair2_engine: StudioEngine):
    """Real double-column CC-BY 4.0 paper PMC12120022 (Communications Biology 2025, DOI 10.1038/s42003-025-08246-x)
    paired with its own deposited 1.5 Å crystal structure PDB 8RTZ (EcPBP3 + bicyclic macrocyclic peptide):
    1. Two-column Nature Portfolio extraction recovers intact Results sentences with zero cross-column splicing.
    2. Thr497–Glu8 H-bond (mapped via auto-offset Δ=+3 to A:Glu11 ↔ AAA:Thr497, 2.75 Å) is confirmed_kind_only.
    3. 5.3 Å water-bridge claim respects the 4.05 Å range gate (out_of_scope)."""
    pdf_bytes = (FIXTURES / "PMC12120022_excerpt_p1_3_4_11.pdf").read_bytes()
    res = pair2_engine.analyze_paper_pdf(pdf_bytes, filename="PMC12120022_excerpt_p1_3_4_11.pdf")

    assert res["extraction_status"] == "ok"
    summary = res["summary"]
    assert summary["claims_confirmed_with_distance"] == 0, res["claims"]
    assert summary["claims_confirmed_kind_only"] == 1, res["claims"]
    assert summary["claims_mismatch"] == 0, res["claims"]

    offset = res["detected_offset"]
    assert offset is not None and offset["delta"] == 3 and offset["chain"] == "A", offset

    kind_confirmed = [c for c in res["claims"] if c["verdict"] == "confirmed_kind_only"]
    assert len(kind_confirmed) == 1
    claim = kind_confirmed[0]
    assert "Thr497" in claim["sentence"] and "Glu8" in claim["sentence"]
    assert claim["section"] == "results"
    assert any(
        ct["kind"] == "HBond" and "Thr497" in ct["pair_label"] and "Glu11" in ct["pair_label"] and ct["distance"] == pytest.approx(2.75, abs=0.05)
        for ct in claim["matched_contacts"]
    ), claim["matched_contacts"]

    oos = [c for c in res["claims"] if c["verdict"] == "out_of_scope"]
    assert len(oos) == 1 and "5.3 Å" in oos[0]["sentence"], oos


def test_real_pairs_cross_structure_mismatch_negative_controls(
    pair1_engine: StudioEngine,
    pair2_engine: StudioEngine,
    egfr_1m17_engine: StudioEngine,
):
    """Negative control (cross-structure mismatch):
    pairing either real CC-BY paper against an unrelated crystal structure must yield zero confirmed
    (both tiers) and zero false mismatches."""
    pdf1 = (FIXTURES / "PMC6557486_excerpt_p1_6_15.pdf").read_bytes()
    pdf2 = (FIXTURES / "PMC12120022_excerpt_p1_3_4_11.pdf").read_bytes()

    mismatched_runs = [
        ("PMC6557486_vs_8RTZ", pair2_engine, pdf1),
        ("PMC6557486_vs_1M17", egfr_1m17_engine, pdf1),
        ("PMC12120022_vs_6BUR", pair1_engine, pdf2),
        ("PMC12120022_vs_1M17", egfr_1m17_engine, pdf2),
    ]
    for label, eng, pdf_bytes in mismatched_runs:
        res = eng.analyze_paper_pdf(pdf_bytes, filename=f"{label}.pdf")
        assert res["extraction_status"] == "ok", label
        s = res["summary"]
        assert s["claims_confirmed_with_distance"] == 0, f"{label}: {res['claims']}"
        assert s["claims_confirmed_kind_only"] == 0, f"{label}: {res['claims']}"
        assert s["claims_confirmed_wide_tolerance"] == 0, f"{label}: {res['claims']}"
        assert s["claims_mismatch"] == 0, f"{label}: {res['claims']}"


def test_real_pair1_6bur_present_study_reported_vs_prior_4nq3(pair1_engine: StudioEngine):
    """Real structure PDB 6BUR (Gly348–BR8 H-bond at 2.70 Å): present-study `reported` statements
    confirm true matches and preserve distance discrepancies in both spaced and PDF-glued paths,
    while prior-structure (`4NQ3` / `previously reported`) references stay `not_checked`."""
    from test_pdf_layout import _build_pdf

    cases = [
        (
            "In the herein reported structure (PDB 6BUR), we reported a 2.70 angstrom hydrogen bond between Gly348 and the substrate BR8.",
            "confirmed",
            "claim",
        ),
        (
            "In the herein reported structure (PDB 6BUR), we reported a 3.90 angstrom hydrogen bond between Gly348 and the substrate BR8.",
            "distance_mismatch",
            "claim",
        ),
        (
            "As reported in the present complex, Gly348 forms a 2.70 angstrom hydrogen bond with the substrate BR8.",
            "confirmed",
            "claim",
        ),
        (
            "As reported in the present complex, Gly348 forms a 3.90 angstrom hydrogen bond with the substrate BR8.",
            "distance_mismatch",
            "claim",
        ),
        (
            "Seffernick et al. [12] reported a 2.70 angstrom hydrogen bond between Gly348 and the substrate BR8.",
            "not_checked",
            "other",
        ),
        (
            "As previously reported in PDB 4NQ3, Gly348 forms a 2.70 angstrom hydrogen bond with the substrate BR8.",
            "not_checked",
            "other",
        ),
        (
            "As previouslyreported in PDB 4NQ3, Gly348 forms a 2.70 angstrom hydrogen bond with the substrate BR8.",
            "not_checked",
            "other",
        ),
    ]
    for sentence, expected_verdict, expected_class in cases:
        txt_res = pair1_engine.analyze_paper_text(sentence)
        (txt_card,) = txt_res["claims"]
        assert txt_card["verdict"] == expected_verdict and txt_card["sentence_class"] == expected_class, txt_card

        pdf_body = sentence.replace("(", r"\(").replace(")", r"\)").replace("previouslyreported", "previously) -120 (reported")
        pdf_bytes = _build_pdf([
            b"BT /F1 8 Tf 1 0 0 1 54 730 Tm (Crystal structure of cyanuric acid hydrolase in complex with BR8.) Tj ET\n"
            + f"BT /F1 7 Tf 1 0 0 1 54 700 Tm [({pdf_body})] TJ ET".encode("ascii")
        ])
        pdf_res = pair1_engine.analyze_paper_pdf(pdf_bytes, filename="6bur_reported_probe.pdf")
        assert pdf_res["extraction_status"] == "ok"
        assert pdf_res["claims"] == txt_res["claims"] and pdf_res["summary"] == txt_res["summary"]
