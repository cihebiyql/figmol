"""Mentioning a contact in a figure or investigation does not establish it."""

import re
from pathlib import Path

import pytest

from figmol.engine import StudioEngine
from figmol.science.paper_claims import Entity, classify_sentence, segment_pages
from figmol.science.paper_companion import extract_pdf_text
from test_pdf_layout import _build_pdf

BENCH = Path(__file__).resolve().parents[1] / "benchmarks"
TIERS = [
    ("", "confirmed_kind_only"),
    (" at 2.7 angstrom", "confirmed"),
    (" at 3.3 +/- 0.8 angstrom", "confirmed_wide_tolerance"),
    (" at 3.8 angstrom", "distance_mismatch"),
]


@pytest.fixture(scope="module")
def egfr(tmp_path_factory: pytest.TempPathFactory) -> StudioEngine:
    engine = StudioEngine(cache_dir=tmp_path_factory.mktemp("purpose"))
    engine.open_structure(str(BENCH / "1M17.cif"))
    return engine


def _check(engine: StudioEngine, sentence: str, expected: str, keys: tuple[str, ...] = ("Met769",)):
    result = engine.analyze_paper_text(sentence)
    (card,) = result["claims"]
    assert card["sentence"] == sentence and card["page"] == 1
    assert card["residue_keys"] == list(keys)
    assert [s["raw"] for s in card["inline_spans"]] == list(keys)
    for span in card["inline_spans"]:
        assert sentence[span["start"]:span["end"]] == span["raw"] == span["residue_key"]
    assert card["verdict"] == expected
    summary = result["summary"]
    assert summary["claims_total"] == 1 and not summary["claims_beyond_limit"]
    for key, counted in (
        ("confirmed_rate", expected == "confirmed"),
        ("confirmed_rate_including_kind_only", expected in ("confirmed", "confirmed_kind_only")),
    ):
        assert summary[key] == {"n": int(counted), "of": 1, "rate": float(counted)}
    if expected == "not_checked":
        assert card["sentence_class"] == "other" and summary["claims_not_checked"] == 1
        assert not card["claimed_distances"] and not card["claimed_uncertainties"] and not card["matched_contacts"]
        assert card["distance_check"] is None and card["scope_check"] is None
    else:
        pair = "A:AQ4999 ↔ A:Met769" if len(keys) == 1 else "E:Lys417 ↔ A:Asp30"
        assert {c["pair_label"] for c in card["matched_contacts"]} == {pair}
        if expected == "confirmed_kind_only":
            assert not card["claimed_distances"] and card["distance_check"] is None
        else:
            assert card["distance_check"]["within_tolerance"] == (expected != "distance_mismatch")
    return result


@pytest.mark.parametrize("suffix", [s for s, _ in TIERS])
@pytest.mark.parametrize("template", [
    "Met769 and AQ4 are shown in the hydrogen bond diagram",
    "The hydrogen-bond diagram shows AQ4 and Met769",
    "The hydrogen bond interaction diagram shows Met769 and AQ4",
    "Met769 and AQ4 were analyzed for hydrogen bonding",
    "Met769 and AQ4 were analyzed for direct hydrogen bonding",
    "Met769 and AQ4 were analyzed for hydrogen bonding interactions",
    "Met769 and AQ4 were analyzed for the presence of a hydrogen bond",
    "AQ4 and Met769 were analysed for hydrogen bonding",
    "We analyzed Met769 and AQ4 for hydrogen bonding",
    "Hydrogen bonding between Met769 and AQ4 was examined",
    "We examined the evidence that Met769 forms a hydrogen bond with erlotinib",
    "We examined the available evidence that Met769 forms a hydrogen bond with AQ4",
    "We examined NMR evidence that Met769 forms a hydrogen bond with AQ4",
    "We reviewed the evidence that Met769 interacts with AQ4 via a hydrogen bond",
    "We assessed the evidence for a hydrogen bond between AQ4 and Met769",
    "Evidence that AQ4 forms a hydrogen bond with Met769 was examined",
    "We examined the evidence that Met769 forms a hydrogen bond with AQ4 and found it unconvincing",
    "We examined the evidence that Met769 forms a hydrogen bond with AQ4 and found it to be an artifact",
])
def test_investigation_without_a_finding(egfr: StudioEngine, template: str, suffix: str):
    _check(egfr, template + suffix + ".", "not_checked")


@pytest.mark.parametrize(("suffix", "expected"), TIERS)
@pytest.mark.parametrize("template", [
    "As shown in the hydrogen bond diagram, Met769 forms a hydrogen bond with AQ4",
    "AQ4 forms a hydrogen bond with Met769, as shown in the hydrogen bond diagram",
    "The diagram shows a hydrogen bond between Met769 and AQ4",
    "Met769 and AQ4 were analyzed for hydrogen bonding and found to form a hydrogen bond",
    "We analyzed the structure and found a hydrogen bond between Met769 and AQ4",
    "We examined the structure and found evidence for a hydrogen bond between Met769 and AQ4",
    "We examined the evidence and confirmed that Met769 forms a hydrogen bond with AQ4",
    "We examined the evidence that Met769 forms a hydrogen bond with AQ4 and confirmed it",
    "Met769 and AQ4 were analyzed for hydrogen bonding and a hydrogen bond was observed",
    "We analyzed Met769 and AQ4 for hydrogen bonding and found it",
    "Met769 and AQ4 were analyzed for hydrogen bonding and it was observed",
    "Hydrogen bonding between Met769 and AQ4 was analyzed and confirmed",
    "Met769 forms a hydrogen bond with AQ4 when the structure was examined",
    "A hydrogen bond between Met769 and AQ4 was observed when the structure was analyzed",
    "Met769 forms a hydrogen bond with AQ4 and its geometry was analyzed",
])
def test_an_explicit_finding_is_still_checked(egfr: StudioEngine, template: str, suffix: str, expected: str):
    _check(egfr, template + suffix + ".", expected)


@pytest.mark.parametrize("gap", [120, 125])
@pytest.mark.parametrize(("template", "finding"), [
    ("Met769 and AQ4 are shown|in the hydrogen bond|diagram", False),
    ("Met769 and AQ4 were|analyzed for hydrogen bonding", False),
    ("Met769 and AQ4 were analyzed|for|hydrogen bonding", False),
    ("We examined|the evidence|that|Met769 forms a hydrogen bond with erlotinib", False),
    ("Evidence that|Met769 forms a hydrogen bond with AQ4|was examined", False),
    ("We found evidence|that|Met769 forms a hydrogen bond with erlotinib", True),
])
@pytest.mark.parametrize(("suffix", "tier"), TIERS)
def test_pdf_spacing_preserves_the_assertion_and_residue(
    egfr: StudioEngine, template: str, finding: bool, gap: int, suffix: str, tier: str,
):
    body = template.replace("|", f") -{gap} (") + suffix + "."
    pdf = _build_pdf([
        b"BT /F1 9 Tf 40 716 Td (We studied the inhibitor in the crystal structure.) Tj ET\n"
        + f"BT /F1 9 Tf 40 700 Td [({body})] TJ ET".encode("ascii")
    ])
    sentence = template.replace("|", "" if gap == 120 else " ") + suffix + "."
    extracted = extract_pdf_text(pdf)
    assert extracted.status == "ok" and sentence in extracted.pages[0]
    pasted = _check(egfr, sentence, tier if finding else "not_checked")
    paper = egfr.analyze_paper_pdf(pdf)
    assert paper["claims"] == pasted["claims"] and paper["summary"] == pasted["summary"]
    assert egfr.reground_active_paper() == paper


@pytest.mark.parametrize(("suffix", "tier"), TIERS)
def test_salt_bridge_inquiry_and_result(tmp_path: Path, suffix: str, tier: str):
    engine = StudioEngine(cache_dir=tmp_path)
    engine.open_structure(str(BENCH / "6M0J.cif"))
    suffix = suffix.replace("2.7", "2.9")
    for subject in ("Lys417 and Asp30", "Asp30 and Lys417"):
        keys = tuple(subject.split(" and "))
        _check(engine, f"{subject} are shown in the salt bridge diagram{suffix}.", "not_checked", keys)
        _check(engine, f"{subject} were analyzed for salt bridges{suffix}.", "not_checked", keys)
        _check(engine, f"The diagram shows a salt bridge between {subject}{suffix}.", tier, keys)


@pytest.mark.parametrize(("suffix", "tier"), TIERS)
@pytest.mark.parametrize("template", [
    "Hydrogen bonding between Met769 and AQ4 was analyzed and was confirmed{}",
    "We examined the evidence that Met769 forms a hydrogen bond with AQ4 and we observed a hydrogen bond between them{}",
    "We analyzed Met769 and AQ4 for hydrogen bonding and observed it{}, as shown in the hydrogen bond diagram",
    "We analyzed Met769 and AQ4 for hydrogen bonding and we observed it{}",
    "We examined the evidence thatMet769 forms a hydrogen bond with erlotinib and confirmed its presence{}",
    "We examined the evidence that Met769 forms a hydrogen bond with AQ4 and a hydrogen bond was observed{}",
    "We examined the evidence that Met769 forms a hydrogen bond with AQ4 and a direct hydrogen bond between them was observed{}",
    "We examined the evidence that Met769 forms a hydrogen bond with AQ4 and we also observed a hydrogen bond{}",
    "We examined the evidence that Met769 forms a hydrogen bond with AQ4 and confirmed it experimentally{}",
    "We analyzed Met769 and AQ4 for hydrogen bonding and observed it directly{}",
    "As shown in the hydrogen bond diagram, we analyzed Met769 and AQ4 for hydrogen bonding and observed it{}",
    "We analyzed Met769 and AQ4 for hydrogen bonding and observed it{}, as shown in the diagram",
    "We analyzed Met769 and AQ4 for hydrogen bonding and we observed it{}, as shown in the diagram of the hydrogen bonds",
    "We examined the existing evidence that Met769 forms a hydrogen bond with AQ4 and we confirmed its presence{}",
    "We analyzed Met769 and AQ4 for any hydrogen bonding and it was found{}",
    "The diagram of the hydrogen bonds shows a hydrogen bond between Met769 and AQ4{}",
])
def test_reported_outcome_survives_an_inquiry(egfr: StudioEngine, template: str, suffix: str, tier: str):
    sentence = template.format(suffix) + "."
    result = _check(egfr, sentence, tier)
    (card,) = result["claims"]
    assert result["summary"]["claims_mismatch"] == int(tier == "distance_mismatch")
    assert card["matched_contacts"][0]["id"] == "hb_7"
    if suffix:
        assert card["claimed_distances"] == [float(suffix.split()[1])]
        assert card["claimed_uncertainties"] == [0.8 if "+/-" in suffix else None]
        assert card["distance_check"]["measured_a"] == 2.7
    if "thatMet769" in sentence:
        body = sentence.replace("thatMet769", "that) -120 (Met769")
        pdf = _build_pdf([f"BT /F1 8 Tf 40 700 Td [({body})] TJ ET".encode("ascii")])
        paper = egfr.analyze_paper_pdf(pdf)
        assert paper["extraction_status"] == "ok" and paper["claims"] == result["claims"]
        assert paper["summary"] == result["summary"] and paper == egfr.reground_active_paper()


@pytest.mark.parametrize(("suffix", "tier"), TIERS)
def test_repeated_subject_reports_salt_bridge(tmp_path: Path, suffix: str, tier: str):
    engine = StudioEngine(cache_dir=tmp_path)
    engine.open_structure(str(BENCH / "6M0J.cif"))
    suffix = suffix.replace("2.7", "2.9")
    text = f"Lys417 and Asp30 were analyzed for a salt bridge and we observed it{suffix}."
    result = _check(engine, text, tier, ("Lys417", "Asp30"))
    (card,) = result["claims"]
    assert result["summary"]["claims_mismatch"] == int(tier == "distance_mismatch")
    assert card["matched_contacts"][0]["id"] == "sb_1"
    if suffix:
        assert card["claimed_distances"] == [float(suffix.split()[1])]
        assert card["claimed_uncertainties"] == [0.8 if "+/-" in suffix else None]
        assert card["distance_check"]["measured_a"] == 2.9


@pytest.mark.parametrize("suffix", [s for s, _ in TIERS])
@pytest.mark.parametrize("template", [
    "Met769 and AQ4 are shown in the diagram of the hydrogen bonds",
    "We examined the existing evidence that Met769 forms a hydrogen bond with AQ4",
    "We analyzed Met769 and AQ4 for any hydrogen bonding",
    "We examined all evidence that Met769 forms a hydrogen bond with AQ4",
    "The hydrogen bond diagram shows Met769 and AQ4 as separate labels",
    "The hydrogen bond network diagram shows Met769 and AQ4",
    "We examined the evidence that Met769 forms a hydrogen bond with AQ4 and we found it unconvincing",
    "We examined the evidence that Met769 forms a hydrogen bond with AQ4 and we found it to be an artifact",
    "We examined the evidence that Met769 forms a hydrogen bond with AQ4 and we observed a change in color",
    "We analyzed Met769 and AQ4 for hydrogen bonding and we found it in the control pocket",
    "Hydrogen bonding between Met769 and AQ4 was analyzed and was found to be an artifact",
])
def test_review_is_not_itself_evidence(egfr: StudioEngine, template: str, suffix: str):
    _check(egfr, template + suffix + ".", "not_checked")


@pytest.mark.parametrize("outcome", [
    "and we did not confirm it",
    "and we found evidence against it",
    "and we found it to be unconvincing, as shown in the hydrogen bond diagram",
    "and we found it to be a refinement artifact",
    "and we found the hydrogen bond unconvincing",
    "and we found this hydrogen bond to be an artifact",
    "and we found the hydrogen bond to be unproven",
    "and its presence remains uncertain",
])
def test_adverse_conclusion_still_blocks_comparison(egfr: StudioEngine, outcome: str):
    text = f"We examined the evidence that Met769 forms a hydrogen bond with AQ4 at 3.8 angstrom {outcome}."
    (card,) = egfr.analyze_paper_text(text)["claims"]
    assert card["sentence"] == text and card["verdict"] == "not_checked"
    assert not card["matched_contacts"] and not card["claimed_distances"] and not card["claimed_uncertainties"]
    assert card["distance_check"] is None and card["scope_check"] is None


def test_repeated_residue_in_independent_result_keeps_both_positions(egfr: StudioEngine):
    text = (
        "We examined the evidence that Met769 forms a hydrogen bond with AQ4 "
        "and we confirmed that Met769 forms a hydrogen bond with AQ4 at 3.8 angstrom."
    )
    (card,) = egfr.analyze_paper_text(text)["claims"]
    assert card["verdict"] == "distance_mismatch" and card["claimed_distances"] == [3.8]
    assert card["sentence"] == text and card["residue_keys"] == ["Met769"]
    assert [(s["start"], s["end"], s["raw"]) for s in card["inline_spans"]] == [(30, 36, "Met769"), (90, 96, "Met769")]


@pytest.mark.parametrize("suffix", [s for s, _ in TIERS])
@pytest.mark.parametrize("object_and_assessment", [
    "the hydrogen bond entirely unconvincing",
    "the apparent hydrogen bond to be an artifact",
    "the hydrogen bond itself unconvincing",
    "the hydrogen bond to be a model building artefact",
    "the claimed hydrogen bond to be spurious",
    "this hydrogen bond to be incorrect",
    "the evidence for this hydrogen bond unconvincing",
    "the evidence for a hydrogen bond to be insufficient",
    "the hydrogen bond between them to be unfounded",
])
def test_assessment_does_not_authorize_the_distance_under_review(
    egfr: StudioEngine, suffix: str, object_and_assessment: str,
):
    for topic in (
        "the evidence that Met769 forms a hydrogen bond with AQ4",
        "evidence for a hydrogen bond between Met769 and AQ4",
    ):
        text = f"We examined {topic}{suffix} and we found {object_and_assessment}."
        result = _check(egfr, text, "not_checked")
        assert result["summary"]["claims_mismatch"] == 0


@pytest.mark.parametrize(("suffix", "tier"), TIERS)
@pytest.mark.parametrize("result", [
    "confirmed that it was present{}",
    "observed it{}, as shown in the hydrogen bond diagram above",
    "observed it{}, as shown in the hydrogen bond diagram in Figure 2",
    "we found a hydrogen bond between them{}",
    "we found the hydrogen bond to be present{}",
    "we observed the hydrogen bond between them{}",
    "we observed a stable hydrogen bond between them{}",
    "we observed that a hydrogen bond was formed between them{}",
])
def test_completed_review_keeps_only_a_real_finding(egfr: StudioEngine, suffix: str, tier: str, result: str):
    for inquiry in (
        "We analyzed Met769 and AQ4 for hydrogen bonding",
        "We examined the evidence that Met769 forms a hydrogen bond with AQ4",
    ):
        sentence = f"{inquiry} and {result.format(suffix)}."
        paper = _check(egfr, sentence, tier)
        (card,) = paper["claims"]
        assert paper["summary"]["claims_mismatch"] == int(tier == "distance_mismatch")
        assert card["claimed_distances"] == ([float(suffix.split()[1])] if suffix else [])
        assert card["claimed_uncertainties"] == ([0.8 if "+/-" in suffix else None] if suffix else [])


@pytest.mark.parametrize("outcome", [
    "but we found the evidence for this hydrogen bond entirely unconvincing",
    "yet found this apparent hydrogen bond to be spurious",
])
def test_contrasting_assessment_withholds_the_original_quantity(egfr: StudioEngine, outcome: str):
    _check(egfr, f"We examined the evidence that Met769 forms a hydrogen bond with AQ4 at 3.8 angstrom, {outcome}.", "not_checked")


def test_named_result_supplies_the_contact_wording(egfr: StudioEngine):
    text = "Met769 and AQ4 were analyzed for hydrogen bonding and found to form a hydrogen bond."
    (card,) = _check(egfr, text, "confirmed_kind_only")["claims"]
    assert card["class_evidence"] == ["contact wording: 'hydrogen bond'"]


@pytest.mark.parametrize("outcome", [
    "found evidence that Met769 forms a hydrogen bond with AQ4",
    "confirmed that a hydrogen bond between Met769 and AQ4 was observed",
    "found Met769 to form a hydrogen bond with AQ4",
])
def test_explicit_result_can_restate_the_pair(egfr: StudioEngine, outcome: str):
    text = f"We examined the evidence that Met769 forms a hydrogen bond with AQ4 and we {outcome} at 3.8 angstrom."
    (card,) = egfr.analyze_paper_text(text)["claims"]
    assert card["verdict"] == "distance_mismatch" and card["claimed_distances"] == [3.8]
    assert card["matched_contacts"][0]["id"] == "hb_7" and card["distance_check"]["measured_a"] == 2.7
    assert [span["start"] for span in card["inline_spans"]] == [text.index("Met769"), text.rindex("Met769")]


@pytest.mark.parametrize("conclusion", ["absent", "an artifact", "unconfirmed", "insufficiently supported"])
def test_confirming_an_adverse_conclusion_is_not_confirming_a_contact(egfr: StudioEngine, conclusion: str):
    sentence = f"We analyzed Met769 and AQ4 for hydrogen bonding and confirmed that it was {conclusion} at 3.8 angstrom."
    paper = egfr.analyze_paper_text(sentence)
    (card,) = paper["claims"]
    assert card["sentence"] == sentence and card["verdict"] == "not_checked"
    assert not card["matched_contacts"] and not card["claimed_distances"] and not card["claimed_uncertainties"]
    assert card["distance_check"] is None and card["scope_check"] is None
    assert paper["summary"]["claims_mismatch"] == 0


def test_assessment_and_result_in_salt_bridge_pdfs(tmp_path: Path):
    engine = StudioEngine(cache_dir=tmp_path)
    engine.open_structure(str(BENCH / "6M0J.cif"))
    topic = "We examined the evidence that Lys417 forms a salt bridge with Asp30"
    for suffix, tier in TIERS:
        suffix = suffix.replace("2.7", "2.9")
        for text, expected in (
            (f"{topic}{suffix} and we found the evidence for this salt bridge unconvincing.", "not_checked"),
            (f"{topic} and we observed a salt bridge between them{suffix}.", tier),
        ):
            pasted = _check(engine, text, expected, ("Lys417", "Asp30"))
            pdf = _build_pdf([f"BT /F1 7 Tf 40 700 Td ({text}) Tj ET".encode("ascii")])
            result = engine.analyze_paper_pdf(pdf)
            assert result["extraction_status"] == "ok" and result["claims"] == pasted["claims"]
            assert result["summary"] == pasted["summary"] and result == engine.reground_active_paper()


@pytest.fixture(scope="module")
def salt_bridge(tmp_path_factory: pytest.TempPathFactory) -> StudioEngine:
    engine = StudioEngine(cache_dir=tmp_path_factory.mktemp("review-salt-bridge"))
    engine.open_structure(str(BENCH / "6M0J.cif"))
    return engine


@pytest.mark.parametrize(("suffix", "tier"), TIERS)
@pytest.mark.parametrize("outcome", [
    "observed one {kind}",
    "observed one {kind} between them",
    "confirmed the presence of a {kind} between them",
    "confirmed the presence of a {kind}",
    "we observed one {kind} between them",
    "we confirmed the presence of a {kind} between them",
    "we detected 1 {kind} between them",
    "established the existence of one direct {kind}",
    "found a short {kind} linking them",
    "one {kind} between them was observed",
    "the presence of a {kind} was confirmed",
    "one {kind} was detected between them",
    "we confirmed that one {kind} between them was formed",
    "we confirmed that there was one {kind} between them",
])
def test_reported_contact_count_is_not_a_distance(
    egfr: StudioEngine, salt_bridge: StudioEngine, suffix: str, tier: str, outcome: str,
):
    for engine, pair, topic, kind, keys, measured in (
        (egfr, "Met769 and AQ4", "hydrogen bonding", "hydrogen bond", ("Met769",), 2.7),
        (salt_bridge, "Lys417 and Asp30", "salt bridges", "salt bridge", ("Lys417", "Asp30"), 2.9),
    ):
        distance = suffix.replace("2.7", str(measured))
        text = f"We analyzed {pair} for {topic} and {outcome.format(kind=kind)}{distance}."
        paper = _check(engine, text, tier, keys)
        (card,) = paper["claims"]
        assert card["claimed_distances"] == ([float(distance.split()[1])] if distance else [])
        assert card["claimed_uncertainties"] == ([0.8 if "+/-" in distance else None] if distance else [])
        assert card["matched_contacts"][0]["distance"] == measured
        assert paper["summary"]["claims_mismatch"] == int(tier == "distance_mismatch")


@pytest.mark.parametrize("outcome", [
    "one hydrogen bond between them was observed",
    "the presence of a hydrogen bond between them was confirmed",
    "we confirmed the presence of one hydrogen bond",
    "we observed one hydrogen bond",
])
def test_named_result_after_evidence_review_keeps_the_wrong_distance(egfr: StudioEngine, outcome: str):
    text = f"We examined the evidence that Met769 forms a hydrogen bond with AQ4 and {outcome} at 3.8 angstrom."
    pasted = _check(egfr, text, "distance_mismatch")
    pdf = _build_pdf([f"BT /F1 7 Tf 40 700 Td ({text}) Tj ET".encode("ascii")])
    result = egfr.analyze_paper_pdf(pdf)
    assert result["extraction_status"] == "ok" and result["claims"] == pasted["claims"]
    assert result["summary"] == pasted["summary"] and result == egfr.reground_active_paper()


def test_counted_passive_result_can_name_the_original_pair(egfr: StudioEngine):
    text = (
        "We examined evidence that Met769 forms a hydrogen bond with AQ4 "
        "and the presence of one hydrogen bond between Met769 and AQ4 was confirmed at 3.8 angstrom."
    )
    (card,) = egfr.analyze_paper_text(text)["claims"]
    assert card["verdict"] == "distance_mismatch" and card["claimed_distances"] == [3.8]
    assert card["matched_contacts"][0]["id"] == "hb_7"
    assert [s["start"] for s in card["inline_spans"]] == [text.index("Met769"), text.rindex("Met769")]


@pytest.mark.parametrize("sentence", [
    "We analyzed Met769 and AQ4 for one hydrogen bond at 2.7 angstrom.",
    "The presence of one hydrogen bond between Met769 and AQ4 was examined at 3.8 angstrom.",
    "We analyzed Met769 and AQ4 for hydrogen bonding and found one hydrogen bond to be an artifact.",
    "We examined evidence for a hydrogen bond between Met769 and AQ4 at 2.7 angstrom and we found the presence of a hydrogen bond entirely unconvincing.",
    "We analyzed Met769 and AQ4 for hydrogen bonding and one hydrogen bond was found to be a model building artifact.",
    "We analyzed Met769 and AQ4 for hydrogen bonding and observed one hydrogen bond with another ligand at 2.7 angstrom.",
    "We analyzed Met769 and AQ4 for hydrogen bonding and we found the evidence for one hydrogen bond unconvincing.",
    "We analyzed Met769 and AQ4 for hydrogen bonding and the presence of one hydrogen bond was investigated at 3.8 angstrom.",
    "We analyzed Met769 and AQ4 for directhydrogen bond at 2.7 angstrom.",
    "We analyzed Met769 and AQ4 for the presence of ahydrogen bond at 2.7 angstrom.",
])
def test_count_or_presence_still_requires_a_complete_finding(egfr: StudioEngine, sentence: str):
    result = _check(egfr, sentence, "not_checked")
    assert not result["summary"]["claims_mismatch"]


@pytest.mark.parametrize(("suffix", "tier"), TIERS)
@pytest.mark.parametrize("finding", [
    "one {kind} was directly observed between them",
    "one {kind} was observed directly between them",
    "one {kind} between the two was observed",
    "one {kind} was observed between the two",
    "the presence of one {kind} was confirmed between them",
    "the presence of one {kind} was confirmed between the two",
    "1 {kind} was observed between the two",
    "one {kind} was observed between these two partners",
    "one {kind} was observed between the two partners directly",
    "one {kind} between the two partners was independently confirmed",
    "one {kind} was experimentally confirmed between the two",
    "one {kind} was formed between them",
    "one {kind} between the two was seen",
    "one {kind} was found to be present between them",
    "exactly one {kind} was observed between them",
    "one {kind} was observed in total",
    "one {kind} was observed after refinement",
])
def test_passive_result_keeps_the_named_pair_across_word_order(
    egfr: StudioEngine, salt_bridge: StudioEngine, suffix: str, tier: str, finding: str,
):
    for engine, pair, topic, kind, keys, measured in (
        (egfr, "Met769 and AQ4", "hydrogen bonding", "hydrogen bond", ("Met769",), 2.7),
        (salt_bridge, "Lys417 and Asp30", "salt bridges", "salt bridge", ("Lys417", "Asp30"), 2.9),
    ):
        distance = suffix.replace("2.7", str(measured))
        text = f"We analyzed {pair} for {topic} and {finding.format(kind=kind)}{distance}."
        paper = _check(engine, text, tier, keys)
        (card,) = paper["claims"]
        assert card["claimed_distances"] == ([float(distance.split()[1])] if distance else [])
        assert card["claimed_uncertainties"] == ([0.8 if "+/-" in distance else None] if distance else [])
        assert card["matched_contacts"][0]["distance"] == measured
        assert paper["summary"]["claims_mismatch"] == int(tier == "distance_mismatch")


@pytest.mark.parametrize(("suffix", "tier"), TIERS)
@pytest.mark.parametrize("quantity", ["one", "1", "a single", "a"])
def test_passive_residue_reference_in_pdf(salt_bridge: StudioEngine, suffix: str, tier: str, quantity: str):
    distance = suffix.replace("2.7", "2.9")
    for pair in ("them", "the two residues", "these residues", "these two residues"):
        text = f"We analyzed Lys417 and Asp30 for salt bridges and {quantity} salt bridge was observed between {pair}{distance}."
        pasted = _check(salt_bridge, text, tier, ("Lys417", "Asp30"))
        pdf = _build_pdf([f"BT /F1 7 Tf 40 700 Td ({text}) Tj ET".encode("ascii")])
        result = salt_bridge.analyze_paper_pdf(pdf)
        assert result["extraction_status"] == "ok" and result["claims"] == pasted["claims"]
        assert result["summary"] == pasted["summary"] and result == salt_bridge.reground_active_paper()
        (card,) = result["claims"]
        assert card["matched_contacts"][0]["id"] == "sb_1"
        assert card["claimed_distances"] == ([float(distance.split()[1])] if distance else [])


@pytest.mark.parametrize("finding", [
    "one hydrogen bond was found between the two to be a refinement artifact",
    "one hydrogen bond was found to be a refinement artifact between them",
    "one hydrogen bond was found to be present between them only in the mutant",
    "one hydrogen bond between the two was found to be unconvincing",
    "one hydrogen bond was observed directly between the two only in the mutant",
    "one hydrogen bond was observed between the two other ligands",
    "one hydrogen bond between the two other ligands was observed",
    "one hydrogen bond between them was observed with a different ligand",
    "one hydrogen bond was observed between them and between the two residues",
    "one hydrogen bond was observed between the two residues",
    "one hydrogen bond was observed directly with another ligand",
    "one hydrogen bond between the two and another ligand was confirmed",
    "the presence of one hydrogen bond between the two was examined",
    "the presence of exactly one hydrogen bond was investigated",
    "exactly one hydrogen bond was found between them to be an artifact",
])
def test_passive_result_requires_the_complete_relation(egfr: StudioEngine, finding: str):
    _check(egfr, f"We analyzed Met769 and AQ4 for hydrogen bonding and {finding} at 3.8 angstrom.", "not_checked")


@pytest.mark.parametrize("reference", ["between them", "between the two", "between these two residues"])
def test_passive_reference_needs_a_unique_pair(salt_bridge: StudioEngine, reference: str):
    text = f"We analyzed Lys417, Asp30 and Tyr41 for salt bridges and one salt bridge was observed {reference} at 2.9 angstrom."
    _check(salt_bridge, text, "not_checked", ("Lys417", "Asp30", "Tyr41"))


@pytest.mark.parametrize(("suffix", "tier"), TIERS)
def test_passive_pair_with_location_and_named_repeats(egfr: StudioEngine, suffix: str, tier: str):
    text = (
        "We analyzed Met769 and AQ4 for hydrogen bonding and one hydrogen bond "
        f"was observed directly between Met769 and AQ4{suffix} in the refined structure."
    )
    (card,) = egfr.analyze_paper_text(text)["claims"]
    assert card["verdict"] == tier and card["matched_contacts"][0]["id"] == "hb_7"
    assert [s["start"] for s in card["inline_spans"]] == [text.index("Met769"), text.rindex("Met769")]


@pytest.mark.parametrize(("suffix", "tier"), TIERS)
@pytest.mark.parametrize("location", ["in the model", "in the refined model", "in the final model"])
def test_passive_finding_in_the_current_model(egfr: StudioEngine, suffix: str, tier: str, location: str):
    text = f"We analyzed Met769 and AQ4 for hydrogen bonding and one hydrogen bond was confirmed{suffix} {location}."
    _check(egfr, text, tier)


@pytest.mark.parametrize("suffix", [s for s, _ in TIERS])
def test_confirmation_by_the_structure_preserves_quantity_checks(egfr: StudioEngine, suffix: str):
    head = "We analyzed Met769 and AQ4 for hydrogen bonding and one hydrogen bond was confirmed"
    if not suffix:
        _check(egfr, f"{head} by the structure.", "confirmed_kind_only")
        return
    # The quantity reader cannot assign a measurement next to "by the structure".
    for text in (f"{head}{suffix} by the structure.", f"{head} by the structure{suffix}."):
        (card,) = egfr.analyze_paper_text(text)["claims"]
        assert card["sentence_class"] == "claim" and card["sentence"] == text
        assert card["unread_quantities"] and card["verdict"] == "not_checked"
        assert not card["matched_contacts"] and card["distance_check"] is None


@pytest.mark.parametrize("location", ["in the control model", "in the model of another ligand", "by the structure of a mutant"])
def test_model_qualifier_cannot_hide_a_different_object(egfr: StudioEngine, location: str):
    text = f"We analyzed Met769 and AQ4 for hydrogen bonding and one hydrogen bond was confirmed at 3.8 angstrom {location}."
    _check(egfr, text, "not_checked")


@pytest.mark.parametrize(("suffix", "tier"), TIERS)
@pytest.mark.parametrize("adverb", ["readily", "repeatedly", "reproducibly", "unequivocally", "reliably", "again"])
def test_observation_manner_keeps_the_same_measurement(
    egfr: StudioEngine, salt_bridge: StudioEngine, suffix: str, tier: str, adverb: str,
):
    for engine, pair, topic, kind, keys, model in (
        (egfr, "Met769 and AQ4", "hydrogen bonding", "hydrogen bond", ("Met769",), 2.7),
        (salt_bridge, "Lys417 and Asp30", "salt bridges", "salt bridge", ("Lys417", "Asp30"), 2.9),
    ):
        distance = suffix.replace("2.7", str(model))
        for verb in (f"{adverb} observed between them", f"observed {adverb} between them", f"observed between them {adverb}"):
            text = f"We analyzed {pair} for {topic} and one {kind} was {verb}{distance}."
            paper = _check(engine, text, tier, keys)
            (card,) = paper["claims"]
            assert card["claimed_distances"] == ([float(distance.split()[1])] if distance else [])
            assert card["claimed_uncertainties"] == ([0.8 if "+/-" in distance else None] if distance else [])
            assert card["matched_contacts"][0]["distance"] == model
            assert paper["summary"]["claims_mismatch"] == int(tier == "distance_mismatch")


@pytest.mark.parametrize(("suffix", "tier"), TIERS)
@pytest.mark.parametrize("name", [
    "the ligand AQ4", "ligand AQ4", "the inhibitor erlotinib", "the drug erlotinib", "the ligand erlotinib",
])
def test_ligand_class_and_name_denote_one_endpoint(egfr: StudioEngine, name: str, suffix: str, tier: str):
    text = f"We analyzed Met769 and {name} for hydrogen bonding and one hydrogen bond was observed between them{suffix}."
    paper = _check(egfr, text, tier)
    (card,) = paper["claims"]
    assert card["matched_contacts"][0]["id"] == "hb_7"
    assert card["inline_spans"][0]["start"] == 12
    assert paper["summary"]["claims_mismatch"] == int(tier == "distance_mismatch")


@pytest.mark.parametrize("verb", [
    "reproducibly observed between them", "observed unequivocally between them", "readily detected between the two",
])
def test_observation_with_a_named_inhibitor_in_pdf(egfr: StudioEngine, verb: str):
    text = f"We analyzed Met769 and the inhibitor erlotinib for hydrogen bonding and one hydrogen bond was {verb} at 3.8 angstrom."
    pasted = _check(egfr, text, "distance_mismatch")
    pdf = _build_pdf([f"BT /F1 7 Tf 40 700 Td ({text}) Tj ET".encode("ascii")])
    paper = egfr.analyze_paper_pdf(pdf)
    assert paper["extraction_status"] == "ok" and paper["claims"] == pasted["claims"]
    assert paper["summary"] == pasted["summary"] and egfr.reground_active_paper() == paper


@pytest.mark.parametrize("verb", [
    "tentatively observed between them", "reportedly observed between them", "allegedly observed between them",
    "only observed between them", "observed apparently between them", "observed only in a different model",
    "never readily observed between them", "not reproducibly confirmed between them",
    "repeatedly found between them to be an artifact", "found reproducibly to be unconvincing",
    "observed readily between them and between them", "observed between the two residues",
])
def test_manner_cannot_authorize_an_unsupported_finding(egfr: StudioEngine, verb: str):
    text = f"We analyzed Met769 and the ligand AQ4 for hydrogen bonding and one hydrogen bond was {verb} at 3.8 angstrom."
    paper = egfr.analyze_paper_text(text)
    (card,) = paper["claims"]
    assert card["sentence"] == text and card["verdict"] == "not_checked"
    assert not card["matched_contacts"] and not card["claimed_distances"] and not card["claimed_uncertainties"]
    assert card["distance_check"] is None and card["scope_check"] is None
    assert paper["summary"]["claims_mismatch"] == 0


@pytest.mark.parametrize("names", [
    "Met769 and AQ4 and gefitinib", "Met769, the ligand AQ4 and the drug gefitinib",
    "Met769 and the ligand and erlotinib", "Met769 and the inhibitor, erlotinib",
    "Met769, Thr766, and the ligand AQ4",
    "Met769 and the ligand AQ4 and another inhibitor",
    "Met769 and the drug erlotinib, and another ligand",
    "Met769 and the ligand and another ligand",
    "Met769 and the inhibitor erlotinib and the ligand AQ4",
])
def test_distinct_or_unresolved_participants_still_block_review(egfr: StudioEngine, names: str):
    keys = ("Met769", "Thr766") if "Thr766" in names else ("Met769",)
    for result in ("one hydrogen bond was observed between them", "we confirmed its presence"):
        text = f"We analyzed {names} for hydrogen bonding and {result} at 2.7 angstrom."
        _check(egfr, text, "not_checked", keys)


@pytest.mark.parametrize("finding", [
    "we tentatively observed one hydrogen bond between them",
    "we allegedly detected a hydrogen bond between them",
    "it was apparently confirmed",
    "it was only observed in another structure",
    "one hydrogen bond was reportedly observed between them",
    "we found this hydrogen bond entirely unconvincing",
])
def test_named_drug_does_not_make_a_qualified_finding_definite(egfr: StudioEngine, finding: str):
    text = f"We analyzed Met769 and the drug erlotinib for hydrogen bonding and {finding} at 2.7 angstrom."
    _check(egfr, text, "not_checked")


@pytest.mark.parametrize("finding", [
    "we observed a hydrogen bond directly between them",
    "we unexpectedly observed one hydrogen bond between them",
    "we observed one hydrogen bond between them reproducibly",
    "one hydrogen bond was readily and reproducibly observed between them",
    "one hydrogen bond was observed repeatedly and unequivocally between them",
    "a hydrogen bond was observed between those two partners",
    "one hydrogen bond was observed between the same two partners",
])
def test_named_ligand_with_unambiguous_observation(egfr: StudioEngine, finding: str):
    text = f"We analyzed Met769 and the compound AQ4 for hydrogen bonding and {finding} at 3.8 angstrom."
    result = _check(egfr, text, "distance_mismatch")
    assert result["summary"]["claims_mismatch"] == 1
    assert result["claims"][0]["claimed_distances"] == [3.8]


@pytest.mark.parametrize(("description", "expected"), [
    ("the compound ZX8", "claim"),
    ("the compound ZX8 and the inhibitor QY7", "other"),
    ("the ligand and ZX8", "other"),
    ("the compound ZX8 QY7", "other"),
])
def test_only_adjacent_class_and_recognized_name_share_a_reference(description: str, expected: str):
    names = re.compile(r"\b(?:compound|ligand|inhibitor|ZX8|QY7)\b", re.IGNORECASE)
    text = f"We analyzed Met769 and {description} for hydrogen bonding and one hydrogen bond was clearly observed between them."
    (sentence,) = segment_pages([text])
    entity = Entity(text.index("Met769"), text.index("Met769") + 6, "Met769")
    assert classify_sentence(sentence, [entity], names).kind == expected


@pytest.mark.parametrize(("suffix", "tier"), TIERS)
@pytest.mark.parametrize("modifiers", [
    "explicitly", "finally", "ultimately", "explicitly and independently", "independently and explicitly",
    "directly, independently and explicitly",
])
def test_definite_modifiers_preserve_the_whole_finding(
    egfr: StudioEngine, salt_bridge: StudioEngine, suffix: str, tier: str, modifiers: str,
):
    for engine, pair, topic, kind, keys, model in (
        (egfr, "Met769 and AQ4", "hydrogen bonding", "hydrogen bond", ("Met769",), 2.7),
        (salt_bridge, "Lys417 and Asp30", "salt bridges", "salt bridge", ("Lys417", "Asp30"), 2.9),
    ):
        distance = suffix.replace("2.7", str(model))
        for result in (
            f"we {modifiers} confirmed it",
            f"we {modifiers} observed one {kind}",
            f"we {modifiers} confirmed the presence of one {kind}",
            f"one {kind} was {modifiers} observed between them",
            f"one {kind} was observed {modifiers} between them",
        ):
            text = f"We analyzed {pair} for {topic} and {result}{distance}."
            paper = _check(engine, text, tier, keys)
            (card,) = paper["claims"]
            assert card["matched_contacts"][0]["distance"] == model
            assert card["claimed_distances"] == ([float(distance.split()[1])] if distance else [])
            assert card["claimed_uncertainties"] == ([0.8 if "+/-" in distance else None] if distance else [])
            assert paper["summary"]["claims_mismatch"] == int(tier == "distance_mismatch")


@pytest.mark.parametrize("suffix", [s for s, _ in TIERS])
@pytest.mark.parametrize("modifiers", [
    "tentatively and independently", "independently and tentatively",
    "provisionally and independently", "independently and provisionally",
    "tentatively, directly and independently", "directly, tentatively and independently",
    "speculatively and explicitly", "explicitly and speculatively",
])
def test_qualification_anywhere_in_one_predicate_withholds_comparison(
    egfr: StudioEngine, salt_bridge: StudioEngine, suffix: str, modifiers: str,
):
    for engine, pair, topic, kind, keys in (
        (egfr, "Met769 and AQ4", "hydrogen bonding", "hydrogen bond", ("Met769",)),
        (salt_bridge, "Lys417 and Asp30", "salt bridges", "salt bridge", ("Lys417", "Asp30")),
    ):
        distance = suffix.replace("2.7", "2.9") if engine is salt_bridge else suffix
        for result in (
            f"we {modifiers} identified it", f"we {modifiers} observed one {kind}",
            f"one {kind} was {modifiers} identified", f"one {kind} was identified {modifiers}",
        ):
            text = f"We analyzed {pair} for {topic} and {result}{distance}."
            paper = _check(engine, text, "not_checked", keys)
            assert paper["summary"]["claims_mismatch"] == 0


@pytest.mark.parametrize(("result", "expected"), [
    ("we tentatively and independently identified it", "not_checked"),
    ("we independently and explicitly confirmed it", "distance_mismatch"),
    ("we tentatively assessed the maps and independently confirmed it", "distance_mismatch"),
    ("we tentatively identified it and we independently confirmed it", "distance_mismatch"),
    ("we tentatively identified it and finally confirmed the presence of a hydrogen bond", "distance_mismatch"),
    ("one hydrogen bond was tentatively identified and we independently confirmed it", "distance_mismatch"),
    ("one hydrogen bond was tentatively and independently identified and then confirmed", "distance_mismatch"),
    ("one hydrogen bond was tentatively identified and provisionally confirmed", "not_checked"),
    ("we identified it tentatively and we subsequently confirmed it", "distance_mismatch"),
    ("we have independently and explicitly confirmed it", "distance_mismatch"),
    ("we have tentatively and independently identified it", "not_checked"),
    ("our team tentatively and independently identified it", "not_checked"),
    ("we tentatively identified it at 2.7 angstrom and we independently confirmed it", "not_checked"),
    ("we tentatively identified it and provisionally confirmed it", "not_checked"),
    ("we finally found the evidence for this hydrogen bond unconvincing", "not_checked"),
    ("we explicitly and independently found it to be an artifact", "not_checked"),
])
def test_modifiers_belong_to_their_own_predicate_in_pdf(egfr: StudioEngine, result: str, expected: str):
    text = f"We analyzed Met769 and AQ4 for hydrogen bonding and {result} at 3.8 angstrom."
    pasted = _check(egfr, text, expected)
    pdf = _build_pdf([f"BT /F1 7 Tf 40 700 Td ({text}) Tj ET".encode("ascii")])
    paper = egfr.analyze_paper_pdf(pdf)
    assert paper["extraction_status"] == "ok" and paper["claims"] == pasted["claims"]
    assert paper["summary"] == pasted["summary"] and egfr.reground_active_paper() == paper


@pytest.mark.parametrize(("suffix", "tier"), TIERS)
def test_later_review_of_a_different_object_has_its_own_modifiers(egfr: StudioEngine, suffix: str, tier: str):
    head = f"We analyzed Met769 and AQ4 for hydrogen bonding and we explicitly confirmed it{suffix}"
    for action in (
        "we tentatively assessed the maps", "independently and tentatively evaluated the density",
        "provisionally reviewed the coordinates",
    ):
        _check(egfr, f"{head} and {action}.", tier)
    for action in (
        "we tentatively assessed the hydrogen bond", "we provisionally assessed it",
        "we tentatively evaluated the maps at 2.7 angstrom", "we found the evidence unconvincing",
        "we subsequently found it to be an artifact",
    ):
        _check(egfr, f"{head} and {action}.", "not_checked")
