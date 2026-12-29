"""A PDF may lose any of the spaces in 'remains to be confirmed'."""

from itertools import product
from pathlib import Path

import pytest

from figmol.engine import StudioEngine
from test_pdf_layout import _build_pdf

TIERS = [
    ("", "confirmed_kind_only"),
    (" (2.7 angstrom)", "confirmed"),
    (" (3.3 +/- 0.8 angstrom)", "confirmed_wide_tolerance"),
    (" (3.8 angstrom)", "distance_mismatch"),
]


@pytest.fixture(scope="module")
def egfr(tmp_path_factory: pytest.TempPathFactory) -> StudioEngine:
    engine = StudioEngine(cache_dir=tmp_path_factory.mktemp("pending"))
    engine.open_structure(str(Path(__file__).resolve().parents[1] / "benchmarks/1M17.cif"))
    return engine


def _read(egfr: StudioEngine, raw: str) -> tuple[dict, dict]:
    # A 0.120 em TJ advance leaves a visible gap below the extraction threshold.
    words = raw.replace("(", r"\(").replace(")", r"\)").replace("|", ") -120 (")
    pdf = _build_pdf([
        b"BT /F1 10 Tf 40 730 Td (We examined direct contacts in the refined structure.) Tj ET\n"
        + f"BT /F1 8 Tf 40 710 Td [({words})] TJ ET".encode("ascii")
    ])
    result = egfr.analyze_paper_pdf(pdf)
    assert result["extraction_status"] == "ok"
    sentence = raw.replace("|", "")
    pasted = egfr.analyze_paper_text(sentence)
    assert result["claims"] == pasted["claims"] and result["summary"] == pasted["summary"]
    (card,) = result["claims"]
    assert card["page"] == 1 and card["sentence"] == sentence
    assert card["residue_keys"] == ["Met769"]
    (span,) = card["inline_spans"]
    assert sentence[span["start"]:span["end"]] == span["raw"] == span["residue_key"] == "Met769"
    return card, result["summary"]


@pytest.mark.parametrize("cue", [
    f"remains{a}to{b}be{c}confirmed" for a, b, c in product((" ", "|"), repeat=3)
])
@pytest.mark.parametrize("template", [
    "The hydrogen bond between Met769 and AQ4{d} {cue}.",
    "A hydrogen bond between Met769 and erlotinib{d} {cue}.",
    "The hydrogen bond between Met769 and AQ4|{cue}{d}.",
    "A hydrogen bond between Met769 and erlotinib|{cue}{d}.",
    "A hydrogen bond between Met769 and erlotinib{d} {cue}|in solution.",
    "It {cue} that Met769 forms a hydrogen bond with erlotinib{d}.",
    "It|{cue}|that Met769 forms a hydrogen bond with erlotinib{d}.",
    "It {cue}: Met769 forms a hydrogen bond with erlotinib{d}.",
    "The hydrogen bond between Met769 and AQ4{d} ({cue}).",
])
def test_pending_contact_keeps_its_card_without_evidence(egfr: StudioEngine, cue: str, template: str):
    for distance, _ in TIERS:
        card, summary = _read(egfr, template.format(cue=cue, d=distance))
        assert (card["sentence_class"], card["verdict"]) == ("other", "not_checked")
        assert "not yet established" in card["class_evidence"][0]
        assert card["claimed_distances"] == card["claimed_uncertainties"] == card["matched_contacts"] == []
        assert card["distance_check"] is card["scope_check"] is None
        assert summary["claims_total"] == summary["claims_not_checked"] == 1
        assert summary["confirmed_rate"] == summary["confirmed_rate_including_kind_only"] == {"n": 0, "of": 1, "rate": 0.0}


@pytest.mark.parametrize("distance, verdict", TIERS)
@pytest.mark.parametrize("template", [
    "We confirmed that Met769 forms a hydrogen bond with erlotinib{}.",
    "The hydrogen bond between Met769 and AQ4{} remains|confirmed.",
    "Met769 forms a hydrogen bond with erlotinib{} and remains|to|better orient the inhibitor.",
])
def test_affirmative_contact_keeps_its_comparison(egfr: StudioEngine, distance: str, verdict: str, template: str):
    card, _ = _read(egfr, template.format(distance))
    assert card["verdict"] == verdict
    (contact,) = card["matched_contacts"]
    assert (contact["pair_label"], contact["distance"]) == ("A:AQ4999 ↔ A:Met769", 2.7)
    if distance:
        assert card["distance_check"]["measured_a"] == 2.7
        assert card["distance_check"]["within_tolerance"] == (verdict != "distance_mismatch")


@pytest.mark.parametrize("distance, verdict", TIERS)
@pytest.mark.parametrize("template", [
    "{claim}; the space group {cue}.",
    "The publication date {cue}; {claim}.",
    "{claim}, but the clinical benefit {cue}.",
    "We confirmed that {claim}; the space group {cue}.",
    "The sample purity {cue}; we confirmed that {claim}.",
    "{claim}, whereas the study timeline {cue}.",
    "{claim}; the crystal system {cue}.",
])
def test_independent_confirmation_preserves_the_contact(egfr: StudioEngine, template: str, distance: str, verdict: str):
    claim = f"Met769 forms a hydrogen bond with erlotinib{distance}"
    control, counts = _read(egfr, claim + ".")
    assert control["verdict"] == verdict
    for a, b, c in product((" ", "|"), repeat=3):
        cue = f"remains{a}to{b}be{c}confirmed"
        card, summary = _read(egfr, template.format(claim=claim, cue=cue))
        assert card["verdict"] == verdict, card["sentence"]
        for field in ("claimed_distances", "claimed_uncertainties", "matched_contacts", "distance_check", "scope_check"):
            assert card[field] == control[field]
        assert summary == counts


@pytest.mark.parametrize("template", [
    "{claim}; it {cue}.",
    "{claim}, but its existence {cue}.",
    "{claim}; the proposed interaction {cue}.",
    "{claim}; the exact distance {cue}.",
    "{claim}; the original assignment {cue}.",
    "{claim}; the experimental result {cue}.",
    "{claim}; the measured spacing {cue}.",
    "{claim}; the precise configuration {cue}.",
    "{claim}; the donor group {cue}.",
    "{claim}; the independent verification {cue}.",
    "{claim}; the observed proximity {cue}.",
    "The exact distance {cue}; {claim}.",
    "The hydrogen bond {cue}; {claim}.",
    "{claim}, but the strength of this bond {cue}.",
    "{claim}, but {cue}.",
    "{claim} in the open state; the publication date {cue}.",
    "It {cue} that {claim}; the space group was reported.",
    "It {cue}; {claim}.",
    "The space group {cue}; it {cue} that {claim}.",
    "The space group {cue}; Met769 forms a hydrogen bond.",
    "Met769 forms a hydrogen bond; the identity of erlotinib {cue}.",
    "Met769 forms a hydrogen bond with erlotinib; the crystal resolution (3.8 angstrom) {cue}.",
    "The space group {cue}; Met769 forms a hydrogen bond near erlotinib (2.7 angstrom).",
])
def test_shared_or_unclear_scope_withholds_the_comparison(egfr: StudioEngine, template: str):
    claim = "Met769 forms a hydrogen bond with erlotinib (3.8 angstrom)"
    for cue in ("remains to be confirmed", "remains|to be confirmed", "remains|to|be|confirmed"):
        card, summary = _read(egfr, template.format(claim=claim, cue=cue))
        assert (card["sentence_class"], card["verdict"]) == ("other", "not_checked")
        assert card["claimed_distances"] == card["claimed_uncertainties"] == card["matched_contacts"] == []
        assert card["distance_check"] is card["scope_check"] is None
        assert summary["claims_total"] == summary["claims_not_checked"] == 1


_ACTIVE = "Met769 forms a hydrogen bond with erlotinib{d}"
_PAIR = "The hydrogen bond between Met769 and AQ4"
_DRUG = "A hydrogen bond between Met769 and erlotinib"
_GROUP = "the space group {cue}"


@pytest.mark.parametrize("distance, verdict", TIERS)
@pytest.mark.parametrize("assertion, joined", [
    (_PAIR + "{d} remains confirmed", "{claim}; " + _GROUP),
    (_PAIR + "{d} was confirmed", "{claim}; " + _GROUP),
    (_PAIR + "{d} has already been confirmed", "{claim}; " + _GROUP),
    (_DRUG + "{d} was confirmed", "{claim}, but " + _GROUP),
    (_DRUG + "{d} remains confirmed", "{claim}, but " + _GROUP),
    (_DRUG + "{d} was confirmed", "The space group {cue}; {claim}"),
    (_PAIR + "{d} remains confirmed", "The space group {cue}; {claim}"),
    (_PAIR + " was observed{d}", "{claim}; " + _GROUP),
    (_PAIR + " was confirmed{d}", "{claim}; " + _GROUP),
    (_PAIR + " was also confirmed{d}", "The sample purity {cue}; {claim}"),
    ("A hydrogen bond was confirmed between Met769 and AQ4{d}", "{claim}; " + _GROUP),
    ("A hydrogen bond exists between Met769 and erlotinib{d}", "The space group {cue}; {claim}"),
    ("We explicitly observed a hydrogen bond between Met769 and AQ4{d}", "{claim}, but " + _GROUP),
    ("We confirmed a hydrogen bond between Met769 and erlotinib{d}", "{claim}; " + _GROUP),
    ("We observed that " + _ACTIVE, "{claim}; " + _GROUP),
    ("We confirm that " + _ACTIVE, "{claim}, but " + _GROUP),
    ("The data show that " + _ACTIVE, "{claim}; the sample size {cue}"),
    ("We explicitly confirmed that " + _ACTIVE, "{claim}; " + _GROUP),
    ("The authors independently verified that " + _ACTIVE, "The trial location {cue}, but {claim}"),
    (_ACTIVE, "{claim}; the trial location {cue}"),
    (_ACTIVE, "{claim}; the crystal size {cue}"),
    (_ACTIVE, "{claim}; the date of publication {cue}"),
    (_ACTIVE, "{claim}; sample purity {cue}"),
    (_ACTIVE, "{claim}, and the publication date {cue}"),
    (_ACTIVE, "{claim}; the space group {cue} independently"),
])
def test_standalone_contact_evidence_survives_unrelated_pending_subject(
    egfr: StudioEngine, assertion: str, joined: str, distance: str, verdict: str,
):
    claim = assertion.format(d=distance)
    control, counts = _read(egfr, claim + ".")
    assert control["verdict"] == verdict
    for cue in ("remains|to be confirmed", "remains|to|be|confirmed", "remains to be confirmed"):
        raw = joined.format(claim=claim, cue=cue) + "."
        card, summary = _read(egfr, raw)
        assert card["verdict"] == verdict, raw
        for field in ("claimed_kinds", "claimed_distances", "claimed_uncertainties", "matched_contacts", "distance_check", "scope_check"):
            assert card[field] == control[field]
        assert summary == counts


@pytest.mark.parametrize("template", [
    "It {cue} that {claim}; the space group {cue}.",
    "The crystal size {cue}; the hydrogen bond between Met769 and AQ4 (3.8 angstrom) {cue}.",
    "We found insufficient evidence that {claim}; the space group {cue}.",
    "We have yet to confirm that {claim}; the space group {cue}.",
    "Assuming that {claim}; the space group {cue}.",
    "Provided that {claim}; the crystal size {cue}.",
    "We suspect that {claim}; the space group {cue}.",
    "We will confirm that {claim}; the trial location {cue}.",
    "We did not confirm that {claim}; the trial location {cue}.",
    "We have yet to confirm a hydrogen bond between Met769 and AQ4 (3.8 angstrom); the space group {cue}.",
    "A hydrogen bond was not confirmed between Met769 and AQ4 (3.8 angstrom); sample purity {cue}.",
    "We explicitly confirmed that {claim}; its clinical benefit {cue}.",
    "This resolution {cue}; we observed that {claim}.",
    "If the sample is cooled then {claim}; the trial location {cue}.",
    "The publication date {cue}, but {claim} only in the closed state.",
    "We explicitly confirmed that {claim}, but its existence {cue}.",
    "The hydrogen bond between Met769 and AQ4 was confirmed but {cue}.",
    "The hydrogen bond between Met769 and AQ4 was confirmed; the crystal resolution (3.8 angstrom) {cue}.",
    "The space group {cue}; the hydrogen bond between Met769 and AQ4 was not confirmed.",
])
def test_unresolved_contact_does_not_inherit_a_finding(egfr: StudioEngine, template: str):
    for cue in ("remains to be confirmed", "remains|to|be|confirmed"):
        card, summary = _read(egfr, template.format(claim=_ACTIVE.format(d=" (3.8 angstrom)"), cue=cue))
        assert card["verdict"] == "not_checked"
        assert card["claimed_distances"] == card["claimed_uncertainties"] == card["matched_contacts"] == []
        assert card["distance_check"] is card["scope_check"] is None
        assert summary["claims_total"] == summary["claims_not_checked"] == 1


@pytest.mark.parametrize("modifier", [
    "falsely", "incorrectly", "erroneously", "mistakenly", "only tentatively",
    "only partially", "allegedly", "prematurely", "incompletely",
])
@pytest.mark.parametrize("template", [
    _PAIR + "{d} was {modifier} confirmed",
    "We {modifier} confirmed that " + _ACTIVE,
])
def test_unreliable_confirmation_never_supplies_evidence(egfr: StudioEngine, modifier: str, template: str):
    for distance, _ in TIERS:
        contact = template.format(d=distance, modifier=modifier)
        for text in (
            f"{contact}.",
            f"{contact}; the space group remains to be confirmed.",
            f"The space group|remains|to be confirmed, but {contact}.",
        ):
            card, summary = _read(egfr, text)
            assert card["verdict"] == "not_checked", text
            assert modifier.split()[-1] in card["verdict_reason"]
            assert card["claimed_distances"] == card["claimed_uncertainties"] == card["matched_contacts"] == []
            assert card["distance_check"] is card["scope_check"] is None
            assert summary["claims_not_checked"] == 1 and summary["claims_mismatch"] == 0
            assert summary["confirmed_rate"] == summary["confirmed_rate_including_kind_only"] == {"n": 0, "of": 1, "rate": 0.0}


@pytest.mark.parametrize("distance, verdict", TIERS)
@pytest.mark.parametrize("template", [
    "A hydrogen bond{d} was confirmed between Met769 and erlotinib",
    "We explicitly confirmed a hydrogen bond{d} between Met769 and AQ4",
    "A hydrogen bond{d} between Met769 and AQ4 was explicitly confirmed",
    "Met769 forms a hydrogen bond{d} with erlotinib",
    "We explicitly confirmed that " + _ACTIVE,
])
def test_contact_distance_and_outer_pending_gaps_are_independent(
    egfr: StudioEngine, distance: str, verdict: str, template: str,
):
    control, counts = _read(egfr, _ACTIVE.format(d=distance) + ".")
    assert control["verdict"] == verdict
    contact = template.format(d=distance)
    for text in (
        f"{contact}.",
        f"{contact}; the space group remains to be confirmed.",
        f"{contact}; the space group|remains to be confirmed.",
        f"The space group|remains|to|be|confirmed; {contact}.",
        f"{contact}, but the space group remains|to be confirmed|independently.",
        f"The space group remains|to|be|confirmed independently, but {contact}.",
        f"{contact}; the space group remains|to be confirmed by diffraction.",
    ):
        card, summary = _read(egfr, text)
        assert card["verdict"] == verdict, text
        for field in ("claimed_distances", "claimed_uncertainties", "matched_contacts", "distance_check", "scope_check"):
            assert card[field] == control[field], text
        assert summary == counts


@pytest.mark.parametrize("aside", [
    "3.8", "3.8 angstrom in solution", "3.8 angstrom squared", "3.8 angstrom or 2.7 angstrom", "possibly",
])
def test_incomplete_or_qualified_parenthesis_is_not_a_contact_distance(egfr: StudioEngine, aside: str):
    text = f"A hydrogen bond ({aside}) was confirmed between Met769 and erlotinib; the space group|remains to be confirmed."
    card, _ = _read(egfr, text)
    assert card["verdict"] == "not_checked"
    assert not card["claimed_distances"] and not card["matched_contacts"] and card["distance_check"] is None


@pytest.mark.parametrize("length", [
    "about 3.8 angstrom", "0.38 nm", "3.3 (+/- 0.8) angstrom", "3.3 angstrom +/- 0.8 angstrom",
])
def test_complete_length_keeps_its_meaning_in_either_position(egfr: StudioEngine, length: str):
    pair = "between Met769 and erlotinib"
    control, counts = _read(egfr, f"A hydrogen bond was confirmed {pair} ({length}).")
    assert control["verdict"] == ("confirmed_wide_tolerance" if "+/-" in length else "distance_mismatch")
    for text in (
        f"A hydrogen bond ({length}) was confirmed {pair}",
        f"A hydrogen bond was confirmed {pair} ({length})",
    ):
        card, summary = _read(egfr, f"The space group|remains|to|be|confirmed|independently, but {text}.")
        assert summary == counts
        for field in ("verdict", "claimed_distances", "claimed_uncertainties", "distance_check", "matched_contacts"):
            assert card[field] == control[field]


@pytest.mark.parametrize("modifier", ["falsely", "incorrectly", "spuriously", "dubiously", "explicitly", "positively"])
def test_modifier_is_not_lost_at_a_narrow_pdf_gap(egfr: StudioEngine, modifier: str):
    for gap in (" ", "|"):
        for tail in ("", "; the space group|remains to be confirmed"):
            text = f"The hydrogen bond between Met769 and AQ4 (3.8 angstrom) was {modifier}{gap}confirmed{tail}."
            card, _ = _read(egfr, text)
            if modifier in {"explicitly", "positively"}:
                assert card["verdict"] == "distance_mismatch"
            else:
                assert card["verdict"] == "not_checked"
                assert not card["matched_contacts"] and not card["claimed_distances"]


@pytest.mark.parametrize("distance, verdict", TIERS)
@pytest.mark.parametrize("modifier", ["falsely", "incorrectly", "only tentatively"])
def test_adverse_assessment_belongs_to_its_own_subject(egfr: StudioEngine, distance: str, verdict: str, modifier: str):
    contact = f"The hydrogen bond between Met769 and AQ4{distance} was explicitly confirmed"
    assessment = f"the space group was {modifier} confirmed"
    control, counts = _read(egfr, contact + ".")
    for text in (f"{contact}; {assessment}.", f"{assessment.capitalize()}, but {contact}."):
        card, summary = _read(egfr, text)
        assert card["verdict"] == verdict
        assert card["distance_check"] == control["distance_check"]
        assert card["matched_contacts"] == control["matched_contacts"]
        assert summary == counts
    for subject in ("this contact", "its existence", "the exact distance", "the space group (2.7 angstrom)"):
        card, _ = _read(egfr, f"{contact}; {subject} was {modifier} confirmed.")
        assert card["verdict"] == "not_checked"
        assert not card["claimed_distances"] and not card["matched_contacts"] and card["distance_check"] is None


@pytest.mark.parametrize("modifier", [
    "fully", "definitely", "finally", "subsequently", "explicitly", "ultimately", "spectroscopically",
])
@pytest.mark.parametrize("template", [
    "We {modifier} confirmed that " + _ACTIVE,
    _PAIR + "{d} was {modifier} confirmed",
])
@pytest.mark.parametrize("distance, verdict", TIERS)
def test_confirmation_strength_time_and_method_preserve_the_finding(
    egfr: StudioEngine, modifier: str, template: str, distance: str, verdict: str,
):
    control, counts = _read(egfr, template.format(modifier="explicitly", d=distance) + ".")
    assert control["verdict"] == verdict
    claim = template.format(modifier=modifier, d=distance)
    for text in (
        claim + ".",
        claim.replace(" confirmed", "|confirmed") + ".",
        f"{claim}; the space group remains to be confirmed.",
        f"{claim}; the space group remains|to be confirmed.",
        f"The space group|remains|to|be|confirmed, but {claim}.",
        f"{claim}; the space group was incorrectly confirmed.",
    ):
        card, summary = _read(egfr, text)
        assert card["verdict"] == verdict, text
        for field in ("claimed_distances", "claimed_uncertainties", "matched_contacts", "distance_check", "scope_check"):
            assert card[field] == control[field]
        assert summary == counts


@pytest.mark.parametrize("modifier", [
    "falsely", "incorrectly", "wrongfully", "only partially", "partly", "tentatively", "provisionally",
    "doubtfully", "inconclusively", "unsuccessfully",
])
def test_limits_on_confirmation_still_apply_with_other_modifiers(egfr: StudioEngine, modifier: str):
    for distance, _ in TIERS:
        for text in (
            f"We subsequently {modifier} confirmed that {_ACTIVE.format(d=distance)}.",
            f"{_PAIR}{distance} was {modifier}|confirmed; the space group remains|to be confirmed.",
            f"The publication date remains|to be confirmed, but {_PAIR}{distance} was confirmed {modifier}.",
        ):
            card, summary = _read(egfr, text)
            assert card["verdict"] == "not_checked", text
            assert not card["claimed_distances"] and not card["claimed_uncertainties"] and not card["matched_contacts"]
            assert card["distance_check"] is card["scope_check"] is None
            assert summary["claims_total"] == summary["claims_not_checked"] == 1
            assert summary["confirmed_rate"] == summary["confirmed_rate_including_kind_only"] == {"n": 0, "of": 1, "rate": 0.0}


@pytest.mark.parametrize("modifier, expected", [
    ("fully", "distance_mismatch"), ("subsequently", "distance_mismatch"),
    ("falsely", "not_checked"), ("incorrectly", "not_checked"),
    ("partially", "not_checked"), ("tentatively", "not_checked"), ("insufficiently", "not_checked"),
])
def test_confirmation_modifier_next_to_auxiliary_or_subject(egfr: StudioEngine, modifier: str, expected: str):
    pair = "The hydrogen bond between Met769 and AQ4 (3.8 angstrom)"
    for claim in (
        f"{pair} was|{modifier} confirmed",
        f"{pair} has {modifier} been confirmed",
        f"We|{modifier}|confirmed that Met769 forms a hydrogen bond with erlotinib (3.8 angstrom)",
    ):
        for tail in (".", "; the space group remains|to be confirmed."):
            card, summary = _read(egfr, claim + tail)
            assert card["verdict"] == expected, claim + tail
            assert summary["claims_mismatch"] == int(expected == "distance_mismatch")
            if expected == "not_checked":
                assert not card["matched_contacts"] and not card["claimed_distances"] and card["distance_check"] is None


@pytest.mark.parametrize("first, second, limited", [
    ("only", "partially", True),
    ("only", "tentatively", True),
    ("subsequently", "incorrectly", True),
    ("subsequently", "falsely", True),
    ("initially", "provisionally", True),
    ("very", "tentatively", True),
    ("quite", "incorrectly", True),
    ("somewhat", "inconclusively", True),
    ("rather", "tentatively", True),
    ("mistakenly", "also", True),
    ("partly", "independently", True),
    ("subsequently", "fully", False),
    ("subsequently", "explicitly", False),
    ("finally", "unambiguously", False),
    ("very", "clearly", False),
    ("quite", "explicitly", False),
])
@pytest.mark.parametrize("template", ["We {} that " + _ACTIVE, _PAIR + "{d} was {}"])
@pytest.mark.parametrize("distance, verdict", TIERS)
def test_both_confirmation_gaps_preserve_the_whole_modifier_phrase(
    egfr: StudioEngine, first: str, second: str, limited: bool, template: str, distance: str, verdict: str,
):
    control, counts = _read(egfr, template.format("explicitly confirmed", d=distance) + ".")
    assert control["verdict"] == verdict
    for left, right in product((" ", "|"), repeat=2):
        phrase = f"{first}{left}{second}{right}confirmed"
        claim = template.format(phrase, d=distance)
        for text in (
            claim + ".",
            f"{claim}; the space group remains|to be confirmed.",
            f"The space group remains|to be confirmed, but {claim}.",
        ):
            card, summary = _read(egfr, text)
            if limited:
                _assert_no_comparison(card, summary)
            else:
                assert card["verdict"] == verdict, text
                for field in ("claimed_distances", "claimed_uncertainties", "matched_contacts", "distance_check"):
                    assert card[field] == control[field]
                assert summary == counts


@pytest.mark.parametrize("distance, verdict", TIERS)
@pytest.mark.parametrize("subject", ["this contact", "its existence", "the space group", "the space group (2.7 angstrom)"])
def test_joined_assessment_keeps_its_subject(egfr: StudioEngine, subject: str, distance: str, verdict: str):
    contact = "We fully confirmed that " + _ACTIVE.format(d=distance)
    control, counts = _read(egfr, contact + ".")
    for phrase in ("only partially confirmed", "only|partially confirmed", "only|tentatively|confirmed"):
        card, summary = _read(egfr, f"{contact}; {subject} was {phrase}.")
        if subject == "the space group":
            assert card["verdict"] == verdict
            assert card["distance_check"] == control["distance_check"]
            assert card["matched_contacts"] == control["matched_contacts"]
            assert summary == counts
        else:
            _assert_no_comparison(card, summary)


def _assert_no_comparison(card: dict, summary: dict):
    assert card["verdict"] == "not_checked", card["sentence"]
    assert card["claimed_distances"] == card["claimed_uncertainties"] == card["matched_contacts"] == []
    assert card["distance_check"] is card["scope_check"] is None
    assert card["mixed_parts"] == []
    assert summary["claims_not_checked"] == summary["claims_total"] == 1 and summary["claims_mismatch"] == 0
    assert summary["confirmed_rate"] == summary["confirmed_rate_including_kind_only"] == {"n": 0, "of": 1, "rate": 0.0}


@pytest.mark.parametrize("distance, verdict", TIERS)
@pytest.mark.parametrize("first, limit", [
    ("only", "partially"), ("only", "tentatively"),
    ("subsequently", "incorrectly"), ("subsequently", "falsely"),
])
@pytest.mark.parametrize("predicate", ["is {}confirmed", "was {}confirmed", "has been {}confirmed", "has {}been confirmed"])
def test_tense_does_not_change_which_subject_is_qualified(
    egfr: StudioEngine, distance: str, verdict: str, first: str, limit: str, predicate: str,
):
    contact = _ACTIVE.format(d=distance)
    control, counts = _read(egfr, contact + ".")
    assert control["verdict"] == verdict
    for left, right in product((" ", "|"), repeat=2):
        evaluation = predicate.format(f"{first}{left}{limit}{right}")
        for text in (f"{contact}; the space group {evaluation}.", f"The space group {evaluation}; {contact}."):
            card, summary = _read(egfr, text)
            assert card["verdict"] == verdict, text
            for field in ("claimed_distances", "claimed_uncertainties", "matched_contacts", "distance_check", "scope_check"):
                assert card[field] == control[field]
            assert summary == counts
            ref = text.replace("the space group", "this contact").replace("The space group", "This contact")
            _assert_no_comparison(*_read(egfr, ref))


@pytest.mark.parametrize("predicate", [
    "is|only|partially|confirmed", "was|subsequently|incorrectly confirmed",
    "has|been|only|partially|confirmed", "has|only|tentatively|been|confirmed",
    "has only|been|partially confirmed", "had already been incorrectly confirmed",
])
def test_auxiliary_gaps_keep_the_assessment_with_its_subject(egfr: StudioEngine, predicate: str):
    claim = _ACTIVE.format(d=" (3.8 angstrom)")
    card, summary = _read(egfr, f"The publication date {predicate}, but {claim}.")
    assert card["verdict"] == "distance_mismatch" and summary["claims_mismatch"] == 1
    assert card["claimed_distances"] == [3.8] and card["distance_check"]["measured_a"] == 2.7
    for subject in ("this contact", "its existence", "the sample purity (2.7 angstrom)"):
        _assert_no_comparison(*_read(egfr, f"{claim}; {subject} {predicate}."))
    _assert_no_comparison(*_read(egfr, f"{_PAIR} (3.8 angstrom) {predicate}."))


@pytest.mark.parametrize("claim", [
    "We found insufficient evidence that " + _ACTIVE,
    "We did not confirm that " + _ACTIVE,
    "It remains|to be confirmed that " + _ACTIVE,
    "If the sample is cooled then " + _ACTIVE,
    _ACTIVE + " in the open state",
])
def test_separate_perfect_clause_does_not_supply_a_contact(egfr: StudioEngine, claim: str):
    text = claim.format(d=" (2.7 angstrom)") + "; the space group has only|partially been confirmed."
    _assert_no_comparison(*_read(egfr, text))


@pytest.mark.parametrize("verb", [
    "has|been subsequently fully|confirmed",
    "has subsequently been fully confirmed",
    "has subsequently fully|been|confirmed",
    "has|been|confirmed subsequently fully",
])
def test_complete_positive_perfect_keeps_its_distance(egfr: StudioEngine, verb: str):
    text = f"{_PAIR} (3.8 angstrom) {verb}; the space group has only|partially been confirmed."
    card, summary = _read(egfr, text)
    assert card["verdict"] == "distance_mismatch"
    assert card["claimed_distances"] == [3.8] and card["distance_check"]["measured_a"] == 2.7
    assert summary["claims_mismatch"] == 1


@pytest.mark.parametrize("verb", [
    "has been|confirmed only partially",
    "has|been|confirmed|only|tentatively",
    "has been confirmed only|partially",
])
def test_postposed_limit_stays_with_the_perfect_predicate(egfr: StudioEngine, verb: str):
    contact = _ACTIVE.format(d=" (2.7 angstrom)")
    _assert_no_comparison(*_read(egfr, f"{_PAIR} (2.7 angstrom) {verb}."))
    _assert_no_comparison(*_read(egfr, f"{contact}; this contact {verb}."))
    card, _ = _read(egfr, f"{contact}; the space group {verb}.")
    assert card["verdict"] == "confirmed"


@pytest.mark.parametrize("verb", ["is|tentatively|confirmed", "has|been|confirmed|tentatively"])
def test_joined_subject_does_not_hide_a_reference_to_the_contact(egfr: StudioEngine, verb: str):
    claim = _ACTIVE.format(d=" (3.8 angstrom)")
    _assert_no_comparison(*_read(egfr, f"{claim}; this contact|{verb}."))
    card, summary = _read(egfr, f"{claim}; the space group|{verb}.")
    assert card["verdict"] == "distance_mismatch" and summary["claims_mismatch"] == 1


@pytest.mark.parametrize("verb", ["has only partially confirmed", "has not been confirmed", "is still uncertain"])
def test_ambiguous_or_negated_predicate_cannot_be_detached(egfr: StudioEngine, verb: str):
    text = _ACTIVE.format(d=" (2.7 angstrom)") + f"; the space group {verb}."
    _assert_no_comparison(*_read(egfr, text))
