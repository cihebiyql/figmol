"""Claimed distances in paper text: sentence splitting, classification, number reading and the verdict.

The central group is "wrong value": a distance that is really wrong must never come out as confirmed, for every kind of
sentence, unit spelling and extraction path. The model used is 1M17, where Met769 is hydrogen bonded to erlotinib at 2.70 Å.
"""

from __future__ import annotations

import re
from pathlib import Path
from typing import Any

import pytest

from figmol.engine import StudioEngine
from figmol.science.paper_claims import (
    Entity,
    classify_sentence,
    extract_quantities,
    segment_pages,
)
from figmol.science.paper_companion import ground_paper_on_complex
from figmol.spec.models import InteractionRuleSpec

BENCH = Path(__file__).resolve().parents[1] / "benchmarks"
HB = "Met769 forms a hydrogen bond with erlotinib"


@pytest.fixture(scope="module")
def egfr(tmp_path_factory: pytest.TempPathFactory) -> StudioEngine:
    eng = StudioEngine(cache_dir=tmp_path_factory.mktemp("egfr"))
    eng.open_structure(str(BENCH / "1M17.cif"))
    return eng


@pytest.fixture(scope="module")
def ace2(tmp_path_factory: pytest.TempPathFactory) -> StudioEngine:
    eng = StudioEngine(cache_dir=tmp_path_factory.mktemp("ace2"))
    eng.open_structure(str(BENCH / "6M0J.cif"))
    return eng


def _claim(eng: StudioEngine, text: str) -> dict[str, Any]:
    claims = eng.analyze_paper_text(text)["claims"]
    assert len(claims) == 1, claims
    return claims[0]


def _confirmed(res: dict[str, Any]) -> int:
    """Sentences counted as confirmed in either tier."""
    return res["summary"]["claims_confirmed_with_distance"] + res["summary"]["claims_confirmed_kind_only"]


def _entities(text: str) -> list[Entity]:
    residues = [Entity(m.start(), m.end(), m[0]) for m in re.finditer(r"\b(?:Met|Thr|Lys|Asp)[ -]?\d{1,4}\b(?!\.\d)", text)]
    return residues + [Entity(m.start(), m.end(), m[0], True) for m in re.finditer(r"\b[A-Z]\d{2,4}[A-Z]\b", text)]


def _classify(text: str) -> Any:
    (sentence,) = segment_pages([text])
    return classify_sentence(sentence, _entities(sentence.text))


def _extract(text: str) -> Any:
    return extract_quantities(text, _entities(text))


# ---------------------------------------------------------------------------------------------------------------------
# Wrong values
# ---------------------------------------------------------------------------------------------------------------------

# (spelling, whether the unit is accepted). "{}" is the number, given in Å or, for nm, divided by ten.
UNITS = [
    ("{} Å", True), ("{}Å", True), ("{}\u00a0Å", True), ("{}\u202fÅ", True), ("{} \u212b", True), ("{} A\u030a", True), ("{}-Å", True), ("{}\nÅ", True),
    ("{} ˚A", True), ("{} °A", True), ("{} ˚ A", True), ("{}°A", True), ("{} A˚", True), ("{} Â°A", True), ("{} Ã…", True), ("{} â„«", True),
    ("{} angstrom", True), ("{} angstroms", True), ("{} Angstroms", True), ("{} ångström", True), ("{} A", True), ("{}A", True), ("{} nm", True), ("{}nm", True),
    # not accepted: the number must be left alone, not taken for Å
    ("{} pm", False), ("{} å", False), ("{} \ufffd", False), ("{} \ufffdA", False), ("{} °", False), ("{} ˚", False), ("{} (cid:23)", False), ("{} a.u.", False), ("{} Ao", False),
    ("{} units", False), ("{} AA", False), ("{} ang", False), ("{} nM", False), ("{} Åaway", False), ("{} \uf0c5", False), ("{}", False),
]


@pytest.mark.parametrize(("unit", "accepted"), UNITS)
def test_wrong_value_in_every_unit_spelling(egfr: StudioEngine, unit: str, accepted: bool):
    in_nm = re.search(r"nm\b", unit) is not None
    for value, verdict in ((3.9, "distance_mismatch"), (5.9, "out_of_scope")):  # inside and outside the range of a hydrogen bond
        wrong = _claim(egfr, f"{HB} at {unit.format(f'{value / 10:.2f}' if in_nm else value)}.")
        assert wrong["verdict"] == (verdict if accepted else "not_checked"), wrong["verdict_reason"]
        assert wrong["claimed_distances"] == ([value] if accepted else [])
    # The same spelling with the right number: accepted spellings are really read, the others stay unread
    right = _claim(egfr, f"{HB} at {unit.format('0.27' if in_nm else '2.7')}.")
    assert right["verdict"] == ("confirmed" if accepted else "not_checked"), right["verdict_reason"]


WRONG_VALUE_BY_PATH = [
    # plain decimals, integers, many digits
    f"{HB} at 5.9 Å.", f"{HB} at 6 Å.", f"{HB} at 5.901 Å.", f"{HB} (5.9 Å).", f"{HB}, 5.9 Å.", f"{HB}: 5.9 Å.", f"{HB}, d = 5.9 Å.", f"{HB} at 12.7 Å.", f"{HB} at 102.7 Å.", f"{HB} at 25 Å.",
    f"{HB} at a distance of 5.9 Å.", "The distance between Met769 and erlotinib is 5.9 Å.", "Met769 forms a 5.9 Å hydrogen bond with erlotinib.",
    # hyphen that is not a range
    "Erlotinib forms a hydrogen bond with Met 769 - 5.9 Å.", "Erlotinib forms a hydrogen bond with Met769-5.9 Å.", "Erlotinib forms a hydrogen bond with Met-769 – 5.9 Å.",
    # residue number swallowing the integer part
    "Erlotinib forms a hydrogen bond with Met 5.9 Å from Met769.",
    # lists
    f"{HB} at 2.7 and 5.9 Å.", f"{HB} at 5.9 and 2.7 Å.", f"{HB} at 2.7 Å and 5.9 Å.", f"{HB} at 2.7, 2.8 and 5.9 Å.", f"{HB} at 2.7 or 5.9 Å.", f"{HB} at 2.7/5.9 Å.",
    f"{HB} at 2.7 Å and 2.8 Å.",  # one measured distance cannot certify two claimed ones
    "Met769 at 5.9 (chain A) and 2.7 Å (chain B) forms a hydrogen bond with erlotinib.",
    # intervals
    f"{HB} at 5.1-5.9 Å.", f"{HB} at 5.1–5.9 Å.", f"{HB} at 5.1 to 5.9 Å.", f"{HB}, between 5.1 and 5.9 Å.", f"{HB} at 2.7 to 5.9 Å.", f"{HB}, 9 - 2.7 Å.", f"{HB}, 5-2.7 Å.", f"{HB}, 5.1 Å to 5.9 Å.",
    # error terms
    f"{HB} at 5.9 ± 0.2 Å.", f"{HB} at 5.9 (± 0.2) Å.", f"{HB} at 5.9 Å ± 0.2 Å.", f"{HB} at 5.9 +/- 0.2 Å.", f"{HB} at 5.9(2) Å.",
    # areas, resolutions, other formats
    f"{HB} at 5.9 Å2.", f"{HB} at 5.9 Å².", f"{HB} at 5.9 A2.", f"{HB} at 5.9 Å 2.", f"{HB} at 5.9 square Å.", f"{HB} at 5.9 Å and 2.6 Å resolution.", f"{HB} at 5.9 Å (50-2.6 Å resolution).",
    f"In the 2.6 Å crystal structure, {HB} at 5.9 Å.", f"{HB} at 5.9 Å, burying a surface area of 404 Å².", "Met769 is buried and its hydrogen bond to erlotinib is 5.9 Å.",
    "Met769 is buried and its hydrogen bond to erlotinib is 25.4 Å.", f"{HB} at 5,9 Å.", f"{HB} at 5·9 Å.", f"{HB} at 5,901 Å.", f"{HB} at .59 nm.", f"{HB} at 5. 9 Å.", f"{HB} at 5 .9 Å.", f"{HB} at 5.\n9 Å.",
    f"{HB} at a distance of 5.9.", f"{HB} at six Å.", f"{HB} at5.9 Å.", f"{HB} at a distance of 5 .",
    # thresholds and movements
    f"{HB} at more than 5.9 Å.", f"{HB} at < 5.9 Å.", f"{HB} at ≤5.9 Å.", f"{HB} at 5.9 Å or less.", f"{HB} at 5.9 Å and below.", "The Met769 hydrogen bond to erlotinib shifts 5.9 Å.",
    "The Met769 hydrogen bond to erlotinib refined to 5.9 Å.", f"{HB}, radius 5.9 Å.",
    # the wrong value sits where an incomplete reading would lose it
    f"{HB} at\n5.9 Å.", f"{HB} at\n\n5.9 Å.", f"{HB} (cf. 5.9 Å).", f"{HB} (ca. 5.9 Å).", f"{HB} (approx. 5.9 Å).", f"{HB} (Fig. 2, 5.9 Å).", f"{HB} (Fig. 2; 5.9 Å).", f"{HB} (see Fig. 2. 5.9 Å).",
    f"{HB}, {'as described at length ' * 16}at 5.9 Å.", f"{HB}; the distance is 5.9 Å.", f"{HB}, while the distance is 5.9 Å.",
]


# The same paths with wrong values that are short enough to be compared
WRONG_VALUE_BY_PATH += [t.replace("5.9", "3.9").replace("5.1", "3.6") for t in WRONG_VALUE_BY_PATH if "5.9" in t]


@pytest.mark.parametrize("text", WRONG_VALUE_BY_PATH)
def test_wrong_value_on_every_extraction_path(egfr: StudioEngine, text: str):
    res = egfr.analyze_paper_text(text)
    assert res["claims"], "must stay visible"
    assert _confirmed(res) == res["summary"]["claims_confirmed_wide_tolerance"] == 0
    assert res["claims"][0]["verdict"] in ("distance_mismatch", "not_checked", "out_of_scope"), res["claims"][0]


@pytest.mark.parametrize("value", ["3.9", "5.9"])
@pytest.mark.parametrize("noise", [" ", "\n", "\n\n", "-\n", "\u00a0", ".", ". ", ",", ";", "; ", "(", ")", "-", "8", "x", "\ufffd", None], ids=repr)
def test_wrong_value_survives_extraction_damage(egfr: StudioEngine, noise: str | None, value: str):
    """Damage the sentence at every position (None deletes a character): the wrong distance must never turn into a confirmation."""
    text = f"{HB} at {value} Å."
    for i in range(len(text)):
        damaged = text[:i] + (noise if noise is not None else "") + text[i + (noise is None) :]
        res = egfr.analyze_paper_text(damaged)
        assert _confirmed(res) == 0, repr(damaged)


@pytest.mark.parametrize("paper_id", ["1M17", "6M0J", "5O45", "1CWA", "7C8V"])
def test_falsified_distances_in_the_curated_papers(tmp_path: Path, paper_id: str):
    eng = StudioEngine(cache_dir=tmp_path)
    paper = eng.open_curated_paper(paper_id, open_structure=True)
    quoted = [c for c in paper["claims"] if c["distance_check"] and c["verdict"].startswith("confirmed")]
    assert quoted
    for claim in quoted:
        for m in re.finditer(r"\d\.\d\d(?= Å)", claim["sentence"]):
            for shift in (0.9, 2.0):
                wrong = claim["sentence"][: m.start()] + f"{float(m[0]) + shift:.2f}" + claim["sentence"][m.end() :]
                assert _confirmed(eng.analyze_paper_text(wrong)) == 0, wrong


@pytest.mark.parametrize(
    ("page_1", "page_2"),
    [(f"{HB} at", "5.9 Å."), (f"{HB} at", "Page 2 of 9\n\n5.9 Å."), ("There is no evidence that", "Met769 forms a hydrogen bond with erlotinib (2.7 Å)."), (f"{HB}", "At 5.9 Å.")],
)
def test_sentence_cut_by_a_page_break_is_not_confirmed(egfr: StudioEngine, page_1: str, page_2: str):
    res = ground_paper_on_complex(
        pages=[page_1, page_2], title="Cut", source_kind="pdf", extraction_status="ok", cpx=egfr.active_complex, report=egfr._compute_interactions(egfr.spec, egfr.active_complex)
    )
    assert res["claims"] and _confirmed(res) == 0


@pytest.mark.parametrize(
    ("text", "verdict"),
    [
        # The other pair has the quoted distance, the named one does not
        ("Lys417 forms a salt bridge with Asp30 (3.9 Å), and Asn487 forms a hydrogen bond with Tyr83 (2.7 Å).", "distance_mismatch"),
        ("Asn487 forms a hydrogen bond with Tyr83 (2.8 Å), and Lys417 forms a salt bridge with Asp30 (3.9 Å).", "distance_mismatch"),
        ("Lys417 forms a salt bridge with Asp30 (5.9 Å), and Asn487 forms a hydrogen bond with Tyr83 (2.7 Å).", "out_of_scope"),
        ("Lys417 and Asn487 contact Asp30 and Tyr83 at 2.8 Å.", "not_checked"),
        ("Lys417 forms a salt bridge with Tyr41 (2.9 Å).", "unverified"),
        ("Lys417 forms a salt bridge at 2.9 Å.", "partial"),
        ("The Cα distance between Lys417 and Asp30 is 5.9 Å.", "not_checked"),
        ("The distance between Lys417 and Asp30 is 5.9 Å.", "not_checked"),  # neither atoms nor interaction given: no accusation
        ("The Ca distance between Lys417 and Asp30 is 5.9 Å.", "not_checked"),  # Cα without its Greek letter
        ("The hydrogen bond between Lys417 (Nζ) and Asp30 (Oδ1) is 3.9 Å.", "partial"),
        ("The salt bridge between Lys417 (Nζ) and Asp30 (Oδ1) is 3.9 Å.", "not_checked"),
        ("The ligand forms a salt bridge with Lys417 at 2.9 Å and Asp30.", "not_checked"),
        ("Lys417 lies 2.9 Å from Asp30 in a salt bridge.", "confirmed"),
        ("In the T500A mutant Lys417 forms a salt bridge with Asp30 (2.9 Å).", "not_checked"),
        ("In 7DF4 Lys417 forms a salt bridge with Asp30 (2.9 Å).", "not_checked"),
        ("Lys417 and Asp30 are apart, while Asn487 is near Tyr83.", "context_only"),  # contact words, but no kind of contact
        # Right values
        ("Lys417 forms a salt bridge with Asp30 (2.9 Å).", "confirmed"),
        ("In 6M0J Lys417 forms a salt bridge with Asp30 (2.9 Å).", "confirmed"),
        ("Lys417 forms a salt bridge with Asp30 at 2.90 Å (disrupted by K417N).", "confirmed"),
    ],
)
def test_distance_belongs_to_its_residue_pair(ace2: StudioEngine, text: str, verdict: str):
    claim = _claim(ace2, text)
    assert claim["verdict"] == verdict, claim["verdict_reason"]


def test_named_ligand_must_be_the_loaded_one(egfr: StudioEngine):
    assert _claim(egfr, "Met769 forms a hydrogen bond with gefitinib at 2.7 Å.")["verdict"] == "not_checked"
    assert _claim(egfr, "Met769 forms a hydrogen bond with the inhibitor at 2.7 Å.")["verdict"] == "confirmed"


# ---------------------------------------------------------------------------------------------------------------------
# Step 1: sentences and sections
# ---------------------------------------------------------------------------------------------------------------------


@pytest.mark.parametrize(
    ("text", "expected"),
    [
        ("Met769 binds (Fig. 2A). Thr766 does too.", ["Met769 binds (Fig. 2A).", "Thr766 does too."]),
        *[(f"Seen by Smith {abbr} The bond is short.", [f"Seen by Smith {abbr} The bond is short."]) for abbr in ("et al.", "ca.", "approx.", "vs.", "e.g.", "i.e.", "Dr.", "No.", "Fig.")],
        ("A bond of 2.7 Å. Thr766 follows.", ["A bond of 2.7 Å.", "Thr766 follows."]),
        ("A bond of 2.7 A. Thr766 follows.", ["A bond of 2.7 A.", "Thr766 follows."]),
        ("The bond to\nMet769 is\n2.7\nÅ long. Next one.", ["The bond to Met769 is 2.7 Å long.", "Next one."]),
        ("A hydro-\ngen bond.", ["A hydrogen bond."]),
        ("First thing\n\nSecond thing.", ["First thing", "Second thing."]),
        ("The distance is\n\n2.7 Å long.", ["The distance is 2.7 Å long."]),
        ("第一句。第二句。", ["第一句。", "第二句。"]),
    ],
)
def test_sentence_boundaries(text: str, expected: list[str]):
    sentences = segment_pages([text])
    assert [s.text for s in sentences] == expected
    for s in sentences:
        assert " ".join(text[s.start : s.end].split())[:5] == s.text[:5]  # offsets point into the raw page


def test_incomplete_sentences_are_marked():
    assert [s.complete for s in segment_pages(["Title without stop\n\nA full sentence. No stop here"])] == [False, True, True]
    assert [s.complete for s in segment_pages(["It binds with", "Met769 at 2.7 Å. Then this."])] == [False, False, True]
    assert [s.complete for s in segment_pages(["Results\nIt binds.\nDiscussion\nof Met769 at 2.7 Å. Then this."])] == [True, False, True]


def test_sections():
    pages = [
        "Some front matter.\nAbstract\nShort text.\nResults\nWe see it.\n\nFigure 1. Overview of the site.\n\nBack in results.\n2. Materials and Methods\nWe did things.",
        "Still methods.\nDiscussion\nThese methods\nare fine.\nFigure 2. No blank line here. Whose sentence is this?\nR E F E R E N C E S\nSmith 2020.\nSupplementary Information\nMore.",
    ]
    assert [(s.section, s.text) for s in segment_pages(pages)] == [
        ("unknown", "Some front matter."), ("abstract", "Short text."), ("results", "We see it."), ("figure_caption", "Figure 1. Overview of the site."),
        ("results", "Back in results."), ("methods", "We did things."), ("methods", "Still methods."), ("discussion", "These methods are fine."),
        ("figure_caption", "Figure 2. No blank line here."), ("unknown", "Whose sentence is this?"), ("references", "Smith 2020."), ("supplementary", "More."),
    ]


@pytest.mark.parametrize("heading", ["Methods", "METHODS", "2. Materials and methods", "MATERIALS & METHODS", "Experimental Section", "STAR★Methods", "Online Methods", "Crystallization"])
def test_methods_section_makes_no_claims(egfr: StudioEngine, heading: str):
    res = egfr.analyze_paper_text(f"{heading}\n{HB} at 5.9 Å.\nResults\n{HB} at 2.7 Å.")
    assert [c["verdict"] for c in res["claims"]] == ["confirmed"]
    assert res["excluded_sentences"][0]["class_evidence"] == ["section: methods"]


# ---------------------------------------------------------------------------------------------------------------------
# Step 2: classes
# ---------------------------------------------------------------------------------------------------------------------

DEFINITIONS = [
    ("Contacts of Met769 were defined as hydrogen bonds at {} Å.", "defined as"),
    ("Met769 and Thr766 were considered hydrogen bonded at {} Å.", "considered"),
    ("Using a cutoff, Met769 is hydrogen bonded to erlotinib at {} Å.", "cutoff"),
    ("A cut-\noff of {} Å was taken for the Met769 hydrogen bond.", "cutoff"),
    ("The criterion for the Met769 hydrogen bond to erlotinib was {} Å.", "criterion"),
    ("Met769 is hydrogen bonded to erlotinib with a threshold of {} Å.", "threshold"),
    ("Met769 is hydrogen bonded to erlotinib with a thres hold of {} Å.", "glued words"),
    ("Residues within {} Å of erlotinib, such as Met769, form hydrogen bonds.", "within X of"),
    ("Residues within a radius of {} Å of erlotinib, such as Met769, form hydrogen bonds.", "within X of"),
    ("A hydrogen bond of Met769 to erlotinib was assigned when it was {} Å.", "assigned when"),
    ("For the Met769 hydrogen bond to erlotinib we used {} Å.", "we used"),
    ("Met769 forms a hydrogen bond with erlotinib if the distance is {} Å.", "if the distance"),
]


@pytest.mark.parametrize("value", ["5.9", "2.7"])
@pytest.mark.parametrize(("template", "rule"), DEFINITIONS)
def test_definitions_are_dropped_whole(egfr: StudioEngine, template: str, rule: str, value: str):
    res = egfr.analyze_paper_text(template.format(value))
    assert res["claims"] == [] and _confirmed(res) == 0
    assert res["summary"]["definition_sentences_excluded"] == 1
    assert any(e.startswith(rule) for e in res["excluded_sentences"][0]["class_evidence"])
    assert "Met769" in {r["key"] for r in res["residues"]}  # the residue itself is not lost


NEGATIONS = [
    "Met769 does not form a hydrogen bond with erlotinib{}.", "Met769 doesn’t form a hydrogen bond with erlotinib{}.", "Met769 doesnotform a hydrogen bond with erlotinib{}.",
    "No contact was observed between Met769 and erlotinib{}.", "Met769 is not within hydrogen bonding distance of erlotinib{}.", "Met769 failed to form a hydrogen bond with erlotinib{}.",
    "The hydrogen bond between Met769 and erlotinib{} is absent.", "Met769 lacks a hydrogen bond with erlotinib{}.", "Met769 cannot form a hydrogen bond with erlotinib{}.",
    "Neither Met769 nor Thr766 forms a hydrogen bond with erlotinib{}.", "The hydrogen bond of Met769 with erlotinib{} is lost.", "Met769 is too far from erlotinib{} for a hydrogen bond.",
    "Met769 no longer forms a hydrogen bond with erlotinib{}.", "In the absence of a hydrogen bond, Met769 contacts erlotinib{}.", "Met769 contacts erlotinib{} without a hydrogen bond.",
    "Met769 is unable to form a hydrogen bond with erlotinib{}.", "Met769 contacts the hinge rather than forming a hydrogen bond with erlotinib{}.",
    "There is no hydrogen bond with Met769 in the erlotinib complex{}.",
    "Met769 and erlotinib do not make a hydrogen bond{}.",
    "Met769 did not establish a hydrogen bond with erlotinib{}.",
    "Met769 could not participate in a hydrogen bond with erlotinib{}.",
    "Met769 can't engage in hydrogen bonding with erlotinib{}.",
    "Met769 doesn't interact with erlotinib via a hydrogen bond{}.",
    "Met769 didn't show a hydrogen bond with erlotinib{}.",
    "Met769 fails to exhibit a hydrogen bond with erlotinib{}.",
    "Met769 never displays a hydrogen bond with erlotinib{}.",
    "Met769 does not mediate a hydrogen bond with erlotinib{}.",
    "Met769 does not maintain a hydrogen bond with erlotinib{}.",
    "Met769 binds erlotinib without forming a hydrogen bond{}.",
    "Met769 binds erlotinib without making a hydrogen bond{}.",
    "Met769 and erlotinib lack a hydrogen bond{}.",
    "Met769 lacked a hydrogen bond with erlotinib{}.",
    "The complex lacking a hydrogen bond between Met769 and erlotinib{} was resolved.",
    "We observed loss of the hydrogen bond between Met769 and erlotinib{}.",
    "Met769 lost its hydrogen bond with erlotinib{}.",
    "Met769 is devoid of hydrogen bonds with erlotinib{}.",
    "Met769 is not involved in a hydrogen bond with erlotinib{}.",
    "Met769 is not forming a hydrogen bond with erlotinib{}.",
    "Met769 is not making a hydrogen bond with erlotinib{}.",
    "Met769 is not engaged in hydrogen bonding with erlotinib{}.",
    "A hydrogen bond between Met769 and erlotinib{} was not observed.",
    "A hydrogen bond between Met769 and erlotinib{} was not detected.",
    "A hydrogen bond between Met769 and erlotinib{} is not present.",
    "The hydrogen bond between Met769 and erlotinib{} remained undetected.",
    "The hydrogen bond between Met769 and erlotinib{} remained unobserved.",
    "Met769 forms neither a hydrogen bond nor a salt bridge with erlotinib{}.",
]


@pytest.mark.parametrize("distance", ["", " (2.7 Å)", " (5.9 Å)"])
@pytest.mark.parametrize("template", NEGATIONS)
def test_negated_contacts_are_never_confirmed(egfr: StudioEngine, template: str, distance: str):
    claim = _claim(egfr, template.format(distance))
    assert claim["verdict"] == "not_checked" and claim["claimed_distances"] == []
    assert claim["sentence_class"] == "negation", claim["class_evidence"]


@pytest.mark.parametrize("distance", ["", " (2.7 Å)", " (3.8 Å)"])
@pytest.mark.parametrize("predicate", [
    "does not form", "doesnʼt form", "didn‘t form", "canʼt make",
    "binds withoutforming", "binds withoutmaking", "is unableto form", "neverforms",
])
def test_negation_with_pdf_spacing_and_apostrophes(egfr: StudioEngine, predicate: str, distance: str):
    claim = _claim(egfr, f"Met769 {predicate} a hydrogen bond with erlotinib{distance}.")
    assert claim["verdict"] == "not_checked"
    assert claim["sentence_class"] == "negation" and "negat" in claim["verdict_reason"]
    assert not claim["claimed_distances"] and not claim["matched_contacts"]
    assert claim["distance_check"] is None


@pytest.mark.parametrize("text", [
    "Met769 does not form a hydrogen bond (3.8 Å).",
    "No hydrogen bond with Met769.",
    "Lys417 lacks a salt bridge with Asp30 (2.9 Å).",
    "Neither Lys417 nor Asp30 forms a salt bridge with the other.",
    "Lys417 forms a salt bridge with Asp30 (2.9 Å), but this contact was not observed.",
    "Lys417 forms a salt bridge with Asp30 (2.9 Å), but the Lys417–Asp30 salt bridge was not observed.",
    "Lys417 forms a salt bridge with Asp30 (2.9 Å), but it was not observed due to a steric clash.",
    "In the apo state Arg100 makes no contacts, but Lys417 forms a salt bridge with Asp30 (2.9 Å).",
    "In T500A Arg100 makes no contacts, but Lys417 forms a salt bridge with Asp30 (2.9 Å).",
    "Does Arg100 make no contacts, whereas Lys417 forms a salt bridge with Asp30 (2.9 Å)?",
    "Lys417 not only fails to form a salt bridge with Asp30 but also loses its other contacts.",
    "Neither Lys417 nor Asp30 forms a salt bridge (but Lys417 forms a salt bridge with Asp30 at 2.9 Å).",
    "No evidence suggests that Lys417 forms a salt bridge with Asp30 (2.9 Å).",
])
def test_negated_contacts_do_not_give_mismatches(ace2: StudioEngine, text: str):
    assert _claim(ace2, text)["verdict"] == "not_checked"


def test_negation_still_covers_the_first_residue_in_a_list(egfr: StudioEngine):
    text = f"{HB} at 2.7 Å, but neither Met769 nor Thr766 forms a hydrogen bond with erlotinib."
    assert _claim(egfr, text)["verdict"] == "not_checked"


@pytest.mark.parametrize("joiner", [", whereas ", " while ", ", but ", "; ", ", and ", ", "])
@pytest.mark.parametrize("positive_first", [True, False])
def test_negation_is_local_to_an_independent_clause(egfr: StudioEngine, joiner: str, positive_first: bool):
    negative = "Arg100 does not form a hydrogen bond with erlotinib (3.8 Å)"
    positive = f"{HB} at 2.7 Å"
    parts = [positive, negative] if positive_first else [negative, positive]
    result = egfr.analyze_paper_text(joiner.join(parts) + ".")
    assert result["summary"]["claims_mismatch"] == 0
    assert _confirmed(result) == 1
    yes, no = result["claims"]
    assert yes["residue_keys"] == ["Met769"] and yes["claimed_distances"] == [2.7]
    assert yes["verdict"] == "confirmed" and "Arg100" not in yes["sentence"]
    assert no["residue_keys"] == ["Arg100"] and no["verdict"] == "not_checked"
    assert no["claimed_distances"] == [] and not no["matched_contacts"]
    for card in (yes, no):
        for span in card["inline_spans"]:
            assert card["sentence"][span["start"]:span["end"]] == span["raw"]


@pytest.mark.parametrize("text", [
    f"No steric clash is observed, and {HB} at 2.7 Å.",
    f"{HB} at 2.7 Å, but no steric clash is observed.",
    "Met769 not only forms a hydrogen bond with erlotinib at 2.7 Å but also stabilizes the ligand.",
    "Not only does Met769 form a hydrogen bond with erlotinib at 2.7 Å, but it also stabilizes the complex.",
    "Met769 does not only form a hydrogen bond with erlotinib at 2.7 Å but also stabilizes it.",
    "Met769 not only forms a hydrogen bond with erlotinib at 2.7 Å but also stabilizes it without a clash.",
])
def test_affirmative_contacts_survive_unrelated_negation(egfr: StudioEngine, text: str):
    assert _claim(egfr, text)["verdict"] == "confirmed"


@pytest.mark.parametrize("prefix", ["No steric clash, and ", "Arg100 does not form a hydrogen bond, whereas "])
def test_positive_without_named_partner_is_still_partial(egfr: StudioEngine, prefix: str):
    cards = egfr.analyze_paper_text(prefix + "Met769 forms a hydrogen bond at 2.7 Å.")["claims"]
    met = next(c for c in cards if "Met769" in c["residue_keys"])
    assert met["sentence_class"] == "claim" and met["verdict"] == "partial"
    assert met["claimed_distances"] == [2.7]


def test_negative_does_not_supply_an_interaction_or_partner_to_the_positive(egfr: StudioEngine):
    text = "Arg100 could not form a salt bridge with erlotinib (3.8 Å), whereas Met769 forms a hydrogen bond."
    cards = egfr.analyze_paper_text(text)["claims"]
    assert {(c["sentence_class"], c["verdict"]) for c in cards} == {("negation", "not_checked"), ("claim", "partial")}
    met = next(c for c in cards if "Met769" in c["residue_keys"])
    assert met["claimed_kinds"] == ["HBond"] and met["claimed_distances"] == []


def test_positive_kind_only_survives_a_separate_negative_contact(egfr: StudioEngine):
    cards = egfr.analyze_paper_text(f"{HB}, while Arg100 lacks a salt bridge with the ligand at 3.8 Å.")["claims"]
    assert [(c["residue_keys"], c["verdict"]) for c in cards] == [
        (["Met769"], "confirmed_kind_only"), (["Arg100"], "not_checked"),
    ]


@pytest.mark.parametrize("text", [
    # The landmark must not hide the overlap with a negated residue list.
    f"{HB} at 2.7 Å near Lys721, but neither Met769 nor Thr766 forms a hydrogen bond with erlotinib in this structure.",
    f"{HB} at 2.7 Å near Lys721, but A:Met769 does not form a hydrogen bond with Thr766.",
    # Shared auxiliary, matrix negation and coordinated noun phrases.
    "The hinge does not contact Arg100, or erlotinib form a hydrogen bond with Met769 at 2.7 Å.",
    "The hinge does not contact Arg100, or erlotinib form a hydrogen bond with Met769 at 3.8 Å.",
    "There is no evidence that Arg100 contacts erlotinib, or that Met769 forms a hydrogen bond with erlotinib at 2.7 Å.",
    "We did not observe that Arg100 contacts erlotinib, or that Met769 forms a hydrogen bond with erlotinib at 2.7 Å.",
    "We could not confirm that Arg100 contacts erlotinib, and that Met769 forms a hydrogen bond with erlotinib at 2.7 Å.",
    f"We could not confirm that Arg100 contacts erlotinib, and {HB} at 3.8 Å.",
    "No salt bridge with Arg100, or hydrogen bond between Met769 and erlotinib at 2.7 Å, was observed.",
    "Loss of the Thr766 water bridge, and the hydrogen bond between Met769 and erlotinib at 2.7 Å, was observed.",
    # The final negation can govern the first contact, even when a different residue follows.
    f"{HB} at 2.7 Å, and Thr766 forms a water bridge, neither of which was observed.",
    f"{HB} at 2.7 Å, and Thr766 contacts the pocket, but neither interaction is observed in this crystal structure.",
    f"{HB} at 2.7 Å, but not in this crystal structure where Thr766 contacts the hinge.",
    f"{HB} at 2.7 Å, which is not observed in the Thr766 contact network.",
    f"{HB} at 2.7 Å, which is unlikely given the Thr766 water bridge.",
    f"Although {HB} at 2.7 Å, this bond and the Thr766 water bridge are absent here.",
    f"{HB} at 2.7 Å, but Thr766 shows that this contact is not present.",
    f"{HB} at 2.7 Å, but Thr766 prevents this interaction.",
    f"{HB} at 2.7 Å, but Arg100 does not show evidence for this hydrogen bond.",
    # The loaded structure need not be the one described by the second clause.
    f"In the Thr790Met variant Arg100 does not form a hydrogen bond, whereas in the wild-type complex {HB} at 2.7 Å.",
    "In the DFG-out state Met769 does not form a hydrogen bond with erlotinib, whereas in the active state Thr766 forms a water bridge with erlotinib at 2.78 Å.",
    f"When Thr766 lacks its water bridge, {HB} at 3.8 Å.",
    f"Arg100 does not contact erlotinib in Thr790Met, whereas {HB} at 2.7 Å.",
    f"Arg100 does not contact erlotinib in the unliganded state, whereas {HB} at 2.7 Å.",
    f"Arg100 does not contact erlotinib, whereas {HB} at 2.7 Å in the WT.",
    f"Arg100 does not contact erlotinib in 7DF4, whereas {HB} at 2.7 Å.",
    f"Arg100 does not form a hydrogen bond, whereas {HB} at 2.7 Å in the alternative conformation.",
    f"Arg100 does not contact erlotinib; that {HB} at 2.7 Å.",
])
def test_ambiguous_negation_scope_keeps_the_whole_statement_unchecked(egfr: StudioEngine, text: str):
    card = _claim(egfr, text)
    assert card["verdict"] == "not_checked" and card["sentence_class"] == "negation"
    assert card["claimed_distances"] == [] and not card["matched_contacts"]
    assert card["distance_check"] is None


@pytest.mark.parametrize("text", [
    "ACE2 does not contact Arg100, or form a salt bridge between Lys417 and Asp30 at 2.9 Å.",
    "ACE2 does not contact Arg100, and form a salt bridge between Lys417 and Asp30 at 3.9 Å.",
    "Lys417 and Asp30 remain non-salt-bridged at 2.9 Å.",
    "Lys417 and Asp30 remain non‑salt‑bridged at 2.9 Å.",
])
def test_negative_salt_bridge_is_not_checked(ace2: StudioEngine, text: str):
    assert _claim(ace2, text)["verdict"] == "not_checked"


@pytest.mark.parametrize("text", [
    "Met769 adopts a non-hydrogen-bonding orientation with erlotinib at 2.7 Å.",
    "Met769 and erlotinib are in a non-hydrogen-bonding arrangement.",
    "Met769 is non-hydrogen-bonding with erlotinib (3.8 Å).",
    "Met769 remains non-hydrogen-bonded to erlotinib (2.7 Å).",
    "Met769 and erlotinib remain non‐bonding in the hydrogen bond network at 2.7 Å.",
    "Met769 is non‑hydrogen‑bonding with erlotinib.",
    "Met769 is non- hydrogen-bonding with erlotinib at 2.7 Å.",
    "Met769 remains non-\nhydrogen-bonded to erlotinib (2.7 Å).",
    "Met769 contacts erlotinib withouta hydrogen bond at 2.7 Å.",
    "Met769 contacts erlotinib with out a hydrogen bond at 2.7 Å.",
    "Met769 contacts erlotinib withoutany hydrogen bond at 3.8 Å.",
    "Met769 hadnot formed a hydrogen bond with erlotinib at 2.7 Å.",
    "Met769 couldnot form a hydrogen bond with erlotinib at 2.7 Å.",
    "Met769 does n ot form a hydrogen bond with erlotinib at 2.7 Å.",
    "Met769 doesn’tform a hydrogen bond with erlotinib at 2.7 Å.",
    "There is noH-bond between Met769 and erlotinib at 2.7 Å.",
    "There is nohydrogen bond between Met769 and erlotinib at 2.7 Å.",
    "Met769 doesn′t form a hydrogen bond with erlotinib at 2.7 Å.",
    "Met769 shouldn’t form a hydrogen bond with erlotinib at 2.7 Å.",
    "Met769 wouldn＇t form a hydrogen bond with erlotinib at 3.8 Å.",
    "Met769 mightn't form a hydrogen bond with erlotinib.",
    "Met769 mustn’t form a hydrogen bond with erlotinib.",
    "Met769 needn't form a hydrogen bond with erlotinib.",
    "We ruled out a hydrogen bond between Met769 and erlotinib at 2.7 Å.",
    "A hydrogen bond between Met769 and erlotinib at 2.7 Å was ruled out.",
    "The structure refutes a hydrogen bond between Met769 and erlotinib at 3.8 Å.",
    "We disproved the hydrogen bond between Met769 and erlotinib.",
])
def test_contact_negation_in_scientific_or_fragmented_text(egfr: StudioEngine, text: str):
    card = _claim(egfr, text)
    assert card["verdict"] == "not_checked" and card["sentence_class"] == "negation"
    assert not card["claimed_distances"] and not card["matched_contacts"]


@pytest.mark.parametrize("text", [
    f"It is noteworthy that {HB} at 2.7 Å.",
    "A hydrogen bond is notably formed between Met769 and erlotinib at 2.7 Å.",
    "A hydrogen bond is noticeably present between Met769 and erlotinib at 2.7 Å.",
    "The hydrogen bond between Met769 and erlotinib at 2.7 Å was notable.",
    "Met769 does notably form a hydrogen bond with erlotinib at 2.7 Å.",
    "Met769 forms an amino hydrogen bond with erlotinib at 2.7 Å.",
    "The anilino contact allows Met769 to form a hydrogen bond with erlotinib at 2.7 Å.",
    f"Near the trefoil knot observed in the fold, {HB} at 2.7 Å.",
    f"With the knot present in the domain, {HB} at 2.7 Å.",
    f"Near the knot detected in the fold, {HB} at 2.7 Å.",
    f"It isnoteworthy that {HB} at 2.7 Å.",
])
def test_glued_negation_does_not_bridge_unrelated_words(egfr: StudioEngine, text: str):
    assert _claim(egfr, text)["verdict"] == "confirmed"


def test_amino_salt_bridge_is_affirmative(ace2: StudioEngine):
    text = "Lys417 forms a direct interaction and Asp30 forms an amino salt bridge with Lys417 at 2.9 Å."
    assert _claim(ace2, text)["verdict"] == "confirmed"


@pytest.mark.parametrize("text", [
    f"Arg100 does not contact erlotinib , whereas {HB} at 2.7 Å.",
    f"Arg100 fails to form a hydrogen bond; {HB} at 2.7 Å.",
    f"Arg100 shows no contact, whereas {HB} at 2.7 Å.",
    f"Arg100 is not involved in a hydrogen bond, whereas {HB} at 2.7 Å.",
    "Arg100 does not contact the ligand, but erlotinib forms a hydrogen bond with Met769 at 2.7 Å.",
    "The inhibitor does not contact Arg100, while Met769 forms a hydrogen bond with erlotinib at 2.7 Å.",
    "Arg100 does not contact the ligand, whereas a hydrogen bond between Met769 and erlotinib is observed at 2.7 Å.",
    f"{HB} at 2.7 Å, but no hydrogen bond was observed with Arg100.",
])
def test_independent_contact_has_its_own_subject_and_predicate(egfr: StudioEngine, text: str):
    yes, no = egfr.analyze_paper_text(text)["claims"]
    assert yes["residue_keys"] == ["Met769"] and yes["verdict"] == "confirmed"
    assert no["residue_keys"] == ["Arg100"] and no["verdict"] == "not_checked"
    assert all(card["sentence"] == card["sentence"].strip() for card in (yes, no))


@pytest.mark.parametrize("distance", ["", " at 2.7 Å", " at 3.8 Å", " at 2.7 ± 0.7 Å"])
@pytest.mark.parametrize("text", [
    "Met769 doesnotdonate a hydrogen bond to erlotinib{}.",
    "Met769 doesn ot form a hydrogen bond with erlotinib{}.",
    "Met769 doesno t form a hydrogen bond with erlotinib{}.",
    "Met769 didnotretain a hydrogen bond with erlotinib{}.",
    "Met769 doesnotshare a hydrogen bond with erlotinib{}.",
    "Met769 couldnotsustain a hydrogen bond with erlotinib{}.",
    "Met769 does nοt accept a hydrogen bond from erlotinib{}.",  # Greek omicron in PDF text
    f"{HB}{{}}, but Thr766 lacks a water bridge and the former interaction was not observed.",
    f"{HB}{{}}, but Thr766 lacks a water bridge and the hydrogen bond is also absent.",
    f"{HB}{{}}, but Thr766 lacks a water bridge — the hydrogen bond is also absent.",
    f"{HB}{{}}, but Thr766 lacks a water bridge as the hydrogen bond was not observed.",
    f"{HB}{{}}, yet Thr766 makes no contacts and the first interaction could not be verified.",
    f"{HB}{{}}, but Thr766 shows no evidence of the same hydrogen bond.",
    f"Thr766 lacks a water bridge, whereas {HB}{{}} and neither interaction is supported.",
    f"It remains uncertain whether {HB}{{}}.",
    f"We tested whether {HB}{{}}.",
    f"We rejected the claim that {HB}{{}}.",
    f"We dismissed the claim that {HB}{{}}.",
    "We questioned the existence of a hydrogen bond between Met769 and erlotinib{}.",
    f"The data contradict the assertion that {HB}{{}}.",
    f"We doubt that {HB}{{}}.",
    "There is insufficient evidence for a hydrogen bond between Met769 and erlotinib{}.",
    "We found little direct evidence for a hydrogen bond between Met769 and erlotinib{}.",
    "The density is incompatible with a hydrogen bond between Met769 and erlotinib{}.",
    "The presence of a hydrogen bond between Met769 and erlotinib{} remains unconfirmed.",
])
def test_unasserted_contact_never_supplies_evidence(egfr: StudioEngine, text: str, distance: str):
    card = _claim(egfr, text.format(distance))
    assert card["verdict"] == "not_checked", card
    assert not card["claimed_distances"] and not card["claimed_uncertainties"]
    assert not card["matched_contacts"] and card["distance_check"] is None
    assert card["sentence_class"] in ("negation", "other") and card["class_evidence"]


@pytest.mark.parametrize(("a", "b"), [
    ("at low pH", "at high pH"),
    ("in the open complex", "in the closed complex"),
    ("in the crystal", "in solution"),
    ("in the dark", "under illumination"),
    ("at room temperature", "upon cooling"),
    ("", "only under acidic conditions"),
])
@pytest.mark.parametrize("positive_first", [False, True])
def test_contrast_across_conditions_is_not_a_model_claim(egfr: StudioEngine, a: str, b: str, positive_first: bool):
    negative = f"Thr766 does not contact erlotinib {a}".strip()
    positive = f"{HB} {b} (3.8 Å)"
    text = f"{positive}, but {negative}." if positive_first else f"{negative}, whereas {positive}."
    card = _claim(egfr, text)
    assert card["verdict"] == "not_checked" and card["distance_check"] is None
    assert not card["claimed_distances"] and not card["matched_contacts"]


@pytest.mark.parametrize("qualifier", ["nonpolar", "non-polar", "non‑polar", "hydrophobic"])
def test_nonpolar_is_a_property_not_a_negation(egfr: StudioEngine, qualifier: str):
    card = _claim(egfr, f"The {qualifier} interaction is weak, but {HB} at 2.7 Å.")
    assert card["verdict"] == "confirmed" and card["claimed_distances"] == [2.7]
    assert card["matched_contacts"][0]["kind"] == "HBond"


@pytest.mark.parametrize("joiner", [", yet ", ", but ", " and ", "; "])
@pytest.mark.parametrize("positive_first", [False, True])
@pytest.mark.parametrize(("distance", "verdict"), [
    ("", "confirmed_kind_only"), (" at 2.7 Å", "confirmed"), (" at 3.8 Å", "distance_mismatch"),
    (" at 2.7 ± 0.7 Å", "confirmed_wide_tolerance"),
])
def test_independent_contact_keeps_its_own_evidence(egfr: StudioEngine, joiner: str, positive_first: bool, distance: str, verdict: str):
    positive = f"Met769 directly forms a hydrogen bond with erlotinib{distance}"
    negative = "Thr766 forms no water bridge with erlotinib at 2.8 Å"
    parts = (positive, negative) if positive_first else (negative, positive)
    yes, no = egfr.analyze_paper_text(joiner.join(parts) + ".")["claims"]
    assert yes["verdict"] == verdict and yes["residue_keys"] == ["Met769"]
    assert yes["claimed_kinds"] == ["HBond"] and yes["claimed_distances"] == ([float(distance.split()[1])] if distance else [])
    assert any(c["kind"] == "HBond" and "Met769" in c["pair_label"] and "AQ4" in c["pair_label"] for c in yes["matched_contacts"])
    assert no["verdict"] == "not_checked" and no["residue_keys"] == ["Thr766"] and no["claimed_kinds"] == ["WaterBridge"]
    assert not no["claimed_distances"] and not no["matched_contacts"] and no["distance_check"] is None
    for card in (yes, no):
        (span,) = card["inline_spans"]
        assert card["sentence"][span["start"]:span["end"]] == span["raw"] == card["residue_keys"][0]


@pytest.mark.parametrize("text", [
    f"Thr766 makes no contacts, yet {HB} at 2.7 Å.",
    "Thr766 makes no contacts, but Met769 directly forms a hydrogen bond with erlotinib at 2.7 Å.",
    "Thr766 did not donate a hydrogen bond, whereas Met769 also forms a hydrogen bond with erlotinib at 2.7 Å.",
    "Thr766 also makes no contacts, yet Met769 directly forms a hydrogen bond with erlotinib at 2.7 Å.",
    f"Thr766 does not engage in a hydrogen bond with erlotinib, whereas {HB} at 2.7 Å.",
    "Thr766 does not participate in a hydrogen bond, but Met769 directly participates in a hydrogen bond with erlotinib at 2.7 Å.",
    "Thr766 has never formed a water bridge, but Met769 does form a hydrogen bond with erlotinib at 2.7 Å.",
    "Thr766 does not form a hydro-\ngen bond, but Met769 forms a hydrogen bond with erlotinib at 2.7 Å.",
    "Met769 forms a hydro-\ngen bond with erlotinib at 2.7 Å, yet Thr766 makes no contacts.",
])
def test_unambiguous_independent_contact_recovers_both_clauses(egfr: StudioEngine, text: str):
    yes, no = egfr.analyze_paper_text(text)["claims"]
    assert (yes["verdict"], yes["residue_keys"], yes["claimed_distances"]) == ("confirmed", ["Met769"], [2.7])
    assert (no["verdict"], no["residue_keys"], no["claimed_distances"]) == ("not_checked", ["Thr766"], [])


@pytest.mark.parametrize("value", ["2.9", "3.8"])
def test_back_reference_can_negate_a_salt_bridge(ace2: StudioEngine, value: str):
    text = f"Lys417 forms a salt bridge with Asp30 at {value} Å, but Thr500 lacks a hydrogen bond with Tyr41 and the former interaction was not observed."
    card = _claim(ace2, text)
    assert card["verdict"] == "not_checked" and not card["claimed_distances"] and not card["matched_contacts"]


def test_yet_keeps_two_independent_residue_pairs(ace2: StudioEngine):
    text = "Thr500 does not form a hydrogen bond with Tyr41 at 3.8 Å, yet Lys417 forms a salt bridge with Asp30 at 2.9 Å."
    yes, no = ace2.analyze_paper_text(text)["claims"]
    assert (yes["verdict"], yes["residue_keys"], yes["claimed_distances"]) == ("confirmed", ["Lys417", "Asp30"], [2.9])
    assert yes["matched_contacts"][0]["kind"] == "SaltBridge"
    assert (no["verdict"], no["residue_keys"]) == ("not_checked", ["Thr500", "Tyr41"])
    assert not no["claimed_distances"] and not no["matched_contacts"]


@pytest.mark.parametrize("d", ["", " (2.7 Å)", " (3.8 Å)", " (2.7 ± 0.7 Å)"])
@pytest.mark.parametrize("text", [
    "Thr766 makes no contacts at 4 °C, yet Met769 forms a hydrogen bond with erlotinib at 37 °C{}.",
    "Thr766 makes no contacts, yet Met769 forms a hydrogen bond with erlotinib only on cooling{}.",
    "We found evidence against a hydrogen bond between Met769 and erlotinib{}.",
    "The data provide strong evidence against a hydrogen bond between Met769 and erlotinib{}.",
    "The authors denied that Met769 forms a hydrogen bond with erlotinib{}.",
    "The data disfavor a hydrogen bond between Met769 and erlotinib{}.",
    "These observations disfavour a hydrogen bond between Met769 and erlotinib{}.",
    "We found insufficient density to assign a hydrogen bond between Met769 and erlotinib{}.",
    "We found inadequate electron density for a hydrogen bond between Met769 and erlotinib{}.",
    "We found insufficient circumstantial evidence for a hydrogen bond between Met769 and erlotinib{}.",
    "We found evidence strongly against a hydrogen bond between Met769 and erlotinib{}.",
    "We tested the possibility of a hydrogen bond between Met769 and erlotinib{}.",
    "The claim that Met769 forms a hydrogen bond with erlotinib{} was withdrawn.",
    "The proposed contact is in doubt: Met769 forms a hydrogen bond with erlotinib{}.",
    "The assignment of a hydrogen bond between Met769 and erlotinib{} remains in question.",
    "There is no doubt that Met769 does not form a hydrogen bond with erlotinib{}.",
    "Met769 wasunable to maintain a hydrogen bond with erlotinib{}.",
    "Met769 is notable to donate a hydrogen bond to erlotinib{}.",
    "We detected noevidence for a hydrogen bond between Met769 and erlotinib{}.",
])
def test_applicability_requires_an_asserted_contact(egfr: StudioEngine, text: str, d: str):
    card = _claim(egfr, text.format(d))
    assert card["verdict"] == "not_checked", card
    assert not card["claimed_distances"] and not card["claimed_uncertainties"]
    assert not card["matched_contacts"] and card["distance_check"] is None


@pytest.mark.parametrize("join", [", yet ", " and ", ", but ", ", whereas "])
@pytest.mark.parametrize("positive_first", [True, False])
@pytest.mark.parametrize(("left", "right"), [
    ("at 277 K", "at 310 K"), ("at 4°C", "at 37°C"), ("at 0 ℃", ""),
    ("(4 °C)", "(37 °C)"), ("", "only by heat treatment"),
    ("", "only following phosphorylation"), ("", "only with added calcium"),
    ("prior to irradiation", "following irradiation"), ("", "exclusively on warming"),
    ("", "only for the oxidized enzyme"), ("", "only once the sample is cooled"),
])
def test_applicability_qualifiers_govern_both_clauses(egfr: StudioEngine, join: str, positive_first: bool, left: str, right: str):
    neg = f"Thr766 makes no contacts {left}".strip()
    pos = f"{HB} {right}".strip() + " (3.8 Å)"
    card = _claim(egfr, join.join((pos, neg) if positive_first else (neg, pos)) + ".")
    assert card["verdict"] == "not_checked" and not card["claimed_distances"]
    assert not card["matched_contacts"] and card["distance_check"] is None


@pytest.mark.parametrize("join", [", yet ", " and ", ", but "])
@pytest.mark.parametrize("positive_first", [True, False])
@pytest.mark.parametrize("phrase", [
    "in the binding pocket (2.7 Å)", "at 2.7 Å in the hinge region", "at the hinge (2.7 Å)",
    "in the active site at 0.27 nm", "in the ATP-binding pocket at 2.7 Å", "at 2.7 °A", "at 2.7 angstrom",
    "at 2.7 Å at the hinge",
])
def test_applicability_recognizes_locations_and_lengths(egfr: StudioEngine, join: str, positive_first: bool, phrase: str):
    neg = "Thr766 makes no contacts"
    pos = f"{HB} {phrase}"
    yes, no = egfr.analyze_paper_text(join.join((pos, neg) if positive_first else (neg, pos)) + ".")["claims"]
    assert (yes["verdict"], yes["residue_keys"], yes["claimed_distances"]) == ("confirmed", ["Met769"], [2.7])
    assert any(c["kind"] == "HBond" and "AQ4" in c["pair_label"] for c in yes["matched_contacts"])
    assert (no["verdict"], no["residue_keys"]) == ("not_checked", ["Thr766"])
    assert not no["claimed_distances"] and not no["matched_contacts"]
    for card in (yes, no):
        for span in card["inline_spans"]:
            assert card["sentence"][span["start"]:span["end"]] == span["raw"]


@pytest.mark.parametrize("text", [
    "The inhibitor in question forms a hydrogen bond with Met769 at 2.7 Å.",
    f"It is beyond doubt that {HB} at 2.7 Å.",
    f"It is notable to us that {HB} at 2.7 Å.",
    f"A notable topic is how {HB} at 2.7 Å.",
    f"There is no doubt that {HB} at 2.7 Å.",
    f"{HB} at 2.7 Å in the structure in question.",
    f"Thr766 does not directly contact erlotinib, but {HB} at 2.7 Å.",
    "Thr766 lacks a water bridge, yet Met769 consistently forms a hydrogen bond with erlotinib at 2.7 Å.",
    "Thr766 did not bind erlotinib, but Met769 clearly forms a hydrogen bond with erlotinib at 2.7 Å.",
    f"Although Thr766 lacks a water bridge, {HB} at 2.7 Å.",
    f"Despite the lack of a water bridge with Thr766, {HB} at 2.7 Å.",
    "The absence of a steric clash allows Met769 to form a hydrogen bond with erlotinib at 2.7 Å.",
    f"{HB} at 2.7 Å without any change in affinity.",
])
def test_applicability_independent_positives(egfr: StudioEngine, text: str):
    yes = egfr.analyze_paper_text(text)["claims"][0]
    assert (yes["verdict"], yes["residue_keys"], yes["claimed_distances"]) == ("confirmed", ["Met769"], [2.7])
    assert yes["matched_contacts"][0]["kind"] == "HBond"


@pytest.mark.parametrize("text", [
    "Thr500 forms no hydrogen bond with Tyr41 at 4 °C, yet Lys417 forms a salt bridge with Asp30 at 37 °C (2.9 Å).",
    "Lys417 forms a salt bridge with Asp30 only following treatment (3.8 Å), but Thr500 makes no contacts.",
    "We found evidence against a salt bridge between Lys417 and Asp30 at 2.9 Å.",
    "The authors denied that Lys417 forms a salt bridge with Asp30 at 3.8 Å.",
])
def test_applicability_salt_bridge(ace2: StudioEngine, text: str):
    card = _claim(ace2, text)
    assert card["verdict"] == "not_checked" and not card["claimed_distances"]
    assert card["distance_check"] is None and not card["matched_contacts"]


def test_applicability_site_name_cannot_supply_or_override_a_ligand(egfr: StudioEngine):
    missing = _claim(egfr, "Met769 forms a hydrogen bond in the erlotinib-binding pocket at 2.7 Å.")
    assert missing["verdict"] == "partial"
    foreign = _claim(egfr, "Met769 forms a hydrogen bond with gefitinib in the ATP-binding pocket at 2.7 Å.")
    assert foreign["verdict"] == "not_checked" and not foreign["matched_contacts"]
    wrong = _claim(egfr, f"{HB} at 3.8 Å at the hinge.")
    assert wrong["verdict"] == "distance_mismatch" and wrong["distance_check"]["claimed_a"] == 3.8


@pytest.mark.parametrize("text", [
    "An electron-withdrawing group stabilizes the hydrogen bond between erlotinib and Met769 at 2.7 Å.",
    "The electron withdrawing substituent of erlotinib forms a hydrogen bond with Met769 at 2.7 Å.",
    f"The effect on the orientation is small, and {HB} at 2.7 Å.",
    f"The data on peptide conformation show that {HB} at 2.7 Å.",
    f"The report on the identification of the site shows that {HB} at 2.7 Å.",
])
def test_applicability_properties_are_not_treatments_or_retractions(egfr: StudioEngine, text: str):
    assert _claim(egfr, text)["verdict"] == "confirmed"


_CONTACT_TIERS = [
    ("", "confirmed_kind_only"), (" (2.7 Å)", "confirmed"),
    (" (3.8 Å)", "distance_mismatch"), (" (2.7 ± 0.7 Å)", "confirmed_wide_tolerance"),
]


def _assert_withheld(card: dict[str, Any]) -> None:
    assert card["verdict"] == "not_checked"
    assert not card["claimed_distances"] and not card["claimed_uncertainties"]
    assert not card["matched_contacts"] and card["distance_check"] is None and card["scope_check"] is None


@pytest.mark.parametrize("d", [d for d, _ in _CONTACT_TIERS])
@pytest.mark.parametrize("site", ["", " in the ATP-binding pocket"])
@pytest.mark.parametrize("template", [
    "The evidence for {} is insufficient.",
    "The electron density supporting {} remains inadequate.",
    "The density was too weak to establish {}.",
    "The data argue strongly against {}.",
    "The observations militate against {}.",
    "These results weigh heavily against {}.",
    "The data argue quite strongly against {}.",
    "The data are at odds with {}.",
    "We are sceptical of {}.",
    "We searched for {}.",
    "We sought {}.",
    "Our aim was to establish {}.",
    "We aimed to detect {}.",
    "We checked for {}.",
    "We tested for {}.",
    "We sought evidence for {}.",
    "We looked for {}.",
    "We investigated the presence of {}.",
    "The evidence for {} was weak.",
    "Support for {} remains equivocal.",
    "The evidence in support of {} falls short.",
    "The claim of {} is untrue.",
    "Thr766 makes no contacts, yet we searched for {}.",
    "The evidence for {} is insufficient, but Thr766 lacks a water bridge.",
])
def test_assertion_scope_independent_of_site(egfr: StudioEngine, d: str, site: str, template: str):
    mention = f"a hydrogen bond between Met769 and erlotinib{site}{d}"
    _assert_withheld(_claim(egfr, template.format(mention)))


@pytest.mark.parametrize("text", [
    f"The assertion that {HB} (2.7 Å) is false.",
    f"The authors mistakenly concluded that {HB} (3.8 Å).",
    f"Thr766 makes no contacts, yet {HB} (2.7 Å), a claim the data refute.",
    f"{HB} (2.7 Å), but Thr766 makes no contacts and the evidence for the first bond is inadequate.",
    f"Thr766 makes no contacts, but {HB} only with added calcium (2.7 Å).",
    f"Thr766 makes no contacts, but {HB} only with the enzyme phosphorylated (3.8 Å).",
    "Met769 is notable to establish a hydrogen bond with erlotinib (2.7 Å).",
    f"We were notable to confirm that {HB} (2.7 Å).",
    "We searched for erlotinib, which might form a hydrogen bond with Met769 (2.7 Å).",
])
def test_assertion_scope_is_checked_before_clause_recovery(egfr: StudioEngine, text: str):
    _assert_withheld(_claim(egfr, text))


@pytest.mark.parametrize(("d", "verdict"), _CONTACT_TIERS)
@pytest.mark.parametrize("site", [
    "at the ligand-binding interface", "in the ligand binding pocket", "in the ligandbinding site",
    "near the erlotinib binding pocket", "at the substrate binding site", "at the binding site for erlotinib",
    "in the AQ4-binding pocket", "at the AQ4 binding interface", "in the erlotinib pocket",
    "at the drug‐binding site", "in the ATP binding site", "in the ATP-binding pocket",
])
def test_contact_endpoints_must_be_named_apart_from_site(egfr: StudioEngine, site: str, d: str, verdict: str):
    for partner in ("", " with erlotinib", " with gefitinib"):
        text = f"Thr766 forms no water bridge with erlotinib at 3.8 Å, yet Met769 forms a hydrogen bond{partner} {site}{d}."
        cards = egfr.analyze_paper_text(text)["claims"]
        assert len(cards) == 2
        met = next(c for c in cards if c["residue_keys"] == ["Met769"])
        _assert_withheld(next(c for c in cards if c["residue_keys"] == ["Thr766"]))
        assert met["claimed_kinds"] == ["HBond"]
        if partner == " with erlotinib":
            assert met["verdict"] == verdict
            assert met["matched_contacts"] and all(c["kind"] == "HBond" and "AQ4" in c["pair_label"] for c in met["matched_contacts"])
            assert met["claimed_uncertainties"] == ([0.7] if "±" in d else [None] if d else [])
        else:
            assert met["verdict"] in ({"not_checked"} if partner else {"partial", "not_checked"})
            assert not met["matched_contacts"] and met["distance_check"] is None
        for c in cards:
            (s,) = c["inline_spans"]
            assert c["sentence"][s["start"]:s["end"]] == s["raw"] == c["residue_keys"][0]


@pytest.mark.parametrize("text", [
    "Met769 forms a hydrogen bond (2.7 Å).",
    "Met769 forms a hydrogen bond at the AQ4-binding interface (5.9 Å).",
    "The ligand binding site contains a hydrogen bond involving Met769 (2.7 Å).",
    "The ligand-binding interface, which contains Met769, shows a hydrogen bond (2.7 Å).",
    "The AQ4-binding interface contains a hydrogen bond involving Met769 (2.7 Å).",
    "A hydrogen bond involving Met769 was detected in the pocket for the inhibitor (3.8 Å).",
    "In the presence of erlotinib, Met769 forms a hydrogen bond (2.7 Å).",
    "With erlotinib present, Met769 forms a hydrogen bond (2.7 Å).",
    "Erlotinib binds elsewhere and Met769 forms a hydrogen bond (2.7 Å).",
    "Erlotinib binds elsewhere, yet Met769 forms a hydrogen bond (2.7 Å).",
    "The ligand remains stable, and Met769 forms a hydrogen bond (3.8 Å).",
    "Met769 forms a hydrogen bond (2.7 Å) and the inhibitor remains stable.",
    "Met769 forms a hydrogen bond with water in the inhibitor binding pocket (3.8 Å).",
])
def test_contact_endpoints_do_not_come_from_the_model_or_context(egfr: StudioEngine, text: str):
    card = _claim(egfr, text)
    assert card["verdict"] in ("partial", "not_checked")
    assert not card["matched_contacts"] and card["distance_check"] is None


@pytest.mark.parametrize(("d", "verdict"), _CONTACT_TIERS)
@pytest.mark.parametrize("partner", ["erlotinib", "AQ4", "the inhibitor", "the ligand in question"])
def test_contact_endpoints_only_with_is_not_proof_of_exclusivity(egfr: StudioEngine, d: str, verdict: str, partner: str):
    card = _claim(egfr, f"Met769 forms a hydrogen bond only with {partner} in the ATP binding site{d}.")
    assert card["verdict"] == verdict
    assert "exclusiv" in card["verdict_reason"] and card["matched_contacts"][0]["kind"] == "HBond"


@pytest.mark.parametrize("text", [
    f"It is notable to medicinal chemists that {HB} at 2.7 Å.",
    f"It was notable to the two reviewers that {HB} at 2.7 Å.",
    "The maps provide strong evidence for a hydrogen bond between Met769 and erlotinib in the ATP binding site (2.7 Å).",
    "We observed a hydrogen bond between Met769 and erlotinib in the ATP-binding site (2.7 Å).",
    "The ATP binding pocket contains a hydrogen bond between the inhibitor and Met769 (2.7 Å).",
    "AQ4 forms a hydrogen bond with Met769 at the ATP-binding interface (2.7 Å).",
    "Met769 is within hydrogen-bonding distance (2.7 Å) of erlotinib.",
    "We observed a hydrogen bond involving Met769 and erlotinib at 2.7 Å.",
    "Met769 and erlotinib are linked by a hydrogen bond (2.7 Å).",
    "The molecule in question is erlotinib, which forms a hydrogen bond with Met769 at 2.7 Å.",
    "The authors identified the inhibitor, which directly forms a hydrogen bond with Met769 (2.7 Å).",
    "A hydrogen bond was observed between the hinge residue Met769 and the bound ligand (2.7 Å).",
    "The residue in question, Met769, forms a hydrogen bond with erlotinib (2.7 Å).",
    "Met769 is buried and its hydrogen bond to erlotinib is 2.7 Å.",
    "A conserved water mediates a water bridge between the quinazoline ring and gatekeeper Thr766 (2.78 Å).",
])
def test_assertion_scope_real_positive(egfr: StudioEngine, text: str):
    card = _claim(egfr, text)
    residue, distance = ("Thr766", 2.78) if "Thr766" in text else ("Met769", 2.7)
    assert (card["verdict"], card["residue_keys"], card["claimed_distances"]) == ("confirmed", [residue], [distance])


def test_assertion_scope_salt_bridge_and_substituted_partner(ace2: StudioEngine):
    pair = "a salt bridge between Lys417 and Asp30 in the ATP binding site"
    _assert_withheld(_claim(ace2, f"The data argue strongly against {pair} (3.8 Å)."))
    _assert_withheld(_claim(ace2, f"The evidence for {pair} (2.9 Å) is insufficient."))
    assert _claim(ace2, f"We observed {pair} (2.9 Å).")["verdict"] == "confirmed"
    assert _claim(ace2, f"We observed {pair} (3.8 Å).")["verdict"] == "distance_mismatch"
    assert _claim(ace2, f"We observed {pair.replace('Asp30', 'Tyr41')} (2.9 Å).")["verdict"] == "unverified"


def test_contact_endpoints_exclusive_claim_reverses_subject(egfr: StudioEngine):
    text = "Thr766 makes no contacts, yet erlotinib forms a hydrogen bond only with Met769 (2.7 Å)."
    yes, no = egfr.analyze_paper_text(text)["claims"]
    assert yes["verdict"] == "confirmed" and "exclusiv" in yes["verdict_reason"]
    _assert_withheld(no)


@pytest.mark.parametrize("where", ["near Asp30", "in the Asp30-binding site", "at the Asp30 binding interface"])
def test_contact_endpoints_are_not_residue_landmarks(ace2: StudioEngine, where: str):
    for distance in ("2.9", "3.8"):
        card = _claim(ace2, f"Lys417 forms a salt bridge {where} at {distance} Å.")
        assert card["verdict"] in ("partial", "not_checked") and not card["matched_contacts"] and card["distance_check"] is None


@pytest.mark.parametrize("d", [d for d, _ in _CONTACT_TIERS])
@pytest.mark.parametrize("template", [
    "We have yet to confirm {}.",
    "The maps fall short of establishing {}.",
    "The authors wrongly assigned {}.",
    "The evidence for {} was judged inadequate.",
    "The evidence for {} was deemed insufficient.",
    "The presence of {} has yet to be established.",
    "It remains to be shown that {} exists.",
    "We searched for and failed to detect {}.",
    "We looked for but have yet to identify {}.",
    "Thr766 lacks a water bridge, yet we have yet to confirm {}.",
])
def test_pending_findings_have_no_evidence(egfr: StudioEngine, d: str, template: str):
    for site in ("", " in the ATP binding pocket"):
        mention = f"a hydrogen bond between Met769 and erlotinib{site}{d}"
        _assert_withheld(_claim(egfr, template.format(mention)))


@pytest.mark.parametrize("text", [
    "We have yet to confirm a salt bridge between Lys417 and Asp30 (2.9 Å).",
    "The evidence for a salt bridge between Lys417 and Asp30 (3.8 Å) was judged inadequate.",
    "It has yet to be established that Lys417 forms a salt bridge with Asp30 (2.9 Å).",
])
def test_pending_salt_bridge_is_not_a_mismatch(ace2: StudioEngine, text: str):
    _assert_withheld(_claim(ace2, text))


@pytest.mark.parametrize("d", [d for d, _ in _CONTACT_TIERS])
@pytest.mark.parametrize("template", [
    "Met769 forms a hydrogen bond adjacent to the inhibitor{}.",
    "Met769 forms a hydrogen bond with water adjacent to erlotinib{}.",
    "Met769 forms a hydrogen bond with water next to the inhibitor{}.",
    "Met769 forms a hydrogen bond with water close to AQ4{}.",
    "Met769 forms a hydrogen bond with a water molecule proximal to erlotinib{}.",
    "Met769 forms a hydrogen bond with water in contact with erlotinib{}.",
    "Met769 forms a hydrogen bond with a water molecule hydrogen-bonded to erlotinib{}.",
    "Met769 forms a hydrogen bond with water when erlotinib binds{}.",
    "Met769 makes a hydrogen bond to an ordered water contacting the inhibitor{}.",
    "Met769 forms a hydrogen bond with water only with erlotinib in the pocket{}.",
    "Met769 forms a hydrogen bond with water only with the ligand in the binding pocket{}.",
    "Met769 forms a hydrogen bond with a backbone carbonyl only with the inhibitor{}.",
    "Met769 forms a hydrogen bond with water in a pocket occupied by erlotinib{}.",
    "The site occupied by erlotinib contains a hydrogen bond involving Met769{}.",
    "The pocket occupied by the inhibitor contains a hydrogen bond involving Met769{}.",
    "Met769 forms a hydrogen bond in the pocket occupied by erlotinib{}.",
    "Met769 forms a hydrogen bond with water in the presence of the inhibitor{}.",
    "Thr766 makes no contacts, yet Met769 forms a hydrogen bond next to erlotinib{}.",
    "Met769 forms a hydrogen bond with water adjacent to the ligand{}, but Thr766 makes no contacts.",
])
def test_location_is_not_a_contact_argument(egfr: StudioEngine, d: str, template: str):
    for site in ("", " in the ATP binding pocket"):
        cards = egfr.analyze_paper_text(template.format(site + d))["claims"]
        assert cards
        for card in cards:
            assert card["verdict"] in ("partial", "not_checked"), card
            assert not card["matched_contacts"] and not card["distance_check"] and not card["scope_check"]
            assert not card.get("exclusivity_unchecked")
            for span in card["inline_spans"]:
                assert card["sentence"][span["start"]:span["end"]] == span["raw"]


@pytest.mark.parametrize(("d", "expected"), _CONTACT_TIERS)
@pytest.mark.parametrize("template", [
    "We searched for and found a hydrogen bond between Met769 and erlotinib{}.",
    "We looked for and detected a hydrogen bond between Met769 and erlotinib{}.",
    "We screened for and observed a hydrogen bond between Met769 and erlotinib{}.",
    "The ligand at the ATP-binding site forms a hydrogen bond with Met769{}.",
    "The ligand bound at the active site forms a hydrogen bond with Met769{}.",
    "Erlotinib occupies the active site and forms a hydrogen bond with Met769{}.",
    "Met769 forms a hydrogen bond with the N1 nitrogen of erlotinib{}.",
    "Met769 participates in a hydrogen bond donated by the inhibitor{}.",
    "The inhibitor in the ATP binding pocket forms a hydrogen bond with Met769{}.",
    "The ligand binds in the ATP pocket and forms a hydrogen bond with Met769{}.",
    "Erlotinib binds at the ATP-binding site and forms a hydrogen bond with Met769{}.",
    "The inhibitor occupies the binding site and makes a hydrogen bond with Met769{}.",
    "Met769 forms a hydrogen bond with erlotinib{}, but not with gefitinib.",
    "In the ATP binding site, Met769 forms a hydrogen bond with erlotinib{}, but Thr766 does not contact erlotinib.",
    "Thr766 does not contact erlotinib, yet in the binding site for ATP, Met769 forms a hydrogen bond with erlotinib{}.",
    "At the AQ4-binding interface, Met769 forms a hydrogen bond with the ligand{}, whereas Thr766 makes no contacts.",
])
def test_local_finding_survives_position_or_shared_predicate(egfr: StudioEngine, d: str, expected: str, template: str):
    cards = egfr.analyze_paper_text(template.format(d))["claims"]
    (hit,) = [c for c in cards if c["verdict"] == expected]
    assert hit["residue_keys"] == ["Met769"] and hit["claimed_kinds"] == ["HBond"]
    assert hit["claimed_distances"] == ([3.8 if "3.8" in d else 2.7] if d else [])
    assert hit["claimed_uncertainties"] == ([0.7] if "±" in d else [None] if d else [])
    assert hit["matched_contacts"] and all(c["kind"] == "HBond" and "AQ4" in c["pair_label"] for c in hit["matched_contacts"])
    for card in cards:
        if card is not hit:
            _assert_withheld(card)
        for span in card["inline_spans"]:
            assert card["sentence"][span["start"]:span["end"]] == span["raw"]


@pytest.mark.parametrize("text", [
    "Erlotinib binds in the ATP binding pocket and Met769 forms a hydrogen bond with water (2.7 Å).",
    "The inhibitor occupies the pocket and Met769 forms a hydrogen bond (3.8 Å).",
    "Met769 forms a hydrogen bond with water in the site occupied by erlotinib (2.7 Å).",
    "We searched for a hydrogen bond with erlotinib and found a water bridge with Thr766 near Met769 (2.7 Å).",
    "Met769 forms a hydrogen bond with erlotinib (2.7 Å), but not with AQ4.",
])
def test_local_finding_never_changes_subject_or_partner(egfr: StudioEngine, text: str):
    cards = egfr.analyze_paper_text(text)["claims"]
    assert cards and all(not c["matched_contacts"] and c["distance_check"] is None for c in cards)


@pytest.mark.parametrize("d", [d for d, _ in _CONTACT_TIERS])
@pytest.mark.parametrize("template", [
    "A water molecule stabilizing erlotinib{} forms a hydrogen bond with Met769{}.",
    "A water molecule bound to erlotinib{} forms a hydrogen bond with Met769{}.",
    "A water molecule contacting the inhibitor{} forms a hydrogen bond with Met769{}.",
    "A water molecule associated with erlotinib{} forms a hydrogen bond with Met769{}.",
    "A water molecule in contact with erlotinib{} forms a hydrogen bond with Met769{}.",
    "A water molecule in contact with the inhibitor{} shares a hydrogen bond with Met769{}.",
    "A water molecule interacting with erlotinib{} often forms a hydrogen bond with Met769{}.",
    "A water molecule interacting with Met769{} forms a hydrogen bond with erlotinib{}.",
    "An ordered water molecule stabilizing Met769{} donates a hydrogen bond to erlotinib{}.",
    "A water molecule in contact with Met769{} shares a hydrogen bond with the ligand{}.",
    "A water molecule coordinated by erlotinib{} forms a hydrogen bond with Met769{}.",
    "A water molecule that interacts with erlotinib{} forms a hydrogen bond with Met769{}.",
    "A water molecule contacting the drug and Met769{} forms a hydrogen bond with Met769{}.",
    "A water molecule bound to erlotinib{}, which forms a hydrogen bond with Met769{}.",
    "A water molecule bridging the ligand and Met769{} forms a hydrogen bond with Met769{}.",
    "The water molecule that coordinates AQ4{} donates a hydrogen bond to Met769{}.",
    "A water molecule that erlotinib contacts{} forms a hydrogen bond with Met769{}.",
    "The solvent molecule which erlotinib binds{} forms a hydrogen bond with Met769{}.",
    "The water molecule that is bound to erlotinib{} forms a hydrogen bond with Met769{}.",
    "A solvent molecule surrounding erlotinib{} makes a hydrogen bond with Met769{}.",
    "The side chain supporting erlotinib{} forms a hydrogen bond with Met769{}.",
    "Met769 forms a hydrogen bond with a water molecule stabilizing erlotinib{}{}.",
    "A hydrogen bond is donated by a water molecule bound to erlotinib{} to Met769{}.",
])
def test_original_subject_cannot_be_replaced_by_its_modifier(egfr: StudioEngine, d: str, template: str):
    for location in ("", " in the active site", " in the ATP-binding pocket"):
        card = _claim(egfr, template.format(location, d))
        assert card["verdict"] in ("partial", "not_checked"), card
        assert not card["matched_contacts"] and card["distance_check"] is None and card["scope_check"] is None
        assert all(card["sentence"][s["start"]:s["end"]] == s["raw"] for s in card["inline_spans"])


@pytest.mark.parametrize(("d", "expected"), _CONTACT_TIERS)
@pytest.mark.parametrize("template", [
    "Erlotinib{} forms a hydrogen bond with Met769{}.",
    "The inhibitor{} donates a hydrogen bond to Met769{}.",
    "A hydrogen bond with Met769 is formed by erlotinib{}{}.",
    "A hydrogen bond is donated by erlotinib{} to Met769{}.",
    "A hydrogen bond is donated to Met769 by erlotinib{}{}.",
    "A hydrogen bond to Met769 was donated by the inhibitor{}{}.",
    "A hydrogen bond was formed by erlotinib{} and Met769{}.",
    "A hydrogen bond was formed by Met769{} and erlotinib{}.",
    "A hydrogen bond with erlotinib{} is formed by Met769{}.",
    "A hydrogen bond is donated by Met769 to erlotinib{}{}.",
    "A hydrogen bond is donated to erlotinib{} by Met769{}.",
    "Erlotinib{} is hydrogen-bonded to Met769{}.",
    "The carbonyl oxygen of erlotinib{} forms a hydrogen bond with Met769{}.",
    "A nitrogen atom of the inhibitor{} accepts a hydrogen bond from Met769{}.",
])
def test_original_subject_preserves_active_and_passive_pairs(egfr: StudioEngine, d: str, expected: str, template: str):
    for location in ("", " in the ATP-binding pocket"):
        card = _claim(egfr, template.format(location, d))
        assert card["verdict"] == expected, card
        assert card["claimed_distances"] == ([3.8 if "3.8" in d else 2.7] if d else [])
        assert card["matched_contacts"] and all("AQ4" in m["pair_label"] and m["kind"] == "HBond" for m in card["matched_contacts"])
        (span,) = card["inline_spans"]
        assert card["sentence"][span["start"]:span["end"]] == span["raw"] == "Met769"


@pytest.mark.parametrize("d", [d for d, _ in _CONTACT_TIERS])
@pytest.mark.parametrize("template", [
    "Confirmation of {} is pending.",
    "Verification of {} remains pending.",
    "The existence of {} awaits confirmation.",
    "The evidence for {} is far from convincing.",
    "The data fall well short of establishing {}.",
    "The authors incorrectly assigned {}.",
    "The density is too diffuse to establish {}.",
    "The evidence for {} was considered inconclusive.",
    "The assertion of {} is unfounded.",
    "It is premature to conclude that {} exists.",
])
def test_unresolved_whole_statement_precedes_contact_roles(egfr: StudioEngine, d: str, template: str):
    for location in ("", " at the ligand-binding site"):
        _assert_withheld(_claim(egfr, template.format(f"a hydrogen bond between Met769 and erlotinib{location}{d}")))


@pytest.mark.parametrize("d", [d for d, _ in _CONTACT_TIERS])
@pytest.mark.parametrize("joiner", [", yet ", " and ", ", whereas ", "; "])
@pytest.mark.parametrize("positive_first", [False, True])
def test_unresolved_whole_statement_survives_location_and_order(egfr: StudioEngine, d: str, joiner: str, positive_first: bool):
    negative = "Thr766 makes no contacts"
    for location in ("", "in the binding pocket, "):
        pending = f"{location}{HB}{d} pending confirmation"
        text = joiner.join((pending, negative) if positive_first else (negative, pending)) + "."
        _assert_withheld(_claim(egfr, text))


def test_unresolved_whole_statement_salt_bridge(ace2: StudioEngine):
    _assert_withheld(_claim(ace2, "Confirmation of a salt bridge between Lys417 and Asp30 (2.9 Å) is pending."))
    _assert_withheld(_claim(ace2, "The evidence for a salt bridge between Lys417 and Asp30 (3.8 Å) is far from convincing."))


def test_original_subject_does_not_hide_a_distance_between_two_arguments(egfr: StudioEngine):
    card = _claim(egfr, "We confirmed a hydrogen bond with erlotinib at 2.8 Å with Met769.")
    assert card["verdict"] == "confirmed" and card["claimed_distances"] == [2.8]


@pytest.mark.parametrize("d", [d for d, _ in _CONTACT_TIERS])
@pytest.mark.parametrize("water", [
    "the erlotinib-bound water molecule",
    "the ligand-bound water molecule",
    "the AQ4‐bound water",
    "an inhibitor-associated water molecule",
    "a water molecule bound to erlotinib",
    "the erlotinib-bound peptide",
])
@pytest.mark.parametrize("phrase", [
    "A hydrogen bond with Met769 is formed by {}",
    "A hydrogen bond is donated to Met769 by {}",
    "A hydrogen bond is donated by {} to Met769",
    "Met769 forms a hydrogen bond with {}",
    "{} forms a hydrogen bond with Met769",
])
def test_complete_endpoint_rejects_water_in_either_order(egfr: StudioEngine, d: str, water: str, phrase: str):
    card = _claim(egfr, phrase.format(water) + d + ".")
    assert card["verdict"] in ("partial", "not_checked")
    assert not card["matched_contacts"] and card["distance_check"] is None and card["scope_check"] is None
    for s in card["inline_spans"]:
        assert card["sentence"][s["start"]:s["end"]] == s["raw"] == "Met769"


@pytest.mark.parametrize(("d", "expected"), _CONTACT_TIERS)
@pytest.mark.parametrize("phrase", [
    "A hydrogen bond with Met769 is formed by erlotinib",
    "A hydrogen bond is donated to Met769 by the bound inhibitor",
    "A hydrogen bond is donated by the ligand to Met769",
    "The ligand bound to water forms a hydrogen bond with Met769",
    "The ligand next to a water molecule forms a hydrogen bond with Met769",
    "The ligand in contact with a water molecule forms a hydrogen bond with Met769",
    "Erlotinib, stabilized by a water molecule, forms a hydrogen bond with Met769",
    "Erlotinib is stabilized by water and forms a hydrogen bond with Met769",
    "A water molecule stabilizes erlotinib, which forms a hydrogen bond with Met769",
    "A water molecule stabilizes the inhibitor, which donates a hydrogen bond to Met769",
    "Erlotinib is directly hydrogen-bonded to Met769",
])
def test_complete_endpoint_preserves_the_ligand_head(egfr: StudioEngine, d: str, expected: str, phrase: str):
    card = _claim(egfr, phrase + d + ".")
    assert card["verdict"] == expected and card["residue_keys"] == ["Met769"]
    assert card["claimed_distances"] == ([3.8 if "3.8" in d else 2.7] if d else [])
    assert card["matched_contacts"] and all(m["kind"] == "HBond" and "AQ4" in m["pair_label"] for m in card["matched_contacts"])
    (span,) = card["inline_spans"]
    assert card["sentence"][span["start"]:span["end"]] == span["raw"] == "Met769"


@pytest.mark.parametrize("text", [
    "A hydrogen bond with Met769 is formed by the water that binds erlotinib (2.7 Å).",
    "A hydrogen bond is donated to Met769 by an ordered water contacting the inhibitor (3.8 Å).",
    "A hydrogen bond with Met769 was formed by an AQ4-bound solvent molecule (2.7 Å).",
])
def test_complete_endpoint_keeps_the_whole_passive_object(egfr: StudioEngine, text: str):
    card = _claim(egfr, text)
    assert card["verdict"] in ("partial", "not_checked") and not card["matched_contacts"]
    assert card["distance_check"] is None and card["scope_check"] is None


@pytest.mark.parametrize("text", [
    "Erlotinib formed a water bridge with Thr766 at 2.78 Å.",
    "Thr766 formed a water bridge with erlotinib at 2.78 Å.",
])
def test_complete_endpoint_water_bridge_is_a_contact(egfr: StudioEngine, text: str):
    card = _claim(egfr, text)
    assert card["verdict"] == "confirmed" and card["claimed_kinds"] == ["WaterBridge"]
    assert card["matched_contacts"][0]["kind"] == "WaterBridge"


@pytest.mark.parametrize("d", [d for d, _ in _CONTACT_TIERS])
@pytest.mark.parametrize("template", [
    "We looked for evidence of {} and found it insufficient.",
    "We looked for evidence of {} and found it unconvincing.",
    "We looked for {} and found it to be an artifact.",
    "We searched for {} and found it to be an artefact.",
    "We looked for {} and found it unreliable.",
    "We looked for {} and found it inconclusive.",
    "We looked for {} and found it to be unsupported by the maps.",
    "The authors misassigned {}.",
    "The existence of {} remains unproven.",
    "We still need to confirm {}.",
    "It is necessary to verify {}.",
    "Further work is needed to establish {}.",
    "It is too early to conclude that {} exists.",
    "The assignment of {} still requires confirmation.",
    "The electron density is too faint to establish {}.",
    "Thr766 makes no contacts, yet we need to verify {}.",
])
def test_complete_result_requires_evidence(egfr: StudioEngine, d: str, template: str):
    _assert_withheld(_claim(egfr, template.format(f"a hydrogen bond between Met769 and erlotinib{d}")))


@pytest.mark.parametrize(("d", "expected"), _CONTACT_TIERS)
def test_complete_result_positive_and_negative_complements(egfr: StudioEngine, d: str, expected: str):
    inquiry = "We looked for a hydrogen bond between Met769 and erlotinib"
    for text in (f"{inquiry}{d} and found it.", f"{inquiry} and found it{d}."):
        assert _claim(egfr, text)["verdict"] == expected
    assert _claim(egfr, f"{inquiry}{d} and found it to be present.")["verdict"] == expected
    _assert_withheld(_claim(egfr, f"{inquiry}{d}."))
    _assert_withheld(_claim(egfr, f"{inquiry}{d} and found it to be a refinement artifact."))


def test_complete_result_unproven_salt_bridge(ace2: StudioEngine):
    _assert_withheld(_claim(ace2, "We still need to confirm a salt bridge between Lys417 and Asp30 (2.9 Å)."))
    _assert_withheld(_claim(ace2, "The existence of a salt bridge between Lys417 and Asp30 (3.8 Å) remains unproven."))


@pytest.mark.parametrize(("d", "expected"), _CONTACT_TIERS)
@pytest.mark.parametrize("location", ["", "In the active site, "])
def test_confirmation_required_in_either_order(egfr: StudioEngine, d: str, expected: str, location: str):
    contact = f"a hydrogen bond between Met769 and erlotinib{d}"
    for statement in (
        f"We still need to confirm {contact}",
        f"Confirmation of {contact} is still needed",
        f"Independent confirmation of {contact} is required",
        f"Verification of {contact} remains necessary",
        f"Further evidence for {contact} is needed",
    ):
        _assert_withheld(_claim(egfr, f"{location}{statement}."))
    assert _claim(egfr, f"{location}We obtained confirmation of {contact}.")["verdict"] == expected


@pytest.mark.parametrize(("distance", "predicate"), [("2.9", "is still needed"), ("3.8", "is required")])
def test_confirmation_required_salt_bridge(ace2: StudioEngine, distance: str, predicate: str):
    _assert_withheld(_claim(ace2, f"Confirmation of a salt bridge between Lys417 and Asp30 ({distance} Å) {predicate}."))


@pytest.mark.parametrize(("d", "expected"), _CONTACT_TIERS)
@pytest.mark.parametrize("detail", ["in the active site", "in the crystal structure", "at the hinge", "intact", "to be present in the binding pocket"])
def test_finding_with_location_or_state(egfr: StudioEngine, d: str, expected: str, detail: str):
    query = "We looked for a hydrogen bond between Met769 and erlotinib"
    texts = [f"{query}{d} and found it {detail}.", f"{query} and found it {detail}{d}."]
    if detail.startswith(("in ", "at ")) and d:
        texts.append(f"{query} and found it{d} {detail}.")
    for text in texts:
        card = _claim(egfr, text)
        assert card["verdict"] == expected and card["residue_keys"] == ["Met769"]
        assert card["claimed_distances"] == ([3.8 if "3.8" in d else 2.7] if d else [])
        assert card["matched_contacts"] and all(m["kind"] == "HBond" and "AQ4" in m["pair_label"] for m in card["matched_contacts"])
        (span,) = card["inline_spans"]
        assert card["sentence"][span["start"]:span["end"]] == span["raw"] == "Met769"


@pytest.mark.parametrize("d", [d for d, _ in _CONTACT_TIERS])
@pytest.mark.parametrize("outcome", [
    "", "and found it only in the mutant", "and found it in the control pocket", "and found it intact only after cooling",
    "and found it at the hinge only in solution", "and found it in the active site insufficient", "and found it to be an artifact",
    "and found it convincing", "and found it intact but unconfirmed", "but did not find it at the hinge",
])
def test_finding_with_location_still_requires_a_complete_result(egfr: StudioEngine, d: str, outcome: str):
    query = f"We looked for a hydrogen bond between Met769 and erlotinib{d}"
    _assert_withheld(_claim(egfr, f"In the active site, {query} {outcome}".rstrip() + "."))


OTHERS = [
    "Met769 could form a hydrogen bond with erlotinib at {} Å.", "Met769 is predicted to form a hydrogen bond with erlotinib at {} Å.", "In simulations Met769 forms a hydrogen bond with erlotinib at {} Å.",
    "In the apo form Met769 forms a hydrogen bond at {} Å.", "Met769 was previously reported to form a hydrogen bond with erlotinib at {} Å.", "Compared to Thr766, Met769 forms a hydrogen bond with erlotinib at {} Å.",
    "Does Met769 form a hydrogen bond with erlotinib at {} Å?", "Met769 与 erlotinib 形成 hydrogen bond，距离 {} Å。",
]


@pytest.mark.parametrize("value", ["5.9", "2.7"])
@pytest.mark.parametrize("template", OTHERS)
def test_other_sentences_are_not_checked(egfr: StudioEngine, template: str, value: str):
    claim = _claim(egfr, template.format(value))
    assert (claim["sentence_class"], claim["verdict"]) == ("other", "not_checked")


@pytest.mark.parametrize(("d", "expected"), _CONTACT_TIERS)
@pytest.mark.parametrize(
    ("template", "control_word"),
    [
        ("We {verb} confirmation of a hydrogen bond between Met769 and erlotinib{d}.", "obtained"),
        ("We {verb} confirmation that Met769 forms a hydrogen bond with erlotinib{d}.", "obtained"),
        ("We {verb} a hydrogen bond between Met769 and erlotinib{d}.", "observed"),
        ("We {verb} that Met769 forms a hydrogen bond with erlotinib{d}.", "observed"),
        ("We {verb} that erlotinib forms a hydrogen bond with Met769{d}.", "observed"),
        ("We have {verb} a hydrogen bond between Met769 and erlotinib{d}.", "observed"),
        ("Herein {verb} structure shows that Met769 forms a hydrogen bond with erlotinib{d}.", "observed"),
        ("The herein-{verb} complex shows a hydrogen bond between Met769 and erlotinib{d}.", "observed"),
        ("The {verb} structure shows that Met769 forms a hydrogen bond with erlotinib{d}.", "observed"),
        ("The {verb} complex reveals a hydrogen bond between Met769 and erlotinib{d}.", "observed"),
        ("In this study, we {verb} a hydrogen bond between Met769 and erlotinib{d}.", "observed"),
        ("As {verb} here, Met769 forms a hydrogen bond with erlotinib{d}.", "observed"),
        ("As {verb} in this study, Met769 forms a hydrogen bond with erlotinib{d}.", "observed"),
        ("As {verb} in the present complex, Met769 forms a hydrogen bond with erlotinib{d}.", "observed"),
        ("As {verb} in the present study, Met769 forms a hydrogen bond with erlotinib{d}.", "observed"),
        ("As {verb} in the present work, Met769 forms a hydrogen bond with erlotinib{d}.", "observed"),
        ("As {verb} in the current study, Met769 forms a hydrogen bond with erlotinib{d}.", "observed"),
        ("As {verb} in our crystal structure, Met769 forms a hydrogen bond with erlotinib{d}.", "observed"),
        ("As {verb} in this crystal structure, Met769 forms a hydrogen bond with erlotinib{d}.", "observed"),
        ("As {verb} for this complex, Met769 forms a hydrogen bond with erlotinib{d}.", "observed"),
        ("As {verb} for the present complex, Met769 forms a hydrogen bond with erlotinib{d}.", "observed"),
        ("As {verb} in the Results, Met769 forms a hydrogen bond with erlotinib{d}.", "observed"),
        ("As {verb} in Table 1, Met769 forms a hydrogen bond with erlotinib{d}.", "observed"),
    ],
)
def test_present_study_reported_matches_word_control_and_preserves_discrepancy(
    egfr: StudioEngine, template: str, control_word: str, d: str, expected: str,
):
    reported = _claim(egfr, template.format(verb="reported", d=d))
    control = _claim(egfr, template.format(verb=control_word, d=d))
    assert reported["sentence_class"] == control["sentence_class"] == "claim"
    assert reported["verdict"] == control["verdict"] == expected
    assert reported["claimed_distances"] == control["claimed_distances"]
    assert reported["distance_check"] == control["distance_check"]
    assert reported["matched_contacts"] == control["matched_contacts"]


@pytest.mark.parametrize(("value", "expected"), [("2.70", "confirmed"), ("3.80", "distance_mismatch")])
@pytest.mark.parametrize(
    "template",
    [
        "We reported a {val} Å hydrogen bond between Met769 and erlotinib.",
        "Reported a {val} Å hydrogen bond between Met769 and erlotinib.",
        "We re-\nported a {val} Å hydrogen bond between Met769 and erlotinib.",
        "In PDB 1M17 reported herein, Met769 forms a {val} Å hydrogen bond with erlotinib.",
    ],
)
def test_present_study_reported_pre_distance_and_hyphenation(
    egfr: StudioEngine, template: str, value: str, expected: str,
):
    card = _claim(egfr, template.format(val=value))
    assert card["sentence_class"] == "claim" and card["verdict"] == expected
    assert card["claimed_distances"] == [float(value)]


@pytest.mark.parametrize("d", [d for d, _ in _CONTACT_TIERS])
@pytest.mark.parametrize(
    ("template", "expected_class"),
    [
        # Prior study / temporal precedence (spaced and line-broken)
        ("Met769 was previously reported to form a hydrogen bond with erlotinib{d}.", "other"),
        ("Met769 was previ-\nously reported to form a hydrogen bond with erlotinib{d}.", "other"),
        ("As previously reported, Met769 forms a hydrogen bond with erlotinib{d}.", "other"),
        ("We previously reported a hydrogen bond between Met769 and erlotinib{d}.", "other"),
        ("Met769 was earlier reported to form a hydrogen bond with erlotinib{d}.", "other"),
        ("As earlier reported, Met769 forms a hydrogen bond with erlotinib{d}.", "other"),
        ("A hydrogen bond between Met769 and erlotinib{d} was reported in a prior study.", "other"),
        ("A hydrogen bond between Met769 and erlotinib{d} was reported in a prior crystal structure.", "other"),
        ("As originally reported, Met769 forms a hydrogen bond with erlotinib{d}.", "other"),
        ("Met769 was formerly reported to form a hydrogen bond with erlotinib{d}.", "other"),
        ("A hydrogen bond between Met769 and erlotinib{d} was reported in the literature.", "other"),
        ("As reported elsewhere, Met769 forms a hydrogen bond with erlotinib{d}.", "other"),
        # External attribution, citations and hearsay passive
        ("As reported by Stamos et al., Met769 forms a hydrogen bond with erlotinib{d}.", "other"),
        ("As reported by [12], Met769 forms a hydrogen bond with erlotinib{d}.", "other"),
        ("A hydrogen bond between Met769 and erlotinib{d} was reported by others.", "other"),
        ("Stamos et al. reported a hydrogen bond between Met769 and erlotinib{d}.", "other"),
        ("Stamos et al. [12] reported a hydrogen bond between Met769 and erlotinib{d}.", "other"),
        ("Stamos et al. (2002) reported that Met769 forms a hydrogen bond with erlotinib{d}.", "other"),
        ("Stamos et al. (2002) have reported that Met769 forms a hydrogen bond with erlotinib{d}.", "other"),
        ("Stamos et al. have reported a hydrogen bond between Met769 and erlotinib{d}.", "other"),
        ("Stamos et al. report that Met769 forms a hydrogen bond with erlotinib{d}.", "other"),
        ("Stamos and Eigenbrot (2002) reported a hydrogen bond between Met769 and erlotinib{d}.", "other"),
        ("Stamos and Eigenbrot (2002) have reported a hydrogen bond between Met769 and erlotinib{d}.", "other"),
        ("Stamos and Eigenbrot [12] reported a hydrogen bond between Met769 and erlotinib{d}.", "other"),
        ("Müller et al. reported a hydrogen bond between Met769 and erlotinib{d}.", "other"),
        ("Ref. 12 reported a hydrogen bond between Met769 and erlotinib{d}.", "other"),
        ("As reported in Ref. 12, Met769 forms a hydrogen bond with erlotinib{d}.", "other"),
        ("As reported [12], Met769 forms a hydrogen bond with erlotinib{d}.", "other"),
        ("As reported, Met769 forms a hydrogen bond with erlotinib{d}.", "other"),
        ("As reported in the previous crystal structure, Met769 forms a hydrogen bond with erlotinib{d}.", "other"),
        ("As reported in the published crystal structure, Met769 forms a hydrogen bond with erlotinib{d}.", "other"),
        ("A hydrogen bond between Met769 and erlotinib{d} was reported [12].", "other"),
        ("A hydrogen bond between Met769 and erlotinib{d} was reported (12).", "other"),
        ("A hydrogen bond between Met769 and erlotinib{d} was reported (Ref. 12).", "other"),
        ("A hydrogen bond between Met769 and erlotinib{d} was reported (see Ref. 12).", "other"),
        ("A hydrogen bond between Met769 and erlotinib{d} was reported (Smith and Jones, 2021).", "other"),
        ("A hydrogen bond between Met769 and erlotinib{d} was reported (Smith & Jones, 2021).", "other"),
        ("A hydrogen bond between Met769 and erlotinib{d} was reported (de Vries et al., 2021).", "other"),
        ("A hydrogen bond between Met769 and erlotinib{d} was reported (O'Brien et al., 2021).", "other"),
        ("A hydrogen bond between Met769 and erlotinib{d} was reported (Smith etal., 2021).", "other"),
        ("A hydrogen bond between Met769 and erlotinib{d} was reported in (Smith et al., 2021).", "other"),
        ("A hydrogen bond between Met769 and erlotinib{d} was reported in Smith et al. (2021).", "other"),
        ("Met769 was reported to form a hydrogen bond with erlotinib{d}.", "other"),
        ("Met769 has been reported to form a hydrogen bond with erlotinib{d}.", "other"),
        ("Met769 has also been reported to form a hydrogen bond with erlotinib{d}.", "other"),
        ("Met769 had also been reported to form a hydrogen bond with erlotinib{d}.", "other"),
        ("Met769 has long been reported to form a hydrogen bond with erlotinib{d}.", "other"),
        ("Met769 was widely reported to form a hydrogen bond with erlotinib{d}.", "other"),
        ("Met769 was frequently reported to form a hydrogen bond with erlotinib{d}.", "other"),
        ("Met769 was reported as forming a hydrogen bond with erlotinib{d}.", "other"),
        ("Met769 reportedly forms a hydrogen bond with erlotinib{d}.", "other"),
        # Another structure, PDB, state or mutant
        ("A hydrogen bond between Met769 and erlotinib{d} was reported in PDB 7DF4.", "other"),
        ("A hydrogen bond between Met769 and erlotinib{d} was reported for PDB 7DF4.", "other"),
        ("A hydrogen bond between Met769 and erlotinib{d} was reported in another structure.", "other"),
        ("A hydrogen bond between Met769 and erlotinib{d} was reported in other complexes.", "other"),
        ("In the apo form, we reported a hydrogen bond between Met769 and erlotinib{d}.", "other"),
        ("In the unliganded structure, we reported a hydrogen bond between Met769 and erlotinib{d}.", "other"),
        ("In the unbound complex, we reported a hydrogen bond between Met769 and erlotinib{d}.", "other"),
        ("In the T790M mutant, we reported a hydrogen bond between Met769 and erlotinib{d}.", "other"),
        ("The literature-reported hydrogen bond between Met769 and erlotinib{d} is conserved.", "other"),
        # Negation and insufficient / unestablished evidence
        ("A hydrogen bond between Met769 and erlotinib{d} was not reported.", "negation"),
        ("A hydrogen bond between Met769 and erlotinib{d} was not re-\nported.", "negation"),
        ("The hydrogen bond between Met769 and erlotinib{d} remained unreported.", "negation"),
        ("We did not report a hydrogen bond between Met769 and erlotinib{d}.", "negation"),
        ("We never reported a hydrogen bond between Met769 and erlotinib{d}.", "negation"),
        ("We reported no hydrogen bond between Met769 and erlotinib{d}.", "negation"),
        ("We reported no evidence that Met769 forms a hydrogen bond with erlotinib{d}.", "negation"),
        ("The reported hydrogen bond between Met769 and erlotinib{d} is absent.", "negation"),
        ("We reported insufficient evidence that Met769 forms a hydrogen bond with erlotinib{d}.", "other"),
        ("We reported weak evidence for a hydrogen bond between Met769 and erlotinib{d}.", "other"),
        ("Confirmation of the reported hydrogen bond between Met769 and erlotinib{d} is still needed.", "other"),
    ],
)
def test_prior_external_negated_and_insufficient_reported_stay_withheld(
    egfr: StudioEngine, template: str, expected_class: str, d: str,
):
    card = _claim(egfr, template.format(d=d))
    _assert_withheld(card)
    assert card["sentence_class"] == expected_class, card["class_evidence"]


def test_reported_salt_bridge_positive_mismatch_and_exclusions(ace2: StudioEngine):
    for text, verdict in (
        ("We reported a 2.90 Å salt bridge between Lys417 and Asp30.", "confirmed"),
        ("We reported a 3.80 Å salt bridge between Lys417 and Asp30.", "distance_mismatch"),
        ("The herein-reported complex reveals a salt bridge between Lys417 and Asp30 (2.90 Å).", "confirmed"),
        ("As previously reported, Lys417 forms a salt bridge with Asp30 (2.90 Å).", "not_checked"),
        ("Lys417 was reported in PDB 7DF4 to form a salt bridge with Asp30 (2.90 Å).", "not_checked"),
        ("A salt bridge between Lys417 and Asp30 (2.90 Å) was not reported.", "not_checked"),
        ("The salt bridge between Lys417 and Asp30 (2.90 Å) remained unreported.", "not_checked"),
    ):
        assert _claim(ace2, text)["verdict"] == verdict, text


@pytest.mark.parametrize(
    "text",
    [
        "Met769 forms a hydrogen bond with erlotinib at 2.7 Å.",
        "Met769 is within hydrogen-bonding distance (2.7 Å) of erlotinib.",  # "within" without a number
        "The hydrogen bond between Met769 and erlotinib is 2.7 Å (No. 5 in Table 2).",  # "No." is not a negation
        "Notably, Met769 forms a hydrogen bond with erlotinib at 2.7 Å.",
        "Nonetheless Met769 forms a hydrogen bond with erlotinib at 2.7 Å.",
        "At a resolution of 2.6 Å, Met769 forms a hydrogen bond with erlotinib at 2.7 Å.",
    ],
)
def test_claims_are_recognised(egfr: StudioEngine, text: str):
    cls = _classify(text)
    assert cls.kind == "claim" and cls.evidence
    assert _claim(egfr, text)["verdict"] in ("confirmed", "not_checked")


def test_naming_residues_is_not_a_claim(egfr: StudioEngine):
    assert _classify("Met769 and Thr766 are conserved.").kind == "other"
    assert _claim(egfr, "Met769 and Thr766 are conserved.")["verdict"] == "context_only"


# ---------------------------------------------------------------------------------------------------------------------
# Step 3: numbers
# ---------------------------------------------------------------------------------------------------------------------


@pytest.mark.parametrize(
    ("written", "expected"),
    [
        ("at 2.7 Å", [2.7]), ("at 10.5 Å", [10.5]), ("at 105.2 Å", [105.2]), ("at 12 Å", [12.0]), ("at 3 Å", [3.0]), ("at 1,250 Å", [1250.0]), ("at 1,250.5 Å", [1250.5]),
        ("at 2.7 and 4.9 Å", [2.7, 4.9]), ("at 2.7, 3 and 4.9 Å", [2.7, 3.0, 4.9]), ("at 2.7 Å and 4.9 Å", [2.7, 4.9]), ("at 0.27 nm", [2.7]), ("at about 2.7 Å", [2.7]), ("at ~2.7 Å", [2.7]), ("(ca. 2.7 Å)", [2.7]),
        ("- 2.7 Å", [2.7]), ("at 2.7 Å from N1", [2.7]), ("(2.7 Å; Fig. 2A)", [2.7]), ("(Fig. 4A, 2.7 Å)", [2.7]), ("at 2.7 Å [12, 13]", [2.7]), ("at 2.7 Å (Figs. 2 and 3)", [2.7]),
    ],
)
def test_measured_distances(written: str, expected: list[float]):
    ex = _extract(f"The ligand contacts Met 769 {written}.")
    assert [m.value_a for m in ex.measurements] == expected
    assert ex.unread == [] and ex.ranges == []


@pytest.mark.parametrize("written", ["3.1 to 3.5 Å", "between 3.1 and 3.5 Å", "3.1-3.5 Å", "3.1–3.5 Å", "3.1 Å to 3.5 Å", "3.1~3.5 Å", "0.31-0.35 nm"])
def test_intervals_are_read_but_not_measured(written: str):
    ex = _extract(f"Met769 contacts the ligand, {written}.")
    assert ex.measurements == [] and len(ex.ranges) == 1


OTHER_QUANTITIES = [
    ("404 Å²", "area"), ("404.5 Å2", "area"), ("404 Å^2", "area"), ("404 A2", "area"), ("404 A^2", "area"), ("404 Å 2", "area"), ("404 square Å", "area"), ("404 Å squared", "area"), ("burying 404 Å", "area"),
    ("SASA of 404 Å", "area"), ("interface area of 404 Å", "area"), ("50-2.6 Å resolution", "resolution"), ("2.6 Å resolution", "resolution"), ("resolution (2.6 Å)", "resolution"), ("2.6 and 2.9 Å resolution", "resolution"),
    ("RMSD of 1.2 Å", "RMSD"), ("r.m.s.d. = 1.2 Å", "RMSD"), ("pH 7.5", "pH"), ("300 K", "other unit"), ("Fig. 4 A", "figure"), ("3 hydrogen bonds", "count"),
]


@pytest.mark.parametrize(("written", "reason"), OTHER_QUANTITIES)
def test_other_quantities_are_recognised(egfr: StudioEngine, written: str, reason: str):
    ex = _extract(f"Met769 contacts the ligand, {written}.")
    assert ex.measurements == [] and ex.unread == [] and ex.ranges == []
    assert ex.other[0].reason.startswith(reason)
    # ... and do not stand in the way of the real distance
    assert _claim(egfr, f"{HB} at 2.7 Å ({written}).")["verdict"] == "confirmed"


@pytest.mark.parametrize("value", ["3.9", "5.9"])
@pytest.mark.parametrize("written", [w for w, _ in OTHER_QUANTITIES])
def test_other_quantities_never_swallow_a_wrong_distance(egfr: StudioEngine, written: str, value: str):
    """"at 5.9 Å (RMSD of 1.2 Å)" was once read as an RMSD of 5.9 Å, which left a contact without a distance."""
    for text in (
        f"{HB} at {value} Å ({written}).", f"{HB} at {value} Å, {written}.", f"{HB} at {value} Å and {written}.", f"{HB} at {value} Å; {written}.", f"{HB} at {value} Å {written}.",
        f"{HB} ({written}) at {value} Å.", f"{HB}, {written}, at {value} Å.", f"{HB}, {written} and {value} Å.", f"{HB} ({written}, {value} Å).", f"With {written}, {HB} at {value} Å.",
    ):
        assert _confirmed(egfr.analyze_paper_text(text)) == 0, text


# ---------------------------------------------------------------------------------------------------------------------
# Verdict: error terms and scope
# ---------------------------------------------------------------------------------------------------------------------


@pytest.mark.parametrize(
    ("written", "error", "verdict"),
    [
        ("2.7 ± 0.2 Å", 0.2, "confirmed"), ("2.7 Å ± 0.2 Å", 0.2, "confirmed"), ("2.7 (± 0.2) Å", 0.2, "confirmed"), ("2.7 Å (± 0.2 Å)", 0.2, "confirmed"), ("0.27 ± 0.02 nm", 0.2, "confirmed"),
        ("3.4 Å", None, "distance_mismatch"), ("3.4 ± 0.1 Å", 0.1, "distance_mismatch"), ("3.4 ± 0.2 Å", 0.2, "confirmed"),  # 0.70 against 0.55, 0.65, 0.75
        ("3.5 ± 0.55 Å", 0.55, "confirmed"), ("3.5 ± 0.56 Å", 0.56, "confirmed_wide_tolerance"), ("2.7 ± 2.0 Å", 2.0, "confirmed_wide_tolerance"), ("3.9 ± 0.5 Å", 0.5, "distance_mismatch"),
        ("3.9 ± 5.0 Å", 5.0, "confirmed_wide_tolerance"),  # wrong centre, saved by a huge error: visible, but not counted as confirmed
    ],
)
def test_claimed_error_widens_the_tolerance(egfr: StudioEngine, written: str, error: float | None, verdict: str):
    res = egfr.analyze_paper_text(f"{HB} at {written}.")
    claim = res["claims"][0]
    assert (claim["verdict"], claim["claimed_uncertainties"]) == (verdict, [error])
    assert claim["distance_check"]["effective_tolerance_a"] == pytest.approx(0.55 + (error or 0.0))
    assert res["summary"]["claims_confirmed_with_distance"] == (verdict == "confirmed")
    assert res["summary"]["claims_confirmed_wide_tolerance"] == (verdict == "confirmed_wide_tolerance")


def _with_rules(eng: StudioEngine, text: str, **rules: Any) -> dict[str, Any]:
    """Analyse with other detection settings, leaving the shared engine untouched."""
    r = InteractionRuleSpec(**rules)
    spec = eng.spec.model_copy(update={"interactions": r})
    cpx = eng.active_complex
    res = ground_paper_on_complex(pages=[text], title="T", source_kind="text", extraction_status="ok", cpx=cpx, report=eng._compute_interactions(spec, cpx), rules=r)
    return res["claims"][0]


@pytest.mark.parametrize(
    ("contact", "limit"),
    [
        ("a hydrogen bond", 4.05), ("a salt bridge", 4.55), ("π–π stacking", 6.35), ("a cation–π interaction", 6.35), ("a halogen bond", 4.25), ("a hydrophobic contact", 4.85),
        ("a water bridge", 4.05), ("a water-mediated hydrogen bond", 4.05), ("a CH–π contact", 5.05),
        ("a contact", 6.35),  # no kind: the widest one enabled
        ("a hydrogen bond and a salt bridge", 4.55), ("a hydrogen bond or π–π stacking", 6.35), ("a halogen bond and a hydrogen bond", 4.25),  # several: the widest one stated
    ],
)
def test_range_follows_the_claimed_kind(egfr: StudioEngine, contact: str, limit: float):
    inside = _claim(egfr, f"Met769 forms {contact} with erlotinib at {limit:.2f} Å.")
    assert inside["verdict"] != "out_of_scope" and inside["scope_check"] is None
    outside = _claim(egfr, f"Met769 forms {contact} with erlotinib at {limit + 0.01:.2f} Å.")
    assert outside["verdict"] == "out_of_scope" and outside["distance_check"] is None
    assert outside["scope_check"]["limit_a"] == limit
    # The reader must see that this is the range of the tool, with the number
    assert f"{limit + 0.01:g} Å exceeds this run's detection limit of {limit:g} Å" in outside["verdict_reason"] and f"{limit:.2f} Å" in outside["verdict_badge"]


def test_several_stated_kinds(egfr: StudioEngine, ace2: StudioEngine):
    # 5.2 Å fits neither a hydrogen bond nor a salt bridge: no comparison and no accusation
    claim = _claim(ace2, "Lys417 forms a hydrogen bond and a salt bridge with Asp30 at 5.2 Å.")
    assert claim["verdict"] == "out_of_scope" and claim["scope_check"]["kind"] == "SaltBridge" and claim["scope_check"]["kind_stated"]
    # It does fit π stacking, so it is compared; the hydrogen bond found instead cannot refute it
    claim = _claim(egfr, "Met769 forms a hydrogen bond or π–π stacking with erlotinib at 5.2 Å.")
    assert claim["scope_check"] is None and claim["verdict"] == "not_checked" and claim["matched_contacts"]
    assert "out of range for the HBond contact" in claim["verdict_reason"]
    # Within the range of the contact found, a wrong distance is still a mismatch
    assert _claim(egfr, "Met769 forms a hydrogen bond or π–π stacking with erlotinib at 3.9 Å.")["verdict"] == "distance_mismatch"
    assert _claim(egfr, "Met769 forms a hydrogen bond or π–π stacking with erlotinib at 2.7 Å.")["verdict"] == "confirmed"


def test_several_kinds_compare_with_the_one_that_fits(tmp_path: Path):
    eng = StudioEngine(cache_dir=tmp_path)
    eng.open_structure(str(BENCH / "5O45.cif"))
    stack = next(c for c in eng._compute_interactions(eng.spec, eng.active_complex).contacts if c.kind == "PiStacking" and {c.partner_resname, c.receptor_resname} <= {"PHE", "TYR", "TRP", "HIS"})
    a, b = (f"{n.capitalize()}{q}" for n, q in ((stack.partner_resname, stack.partner_auth_seq), (stack.receptor_resname, stack.receptor_auth_seq)))
    claim = _claim(eng, f"{a} forms a hydrogen bond or π–π stacking with {b} at 5.2 Å.")
    assert claim["verdict"] == ("confirmed" if abs(stack.distance - 5.2) <= 0.85 else "distance_mismatch"), claim["verdict_reason"]


def test_mixed_sentences_say_so(ace2: StudioEngine):
    claim = _claim(ace2, "Lys417 forms a salt bridge with Asp30 (2.9 Å), and Thr500 forms a hydrogen bond with Tyr41.")
    assert claim["verdict"] == "confirmed_kind_only"
    assert [p["verdict"] for p in claim["mixed_parts"]] == ["confirmed", "confirmed_kind_only"]
    assert claim["verdict_reason"].startswith("mixed sentence, counted by its weakest part (confirmed + confirmed_kind_only)")
    assert claim["distance_check"]["claimed_a"] == 2.9
    claim = _claim(ace2, "Lys417 forms a salt bridge with Asp30 (2.9 Å), and Thr500 forms a hydrogen bond with Tyr41 (7.0 Å).")
    assert claim["verdict"] == "out_of_scope" and len(claim["mixed_parts"]) == 2 and "mixed sentence" in claim["verdict_reason"]
    for plain in ("Thr500 forms a hydrogen bond with Tyr41.", "Lys417 forms a salt bridge with Asp30 (2.9 Å)."):
        claim = _claim(ace2, plain)
        assert claim["mixed_parts"] == [] and "mixed" not in claim["verdict_reason"]


def test_same_distance_is_in_range_for_one_kind_only(egfr: StudioEngine):
    assert _claim(egfr, f"{HB} at 5.2 Å.")["verdict"] == "out_of_scope"
    assert _claim(egfr, "Met769 forms π–π stacking with erlotinib at 5.2 Å.")["verdict"] == "partial"


@pytest.mark.parametrize(("field", "contact"), [("hbond_cutoff", "a hydrogen bond"), ("salt_bridge_cutoff", "a salt bridge"), ("pi_stacking_cutoff", "π–π stacking"), ("halogen_cutoff", "a halogen bond")])
def test_range_is_read_from_the_rules_of_this_run(egfr: StudioEngine, field: str, contact: str):
    for cutoff in (3.5, 4.4):
        claim = _with_rules(egfr, f"Met769 forms {contact} with erlotinib at 7.5 Å.", **{field: cutoff})
        assert claim["scope_check"]["cutoff_a"] == cutoff
    # interface_cutoff_angstrom selects residues, it has no say here
    spec = egfr.spec.model_copy(deep=True)
    spec.layers.interface_cutoff_angstrom = 8.0
    res = ground_paper_on_complex(
        pages=[f"{HB} at 7.0 Å."], title="T", source_kind="text", extraction_status="ok", cpx=egfr.active_complex, report=egfr._compute_interactions(spec, egfr.active_complex), rules=spec.interactions
    )
    assert res["claims"][0]["verdict"] == "out_of_scope"


def test_engine_passes_its_current_rules(tmp_path: Path):
    from figmol.spec.models import SpecPatch

    eng = StudioEngine(cache_dir=tmp_path)
    eng.open_structure(str(BENCH / "1M17.cif"))
    assert _claim(eng, f"{HB} at 4.5 Å.")["scope_check"]["limit_a"] == 4.05
    eng.apply_patch(SpecPatch(reason="wider", updates={"interactions": {"hbond_cutoff": 4.5}}))
    assert _claim(eng, f"{HB} at 4.5 Å.")["verdict"] == "distance_mismatch"


def test_no_dead_band_at_the_cutoff(ace2: StudioEngine):
    """3.6 Å claimed, cutoff 3.5 Å: a contact at 3.1-3.5 Å still agrees within the tolerance."""
    contact = next(c for c in ace2._compute_interactions(ace2.spec, ace2.active_complex).contacts if c.kind == "HBond" and 3.1 <= c.distance <= 3.5)
    a, b = (f"{n.capitalize()}{q}" for n, q in ((contact.receptor_resname, contact.receptor_auth_seq), (contact.partner_resname, contact.partner_auth_seq)))
    claim = _claim(ace2, f"{a} forms a hydrogen bond with {b} at 3.6 Å.")
    assert claim["verdict"] == "confirmed", claim["verdict_reason"]


def test_water_bridge_is_judged_per_leg(egfr: StudioEngine):
    # Thr766: legs of 2.78 and 3.10 Å; the end-to-end span is not what the model records
    assert _claim(egfr, "Thr766 forms a water bridge with erlotinib at 3.1 Å.")["verdict"] == "confirmed"
    span = _claim(egfr, "Thr766 forms a water bridge with erlotinib at 5.0 Å.")
    assert span["verdict"] == "out_of_scope" and "per water leg" in span["verdict_reason"]


_WB_TIERS = [
    ("", "confirmed_kind_only"),
    (" at 2.78 Å", "confirmed"),
    (" at 3.80 Å", "distance_mismatch"),
    (" at 3.3 ± 0.8 Å", "confirmed_wide_tolerance"),
]


@pytest.mark.parametrize(("d", "expected"), _WB_TIERS)
@pytest.mark.parametrize(
    "verb",
    [
        "retained", "retains", "maintained", "maintains",
        "preserved", "preserves", "sustained", "sustains",
        "kept", "keeps", "formed", "forms", "established", "establishes",
        "has retained", "has maintained", "is maintaining",
    ],
)
@pytest.mark.parametrize(
    "template",
    [
        "Erlotinib {verb} a water bridge with Thr766{d}.",
        "Thr766 {verb} a water bridge with erlotinib{d}.",
        "Erlotinib {verb} a water-mediated hydrogen bond with Thr766{d}.",
        "Thr766 {verb} a water-mediated hydrogen bond with erlotinib{d}.",
        "The inhibitor {verb} a bridging water interaction with Thr766{d}.",
        "AQ4 {verb} a water bridge with Thr766{d}.",
    ],
)
def test_water_bridge_synonym_verbs_both_orders_and_tiers(
    egfr: StudioEngine, template: str, verb: str, d: str, expected: str,
):
    text = template.format(verb=verb, d=d)
    card = _claim(egfr, text)
    assert card["sentence"] == text and card["sentence_class"] == "claim"
    assert card["verdict"] == expected, (text, card["verdict_reason"])
    assert card["claimed_kinds"] == ["WaterBridge"]
    assert card["residue_keys"] == ["Thr766"]
    (span,) = card["inline_spans"]
    assert text[span["start"]:span["end"]] == span["raw"] == span["residue_key"] == "Thr766"
    assert card["matched_contacts"] and all(
        c["kind"] == "WaterBridge" and "Thr766" in c["pair_label"] and "AQ4" in c["pair_label"]
        for c in card["matched_contacts"]
    )
    if expected == "confirmed":
        assert card["distance_check"]["measured_a"] == 2.78
        assert card["distance_check"]["water_legs"] == [2.78, 3.1]
    elif expected == "distance_mismatch":
        assert card["distance_check"]["claimed_a"] == 3.8
        assert card["distance_check"]["measured_a"] == 3.1
        assert card["distance_check"]["within_tolerance"] is False


@pytest.mark.parametrize(("d", "expected"), _WB_TIERS)
@pytest.mark.parametrize("verb", ["retained", "maintained", "preserved", "sustained", "kept", "formed", "established"])
@pytest.mark.parametrize(
    "template",
    [
        "A water bridge with Thr766 was {verb} by erlotinib{d}.",
        "A water bridge with erlotinib was {verb} by Thr766{d}.",
        "A water bridge is {verb} by erlotinib with Thr766{d}.",
        "A water bridge between erlotinib and Thr766 was {verb}{d}.",
        "A water bridge between Thr766 and erlotinib was {verb}{d}.",
        "A water-mediated hydrogen bond with Thr766 was {verb} by erlotinib{d}.",
        "Erlotinib binds in the pocket and {verb} a water bridge with Thr766{d}.",
        "Erlotinib occupies the ATP cleft and {verb} a water bridge with Thr766{d}.",
    ],
)
def test_water_bridge_passive_between_and_shared_subject_both_orders(
    egfr: StudioEngine, template: str, verb: str, d: str, expected: str,
):
    text = template.format(verb=verb, d=d)
    card = _claim(egfr, text)
    assert card["verdict"] == expected, (text, card["verdict_reason"])
    assert card["claimed_kinds"] == ["WaterBridge"]
    assert card["matched_contacts"] and all(c["kind"] == "WaterBridge" for c in card["matched_contacts"])
    (span,) = card["inline_spans"]
    assert text[span["start"]:span["end"]] == span["raw"] == span["residue_key"] == "Thr766"


@pytest.mark.parametrize("d", ["", " at 2.70 Å"])
@pytest.mark.parametrize("verb", ["retained", "maintained", "preserved", "sustained", "kept", "formed", "established"])
@pytest.mark.parametrize(
    "template",
    [
        "Erlotinib {verb} a water bridge with Met769{d}.",
        "Met769 {verb} a water bridge with erlotinib{d}.",
        "Erlotinib {verb} a water-mediated hydrogen bond with Met769{d}.",
        "Met769 {verb} a water-mediated H-bond with erlotinib{d}.",
        "Erlotinib {verb} a watermediated hydrogen bond with Met769{d}.",
        "Erlotinib {verb} a water-mediatedhydrogen bond with Met769{d}.",
        "Erlotinib {verb} a waterbridge with Met769{d}.",
        "A water bridge with Met769 was {verb} by erlotinib{d}.",
    ],
)
def test_water_bridge_never_misattributes_direct_hbond(egfr: StudioEngine, template: str, verb: str, d: str):
    """Met769 has a direct H-bond (2.70 Å) and no water bridge: water-bridge wording must never confirm via HBond."""
    text = template.format(verb=verb, d=d)
    card = _claim(egfr, text)
    assert card["claimed_kinds"] == ["WaterBridge"]
    assert card["verdict"] == "partial", (text, card["verdict_reason"])
    assert card["distance_check"] is None
    (span,) = card["inline_spans"]
    assert text[span["start"]:span["end"]] == span["raw"] == span["residue_key"] == "Met769"


@pytest.mark.parametrize("d", ["", " at 2.78 Å", " at 3.80 Å", " at 3.3 ± 0.8 Å"])
@pytest.mark.parametrize(
    ("template", "expected_class"),
    [
        # Negations in both orders (spaced and glued)
        ("Erlotinib did not retain a water bridge with Thr766{d}.", "negation"),
        ("Erlotinib didnotretain a water bridge with Thr766{d}.", "negation"),
        ("Erlotinib failed to maintain a water bridge with Thr766{d}.", "negation"),
        ("Erlotinib failedtomaintain a water bridge with Thr766{d}.", "negation"),
        ("Erlotinib does not preserve a water bridge with Thr766{d}.", "negation"),
        ("Erlotinib could not sustain a water bridge with Thr766{d}.", "negation"),
        ("Erlotinib kept no water bridge with Thr766{d}.", "negation"),
        ("Erlotinib keptno water bridge with Thr766{d}.", "negation"),
        ("Erlotinib retained no water bridge with Thr766{d}.", "negation"),
        ("Erlotinib retainednowater bridge with Thr766{d}.", "negation"),
        ("No water bridge between erlotinib and Thr766 was maintained{d}.", "negation"),
        ("Nowater bridge between erlotinib and Thr766 was maintained{d}.", "negation"),
        ("The water bridge between erlotinib and Thr766 is absent{d}.", "negation"),
        ("A water bridge with Thr766 was not retained by erlotinib{d}.", "negation"),
        ("A water bridge with Thr766 was notmaintained by erlotinib{d}.", "negation"),
        ("Thr766 did not retain a water bridge with erlotinib{d}.", "negation"),
        ("Thr766 failed to maintain a water bridge with erlotinib{d}.", "negation"),
        ("Thr766 preserved no water bridge with erlotinib{d}.", "negation"),
        # Prior / other structure / external attribution / foreign ligand
        ("In a prior structure, erlotinib retained a water bridge with Thr766{d}.", "other"),
        ("As previously reported, erlotinib maintained a water bridge with Thr766{d}.", "other"),
        ("In another complex, erlotinib preserved a water bridge with Thr766{d}.", "other"),
        ("In the T790M mutant, erlotinib sustained a water bridge with Thr766{d}.", "other"),
        ("In the apo form, Thr766 kept a water bridge with erlotinib{d}.", "other"),
        ("Stamos et al. (2002) reported that erlotinib retained a water bridge with Thr766{d}.", "other"),
        ("Gefitinib retained a water bridge with Thr766{d}.", "claim"),
        ("In PDB 7DF4, erlotinib maintained a water bridge with Thr766{d}.", "claim"),
    ],
)
def test_water_bridge_negated_and_other_structure_controls_both_orders(
    egfr: StudioEngine, template: str, expected_class: str, d: str,
):
    text = template.format(d=d)
    card = _claim(egfr, text)
    assert card["sentence_class"] == expected_class, (text, card["class_evidence"])
    assert card["verdict"] == "not_checked", (text, card["verdict_reason"])
    assert not card["matched_contacts"] and card["distance_check"] is None and card["scope_check"] is None
    if expected_class != "claim":
        assert not card["claimed_distances"] and not card["claimed_uncertainties"]
    for span in card["inline_spans"]:
        assert text[span["start"]:span["end"]] == span["raw"] == span["residue_key"]


@pytest.mark.parametrize(
    "text",
    [
        "Erlotinib is retained in the pocket, and Thr766 forms a water bridge at 2.78 Å.",
        "Erlotinib is maintained in the pocket where Met769 forms a hydrogen bond at 2.70 Å.",
        "Erlotinib is preserved in the binding site, whereas Met769 forms a hydrogen bond at 2.70 Å.",
        "Erlotinib is kept in the cleft while Thr766 forms a water bridge at 2.78 Å.",
        "Erlotinib retained a planar conformation where Met769 forms a hydrogen bond at 2.70 Å.",
        "Erlotinib maintained its orientation in the pocket where Thr766 forms a water bridge at 2.78 Å.",
        "Erlotinib kept a buried conformation in which Met769 forms a hydrogen bond at 2.70 Å.",
        "Erlotinib preserved its binding pose that allows Met769 to form a hydrogen bond at 2.70 Å.",
        "Erlotinib sustained a planar conformation as Met769 forms a hydrogen bond at 2.70 Å.",
        "Erlotinib retained a rigid pose enabling Met769 to form a hydrogen bond at 2.70 Å.",
        "Erlotinib shows a planar conformation where Met769 forms a hydrogen bond at 2.70 Å.",
        "Erlotinib retained a planar conformation to allow Met769 to form a hydrogen bond at 2.70 Å.",
        "Erlotinib retained a planar conformation with Met769 forming a hydrogen bond at 2.70 Å.",
        "The erlotinib bound state retains a water bridge with Thr766 at 2.78 Å.",
        "The ligand bound complex maintains a hydrogen bond with Met769 at 2.70 Å.",
        "The inhibitor bound form preserves a water bridge with Thr766 at 2.78 Å.",
        "The erlotinib bound enzyme retains a water bridge with Thr766 at 2.78 Å.",
        "The erlotinib bound pocket retains a water bridge with Thr766 at 2.78 Å.",
        "The erlotinib bound active site retains a water bridge with Thr766 at 2.78 Å.",
        "Erlotinib retained a bound conformation with Met769 forming a hydrogen bond at 2.70 Å.",
        "Erlotinib maintained a bound pose with Thr766 forming a water bridge at 2.78 Å.",
        "Erlotinib kept a stably bound geometry with Thr766 maintaining a water bridge at 2.78 Å.",
        "Erlotinib retained a hydrogen-bonding orientation with Met769 forming a hydrogen bond at 2.70 Å.",
        "Met769 forms a hydrogen bond (2.70 Å) although erlotinib retains a planar conformation.",
        "Met769 forms a hydrogen bond although erlotinib retains a planar conformation.",
        "Thr766 forms a water bridge (2.78 Å) although erlotinib maintains a planar pose.",
        "Met769 forms a hydrogen bond (2.70 Å) after erlotinib retains its planar pose.",
        "Met769 forms a hydrogen bond (2.70 Å) before erlotinib retains its planar pose.",
        "Met769 forms a hydrogen bond (2.70 Å) despite erlotinib retaining a planar pose.",
        "Met769 forms a hydrogen bond (2.70 Å) near which erlotinib retains a planar pose.",
    ],
)
def test_water_bridge_non_contact_ligand_clauses_do_not_fabricate_partner(egfr: StudioEngine, text: str):
    card = _claim(egfr, text)
    assert card["verdict"] in ("partial", "not_checked"), (text, card["verdict_reason"])
    assert not card["matched_contacts"] and card["distance_check"] is None
    for span in card["inline_spans"]:
        assert text[span["start"]:span["end"]] == span["raw"] == span["residue_key"]


@pytest.mark.parametrize(
    ("text", "expected_kind", "residue"),
    [
        ("Erlotinib is bound in the pocket and retained a water bridge with Thr766 at 2.78 Å.", "WaterBridge", "Thr766"),
        ("Erlotinib binds the kinase and retains a water bridge with Thr766 at 2.78 Å.", "WaterBridge", "Thr766"),
        ("Erlotinib bound the kinase and retained a water bridge with Thr766 at 2.78 Å.", "WaterBridge", "Thr766"),
        ("Erlotinib retained a water bridge with gatekeeper Thr766 at 2.78 Å.", "WaterBridge", "Thr766"),
        ("Erlotinib retains a water bridge with EGFR Thr766 at 2.78 Å.", "WaterBridge", "Thr766"),
        ("Erlotinib retains a water bridge with human Thr766 at 2.78 Å.", "WaterBridge", "Thr766"),
        ("Erlotinib forms a hydrogen bond with EGFR Met769 at 2.70 Å.", "HBond", "Met769"),
        ("Erlotinib forms a hydrogen bond with the kinase domain residue Met769 at 2.70 Å.", "HBond", "Met769"),
        ("Erlotinib forms a hydrogen bond as an acceptor with Met769 at 2.70 Å.", "HBond", "Met769"),
        ("Erlotinib retains a water bridge as a donor with Thr766 at 2.78 Å.", "WaterBridge", "Thr766"),
        ("Erlotinibhasretained a water bridge with Thr766 at 2.78 Å.", "WaterBridge", "Thr766"),
        ("Erlotinibismaintaining a water bridge with Thr766 at 2.78 Å.", "WaterBridge", "Thr766"),
        ("AwaterbridgewithThr766hasbeenretainedbyerlotinib at 2.78 Å.", "WaterBridge", "Thr766"),
    ],
)
def test_water_bridge_shared_passive_state_and_glued_compound_tenses(
    egfr: StudioEngine, text: str, expected_kind: str, residue: str,
):
    card = _claim(egfr, text)
    assert card["verdict"] == "confirmed" and card["claimed_kinds"] == [expected_kind]
    assert card["matched_contacts"] and card["matched_contacts"][0]["kind"] == expected_kind
    (span,) = card["inline_spans"]
    assert text[span["start"]:span["end"]] == span["raw"] == span["residue_key"] == residue


@pytest.mark.parametrize("verb", ["retained", "maintained", "preserved", "sustained", "kept", "formed", "established"])
def test_water_bridge_residue_pair_both_orders(tmp_path: Path, verb: str):
    eng = StudioEngine(cache_dir=tmp_path)
    eng.open_structure(str(BENCH / "5O45.cif"))
    for text, expected in (
        (f"Trp10 {verb} a water bridge with Arg113 at 2.85 Å.", "confirmed"),
        (f"Arg113 {verb} a water bridge with Trp10 at 2.85 Å.", "confirmed"),
        (f"Trp10 {verb} a water-mediated hydrogen bond with Arg113 at 3.95 Å.", "distance_mismatch"),
        (f"Arg113 {verb} a water-mediated hydrogen bond with Trp10 at 3.95 Å.", "distance_mismatch"),
        (f"Trp10{verb} a waterbridge withArg113 at 2.85 Å.", "confirmed"),
    ):
        card = _claim(eng, text)
        assert card["verdict"] == expected and card["claimed_kinds"] == ["WaterBridge"]
        assert card["matched_contacts"] and card["matched_contacts"][0]["kind"] == "WaterBridge"
        for span in card["inline_spans"]:
            assert text[span["start"]:span["end"]] == span["raw"] == span["residue_key"]


@pytest.mark.parametrize("verb", ["retained", "maintained", "preserved", "sustained", "kept", "mediated", "shared", "bridged"])
def test_water_subject_invariants_preserved_for_stability_verbs(egfr: StudioEngine, ace2: StudioEngine, verb: str):
    """Water-as-subject, passive water-agent, and water-as-object guards remain intact across stability/bridging verbs."""
    for text in (
        f"Erlotinib and Met769 {verb} hydrogen bonds with the same water molecule at 2.7 Å.",
        f"A water molecule {verb} a hydrogen bond with erlotinib and Met769 at 2.7 Å.",
        f"A water molecule {verb} a hydrogen bond between erlotinib and Met769 at 2.7 Å.",
        f"A hydrogen bond between erlotinib and Met769 was {verb} by a water molecule at 2.7 Å.",
        f"A hydrogen bond with Met769 and erlotinib was {verb} by a water molecule at 2.7 Å.",
        f"A water molecule bound to erlotinib {verb} a hydrogen bond with Met769 at 2.7 Å.",
    ):
        card = _claim(egfr, text)
        assert card["verdict"] in ("not_checked", "partial"), (text, card["verdict_reason"])
        assert not card["matched_contacts"] and card["distance_check"] is None
    if verb in ("retained", "maintained", "preserved", "sustained", "kept"):
        direct = _claim(egfr, f"Erlotinib and Met769 {verb} a direct hydrogen bond (2.7 Å) with a nearby water molecule (W1) present.")
        assert direct["verdict"] == "confirmed" and direct["matched_contacts"][0]["kind"] == "HBond"
    for text in (
        f"The water molecule between Asn487 and Tyr83 {verb} a hydrogen bond at 2.8 Å.",
        f"Asn487 and Tyr83 {verb} hydrogen bonds with the same water molecule at 2.8 Å.",
        f"A hydrogen bond between Asn487 and Tyr83 was {verb} by a water molecule at 2.8 Å.",
        f"A water molecule {verb} a contact between Lys417 and Asp30 at 2.9 Å.",
        f"A water molecule {verb} a salt bridge between Lys417 and Asp30 at 2.9 Å.",
    ):
        card = _claim(ace2, text)
        assert card["verdict"] == "not_checked" and not card["matched_contacts"] and card["distance_check"] is None


@pytest.mark.parametrize(("distance", "expected"), _CONTACT_TIERS)
@pytest.mark.parametrize(
    "template",
    [
        "Met769 forms a direct hydrogen bond with erlotinib{d}, with water absent from the adjacent cavity.",
        "Met769 forms a direct hydrogen bond with erlotinib{d}, with water missing from the neighboring pocket.",
        "Met769 forms a direct hydrogen bond with erlotinib{d}, while water is absent from the adjacent cavity.",
        "Met769 forms a direct hydrogen bond with erlotinib{d}, while ordered water is absent in the adjacent cavity.",
        "Met769 forms a direct hydrogen bond with erlotinib{d}, whereas crystallographic water is missing from the nearby channel.",
        "Met769 forms a direct hydrogen bond with erlotinib{d}, despite water being absent from the adjacent cavity.",
        "Met769 forms a direct hydrogen bond with erlotinib{d}, despite water being missing from the adjacent cleft.",
        "Met769 forms a direct hydrogen bond with erlotinib{d}, although water is missing from the neighbouring groove.",
        "Met769 forms a direct hydrogen bond with erlotinib{d} although water is absent from the adjacent region.",
        "Met769 forms a direct hydrogen bond with erlotinib{d} despite water being absent from the adjacent cavity.",
        "Met769 forms a direct hydrogen bond with erlotinib{d} (water absent from the adjacent cavity).",
        "Met769 forms a direct hydrogen bond with erlotinib{d} (with water missing from the nearby pocket).",
        "Met769 forms a direct hydrogen bond with erlotinib{d} (ordered water is absent in the adjacent cavity).",
        "Met769 forms a direct hydrogen bond with erlotinib{d}; water is absent from the adjacent cavity.",
        "Met769 forms a direct hydrogen bond with erlotinib{d}, and water is absent from the adjacent cavity.",
        "Met769 forms a direct hydrogen bond with erlotinib{d}, despite the absence of water in the adjacent cavity.",
        "Met769 forms a direct hydrogen bond with erlotinib{d}, with no water in the adjacent cavity.",
        "Met769 forms a direct hydrogen bond with erlotinib{d}, without water in the adjacent cavity.",
        "Met769 forms a direct hydrogen bond with erlotinib{d}, while the adjacent cavity is devoid of water.",
        "With water absent from the adjacent cavity, Met769 forms a direct hydrogen bond with erlotinib{d}.",
        "Although water is absent from the adjacent cavity, Met769 forms a direct hydrogen bond with erlotinib{d}.",
        "Despite water being missing from the neighboring pocket, Met769 forms a direct hydrogen bond with erlotinib{d}.",
        "While ordered water is absent in the adjacent cavity, Met769 forms a direct hydrogen bond with erlotinib{d}.",
        "Water is absent from the adjacent cavity, and Met769 forms a direct hydrogen bond with erlotinib{d}.",
        "Erlotinib forms a direct hydrogen bond with Met769{d}, with water absent from the adjacent cavity.",
        "Met769 and erlotinib form a direct hydrogen bond{d}, with water absent from the adjacent cavity.",
        "Met769 and erlotinib form a direct hydrogen bond{d} with water missing from the neighboring pocket.",
        "Met769 forms a direct hydrogen bond with erlotinib via O1{d}, with water absent from the adjacent cavity.",
    ],
)
def test_adjacent_cavity_water_absence_preserves_direct_hbond_and_mismatches(
    egfr: StudioEngine, template: str, distance: str, expected: str,
):
    text = template.format(d=distance)
    card = _claim(egfr, text)
    assert card["sentence_class"] == "claim", (text, card["class_evidence"])
    assert card["verdict"] == expected, (text, card["verdict_reason"])
    assert card["claimed_kinds"] == ["HBond"]
    assert card["matched_contacts"] and card["matched_contacts"][0]["kind"] == "HBond"
    assert card["matched_contacts"][0]["distance"] == 2.7
    (span,) = card["inline_spans"]
    assert text[span["start"]:span["end"]] == span["raw"] == span["residue_key"] == "Met769"
    if expected == "confirmed":
        assert card["claimed_distances"] == [2.7]
        assert card["distance_check"]["measured_a"] == 2.7 and card["distance_check"]["within_tolerance"] is True
    elif expected == "distance_mismatch":
        assert card["claimed_distances"] == [3.8]
        assert card["distance_check"]["claimed_a"] == 3.8 and card["distance_check"]["measured_a"] == 2.7
        assert card["distance_check"]["within_tolerance"] is False
    elif expected == "confirmed_kind_only":
        assert card["claimed_distances"] == [] and card["distance_check"] is None


def test_adjacent_cavity_water_absence_preserves_salt_bridge_hydrophobic_and_pi_stacking(
    egfr: StudioEngine, ace2: StudioEngine,
):
    # Salt bridge on 6M0J (Lys417–Asp30 at 2.90 Å)
    for text, expected, dists in (
        ("Lys417 forms a direct salt bridge with Asp30 at 2.90 Å, with water absent from the adjacent cavity.", "confirmed", [2.9]),
        ("Lys417 forms a direct salt bridge with Asp30 at 3.90 Å, with water missing from the neighboring pocket.", "distance_mismatch", [3.9]),
        ("Lys417 forms a salt bridge with Asp30, while ordered water is absent in the adjacent cavity.", "confirmed_kind_only", []),
        ("Lys417 and Asp30 form a direct salt bridge (2.90 Å) with water absent from the adjacent cavity.", "confirmed", [2.9]),
    ):
        card = _claim(ace2, text)
        assert card["sentence_class"] == "claim" and card["verdict"] == expected, (text, card["verdict_reason"])
        assert card["claimed_distances"] == dists and card["claimed_kinds"] == ["SaltBridge"]
        assert [text[s["start"]:s["end"]] for s in card["inline_spans"]] == ["Lys417", "Asp30"]

    # Hydrophobic contacts on 1M17 (Leu764–erlotinib 3.43 Å) and 6M0J (Phe486–Met82 3.58 Å)
    for engine, text, expected, dists, keys in (
        (egfr, "Leu764 forms a hydrophobic contact with erlotinib at 3.43 Å, with water absent from the adjacent cavity.", "confirmed", [3.43], ["Leu764"]),
        (egfr, "Leu764 forms a hydrophobic contact with erlotinib at 4.60 Å, with water missing from the adjacent cavity.", "distance_mismatch", [4.6], ["Leu764"]),
        (ace2, "Phe486 forms a hydrophobic contact with Met82 at 3.58 Å, while ordered water is absent in the adjacent cavity.", "confirmed", [3.58], ["Phe486", "Met82"]),
    ):
        card = _claim(engine, text)
        assert card["sentence_class"] == "claim" and card["verdict"] == expected, (text, card["verdict_reason"])
        assert card["claimed_distances"] == dists and card["claimed_kinds"] == ["Hydrophobic"]
        assert [text[s["start"]:s["end"]] for s in card["inline_spans"]] == keys

    # π–π stacking classification & quantity extraction preserve exact offsets
    pi_text = "Phe486 forms π-π stacking with Tyr83 at 3.70 Å, with water absent from the adjacent cavity."
    entities = [Entity(0, 6, "Phe486"), Entity(31, 36, "Tyr83")]
    (pi_sent,) = segment_pages([pi_text])
    cls = classify_sentence(pi_sent, entities)
    ex = extract_quantities(pi_text, entities)
    assert cls.kind == "claim"
    assert [m.value_a for m in ex.measurements] == [3.7]
    assert pi_text[ex.measurements[0].start : ex.measurements[0].end] == "3.70 Å"


@pytest.mark.parametrize(
    ("text", "expected_class"),
    [
        # Direct contact itself negated (must never be exempted even if adjacent cavity is mentioned)
        ("The direct hydrogen bond between Met769 and erlotinib is absent.", "negation"),
        ("The direct hydrogen bond between Met769 and erlotinib is missing.", "negation"),
        ("The direct hydrogen bond between Met769 and erlotinib is absent in the adjacent cavity.", "negation"),
        ("The direct hydrogen bond between Met769 and erlotinib is missing from the adjacent cavity.", "negation"),
        ("The direct hydrogen bond between Met769 and erlotinib ismissing at 2.70 Å.", "negation"),
        ("The contact between Met769 and erlotinib is absent at 2.70 Å.", "negation"),
        ("Met769 forms no hydrogen bond with erlotinib at 2.70 Å.", "negation"),
        ("Met769 lacks a hydrogen bond with erlotinib at 2.70 Å.", "negation"),
        # Water-bridge / bridging-water / interfacial-water negations (zero false confirmations)
        ("The water bridge between Thr766 and erlotinib is absent at 2.78 Å.", "negation"),
        ("The water bridge between Thr766 and erlotinib is missing at 2.78 Å.", "negation"),
        ("The water bridge between Thr766 and erlotinib is absent in the adjacent cavity.", "negation"),
        ("The waterbridge between Thr766 and erlotinib ismissing from the adjacent cavity.", "negation"),
        ("A water-mediated hydrogen bond between Thr766 and erlotinib is absent at 2.78 Å.", "negation"),
        ("A water-mediated hydrogen bond between Thr766 and erlotinib is missing from the adjacent cavity.", "negation"),
        ("The bridging water between Thr766 and erlotinib is absent at 2.78 Å.", "negation"),
        ("The bridging water between Thr766 and erlotinib is missing from the adjacent cavity.", "negation"),
        ("No bridging water connects Thr766 and erlotinib in the adjacent cavity.", "negation"),
        ("Water mediating the contact between Thr766 and erlotinib is absent at 2.78 Å.", "negation"),
        ("Water mediating the contact between Thr766 and erlotinib is missing from the adjacent cavity.", "negation"),
        ("The interfacial water between Thr766 and erlotinib is absent at 2.78 Å.", "negation"),
        ("The interfacial water between Thr766 and erlotinib is missing from the adjacent cavity at 2.78 Å.", "negation"),
        # WaterBridge claim accompanied by adjacent-water-absent aside must still be rejected
        ("Thr766 forms a water bridge with erlotinib at 2.78 Å, with water absent from the adjacent cavity.", "negation"),
        ("Thr766 forms a water-mediated hydrogen bond with erlotinib at 2.78 Å, with water absent from the adjacent cavity.", "negation"),
        ("Thr766 forms a water-mediated hydrogen bond with erlotinib at 2.78 Å, while ordered water is missing from the neighboring pocket.", "negation"),
        ("Thr766 forms a water-mediated hydrogen bond with erlotinib at 2.78 Å, withwaterabsentfromtheadjacentcavity.", "negation"),
        ("Thr766 forms a hydrogen bond via water with erlotinib at 2.78 Å, with water absent from the adjacent cavity.", "negation"),
        # Non-adjacent cavity, bare water absence, interfacial/bridging modifiers, or structural syntax traps
        ("Met769 forms a direct hydrogen bond with erlotinib at 2.70 Å, with water absent.", "negation"),
        ("Met769 forms a direct hydrogen bond with erlotinib at 2.70 Å, with water absent from the binding pocket.", "negation"),
        ("Met769 forms a direct hydrogen bond with erlotinib at 2.70 Å, with water missing from the active site.", "negation"),
        ("Met769 forms a direct hydrogen bond with erlotinib at 2.70 Å, with interfacial water absent from the adjacent cavity.", "negation"),
        ("Met769 forms a direct hydrogen bond with erlotinib at 2.70 Å, with bridging water missing from the adjacent cavity.", "negation"),
        ("Met769 forms a direct hydrogen bond with erlotinib at 2.70 Å, withwaterabsent from the binding pocket.", "negation"),
        ("Met769 forms a direct hydrogen bond with erlotinib at 2.70 Å, withorderedwaterabsent from the binding pocket.", "negation"),
        ("The hydrogen bond with water is absent from the adjacent cavity between Met769 and erlotinib at 2.70 Å.", "negation"),
        ("The hydrogen bond between Met769, erlotinib, and water is absent from the adjacent cavity at 2.70 Å.", "negation"),
        # Compound-subject negations with decimals, participial/prepositional noun phrases, or singular-water plural-verb agreement
        ("The hydrogen bond between Met769 and erlotinib (2.70 Å), and water are absent from the adjacent cavity.", "negation"),
        ("The hydrogen bond between Met769 and erlotinib at 2.70 Å, and water are absent from the adjacent cavity.", "negation"),
        ("The hydrogen bond linking Met769 and erlotinib (2.70 Å), and water are absent from the adjacent cavity.", "negation"),
        ("The direct hydrogen bond involving Met769 and erlotinib, and water are absent from the adjacent cavity.", "negation"),
        ("The hydrogen bond connecting Met769 and erlotinib, and water are absent from the adjacent cavity.", "negation"),
        ("The hydrogen bond formed by Met769 and erlotinib (2.70 Å), and water are absent from the adjacent cavity.", "negation"),
        ("The hydrogen bond of Met769 with erlotinib (2.70 Å), and water are absent from the adjacent cavity.", "negation"),
        ("The hydrogen bond between Met769 and erlotinib (2.70 Å), and ordered waters are absent from the adjacent cavity.", "negation"),
        ("The direct contact of Met769 with erlotinib (2.70 Å), and ordered waters are absent from the adjacent cavity.", "negation"),
        ("The direct hydrogen bond that Met769 forms with erlotinib (2.70 Å), and ordered waters are absent from the adjacent cavity.", "negation"),
        ("The hydrogen bond between Met769 and erlotinib (2.70 Å), andwaterareabsentfromtheadjacentcavity.", "negation"),
        ("The hydrogen bond linking Met769 and erlotinib (2.70 Å), andwaterareabsentfromtheadjacentcavity.", "negation"),
        ("Met769 forms a direct hydrogen bond with erlotinib at 2.70 Å, andwaterisabsentfromthebindingpocket.", "negation"),
        # Solvent-mediated, multi-water/network/buried/catalytic/trapped water, named water ID, and glued passive water-bridge claims
        ("Met769 forms a solvent-mediated hydrogen bond with erlotinib at 2.70 Å, with water absent from the adjacent cavity.", "negation"),
        ("Met769 forms a solvent-bridged hydrogen bond with erlotinib at 2.70 Å, with water absent from the adjacent cavity.", "negation"),
        ("Met769 forms a hydrogen bond with erlotinib bridged by a nearby water molecule at 2.70 Å, with water absent from the adjacent cavity.", "negation"),
        ("Met769 forms a hydrogen bond with erlotinib via an intervening water molecule at 2.70 Å, with water absent from the adjacent cavity.", "negation"),
        ("Met769 forms a hydrogen bond with erlotinib bridged by two water molecules at 2.70 Å, with water absent from the adjacent cavity.", "negation"),
        ("Met769 forms a hydrogen bond with erlotinib mediated by 2 water molecules at 2.70 Å, with water absent from the adjacent cavity.", "negation"),
        ("Met769 forms a hydrogen bond with erlotinib via a network of water molecules at 2.70 Å, with water absent from the adjacent cavity.", "negation"),
        ("Met769 forms a hydrogen bond with erlotinib through a chain of water molecules at 2.70 Å, with water absent from the adjacent cavity.", "negation"),
        ("Met769 forms a hydrogen bond with erlotinib via a buried water molecule at 2.70 Å, with water absent from the adjacent cavity.", "negation"),
        ("Met769 forms a hydrogen bond with erlotinib bridged by a catalytic water at 2.70 Å, with water absent from the adjacent cavity.", "negation"),
        ("Met769 forms a hydrogen bond with erlotinib mediated by a trapped water molecule at 2.70 Å, with water absent from the adjacent cavity.", "negation"),
        ("Met769 forms a hydrogen bond with erlotinib bridged by a tightly bound water molecule at 2.70 Å, with water absent from the adjacent cavity.", "negation"),
        ("Met769 forms a hydrogen bond with erlotinib via HOH43 at 2.70 Å, with water absent from the adjacent cavity.", "negation"),
        ("Met769 forms a hydrogen bond with erlotinib via OW1 at 2.70 Å, with water absent from the adjacent cavity.", "negation"),
        ("Met769 forms a hydrogen bond with erlotinib mediated by W101 at 2.70 Å, with water absent from the adjacent cavity.", "negation"),
        ("Met769 forms a hydrogen bond with erlotinib that ismediatedbywater at 2.70 Å, withwaterabsentfromtheadjacentcavity.", "negation"),
        # Symmetric PDF-glued double-lead, no-water, absence-of, devoid-of, lack-of, named-water-ID, and article-less binding/active negations
        ("Met769 forms a direct hydrogen bond with erlotinib at 2.70 Å, withthewaterabsentfromthebindingpocket.", "negation"),
        ("Met769 forms a direct hydrogen bond with erlotinib at 2.70 Å, whilethewaterisabsentfromthebindingpocket.", "negation"),
        ("Met769 forms a direct hydrogen bond with erlotinib at 2.70 Å, whilethebridgingwaterismissingfromtheneighboringpocket.", "negation"),
        ("Met769 forms a direct hydrogen bond with erlotinib at 2.70 Å, whiletheinterfacialwaterisabsentfromtheadjacentcavity.", "negation"),
        ("Met769 forms a direct hydrogen bond with erlotinib at 2.70 Å, whilethestructuralwaterismissingfromtheadjacentcavity.", "negation"),
        ("Met769 forms a direct hydrogen bond with erlotinib at 2.70 Å, whilethehydrogenbondisabsent.", "negation"),
        ("Met769 forms a direct hydrogen bond with erlotinib at 2.70 Å, withnowaterinthebindingpocket.", "negation"),
        ("Met769 forms a direct hydrogen bond with erlotinib at 2.70 Å, withnowaterpresentintheactivesite.", "negation"),
        ("Met769 forms a direct hydrogen bond with erlotinib at 2.70 Å, withnowatermoleculesinthebindingpocket.", "negation"),
        ("Met769 forms a direct hydrogen bond with erlotinib at 2.70 Å, withnowatersinthebindingpocket.", "negation"),
        ("Met769 forms a direct hydrogen bond with erlotinib at 2.70 Å, withnosolventinthebindingpocket.", "negation"),
        ("Met769 forms a direct hydrogen bond with erlotinib at 2.70 Å, whilethereisnowatermoleculeinthebindingpocket.", "negation"),
        ("Met769 forms a direct hydrogen bond with erlotinib at 2.70 Å, whiletherearenowatersinthebindingpocket.", "negation"),
        ("Met769 forms a direct hydrogen bond with erlotinib at 2.70 Å, despitetheabsenceofwaterinthebindingpocket.", "negation"),
        ("Met769 forms a direct hydrogen bond with erlotinib at 2.70 Å, despitethelackofwaterinthebindingpocket.", "negation"),
        ("Met769 forms a direct hydrogen bond with erlotinib at 2.70 Å, withalackofwaterinthebindingpocket.", "negation"),
        ("Met769 forms a direct hydrogen bond with erlotinib at 2.70 Å, whilethebindingpocketisdevoidofwater.", "negation"),
        ("Met769 forms a direct hydrogen bond with erlotinib at 2.70 Å, whilethebindingpocketlacksorderedwater.", "negation"),
        ("Met769 forms a direct hydrogen bond with erlotinib at 2.70 Å, whilethebindingpocketlacksanywater.", "negation"),
        ("Met769 forms a direct hydrogen bond with erlotinib at 2.70 Å, while HOH43isabsentfromtheadjacentcavity.", "negation"),
        ("Met769 forms a direct hydrogen bond with erlotinib at 2.70 Å, while W101ismissingfromtheadjacentcavity.", "negation"),
        ("Met769 forms a direct hydrogen bond with erlotinib at 2.70 Å, withwaterabsentfrombindingpocket.", "negation"),
        # Compound true negation or other-structure/hedging cues must still win
        ("Met769 does not form a hydrogen bond with erlotinib at 2.70 Å, with water absent from the adjacent cavity.", "negation"),
        ("Met769 fails to form a hydrogen bond with erlotinib at 2.70 Å, with water missing from the neighboring pocket.", "negation"),
        ("Met769 forms no hydrogen bond with erlotinib at 2.70 Å, with water absent from the adjacent cavity.", "negation"),
        ("In the T790M mutant, Met769 forms a direct hydrogen bond with erlotinib at 2.70 Å, with water absent from the adjacent cavity.", "other"),
        ("In the apo structure, Met769 forms a direct hydrogen bond with erlotinib at 2.70 Å, with water absent from the adjacent cavity.", "other"),
        ("As previously reported, Met769 forms a direct hydrogen bond with erlotinib at 2.70 Å, with water absent from the adjacent cavity.", "other"),
        ("Met769 may form a direct hydrogen bond with erlotinib at 2.70 Å, with water absent from the adjacent cavity.", "other"),
        ("Met769 forms a direct hydrogen bond with erlotinib only with water absent from the adjacent cavity.", "other"),
        ("Met769 forms a direct hydrogen bond with erlotinib at 2.70 Å, while water is absent from the adjacent cavity in the T790M mutant.", "other"),
    ],
)
def test_adjacent_water_absence_never_exempts_true_negation_water_bridge_or_other_scope(
    egfr: StudioEngine, text: str, expected_class: str,
):
    card = _claim(egfr, text)
    assert card["sentence_class"] == expected_class, (text, card["class_evidence"])
    assert card["verdict"] == "not_checked", (text, card["verdict_reason"])
    assert not card["matched_contacts"] and card["distance_check"] is None and card["scope_check"] is None
    assert not card["claimed_distances"] and not card["claimed_uncertainties"]
    for span in card["inline_spans"]:
        assert text[span["start"]:span["end"]] == span["raw"] == span["residue_key"]


def test_copy_agrees_ignores_ligand_seq_id_collision(egfr: StudioEngine):
    """When judging a ligand contact mismatch, _copy_agrees must check only the non-ligand endpoint."""
    from types import SimpleNamespace

    from figmol.science.paper_claims import Measurement
    from figmol.science.paper_companion import _ClaimJudge

    # Synthetic contact where the ligand's own auth_seq_id collides with Thr766 (766),
    # while the protein partner is an unrelated residue (Leu718).
    colliding = SimpleNamespace(
        id="wb_fake",
        kind="WaterBridge",
        receptor_chain="B",
        receptor_resname="LEU",
        receptor_auth_seq=718,
        receptor_icode="",
        partner_chain="B",
        partner_resname="AQ4",
        partner_auth_seq=766,
        partner_icode="",
        distance=3.80,
        via_water={"d1": 3.80, "d2": 3.10},
    )
    judge = _ClaimJudge({}, "AQ4", re.compile(r"\berlotinib\b", re.IGNORECASE), SimpleNamespace(contacts=[colliding]), InteractionRuleSpec())  # type: ignore[arg-type]
    assert judge._copy_agrees(("A", 766, ""), None, Measurement(3.8, None, "3.8 Å", "Å", 0, 5), {"WaterBridge"}) is False


def test_misread_warning_decides_nothing(egfr: StudioEngine):
    for written, warned in (("199", False), ("200", False), ("948", True)):
        claim = _claim(egfr, f"{HB} at {written} Å.")
        assert (claim["verdict"], bool(claim["extraction_warnings"])) == ("out_of_scope", warned)


# ---------------------------------------------------------------------------------------------------------------------
# Verdict: contacts without a distance, and the summary
# ---------------------------------------------------------------------------------------------------------------------


@pytest.mark.parametrize(
    ("text", "verdict"),
    [
        ("Lys417 forms a salt bridge with Asp30.", "confirmed_kind_only"),
        ("Thr500 forms a hydrogen bond with Tyr41.", "confirmed_kind_only"),
        ("Phe486 forms hydrophobic contacts with Met82.", "partial"),
        ("Lys417 forms a noncovalent salt bridge with Asp30.", "confirmed_kind_only"),  # not a covalent bond
        ("Lys417 forms π–π stacking with Asp30.", "partial"),
        ("Phe486 forms a cation–π interaction with Met82.", "partial"),  # other π contacts do not stand in for it
        ("Lys417 and Asp30 are conserved.", "context_only"),
        ("Lys417 forms a salt bridge with Asp30 (2.9 Å).", "confirmed"),
        ("Lys417 forms a salt bridge with Asp30 (2.9 Å), and Thr500 forms a hydrogen bond with Tyr41.", "confirmed_kind_only"),  # the weaker half counts
    ],
)
def test_contacts_without_a_distance(ace2: StudioEngine, text: str, verdict: str):
    claim = _claim(ace2, text)
    assert claim["verdict"] == verdict, claim["verdict_reason"]


def test_summary_adds_up(ace2: StudioEngine):
    res = ace2.analyze_paper_text(
        "Lys417 forms a salt bridge with Asp30 (2.9 Å). Thr500 forms a hydrogen bond with Tyr41. Phe486 forms hydrophobic contacts with Met82. Lys417 forms a salt bridge with Asp30 (3.9 Å). "
        "Lys417 forms a salt bridge with Asp30 (7.0 Å). Lys417 forms a salt bridge with Asp30 at 2.9 ± 2.0 Å. Lys417 does not form a salt bridge with Asp30. Lys417 forms a salt bridge with Tyr41. "
        "Lys417 and Asp30 are conserved."
    )
    s = res["summary"]
    fields = ["confirmed_with_distance", "confirmed_kind_only", "partial", "mismatch", "out_of_scope", "confirmed_wide_tolerance", "not_checked", "unverified", "context_only"]
    assert [s[f"claims_{f}"] for f in fields] == [1] * 9
    assert s["claims_total"] == 9 == len(res["claims"])
    assert "claims_confirmed" not in s  # no pooled number that hides the split
    assert s["confirmed_rate"] == {"n": 1, "of": 9, "rate": 0.1111} and s["confirmed_rate_including_kind_only"] == {"n": 2, "of": 9, "rate": 0.2222}


def test_every_card_that_is_counted_is_returned(ace2: StudioEngine):
    res = ace2.analyze_paper_text("Lys417 forms a salt bridge with Asp30. " * 40)
    assert res["summary"]["claims_total"] == len(res["claims"]) == 36 and res["summary"]["claims_beyond_limit"] == 4
    empty = ace2.analyze_paper_text("Nothing about residues here.")["summary"]
    assert empty["claims_total"] == 0 and empty["confirmed_rate"] == {"n": 0, "of": 0, "rate": None}


def test_probable_hydrogen_atom_distance_is_no_accusation(egfr: StudioEngine):
    assert _claim(egfr, f"{HB} at 1.8 Å.")["verdict"] == "not_checked"


# ---------------------------------------------------------------------------------------------------------------------
# What the reader sees
# ---------------------------------------------------------------------------------------------------------------------


@pytest.mark.browser
@pytest.mark.parametrize("legacy", [False, True])
def test_ui_contact_scope_in_both_languages(tmp_path: Path, egfr: StudioEngine, legacy: bool):
    import figmol
    from figmol.adapters.headless_renderer import HeadlessRenderer

    if not (Path(figmol.__file__).parent / "static_ui" / "index.html").exists():
        pytest.skip("static_ui is not built")
    text = " ".join(
        f"Met769 forms a hydrogen bond only with erlotinib{d}." for d in (" at 2.7 Å", "", " at 3.8 Å", " at 2.7 ± 0.7 Å")
    ) + f" {HB} at 2.7 Å."
    cards = egfr.analyze_paper_text(text)["claims"]
    assert len(cards) == 5 and {c["verdict"] for c in cards} == {tier for _, tier in _CONTACT_TIERS}
    clean = StudioEngine(cache_dir=tmp_path)
    clean.open_structure(str(BENCH / "1M17.cif"))
    renderer = HeadlessRenderer(clean)
    try:
        renderer._ensure_started()
        assert renderer._browser is not None
        page = renderer._browser.new_context(viewport={"width": 1600, "height": 1000}).new_page()
        if legacy:
            def remove_new_flag(route: Any) -> None:
                response = route.fetch()
                payload = response.json()
                for claim in payload["claims"]:
                    claim.pop("exclusivity_unchecked", None)
                route.fulfill(response=response, json=payload)

            page.route("**/api/paper/analyze-text*", remove_new_flag)
        page.goto(f"http://127.0.0.1:{renderer._port}/", wait_until="networkidle", timeout=40000)
        page.click("[data-testid=btn-paper-companion]")
        page.fill("[data-testid=paper-paste-textarea]", text)
        page.click("[data-testid=btn-analyze-paper-text]")
        page.wait_for_selector("[data-testid=paper-claim-breakdown]", timeout=20000)
        for language, qualifier in (("zh", "未验证排他性"), ("en", "does not assess exclusivity")):
            if language == "en":
                page.locator('button[title="Switch Chinese / English UI"]').evaluate("button => button.click()")
            for card in cards:
                node = page.get_by_test_id(f"paper-claim-{card['id']}")
                if "only with" in card["sentence"]:
                    assert node.inner_text().count(qualifier) == 1
                    assert node.get_by_test_id("paper-contact-scope").count() == 1
                    assert node.get_by_test_id("paper-contact-scope").is_visible()
                else:
                    assert qualifier not in node.inner_text()
                    assert node.get_by_test_id("paper-contact-scope").count() == 0
    finally:
        renderer.close()


@pytest.mark.browser
def test_ui_scope_reason_precedence(tmp_path: Path):
    import figmol
    from figmol.adapters.headless_renderer import HeadlessRenderer

    if not (Path(figmol.__file__).parent / "static_ui" / "index.html").exists():
        pytest.skip("static_ui is not built")
    engine = StudioEngine(cache_dir=tmp_path)
    engine.open_structure(str(BENCH / "1M17.cif"))
    renderer = HeadlessRenderer(engine)
    text = " ".join(f"Met769 forms a hydrogen bond only with erlotinib{d}." for d, _ in _CONTACT_TIERS)

    def replay(route: Any) -> None:
        response = route.fetch()
        payload = response.json()
        variants = []
        for card in payload["claims"]:
            tag = card["verdict"]
            old = card.copy()
            old.pop("exclusivity_unchecked", None)
            variants.extend([
                dict(old, id=f"old-{tag}"),
                dict(card, id=f"false-{tag}", exclusivity_unchecked=False),
                dict(old, id=f"missing-{tag}", matched_contacts=[]),
                dict(card, id=f"true-{tag}", verdict_reason=None),
                dict(old, id=f"ordinary-{tag}", verdict_reason=None),
            ])
        route.fulfill(response=response, json={**payload, "claims": variants})

    try:
        renderer._ensure_started()
        assert renderer._browser is not None
        page = renderer._browser.new_context(viewport={"width": 1280, "height": 960}).new_page()
        page.route("**/api/paper/analyze-text*", replay)
        page.goto(f"http://127.0.0.1:{renderer._port}/", wait_until="networkidle", timeout=40000)
        page.click("[data-testid=btn-paper-companion]")
        page.fill("[data-testid=paper-paste-textarea]", text)
        page.click("[data-testid=btn-analyze-paper-text]")
        page.wait_for_selector("[data-testid=paper-claim-breakdown]", timeout=20000)
        for lang, scope in (("zh", "未验证排他性"), ("en", "does not assess exclusivity")):
            if lang == "en":
                page.locator('button[title="Switch Chinese / English UI"]').evaluate("button => button.click()")
            for _, tier in _CONTACT_TIERS:
                for mode in ("old", "false", "missing", "true", "ordinary"):
                    node = page.get_by_test_id(f"paper-claim-{mode}-{tier}")
                    shown = node.inner_text()
                    wanted = mode in ("old", "true")
                    assert shown.count(scope) == int(wanted)
                    assert shown.count("未验证排他性") + shown.count("does not assess exclusivity") == int(wanted)
                    assert node.get_by_test_id("paper-contact-scope").count() == int(wanted)
                    if mode in ("false", "missing") and tier == "distance_mismatch":
                        assert "the model shows this contact at another distance" in shown
    finally:
        renderer.close()


@pytest.mark.browser
def test_ui_never_pools_the_confirmed_claims(tmp_path: Path):
    """Render the built UI: split counters, the range number on out_of_scope cards, distinct badges, nothing undefined."""
    import figmol
    from figmol.adapters.headless_renderer import HeadlessRenderer

    if not (Path(figmol.__file__).parent / "static_ui" / "index.html").exists():
        pytest.skip("static_ui is not built")
    text = (
        "Lys417 forms a salt bridge with Asp30 (2.9 Å). Thr500 forms a hydrogen bond with Tyr41. Lys417 forms a salt bridge with Asp30 (7.0 Å). "
        "Lys417 forms a salt bridge with Asp30 (2.9 Å), and Thr500 forms a hydrogen bond with Tyr41."
    )
    lines = [f"BT /F1 10 Tf 1 0 0 1 54 {700 - 16 * i} Tm ({t.strip()}.) Tj ET" for i, t in enumerate(text.replace("Å", "angstrom").split(". "))]
    stream = "\n".join(lines).encode()
    pdf = (
        b"%PDF-1.4\n1 0 obj << /Type /Catalog /Pages 2 0 R >> endobj\n2 0 obj << /Type /Pages /Kids [3 0 R] /Count 1 >> endobj\n"
        b"3 0 obj << /Type /Page /Parent 2 0 R /MediaBox [0 0 612 792] /Contents 4 0 R >> endobj\n4 0 obj << /Length " + str(len(stream)).encode() + b" >>\nstream\n" + stream + b"\nendstream endobj\n%%EOF\n"
    )
    eng = StudioEngine(cache_dir=tmp_path)
    eng.open_structure(str(BENCH / "6M0J.cif"))
    renderer = HeadlessRenderer(eng)
    try:
        renderer._ensure_started()
        assert renderer._browser is not None
        page = renderer._browser.new_context(viewport={"width": 1600, "height": 1000}).new_page()
        errors: list[str] = []
        page.on("pageerror", lambda e: errors.append(str(e)))
        page.goto(f"http://127.0.0.1:{renderer._port}/", wait_until="networkidle", timeout=40000)
        page.click("[data-testid=btn-paper-companion]")
        page.fill("[data-testid=paper-paste-textarea]", text)
        page.click("[data-testid=btn-analyze-paper-text]")
        page.wait_for_selector("[data-testid=paper-claim-breakdown]", timeout=20000)
        pane = page.locator("[data-testid=paper-companion-pane]")
        split = "距离吻合 1 · 仅类型吻合 2 · 共 4 条"
        shown = page.inner_text("body")
        assert shown.count(split) == 2  # notification and heading
        assert "证实率 25% (1/4)；含仅类型吻合 75% (3/4)" in shown
        assert "声称 7 Å 超出本次运行的接触判定上限 4.55 Å，未核对；这是工具的量程限制，不代表论文有误" in shown
        assert "混合句：距离吻合 + 仅类型吻合，按最弱的一部分计数" in shown
        assert not re.search(r"undefined|NaN|\[object|已证实\s*\d|论断确认|条论断获", shown)
        styles = {
            label: pane.locator("span.rounded-full", has_text=label).first.evaluate("n => { const s = getComputedStyle(n); return [s.color, s.backgroundColor, s.borderStyle].join() }")
            for label in ("距离吻合 ·", "仅类型吻合 ·", "超出工具量程 ·")
        }
        assert len(set(styles.values())) == 3, styles
        # The PDF view has its own summary strip
        page.locator("input[type=file][accept*=pdf]").first.set_input_files({"name": "p.pdf", "mimeType": "application/pdf", "buffer": pdf})
        page.wait_for_selector("iframe[title='Paper PDF Viewer']", timeout=20000)
        strip = pane.locator("button", has_text="论断：")
        strip.wait_for(timeout=20000)
        assert split in strip.inner_text() and "undefined" not in pane.inner_text()
        assert errors == []
    finally:
        renderer.close()
