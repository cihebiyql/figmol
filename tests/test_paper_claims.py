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
]


@pytest.mark.parametrize("distance", ["", " (2.7 Å)", " (5.9 Å)"])
@pytest.mark.parametrize("template", NEGATIONS)
def test_negated_contacts_are_never_confirmed(egfr: StudioEngine, template: str, distance: str):
    claim = _claim(egfr, template.format(distance))
    assert claim["sentence_class"] == "negation", claim["class_evidence"]
    assert claim["verdict"] == "not_checked" and claim["claimed_distances"] == []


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
