"""A model contact between two residues does not identify the subject of a paper's bond."""

from pathlib import Path

import pytest
from PIL import Image

from figmol.compiler.pdf_exporter import compose_vector_pdf_bytes
from figmol.engine import StudioEngine

BENCH = Path(__file__).resolve().parents[1] / "benchmarks"


@pytest.fixture(scope="module")
def pair(tmp_path_factory: pytest.TempPathFactory) -> StudioEngine:
    engine = StudioEngine(cache_dir=tmp_path_factory.mktemp("water_residue_pair"))
    engine.open_structure(str(BENCH / "6M0J.cif"))
    return engine


def _both_inputs(engine: StudioEngine, sentence: str, left: str, right: str):
    svg = f'<svg width="900" height="200"><text x="10" y="60" font-size="10">The structure was refined. {sentence}</text></svg>'
    pdf = compose_vector_pdf_bytes(Image.new("RGBA", (1, 1)), svg)
    pasted = engine.analyze_paper_text(sentence)
    assert engine.reground_active_paper() == pasted
    paper = engine.analyze_paper_pdf(pdf)
    assert engine.reground_active_paper() == paper
    assert paper["claims"] == pasted["claims"] and paper["summary"] == pasted["summary"]
    (card,) = paper["claims"]
    names = sorted((left, right), key=sentence.index)
    assert card["page"] == 1 and card["sentence"] == sentence and card["residue_keys"] == names
    for span, name in zip(card["inline_spans"], names, strict=True):
        assert sentence[span["start"]:span["end"]] == span["raw"] == span["residue_key"] == name
    return card, paper["summary"], paper["residues"]


def _assert_counts(summary, verdict: str):
    assert summary["claims_mismatch"] == int(verdict == "distance_mismatch")
    assert summary["claims_confirmed_wide_tolerance"] == int(verdict == "confirmed_wide_tolerance")
    for key, counted in [
        ("confirmed_rate", verdict == "confirmed"),
        ("confirmed_rate_including_kind_only", verdict in ("confirmed", "confirmed_kind_only")),
    ]:
        assert summary[key] == {"n": int(counted), "of": 1, "rate": float(counted)}


@pytest.mark.parametrize(("value", "error", "direct_verdict"), [
    (None, None, "confirmed_kind_only"),
    (2.8, None, "confirmed"),
    (3.9, None, "distance_mismatch"),
    (3.4, 0.8, "confirmed_wide_tolerance"),
])
@pytest.mark.parametrize(("phrase", "direct"), [
    ("The water molecule between Asn487 and Tyr83 forms a hydrogen bond", False),
    ("The water molecule between Tyr83 and Asn487 forms a hydrogen bond", False),
    ("A water molecule forms a hydrogen bond with Asn487 and Tyr83", False),
    ("A water molecule forms a hydrogen bond with Tyr83 and Asn487", False),
    ("A water molecule forms a hydrogen bond with both Asn487 and Tyr83", False),
    ("A water molecule located between Asn487 and Tyr83 forms a hydrogen bond", False),
    ("The water molecule (W1), located between Tyr83 and Asn487, formed a hydrogen bond", False),
    ("A water molecule, HOH 43, in the pocket donated hydrogen bonds to Tyr83 and Asn487", False),
    ("A water molecule (WAT27), in turn, maintained a hydrogen bond with both Tyr83 and Asn487", False),
    ("An ordered water molecule (W1) formed a hydrogen bond{quote} with Tyr83 and Asn487", False),
    ("A water molecule formed a hydrogen bond{at} with Asn487 and Tyr83", False),
    ("A water molecule has formed hydrogen bonds with Asn487 and with Tyr83", False),
    ("Between Asn487 and Tyr83, a water molecule (W1) made a hydrogen bond", False),
    ("Between Asn487 and Tyr83, a water molecule (W1) has formed a hydrogen bond", False),
    ("Between Asn487 and Tyr83 a water molecule was forming a hydrogen bond", False),
    ("Between Asn487 and Tyr83, a water molecule, in turn, forms a hydrogen bond", False),
    ("A water molecule formed a hydrogen bond with both residues Asn487 and Tyr83", False),
    ("A water molecule forms hydrogen bonds with the side chains of Asn487 and Tyr83", False),
    ("A water molecule (W1) formed and maintained hydrogen bonds with Asn487 and Tyr83", False),
    ("A water molecule located between residues Asn487 and Tyr83 forms a hydrogen bond", False),
    ("Asn487 forms a hydrogen bond with Tyr83", True),
    ("Tyr83 forms a hydrogen bond with Asn487", True),
    ("In water, Asn487 forms a hydrogen bond with Tyr83", True),
    ("With water also present, Tyr83 and Asn487 maintained a direct hydrogen bond", True),
    ("Asn487 and Tyr83 formed a direct hydrogen bond{quote} with a water molecule (W1) still present", True),
    ("A water molecule stabilized a direct hydrogen bond between Tyr83 and Asn487", True),
    ("A water molecule is nearby and Asn487 forms a hydrogen bond with Tyr83", True),
    ("A water molecule was present between Asn487 and Tyr83, which formed a direct hydrogen bond", True),
    ("A water molecule was observed between Asn487 and Tyr83, which directly hydrogen-bonded to each other", True),
    ("A water molecule was present between Asn487 and Tyr83, which form a direct hydrogen bond", True),
    ("A water molecule was located between Asn487 and Tyr83, which form a direct hydrogen bond", True),
    ("A water molecule was present between Tyr83 and Asn487, which formed a direct hydrogen bond with each other", True),
    ("A water molecule was present between Tyr83 and Asn487, which formed a hydrogen bond with each other", True),
    ("A water molecule forms hydrogen bonds with the residues Asn487 and Tyr83", False),
    ("A water molecule forms hydrogen bonds with the two residues Asn487 and Tyr83", False),
    ("The water molecule located between the residues Tyr83 and Asn487 forms a hydrogen bond", False),
    ("The water molecule located between the two residues Tyr83 and Asn487 forms a hydrogen bond", False),
    ("Between Asn487 and Tyr83, a water molecule (W7) was forming a hydrogen bond", False),
    ("Between Asn487 and Tyr83, a water molecule (W7) has been forming a hydrogen bond", False),
    ("The water molecule between residue Asn487 and residue Tyr83 forms a hydrogen bond", False),
    ("A water molecule forms hydrogen bonds with the side chain of Tyr83 and the side chain of Asn487", False),
    ("A water molecule lies between Asn487 and Tyr83, which hydrogen-bonded to each other", True),
    ("A water molecule sits between Tyr83 and Asn487, which hydrogen-bond directly", True),
    ("A water molecule was situated between Tyr83 and Asn487, which formed a hydrogen bond with one another", True),
    ("A water molecule was located between Asn487 and Tyr83, which each form a direct hydrogen bond with it", False),
    ("A water molecule was present between Asn487 and Tyr83, which formed direct hydrogen bonds with this water", False),
    ("A water molecule was present between Tyr83 and Asn487, which form a direct hydrogen bond with water", False),
    ("The water molecule between Asn487 and Tyr83 formed a direct hydrogen bond", False),
    ("A water molecule formed direct hydrogen bonds with both of the residues Tyr83 and Asn487", False),
    ("Between Tyr83 and Asn487, a water molecule (W7) had been forming a direct hydrogen bond", False),
    ("A water molecule (W7) formed and then maintained hydrogen bonds with both Tyr83 and Asn487", False),
    ("A water molecule was located between Asn487 and Tyr83, which forms a direct hydrogen bond", False),
    ("A water molecule was located between Asn487 and Tyr83, which have formed a direct hydrogen bond", True),
    ("A water molecule was located between Asn487 and Tyr83, which were directly hydrogen-bonded", True),
    ("A water molecule was located between Asn487 and Tyr83, which form a direct hydrogen bond stabilized by water", True),
    ("A water molecule was located between Asn487 and Tyr83, which form a direct hydrogen bond with water also present", True),
    ("A water molecule was present between Asn487 and Tyr83, which together form a direct hydrogen bond", True),
    ("A water molecule was present between Asn487 and Tyr83, which form a direct hydrogen bond{length}", True),
    ("A water molecule was observed between Tyr83 and Asn487, which consistently form a direct hydrogen bond", True),
    ("A water molecule was present between Asn487 and Tyr83, which face each other and form hydrogen bonds with this water", False),
    ("A water molecule was located between Tyr83 and Asn487, which face one another and each form a hydrogen bond with it", False),
    ("A water molecule was present between Tyr83 and Asn487, which hydrogen-bond to each other through this water", False),
    ("Water was observed between Tyr83 and Asn487, which face each other and form a direct hydrogen bond", True),
    ("Water was observed between Tyr83 and Asn487, which face each other and form a direct hydrogen bond with it", False),
    ("Water was observed between Asn487 and Tyr83, which jointly form a direct hydrogen bond{length}", True),
    ("Water was observed between Asn487 and Tyr83, which jointly form a direct hydrogen bond with it{length}", False),
    ("Water was observed between Asn487 and Tyr83, which consistently hydrogen-bond to one another", True),
    ("Water was observed between Asn487 and Tyr83, which consistently hydrogen-bond to one another via this water", False),
    ("Water was observed between Tyr83 and Asn487, which together form a direct hydrogen bond with water nearby", True),
    ("Water was observed between Tyr83 and Asn487, which together form a direct hydrogen bond with this water", False),
    ("Water was observed between Tyr83 and Asn487, which form hydrogen bonds with it and face one another", False),
    ("Water was observed between Tyr83 and Asn487, which face one another and hydrogen-bond to each other", True),
    ("Water was observed between Tyr83 and Asn487, which hydrogen-bond to each other through their side chains", True),
    ("Water was observed between Tyr83 and Asn487, which hydrogen-bond to each other through it", False),
    ("Water was observed between Asn487 and Tyr83, which interact with each other via a direct hydrogen bond", True),
    ("Water was observed between Asn487 and Tyr83, which interact with each other via a hydrogen bond to this water", False),
    ("A water molecule was present between Tyr83 and Asn487, which often form a direct hydrogen bond", True),
    ("A water molecule was present between Tyr83 and Asn487, which approach each other and then form a direct hydrogen bond", True),
    ("A water molecule was present between Tyr83 and Asn487, which face each other and then form a direct hydrogen bond", True),
    ("A water molecule was present between Tyr83 and Asn487, which face each other and then form hydrogen bonds with this water", False),
    ("A water molecule was present between Tyr83 and Asn487, which face each other and form direct hydrogen bonds with the water", False),
    ("A water molecule was present between Tyr83 and Asn487, which hydrogen-bond to each other via their side chains with water also present", True),
    ("A water molecule was present between Tyr83 and Asn487, which hydrogen-bond to each other via this water", False),
    ("Water was observed between Asn487 and Tyr83, which hydrogen-bond to one another through their side chains with water", False),
    ("Water was observed between Asn487 and Tyr83, which directly hydrogen-bond through their side-chain atoms with water nearby", True),
    ("Water was observed between Asn487 and Tyr83, which often form a direct hydrogen bond with it", False),
    ("Water was present between Asn487 and Tyr83, which face one another and later form a direct hydrogen bond", True),
    ("Water was present between Tyr83 and Asn487, which face one another and soon form a direct hydrogen bond", True),
    ("Water was present between Tyr83 and Asn487, which approach each other and thereafter form a direct hydrogen bond", True),
    ("Water was present between Asn487 and Tyr83, which face one another and later form hydrogen bonds with this water", False),
    ("Water was present between Tyr83 and Asn487, which face one another and soon form direct hydrogen bonds with the water", False),
    ("A water molecule was located between Asn487 and Tyr83, which later forms a direct hydrogen bond", False),
    ("Water was observed between Asn487 and Tyr83, which hydrogen-bond to each other via their side-chain oxygen atoms with water also present", True),
    ("Water was observed between Tyr83 and Asn487, which hydrogen-bond to each other through their polar side chains with water nearby", True),
    ("Water was observed between Tyr83 and Asn487, which hydrogen-bond to one another via their polar side-chain hydroxyl groups with water also present", True),
    ("Water was observed between Asn487 and Tyr83, which hydrogen-bond to each other via their backbone carbonyl oxygens with water nearby", True),
    ("Water was observed between Tyr83 and Asn487, which hydrogen-bond to each other via their oxygen atoms with water also present", True),
    ("Water was observed between Asn487 and Tyr83, which hydrogen-bond to each other via its oxygen atom", False),
    ("Water was observed between Asn487 and Tyr83, which hydrogen-bond to each other via the intervening water molecule", False),
    ("Water was observed between Asn487 and Tyr83, which form hydrogen bonds through their polar side chains with the water", False),
    ("Water was observed between Tyr83 and Asn487, which form a direct hydrogen bond via their side-chain oxygen atoms with this water", False),
    ("Water was observed between Tyr83 and Asn487, which hydrogen-bond to each other via their side-chain oxygen atoms with it", False),
    ("Water was observed between Asn487 and Tyr83, which hydrogen-bond to each other via their water-bound side chains with water nearby", False),
    ("Between Tyr83 and Asn487, a water molecule W7 forms a hydrogen bond", False),
    ("A water molecule donates a hydrogen bond to Asn487 and accepts one from Tyr83", False),
    ("A water molecule made a hydrogen bond with Asn487 and another with Tyr83", False),
    ("The complex in water shows a direct hydrogen bond between Asn487 and Tyr83", True),
    ("A water molecule stabilizes Asn487, which forms a hydrogen bond with Tyr83", True),
    ("A water molecule forms a network and a direct hydrogen bond is observed between Asn487 and Tyr83", True),
])
def test_water_subject_and_residue_pair(pair, phrase, direct, value, error, direct_verdict):
    length = f"{value} ± {error} Å" if error else f"{value} Å"
    if "{" not in phrase:
        phrase += "{at}"
    sentence = phrase.format(
        at=f" at {length}" if value else "",
        quote=f" ({length})" if value else "",
        length=f" with a length of {length}" if value else "",
    ) + "."
    _assert_pair(pair, sentence, direct, value, error, direct_verdict)


@pytest.mark.parametrize(("value", "error", "direct_verdict"), [
    (2.8, None, "confirmed"),
    (3.9, None, "distance_mismatch"),
    (3.4, 0.8, "confirmed_wide_tolerance"),
])
@pytest.mark.parametrize(("template", "direct"), [
    ("A water molecule was located between Asn487 and Tyr83, which form a direct hydrogen bond with a measured length of {}", True),
    ("A water molecule was located between Asn487 and Tyr83, which form a direct hydrogen bond with an observed distance of {}", True),
    ("A water molecule was located between Asn487 and Tyr83, which form a direct hydrogen bond with a donor–acceptor distance of {}", True),
    ("A water molecule was present between Tyr83 and Asn487, which face each other and form a direct hydrogen bond with a measured length of {}", True),
    ("Water was observed between Tyr83 and Asn487, which form a direct hydrogen bond with a measured length of {} with water also present", True),
    ("Water was observed between Tyr83 and Asn487, which form a direct hydrogen bond with a measured length of {} with this water", False),
    ("Water was observed between Tyr83 and Asn487, which form a direct hydrogen bond with it with an observed distance of {}", False),
    ("Water was observed between Tyr83 and Asn487, which often form a direct hydrogen bond with the nearby water at an observed distance of {}", False),
    ("Water was observed between Tyr83 and Asn487, which often form a direct hydrogen bond with water also present at an observed distance of {}", True),
    ("A water molecule was present between Tyr83 and Asn487, which face each other and form a direct hydrogen bond with a donor-to-acceptor distance of {}", True),
    ("A water molecule was present between Asn487 and Tyr83, which face each other and form a direct hydrogen bond with a donor to acceptor distance of {}", True),
    ("A water molecule was present between Tyr83 and Asn487, which face each other and form a direct hydrogen bond with a crystallographic length of {}", True),
    ("A water molecule was present between Asn487 and Tyr83, which face each other and form a direct hydrogen bond with an interatomic separation of {}", True),
    ("A water molecule was present between Tyr83 and Asn487, which face each other and form a direct hydrogen bond with an O···O distance of {}", True),
    ("A water molecule was present between Tyr83 and Asn487, which face each other and later hydrogen-bond to each other via their polar side-chain oxygen atoms with a crystallographic donor-to-acceptor distance of {} with water also present", True),
    ("A water molecule was present between Tyr83 and Asn487, which face each other and later hydrogen-bond to each other via their polar side-chain oxygen atoms with a crystallographic donor-to-acceptor distance of {} with this water", False),
    ("A water molecule was present between Tyr83 and Asn487, which face each other and form hydrogen bonds with this water at a measured distance of {}", False),
    ("A water molecule was present between Asn487 and Tyr83, which face each other and form a direct hydrogen bond with a donor-to-acceptor distance of {} with this water", False),
    ("A water molecule was present between Asn487 and Tyr83, which face each other and form a direct hydrogen bond with it at a crystallographic length of {}", False),
    ("A water molecule was present between Tyr83 and Asn487, which face each other and form a direct hydrogen bond with a donor-to-water distance of {}", False),
    ("A water molecule was present between Tyr83 and Asn487, which face each other and form a direct hydrogen bond with a water-to-residue distance of {}", False),
])
def test_measured_length_is_not_a_bond_partner(pair, template, direct, value, error, direct_verdict):
    length = f"{value} ± {error} Å" if error else f"{value} Å"
    _assert_pair(pair, template.format(length) + ".", direct, value, error, direct_verdict)


@pytest.mark.parametrize(("predicate", "sentence_class"), [
    ("do not form a direct hydrogen bond at 2.8 Å", "negation"),
    ("did not form a direct hydrogen bond with a measured length of 3.9 Å", "negation"),
    ("may form a direct hydrogen bond at 2.8 Å", "other"),
    ("might hydrogen-bond via their side chains with water also present at 3.9 Å", "other"),
    ("do not later form a direct hydrogen bond with a crystallographic length of 3.9 Å", "negation"),
    ("may hydrogen-bond to each other through their polar side chains with water nearby at 2.8 Å", "other"),
])
def test_relative_bond_still_requires_an_assertion(pair, predicate, sentence_class):
    text = f"Water was observed between Asn487 and Tyr83, which {predicate}."
    card, summary, _ = _both_inputs(pair, text, "Asn487", "Tyr83")
    assert card["sentence_class"] == sentence_class and card["verdict"] == "not_checked"
    assert not card["matched_contacts"] and card["distance_check"] is None and card["scope_check"] is None
    _assert_counts(summary, "not_checked")


def _assert_pair(pair, sentence, direct, value, error, direct_verdict):
    card, summary, residues = _both_inputs(pair, sentence, "Asn487", "Tyr83")
    assert {(r["key"], r["chain"]) for r in residues} == {("Asn487", "E"), ("Tyr83", "A")}
    assert all(any(c["id"] == "hb_13" for c in r["contacts"]) for r in residues)
    assert card["claimed_kinds"] == ["HBond"]
    assert card["claimed_distances"] == ([value] if value else [])
    assert card["claimed_uncertainties"] == ([error] if value else [])
    expected = direct_verdict if direct else "not_checked"
    assert card["verdict"] == expected
    _assert_counts(summary, expected)
    if direct:
        (contact,) = card["matched_contacts"]
        assert (contact["id"], contact["pair_label"], contact["distance"]) == ("hb_13", "E:Asn487 ↔ A:Tyr83", 2.79)
        if value:
            check = card["distance_check"]
            assert (check["claimed_a"], check["measured_a"], check["water_legs"]) == (value, 2.79, None)
            assert check["delta_a"] == pytest.approx(2.79 - value)
        else:
            assert card["distance_check"] is None
    else:
        assert not card["matched_contacts"] and card["distance_check"] is None and card["scope_check"] is None


@pytest.mark.parametrize("phrase", [
    "The water molecule between Trp10 and Arg113 mediates a water bridge",
    "The water molecule (W1), located between Arg113 and Trp10, forms a water-mediated hydrogen bond",
])
def test_explicit_residue_water_bridge(tmp_path, phrase):
    engine = StudioEngine(cache_dir=tmp_path)
    engine.open_structure(str(BENCH / "5O45.cif"))
    card, summary, _ = _both_inputs(engine, phrase + " at 2.85 Å.", "Arg113", "Trp10")
    assert card["verdict"] == "confirmed" and card["claimed_distances"] == [2.85]
    (contact,) = card["matched_contacts"]
    assert (contact["id"], contact["kind"], contact["pair_label"]) == ("wb_23", "WaterBridge", "B:Trp10 ↔ A:Arg113")
    assert card["distance_check"]["water_legs"] == [2.85, 3.32]
    assert card["distance_check"]["measured_a"] == 2.85
    _assert_counts(summary, "confirmed")
