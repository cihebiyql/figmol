"""A bond made by water does not measure the residue–ligand contact in 1M17."""

from pathlib import Path
from typing import Any

import pytest
from PIL import Image

from figmol.compiler.pdf_exporter import compose_vector_pdf_bytes
from figmol.engine import StudioEngine


@pytest.fixture(scope="module")
def egfr(tmp_path_factory: pytest.TempPathFactory) -> StudioEngine:
    engine = StudioEngine(cache_dir=tmp_path_factory.mktemp("water_partners"))
    engine.open_structure(str(Path(__file__).resolve().parents[1] / "benchmarks" / "1M17.cif"))
    return engine


def _both_inputs(engine: StudioEngine, sentence: str, *residues: str) -> tuple[dict[str, Any], dict[str, Any]]:
    # Even the shortest unmeasured statement needs a page with at least 60 characters.
    svg = f'<svg width="800" height="400"><text x="12" y="100" font-size="10">The structure was refined. {sentence}</text></svg>'
    pdf = compose_vector_pdf_bytes(Image.new("RGBA", (1, 1)), svg)
    paper = engine.analyze_paper_pdf(pdf)
    assert engine.reground_active_paper() == paper
    pasted = engine.analyze_paper_text(sentence)
    assert engine.reground_active_paper() == pasted
    assert paper["extraction_status"] == "ok"
    assert paper["claims"] == pasted["claims"] and paper["summary"] == pasted["summary"]
    (card,) = paper["claims"]
    assert card["page"] == 1 and card["sentence"] == sentence and card["residue_keys"] == list(residues)
    for span, residue in zip(card["inline_spans"], residues, strict=True):
        assert sentence[span["start"]:span["end"]] == span["raw"] == span["residue_key"] == residue
    return card, paper["summary"]


TIERS = [
    ("", "confirmed_kind_only"),
    (" at 2.7 Å", "confirmed"),
    (" at 3.8 Å", "distance_mismatch"),
    (" at 3.3 ± 0.8 Å", "confirmed_wide_tolerance"),
]


@pytest.mark.parametrize("distance", [d for d, _ in TIERS])
@pytest.mark.parametrize("phrase", [
    "The water molecule between Met769 and erlotinib forms a hydrogen bond",
    "An ordered water located between erlotinib and Met769 donates a hydrogen bond",
    "The water molecule that lies between Met769 and erlotinib forms a hydrogen bond",
    "Between Met769 and erlotinib, a water molecule forms a hydrogen bond",
    "A water molecule forms a hydrogen bond with Met769 and erlotinib",
    "A water molecule forms a hydrogen bond with erlotinib and Met769",
    "A bridging water molecule makes a hydrogen bond with Met769 and the inhibitor",
    "Water molecules donate hydrogen bonds to AQ4 and Met769",
    "A water molecule often forms a hydrogen bond with Met769 and the inhibitor",
    "An ordered water molecule H-bonds with Met769 and erlotinib",
    "A water molecule is hydrogen-bonded to Met769 and erlotinib",
    "A water molecule forms hydrogen bonds with both Met769 and erlotinib",
    "A water molecule forms hydrogen bonds with erlotinib and with Met769",
    "A hydrogen bond with Met769 and erlotinib is formed by a water molecule",
    "A hydrogen bond is formed by the water molecule between Met769 and erlotinib",
    "With Met769 and erlotinib, a water molecule forms a hydrogen bond",
    "Erlotinib and Met769 form hydrogen bonds with water",
    "Erlotinib in the binding pocket and Met769 form hydrogen bonds with water",
    "Met769 and erlotinib accept hydrogen bonds from the same water molecule",
    "A water molecule in the binding site forms a hydrogen bond with Met769 and erlotinib",
    "A water molecule, in the active site, forms a hydrogen bond with erlotinib and Met769",
    "A water molecule, W1, forms a hydrogen bond with Met769 and erlotinib",
    "A water molecule, HOH 43, forms a hydrogen bond with erlotinib and Met769",
    "A water molecule forms a hydrogen bond involving Met769 and erlotinib",
    "A water molecule accepts a hydrogen bond from Met769 with erlotinib",
])
def test_water_contact_does_not_compare_the_direct_pair(egfr: StudioEngine, phrase: str, distance: str):
    card, summary = _both_inputs(egfr, phrase + distance + ".", "Met769")
    assert card["verdict"] in ("partial", "not_checked")
    assert not card["matched_contacts"] and card["distance_check"] is None and card["scope_check"] is None
    for key in ("confirmed_rate", "confirmed_rate_including_kind_only"):
        assert summary[key] == {"n": 0, "of": 1, "rate": 0.0}
    assert summary["claims_mismatch"] == summary["claims_confirmed_wide_tolerance"] == 0


@pytest.mark.parametrize("distance", [d for d, _ in TIERS])
def test_water_position_does_not_name_a_residue_pair(egfr: StudioEngine, distance: str):
    phrase = "Met769 forms a hydrogen bond with the water molecule between Thr766 and erlotinib"
    card, _ = _both_inputs(egfr, phrase + distance + ".", "Met769", "Thr766")
    assert card["verdict"] == "not_checked"
    assert not card["matched_contacts"] and card["distance_check"] is None and card["scope_check"] is None


@pytest.mark.parametrize("sentence", [
    "A water molecule forms a hydrogen bond (2.7 Å) with Met769 and erlotinib.",
    "The water molecule between Met769 and erlotinib makes a contact at 2.7 Å.",
])
def test_distance_belongs_to_water(egfr: StudioEngine, sentence: str):
    card, _ = _both_inputs(egfr, sentence, "Met769")
    assert card["verdict"] in ("partial", "not_checked")
    assert not card["matched_contacts"] and card["distance_check"] is None


@pytest.mark.parametrize(("distance", "expected"), TIERS)
@pytest.mark.parametrize("phrase", [
    "A water molecule stabilizes a direct hydrogen bond between erlotinib and Met769",
    "A water molecule stabilizes a direct hydrogen bond formed by Met769 and erlotinib",
    "A water molecule stabilizes a direct hydrogen bond formed by erlotinib and Met769",
    "Water molecules form a network and a direct hydrogen bond is observed between Met769 and erlotinib",
    "The structure in water shows a direct hydrogen bond between Met769 and erlotinib",
    "The complex in water retains a hydrogen bond between erlotinib and Met769",
    "The complex near a water molecule shows a hydrogen bond between erlotinib and Met769",
    "Met769 and erlotinib form a direct hydrogen bond stabilized by water",
    "Met769 and erlotinib form a direct hydrogen bond with a water molecule nearby",
    "Erlotinib in the binding pocket and Met769 form a hydrogen bond",
    "The ligand next to a water molecule forms a hydrogen bond with Met769",
])
def test_water_context_preserves_the_direct_pair(egfr: StudioEngine, phrase: str, distance: str, expected: str):
    card, _ = _both_inputs(egfr, phrase + distance + ".", "Met769")
    assert card["verdict"] == expected
    (contact,) = card["matched_contacts"]
    assert contact["kind"] == "HBond" and contact["distance"] == 2.7


@pytest.mark.parametrize("phrase", [
    "A conserved water mediates a water bridge between Thr766 and erlotinib",
    "The water molecule between erlotinib and Thr766 mediates a water bridge",
    "The water molecule between Thr766 and erlotinib forms a water-mediated hydrogen bond",
    "Thr766 forms a water-mediated hydrogen bond with erlotinib",
])
def test_explicit_water_bridge_uses_its_own_legs(egfr: StudioEngine, phrase: str):
    card, _ = _both_inputs(egfr, phrase + " at 2.78 Å.", "Thr766")
    assert card["verdict"] == "confirmed"
    assert card["matched_contacts"][0]["kind"] == "WaterBridge"
    assert 2.78 in card["distance_check"]["water_legs"]


# Use the same verb for the two readings. In the last one water is present
# while the two named molecules make the direct contact.
VERB_CASES = [
    (sentence, direct)
    for verb in (
        "maintain", "maintained", "establish", "established", "share", "shared",
        "retain", "retained", "form", "formed", "make", "made",
    )
    for sentence, direct in (
        (f"Met769 and erlotinib {verb} hydrogen bonds with the same water molecule{{at}}", False),
        (f"Erlotinib and Met769 each {verb} a hydrogen bond with a nearby water molecule (W1){{at}}", False),
        (f"Erlotinib and Met769 {verb} a direct hydrogen bond{{quote}} with a nearby water molecule (W1) present", True),
    )
]


# Keep the contact noun and water label fixed while changing the role of water.
MODIFIED_BOND_CASES = [
    (sentence, direct)
    for subjects, verb in (
        ("Erlotinib and Met769", "maintained"),
        ("Met769 and erlotinib, in turn,", "maintain"),
        ("Met769 and erlotinib", "established"),
        ("Met769 and erlotinib", "retained"),
    )
    for modifier in ("hinge", "intermolecular", "backbone", "protein-ligand", "protein–ligand")
    for sentence, direct in (
        (f"{subjects} {verb} a direct {modifier} hydrogen bond{{quote}} with a nearby water molecule (W1) also present", True),
        (f"{subjects} {verb} a direct {modifier} hydrogen bond{{quote}} with a nearby water molecule (W1)", False),
    )
]


@pytest.mark.parametrize(("value", "error", "direct_verdict"), [
    (None, None, "confirmed_kind_only"),
    (2.7, None, "confirmed"),
    (3.9, None, "distance_mismatch"),
    (3.3, 0.8, "confirmed_wide_tolerance"),
])
@pytest.mark.parametrize(("template", "direct"), [
    *VERB_CASES,
    *MODIFIED_BOND_CASES,
    ("Met769 and erlotinib maintained a direct hydrogen bond{quote} with water also present", True),
    ("Met769 and erlotinib maintained a direct hinge hydrogen bond{quote} with water also present", True),
    ("Met769 and erlotinib maintained a direct hinge hydrogen bond{quote} with a nearby water molecule (W1) present", True),
    ("Met769 and erlotinib maintained a direct hinge hydrogen bond{quote} with a nearby water molecule (W1) still present", True),
    ("Met769 and erlotinib maintain a direct hinge hydrogen bond{quote} with water also present", True),
    ("Met769 and erlotinib maintain a direct polar hydrogen bond{quote} with water also observed", True),
    ("Erlotinib and Met769 shared a direct backbone amide H-bond{quote} with water (WAT 17) in the pocket", True),
    ("Met769 and erlotinib established a hydrogen bond{quote} with a nearby water molecule (W1) also present", True),
    ("Met769 and erlotinib, in turn, maintained a direct hinge hydrogen bond{quote} with water also present", True),
    ("Met769 and erlotinib maintained a direct hinge hydrogen bond{quote} with water (W1), however, still present", True),
    ("Met769 and erlotinib, in turn, maintained a direct hinge hydrogen bond with water{at}", False),
    ("Met769 and erlotinib each maintained a direct hinge hydrogen bond with a water molecule nearby{at}", False),
    ("Erlotinib and Met769 each share a direct backbone H-bond with the same water molecule (W1){at}", False),
    ("Erlotinib and Met769 each establish a direct protein-ligand hydrogen bond with water{at}", False),
    ("Erlotinib and Met769 each establish a direct receptor–inhibitor hydrogen bond with water{at}", False),
    ("Met769 and erlotinib maintained a direct hinge hydrogen bond with water that was already present{at}", False),
    ("Met769 and erlotinib maintained a direct hinge hydrogen bond with water as the donor{at}", False),
    ("Erlotinib and Met769 retained a direct backbone hydrogen bond with water (W1) acting as the acceptor{at}", False),
    ("Erlotinib and Met769 retained a direct backbone hydrogen bond with water (W1) acting as the donor in the pocket{at}", False),
    ("Erlotinib and Met769 established a direct intermolecular hydrogen bond with a water molecule bridging them{at}", False),
    ("A water molecule establishes a hydrogen bond between Met769 and erlotinib{at}", False),
    ("A water molecule stabilized the direct hydrogen bond between Met769 and erlotinib{at}", True),
    ("Met769 and erlotinib have each established a single hydrogen bond with the same water molecule{at}", False),
    ("Met769 and erlotinib formed and maintained hydrogen bonds with the same water molecule{at}", False),
    ("Erlotinib and Met769 were each sharing a hydrogen bond with a water molecule (W3){at}", False),
    ("Met769 and erlotinib both still maintained hydrogen bonds with the same water molecule{at}", False),
    ("Met769 and erlotinib were each observed to maintain hydrogen bonds with the same water molecule{at}", False),
    ("Erlotinib and Met769 continue to share hydrogen bonds with a water molecule (W1){at}", False),
    ("Met769 and erlotinib each donated a hydrogen bond to water (W12){at}", False),
    ("Erlotinib and Met769 each accepted a hydrogen bond from a water molecule{at}", False),
    ("The water molecule, between Met769 and erlotinib, forms a hydrogen bond{at}", False),
    ("The water molecule, located between erlotinib and Met769, forms a hydrogen bond{at}", False),
    ("The water molecule, W1, between Met769 and erlotinib forms a hydrogen bond{at}", False),
    ("The water molecule, located between Met769 and erlotinib, forms a hydrogen bond{at}", False),
    ("The water molecule (W1), located between Met769 and erlotinib, forms a hydrogen bond{at}", False),
    ("The water molecule (WAT27), located between erlotinib and Met769, forms a hydrogen bond{at}", False),
    ("The water molecule (O38), located between Met769 and erlotinib, makes a hydrogen bond{at}", False),
    ("The water molecule W9, located between Met769 and erlotinib, forms a hydrogen bond{at}", False),
    ("The water molecule [W23], located between erlotinib and Met769, forms a hydrogen bond{at}", False),
    ("The water molecule, located between Met769 and erlotinib, also forms a hydrogen bond{at}", False),
    ("A water molecule, in turn, forms a hydrogen bond with Met769 and erlotinib{at}", False),
    ("A water molecule (W1), in turn, forms a hydrogen bond with Met769 and erlotinib{at}", False),
    ("A water molecule (WatA), in turn, forms a hydrogen bond with Met769 and erlotinib{at}", False),
    ("A water molecule (HOH 43), in turn, forms a hydrogen bond with erlotinib and Met769{at}", False),
    ("A water molecule, in turn, forms a hydrogen bond with both Met769 and erlotinib{at}", False),
    ("A water molecule, which is conserved, forms a hydrogen bond with erlotinib and Met769{at}", False),
    ("A water molecule, called W1, forms a hydrogen bond with Met769 and erlotinib{at}", False),
    ("Met769 and erlotinib form hydrogen bonds with a nearby water molecule{quote}", False),
    ("Met769 and erlotinib each form a hydrogen bond with the same water molecule{at}", False),
    ("Met769 and erlotinib each form a single hydrogen bond with the same water molecule{at}", False),
    ("Met769 and erlotinib each form a single hydrogen bond{at} with the same water molecule", False),
    ("Erlotinib and Met769 each make a separate H-bond with the same nearby water molecule{at}", False),
    ("Met769 and erlotinib each form a single relatively strong hydrogen bond with water{at}", False),
    ("Met769 and erlotinib have each formed a single hydrogen bond with the same water molecule{at}", False),
    ("Met769 and erlotinib independently form a hydrogen bond with the same water molecule (W12){at}", False),
    ("Met769 and erlotinib are both directly hydrogen bonded to the same water molecule{at}", False),
    ("Met769 and erlotinib are each linked by a hydrogen bond to the same water molecule{at}", False),
    ("Met769 and erlotinib each form a direct hydrogen bond with the same water molecule (W12){at}", False),
    ("Met769 and erlotinib form hydrogen bonds with a water molecule nearby{quote}", False),
    ("Met769 and erlotinib each form a hydrogen bond with a water molecule nearby{at}", False),
    ("Met769 and erlotinib form hydrogen bonds with a water molecule{quote}", False),
    ("Erlotinib and Met769 form hydrogen bonds with a single solvent molecule{at}", False),
    ("Met769 and erlotinib form a direct hydrogen bond with a nearby water molecule{at}", False),
    ("Met769 and erlotinib form direct hydrogen bonds with a nearby water molecule in the pocket{at}", False),
    ("Erlotinib forms hydrogen bonds with Met769 and water{at}", False),
    ("Met769 and erlotinib form a direct hydrogen bond{quote} with water present", True),
    ("Met769 and erlotinib form a direct hydrogen bond{quote} with a nearby water molecule present", True),
    ("Met769 and erlotinib form a direct hydrogen bond{quote} with a nearby water molecule (W1) present", True),
    ("Met769 and erlotinib form a direct hydrogen bond{quote} with a nearby water molecule (W1) also present", True),
    ("Met769 and erlotinib form a direct hydrogen bond{quote} with a nearby water molecule (W1) still present", True),
    ("Met769 and erlotinib form a direct hydrogen bond{quote} with an adjacent water molecule (W1) present", True),
    ("Met769 and erlotinib form a direct hydrogen bond{quote} with a neighboring water molecule (W1) present", True),
    ("Erlotinib and Met769 form a direct hydrogen bond{quote} with a water molecule (HOH 43) present", True),
    ("Erlotinib and Met769 form a direct hydrogen bond{quote} with water (W24) nearby", True),
    ("Met769 and erlotinib form a direct hydrogen bond{quote} with water also present", True),
    ("Erlotinib and Met769 form a direct hydrogen bond{quote} with a water molecule close by", True),
    ("Met769 and erlotinib form a direct hydrogen bond with water in the pocket{at}", True),
    ("Met769 and erlotinib form a direct hydrogen bond with water molecules surrounding the complex{at}", True),
    ("A water molecule is nearby and Met769 forms a hydrogen bond with erlotinib{at}", True),
    ("A water molecule is nearby and erlotinib forms a hydrogen bond with Met769{at}", True),
    ("A water molecule, in turn, stabilizes Met769, which forms a hydrogen bond with erlotinib{at}", True),
    ("A water molecule, in turn, stabilizes erlotinib, which forms a hydrogen bond with Met769{at}", True),
])
def test_water_subject_or_object_and_direct_bond_context(
    egfr: StudioEngine, template: str, direct: bool, value: float | None, error: float | None, direct_verdict: str,
):
    length = f"{value} ± {error} Å" if error else f"{value} Å"
    sentence = template.format(at=f" at {length}" if value else "", quote=f" ({length})" if value else "") + "."
    card, summary = _both_inputs(egfr, sentence, "Met769")
    assert card["claimed_distances"] == ([value] if value else [])
    assert card["claimed_uncertainties"] == ([error] if value else [])
    assert card["claimed_kinds"] == ["HBond"]
    if direct:
        assert card["verdict"] == direct_verdict
        (contact,) = card["matched_contacts"]
        assert (contact["id"], contact["pair_label"], contact["distance"]) == ("hb_7", "A:AQ4999 ↔ A:Met769", 2.7)
        if value:
            check = card["distance_check"]
            assert (check["claimed_a"], check["measured_a"]) == (value, 2.7)
            assert check["delta_a"] == pytest.approx(2.7 - value)
        else:
            assert card["distance_check"] is None
    else:
        assert card["verdict"] in ("not_checked", "partial")
        assert not card["matched_contacts"] and card["distance_check"] is None and card["scope_check"] is None
    assert summary["claims_mismatch"] == int(direct and direct_verdict == "distance_mismatch")
    assert summary["claims_confirmed_wide_tolerance"] == int(direct and direct_verdict == "confirmed_wide_tolerance")
    for key, counted in [
        ("confirmed_rate", direct_verdict == "confirmed"),
        ("confirmed_rate_including_kind_only", direct_verdict in ("confirmed", "confirmed_kind_only")),
    ]:
        n = int(direct and counted)
        assert summary[key] == {"n": n, "of": 1, "rate": float(n)}


def test_water_label_cannot_hide_an_actual_length(egfr: StudioEngine):
    text = "Met769 and erlotinib each form a 3.9 Å hydrogen bond with the same water molecule."
    card, _ = _both_inputs(egfr, text, "Met769")
    assert card["claimed_distances"] == [3.9]
    assert not card["matched_contacts"] and card["distance_check"] is None
    text = "Met769 and erlotinib form a direct hydrogen bond with a nearby water molecule (W12) (3.9 Å)."
    card, _ = _both_inputs(egfr, text, "Met769")
    assert card["claimed_distances"] == [3.9]
    assert not card["matched_contacts"] and card["distance_check"] is None
    text = "Met769 and erlotinib form a direct hydrogen bond (2.7 Å) with water (HOH 43.5) present."
    card, _ = _both_inputs(egfr, text, "Met769")
    assert card["verdict"] == "not_checked" and not card["matched_contacts"]
    assert any("43.5" in item for item in card["unread_quantities"])


@pytest.mark.parametrize("distance", [d for d, _ in TIERS])
@pytest.mark.parametrize("verb", ["retained", "maintained", "preserved", "sustained", "kept", "mediated", "shared", "bridged"])
@pytest.mark.parametrize("order", [
    "A hydrogen bond between erlotinib and Met769 was {verb} by a water molecule",
    "A hydrogen bond with Met769 and erlotinib was {verb} by a water molecule",
])
def test_passive_water_agent_stability_verbs_never_confirm_direct_hbond(
    egfr: StudioEngine, order: str, verb: str, distance: str,
):
    card, summary = _both_inputs(egfr, order.format(verb=verb) + distance + ".", "Met769")
    assert card["verdict"] == "not_checked"
    assert not card["matched_contacts"] and card["distance_check"] is None and card["scope_check"] is None
    for key in ("confirmed_rate", "confirmed_rate_including_kind_only"):
        assert summary[key] == {"n": 0, "of": 1, "rate": 0.0}


@pytest.mark.parametrize(("distance", "expected"), TIERS)
@pytest.mark.parametrize(
    "phrase",
    [
        "Met769 forms a direct hydrogen bond with erlotinib{d}, with water absent from the adjacent cavity",
        "Met769 forms a direct hydrogen bond with erlotinib{d}, while ordered water is missing from the neighboring pocket",
        "Met769 and erlotinib form a direct hydrogen bond{d} with water absent from the adjacent cavity",
        "Met769 and erlotinib form a direct hydrogen bond{d} with water missing from the neighboring pocket",
    ],
)
def test_adjacent_cavity_water_absence_preserves_direct_pair_in_pdf_and_text(
    egfr: StudioEngine, phrase: str, distance: str, expected: str,
):
    card, _ = _both_inputs(egfr, phrase.format(d=distance) + ".", "Met769")
    assert card["sentence_class"] == "claim"
    assert card["verdict"] == expected
    (contact,) = card["matched_contacts"]
    assert contact["kind"] == "HBond" and contact["distance"] == 2.7


@pytest.mark.parametrize("distance", [d for d, _ in TIERS])
@pytest.mark.parametrize(
    ("phrase", "residue"),
    [
        ("Met769 and erlotinib each form a direct hydrogen bond with water absent from the adjacent cavity{d}", "Met769"),
        ("Met769 and erlotinib form hydrogen bonds{d} with water absent from the adjacent cavity", "Met769"),
        ("Met769 and erlotinib form contacts{d} with water absent from the adjacent cavity", "Met769"),
        ("Met769 and erlotinib form polar interactions{d} with water absent from the adjacent cavity", "Met769"),
        ("Met769 and erlotinib form a direct hydrogen bond{d} with water absent from the binding pocket", "Met769"),
        ("Thr766 forms a water-mediated hydrogen bond with erlotinib{d}, with water absent from the adjacent cavity", "Thr766"),
        ("The bridging water between Thr766 and erlotinib is absent in the adjacent cavity{d}", "Thr766"),
    ],
)
def test_adjacent_water_absence_preserves_water_partner_and_bridge_guards(
    egfr: StudioEngine, phrase: str, residue: str, distance: str,
):
    card, summary = _both_inputs(egfr, phrase.format(d=distance) + ".", residue)
    assert card["verdict"] == "not_checked"
    assert not card["matched_contacts"] and card["distance_check"] is None and card["scope_check"] is None
    for key in ("confirmed_rate", "confirmed_rate_including_kind_only"):
        assert summary[key] == {"n": 0, "of": 1, "rate": 0.0}


def test_adjacent_water_absence_plural_bridges_and_compound_subject_on_6m0j(tmp_path: Path):
    eng = StudioEngine(cache_dir=tmp_path)
    eng.open_structure(str(Path(__file__).resolve().parents[1] / "benchmarks" / "6M0J.cif"))
    for sentence in (
        "Lys417 and Asp30 form salt bridges (2.90 Å) with water absent from the adjacent cavity.",
        "Lys417 and Asp30 form salt bridges (2.90 Å) withwaterabsentfromtheadjacentcavity.",
        "The salt bridge between Lys417 and Asp30 (2.90 Å), and water are absent from the adjacent cavity.",
        "The direct salt bridge that Lys417 forms with Asp30 (2.90 Å), and ordered waters are absent from the adjacent cavity.",
    ):
        card, summary = _both_inputs(eng, sentence, "Lys417", "Asp30")
        assert card["verdict"] == "not_checked"
        assert not card["matched_contacts"] and card["distance_check"] is None and card["scope_check"] is None
        for key in ("confirmed_rate", "confirmed_rate_including_kind_only"):
            assert summary[key] == {"n": 0, "of": 1, "rate": 0.0}
    # Singular direct salt bridge with glued adjacent-water-absent still confirms cleanly
    ok_card, _ = _both_inputs(
        eng,
        "Lys417 and Asp30 form a direct salt bridge (2.90 Å) withwaterabsentfromtheadjacentcavity.",
        "Lys417",
        "Asp30",
    )
    assert ok_card["verdict"] == "confirmed"
    assert ok_card["matched_contacts"][0]["kind"] == "SaltBridge"


def test_adjacent_water_absence_ligand_oxygen_via_o2_on_6bur(tmp_path: Path):
    """Ligand oxygen atom names (O1/O2) must not be mistaken for crystallographic water IDs."""
    import gzip

    fixture = Path(__file__).resolve().parents[1] / "tests" / "fixtures" / "real_papers" / "6BUR.cif.gz"
    cif = tmp_path / "6BUR.cif"
    cif.write_bytes(gzip.decompress(fixture.read_bytes()))
    eng = StudioEngine(cache_dir=tmp_path)
    eng.open_structure(str(cif))
    card, _ = _both_inputs(
        eng,
        "Gly348 forms a direct hydrogen bond with BR8 via O2 at 2.70 Å, with water absent from the adjacent cavity.",
        "Gly348",
    )
    assert card["sentence_class"] == "claim" and card["verdict"] == "confirmed"
    assert card["matched_contacts"][0]["kind"] == "HBond"
