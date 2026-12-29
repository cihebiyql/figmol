"""An interaction report must follow the current partner role even for identical geometry."""

from dataclasses import replace
from pathlib import Path

import pytest
from fastapi.testclient import TestClient

from figmol.engine import StudioEngine
from figmol.science.interactions import InteractionEngine
from figmol.science.structure import StructureStore
from figmol.server.app import create_app
from figmol.spec.models import InteractionRuleSpec

BENCH = Path(__file__).resolve().parents[1] / "benchmarks"


def _untitled_pdb() -> str:
    # The VHH filename hint changes the default pairing from A/C to B/A.
    lines = []
    for chain, length, y, atom, res in [
        ("A", 100, 0, "CA", "ALA"),
        ("B", 50, 4, "CA", "ALA"),
        ("C", 10, -4, "P", "DA"),
    ]:
        for i in range(1, length + 1):
            lines.append(
                f"ATOM  {len(lines) + 1:5d} {(' ' + atom):4} {res:>3} {chain}{i:4d}    "
                f"{3.8 * i:8.3f}{y:8.3f}{0:8.3f}{1:6.2f}{80:6.2f}          {atom[0]:>2}"
            )
        lines.append("TER")
    return "\n".join([*lines, "END", ""])


@pytest.mark.parametrize("reverse", [False, True])
def test_same_pdb_switch_matches_independent_cold_opens(tmp_path: Path, reverse: bool):
    pdb = _untitled_pdb()
    cases = [
        ("test_vhh.pdb", "protein", {"receptor_chain": "A", "partner_chain": "C"}),
        ("plain.pdb", "nucleic", {}),
    ]
    engine = StudioEngine(cache_dir=tmp_path / "python")
    app = create_app(engine=StudioEngine(cache_dir=tmp_path / "rest"))
    with TestClient(app, headers={"X-FigMOL-Token": app.state.session_token}) as client:
        for name, kind, selection in reversed(cases) if reverse else cases:
            path = tmp_path / name
            path.write_text(pdb, encoding="ascii")
            args = {"path_or_id": str(path), **selection}
            reference = StudioEngine(cache_dir=tmp_path / f"cold-{path.stem}")
            cold = reference.open_structure(**args)
            report = cold["interactions"]
            assert (report["receptor_chain"], report["partner_chain"]) == ("A", "C")
            assert report["partner_kind"] == cold["inspect"]["partner_kind"] == kind

            opened = client.post("/api/open", json=args).raise_for_status().json()
            state = client.get("/api/state").raise_for_status().json()
            for view in (opened, state, engine.open_structure(**args)):
                assert view["inspect"]["source_name"] == name
                assert view["inspect"]["partner_kind"] == kind
                assert view["interactions"] == report
            for fmt in ("csv", "tsv"):
                table = client.post("/api/interactions/table", json={"fmt": fmt}).raise_for_status()
                assert table.text == engine.export_contacts_table(fmt) == reference.export_contacts_table(fmt)


@pytest.mark.parametrize("protein_first", [False, True])
def test_imhb_depends_on_role_and_rule_but_reuses_display_changes(tmp_path: Path, protein_first: bool):
    peptide = StructureStore(tmp_path / "cache").load(str(BENCH / "5O45.cif"))
    # Vary only the role to isolate the IMHB gate from geometry and chain selection.
    protein = replace(peptide, partner_kind="protein")
    engine = InteractionEngine()
    for show in (True, False):
        rules = InteractionRuleSpec(show_imhb=show)
        for cpx in (protein, peptide) if protein_first else (peptide, protein):
            cold = InteractionEngine().analyze(cpx, rules)
            expected = show and cpx is peptide
            assert any(c.kind == "IMHB" for c in cold.contacts) == expected
            assert bool(cold.layout_2d["imhb_arcs"]) == expected
            assert bool(cold.permeability_radar["imhb_shielded_count"]) == expected
            assert engine.analyze(cpx, rules) == cold

    cached = engine._cache.copy()
    assert len(cached) == 4
    for show in (True, False):
        display = InteractionRuleSpec(show_imhb=show, show_types_2d=[], show_types_3d=[], max_3d_contacts=1)
        for cpx in (peptide, protein):
            assert engine.analyze(cpx, display) == InteractionEngine().analyze(cpx, display)
    assert len(engine._cache) == len(cached)
    assert all(engine._cache[key] is report for key, report in cached.items())
