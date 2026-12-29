"""Covalent bridge confidence must agree across the contact table, ribbon and CSV."""

from __future__ import annotations

import csv
import io
import json
import os
import shutil
from dataclasses import replace
from pathlib import Path
from types import SimpleNamespace

import gemmi
import pytest
from fastapi.testclient import TestClient
from playwright.sync_api import expect

from figmol.adapters.headless_renderer import HeadlessRenderer
from figmol.engine import StudioEngine
from figmol.science.batch_triage import triage_folder
from figmol.science.interactions import ContactRecord, InteractionReport
from figmol.science.layout_2d import _build_ppi_ribbon_2d_layout
from figmol.server.app import STATIC_UI_DIR, create_app
from figmol.spec.models import SpecPatch

BENCH = Path(__file__).resolve().parents[1] / "benchmarks"


def _check_bridge(view: dict, table: str, expected: float | None) -> None:
    report = view["interactions"]
    (bridge,) = report["layout_2d"]["covalent_bridges"]
    contact = next(c for c in report["contacts"] if c["id"] == bridge["id"])
    (row,) = (r for r in csv.DictReader(io.StringIO(table)) if r["Type"] == "CovalentBridge")
    assert contact["id"] == "cov_1" and contact["plddt_min"] == expected
    assert row["Min pLDDT"] == ("'-" if expected is None else f"{expected:.2f}")
    assert bridge == contact


def _open(client: TestClient, path: Path, expected: float | None) -> dict:
    view = client.post("/api/open", json={"path_or_id": str(path)}).raise_for_status().json()
    state = client.get("/api/state").raise_for_status().json()
    assert state["inspect"] == view["inspect"]
    assert state["interactions"] == view["interactions"]
    table = client.post("/api/interactions/table", json={"fmt": "csv"}).raise_for_status()
    _check_bridge(view, table.text, expected)
    return view


@pytest.mark.parametrize(
    ("name", "expected"),
    [("synthetic_predicted_demo", 92.5), ("1CWA", 23.0), ("5O45", 9.2), ("synthetic_missing_conn_cyclic", 9.2)],
)
def test_bridge_matches_python_rest_and_csv_on_cold_and_warm_reads(tmp_path: Path, name: str, expected: float):
    path = BENCH / f"{name}.cif"
    if name != "synthetic_predicted_demo":
        path = Path(shutil.copyfile(path, tmp_path / path.name))
        (tmp_path / f"{name}_confidence.json").write_text('{"ipsae":0.81}', encoding="utf-8")

    engine = StudioEngine(cache_dir=tmp_path / "python")
    cold = engine.open_structure(str(path))
    _check_bridge(cold, engine.export_contacts_table(), expected)
    cold["interactions"]["layout_2d"]["covalent_bridges"][0]["plddt_min"] = -1
    warm = engine.build_view_payload()
    _check_bridge(warm, engine.export_contacts_table(), expected)
    (cached,) = engine.interactions._cache.values()
    assert cached.layout_2d["covalent_bridges"][0]["plddt_min"] is None
    assert all(c.plddt_min is None for c in cached.contacts)

    app = create_app(engine=StudioEngine(cache_dir=tmp_path / "rest"))
    with TestClient(app, headers={"X-FigMOL-Token": app.state.session_token}) as client:
        for _ in range(2):
            assert _open(client, path, expected)["interactions"] == warm["interactions"]
        if name == "synthetic_predicted_demo":
            # The embedded title still identifies this demo as predicted without the PAE sidecar.
            copy = tmp_path / "demo.cif"
            sidecar = tmp_path / "demo_confidence.json"
            shutil.copyfile(path, copy)
            shutil.copyfile(BENCH / f"{name}_confidence.json", sidecar)
            assert _open(client, copy, expected)["inspect"]["has_pae"]
            sidecar.unlink()
            assert not _open(client, copy, expected)["inspect"]["has_pae"]


@pytest.mark.parametrize("order", ["ab", "ba", "batch"])
def test_bridge_confidence_follows_sidecar_without_polluting_shared_geometry(tmp_path: Path, order: str):
    folder = tmp_path / "twins"
    folder.mkdir()
    a, b = folder / "a.cif", folder / "b.cif"
    for path in (a, b):
        shutil.copyfile(BENCH / "5O45.cif", path)
    sidecar = folder / "a_confidence.json"
    sidecar.write_text('{"ipsae":0.95}', encoding="utf-8")
    engine = StudioEngine(cache_dir=tmp_path / "cache")
    app = create_app(engine=engine)
    with TestClient(app, headers={"X-FigMOL-Token": app.state.session_token}) as client:
        if order == "batch":
            client.post("/api/batch/triage", json={"folder": str(folder)}).raise_for_status()
        for path in (a, b) if order == "ab" else (b, a):
            view = _open(client, path, 9.2 if path == a else None)
            assert view["inspect"]["plddt_detected"] == (path == a)
        stamp = sidecar.stat()
        for payload, expected in [('{"ipsae":0.05}', 9.2), ('{"other":0.05}', None), ('{"ipsae":0.95}', 9.2)]:
            sidecar.write_text(payload, encoding="utf-8")
            os.utime(sidecar, ns=(stamp.st_atime_ns, stamp.st_mtime_ns))
            _open(client, a, expected)
        sidecar.unlink()
        assert _open(client, a, None)["inspect"]["source_kind"] == "experimental"
        _open(client, b, None)
    assert len(engine.store._mem) == len(engine.interactions._cache) == 1


@pytest.mark.parametrize("numbering", ["auth", "label"])
def test_bridge_binding_uses_ids_and_preserves_the_six_displayed_bridges(numbering: str):
    template = ContactRecord(
        "cov_0", "CovalentBridge", "B", "PHE", 1, 101, "N", [0, 0, 0], "A", "CYS", 1, 201, "C", [1, 0, 0], 1.3
    )
    endpoints = [(0.0, 80), (None, 71.26), (None, None), (50, None), (90, 12.34), (15, 80), (85, 98)]
    contacts = [
        replace(template, id=f"cov_{i}", partner_auth_seq=i, receptor_auth_seq=i) for i in range(1, len(endpoints) + 1)
    ]
    layout = _build_ppi_ribbon_2d_layout(contacts, {}, numbering)
    # The layout has already selected its subset. A positional zip would now pick the wrong bridges.
    report = InteractionReport("B", None, "A", "protein", contacts[::-1], [], [], {}, layout)
    cpx = SimpleNamespace(
        plddt_detected=True,
        residue_plddt=lambda chain, seq, ic: endpoints[seq - 1][0 if chain == "B" else 1],
    )
    bound = report._for_complex(cpx)
    bridges = bound.layout_2d["covalent_bridges"]
    assert [b["id"] for b in bridges] == [f"cov_{i}" for i in range(1, 7)]
    assert [b["plddt_min"] for b in bridges] == [0.0, 71.3, None, 50, 12.3, 15]
    by_id = {c.id: c.to_dict(numbering) for c in bound.contacts}
    assert bridges == [by_id[b["id"]] for b in bridges]
    assert all(b["plddt_min"] is None for b in layout["covalent_bridges"])


@pytest.mark.parametrize("mode", ["annotated", "reversed", "repaired"])
def test_bridge_endpoints_distinguish_author_2a_from_2(tmp_path: Path, mode: str):
    source = "synthetic_missing_conn_cyclic" if mode == "repaired" else "5O45"
    st = gemmi.read_structure(str(BENCH / f"{source}.cif"))
    first = 0.0 if mode == "reversed" else 21.0
    for res in st[0]["B"]:
        seq = res.seqid.num
        if seq in (1, 2, 13):
            for atom in res:
                atom.b_iso = {1: first, 2: 80.0, 13: 90.0}[seq]
        if seq == 1:
            res.seqid = gemmi.SeqId(2, "A")
    for conn in st.connections:
        for addr in (conn.partner1, conn.partner2):
            if addr.chain_name == "B" and addr.res_id.seqid.num == 1:
                addr.res_id.seqid = gemmi.SeqId(2, "A")
        if mode == "reversed" and conn.name == "covale2":
            conn.partner1 = conn.partner2
            conn.partner2 = gemmi.AtomAddress("B", gemmi.SeqId(2, "A"), "PHE", "N")
    path = tmp_path / "codes.cif"
    st.make_mmcif_document().write_file(str(path))
    (tmp_path / "codes_confidence.json").write_text('{"ipsae":0.8}', encoding="utf-8")

    # Independent of the reported contact, the original closure is PHE1.N to CCS13.CE.
    endpoints = [(2, "A", 1, "PHE", "N"), (13, "", 13, "CCS", "CE")]
    if mode == "reversed":
        endpoints.reverse()
    engine = StudioEngine(cache_dir=tmp_path / "cache")
    view = engine.open_structure(str(path))
    for numbering in ("auth", "label"):
        if numbering == "label":
            view = engine.apply_patch(SpecPatch(updates={"numbering": numbering}))
        _check_bridge(view, engine.export_contacts_table(), first)
        bridge = view["interactions"]["layout_2d"]["covalent_bridges"][0]
        labels = []
        for side, (seq, ic, label, name, atom) in zip(("partner", "receptor"), endpoints, strict=True):
            assert tuple(bridge[f"{side}_{field}"] for field in ("chain", "auth_seq", "icode", "label_seq", "resname", "atom")) == (
                "B", seq, ic, label, name, atom
            )
            num = f"{seq}{ic}" if numbering == "auth" else str(label)
            labels.append(("Phe" if name == "PHE" else name) + num)
            assert bridge[f"{side}_label"] == labels[-1]
        for fmt, delimiter in (("csv", ","), ("tsv", "\t")):
            rows = csv.DictReader(io.StringIO(engine.export_contacts_table(fmt)), delimiter=delimiter)
            (row,) = (r for r in rows if r["Type"] == "CovalentBridge")
            assert [row["Partner residue"], row["Receptor residue"]] == labels
            assert row["Min pLDDT"] == f"{first:.2f}"
        tooltip = " — ".join(f"{label.upper()}.{ep[-1]}" for label, ep in zip(labels, endpoints, strict=True))
        assert f"Covalent Bridge: {tooltip}" in json.dumps(view["mvs_primary"], ensure_ascii=False)
        if mode == "repaired":
            assert ("PHE2A.N–CCS13.CE" if numbering == "auth" else "PHE1.N–CCS13.CE") in view["methods_snippet"]
        _, placed = engine.compose_svg_from_projections(projected_primary={"res:B:2A": [150, 150], "res:B:13": [400, 300]})
        texts = {p["id"]: p["text"] for p in placed}
        assert texts["res:B:2A"] == ("Phe2A (B) *" if numbering == "auth" else "Phe1 (B) *")
        assert texts["res:B:13"] == "CCS13 (B)"

    (closure,) = next(ch["cyclic_bonds"] for ch in view["inspect"]["chains"] if ch["auth_asym_id"] == "B")
    assert [closure["res1"], closure["res2"]] == [f"{name}{seq}{ic}.{atom}" for seq, ic, _, name, atom in endpoints]
    if mode == "repaired":
        assert view["inspect"]["repaired_cyclic_bonds"][0]["res1"] == "PHE2A"
        served = gemmi.read_structure(str(engine.active_complex.served_cif_path))
        assert any(c.partner1.res_id.seqid == gemmi.SeqId(2, "A") for c in served.connections)


def test_bridge_selection_and_flip_keep_both_insertion_codes(tmp_path: Path):
    st = gemmi.read_structure(str(BENCH / "5O45.cif"))
    # Give the two MEA copies the same author number. Only 2A has this test connection.
    st.connections.clear()
    st[0]["B"]["7"][0].seqid = gemmi.SeqId(2, "A")
    st[0]["A"]["58"][0].seqid = gemmi.SeqId(58, "R")
    conn = gemmi.Connection()
    conn.type = gemmi.ConnectionType.Covale
    conn.name = "reverse"
    conn.partner1 = gemmi.AtomAddress("A", gemmi.SeqId(58, "R"), "GLU", "N")
    conn.partner2 = gemmi.AtomAddress("B", gemmi.SeqId(2, "A"), "MEA", "C")
    st.connections.append(conn)
    path = tmp_path / "copies.cif"
    st.make_mmcif_document().write_file(str(path))
    engine = StudioEngine(cache_dir=tmp_path / "cache")
    engine.open_structure(str(path), receptor_chain="A", partner_chain="B", partner_resname="MEA")
    for ic in ("A", "", "A"):
        view = engine.apply_patch(SpecPatch(updates={"partner_auth_seq": 2, "partner_icode": ic}))
        bridges = [c for c in view["interactions"]["contacts"] if c["kind"] == "CovalentBridge"]
        assert [(b["partner_label"], b["receptor_label"], b["plddt_min"]) for b in bridges] == (
            [("MEA2A", "Glu58R", None)] if ic else []
        )


@pytest.mark.parametrize(
    ("phe", "ccs", "expected"),
    [("?", "90", 90), (".", "?", None), ("73.5", ".", 73.5), ("0", "90", 0), ("20", "90", 20)],
)
def test_bridge_only_uses_observed_b_values(tmp_path: Path, phe: str, ccs: str, expected: float | None):
    st = gemmi.read_structure(str(BENCH / "5O45.cif"))
    st[0]["B"]["1"][0].seqid = gemmi.SeqId(2, "A")
    closure = next(c for c in st.connections if c.name == "covale2")
    closure.partner1 = closure.partner2
    closure.partner2 = gemmi.AtomAddress("B", gemmi.SeqId(2, "A"), "PHE", "N")
    doc = st.make_mmcif_document()
    # Set the raw tokens last. Reading and re-serializing through Atom.b_iso loses ? and .
    for row in doc.sole_block().find("_atom_site.", ["auth_asym_id", "label_seq_id", "B_iso_or_equiv"]):
        if row[0] == "B" and row[1] in ("1", "2", "13"):
            row[2] = {"1": phe, "2": "80", "13": ccs}[row[1]]
    path = tmp_path / "codes.cif"
    doc.write_file(str(path))
    engine = StudioEngine(cache_dir=tmp_path / "cache")
    experimental = engine.open_structure(str(path))
    _check_bridge(experimental, engine.export_contacts_table(), None)
    sidecar = tmp_path / "codes_confidence.json"
    sidecar.write_text('{"ipsae":0.8}', encoding="utf-8")
    view = engine.open_structure(str(path))
    _check_bridge(view, engine.export_contacts_table(), expected)
    assert engine.active_complex.residue_plddt("B", 2, "A") == (None if phe in ("?", ".") else float(phe))
    assert engine.active_complex.residue_plddt("B", 2) == 80
    if phe == "?":
        colored = engine.apply_patch(SpecPatch(updates={"layers": {"color_by_plddt": True}}))
        # An omitted insertion-code selector also colors the missing Phe2A with MEA2's score.
        assert json.dumps({"auth_asym_id": "B", "auth_seq_id": 2, "pdbx_PDB_ins_code": ""}) in json.dumps(
            colored["mvs_primary"]
        )
    sidecar.unlink()
    restored = engine.open_structure(str(path))
    assert restored["inspect"] == experimental["inspect"]
    assert restored["interactions"] == experimental["interactions"]


def test_absent_b_column_does_not_supply_confidence_or_override_pae(tmp_path: Path):
    folder = tmp_path / "inputs"
    folder.mkdir()
    path = folder / "case.cif"
    doc = gemmi.cif.read(str(BENCH / "synthetic_predicted_demo.cif"))
    doc.sole_block().find_loop("_atom_site.B_iso_or_equiv").erase()
    doc.write_file(str(path))
    shutil.copyfile(BENCH / "synthetic_predicted_demo_confidence.json", folder / "case_confidence.json")
    engine = StudioEngine(cache_dir=tmp_path / "cache")
    app = create_app(engine=engine)
    with TestClient(app, headers={"X-FigMOL-Token": app.state.session_token}) as client:
        view = _open(client, path, None)
    ins = view["inspect"]
    assert ins["source_kind"] == "predicted" and ins["has_pae"]
    assert ins["confidence_metrics"]["ipsae_computed"] is not None
    assert ins["confidence_metrics"].get("pdockq2") is None
    assert all(c["plddt_min"] is None for c in view["interactions"]["contacts"])
    assert all(r["bfactor"] is None for c in ins["chains"] for r in c["sequence_residues"])
    assert "annotated contact residues span pLDDT" not in view["methods_snippet"]
    assert engine.lint_active_structure()["stats"]["low_plddt_residues"] == 0
    (candidate,) = triage_folder(folder, store=engine.store)["candidates"]
    assert candidate["mean_plddt"] is None


@pytest.mark.parametrize("suffix", ["pdb", "cif"])
def test_mixed_missing_b_uses_only_primary_heavy_atoms_and_preserves_scale(tmp_path: Path, suffix: str):
    # The selected CA is missing. Neither the other conformer nor H should supply a value.
    path = tmp_path / f"mixed_pred.{suffix}"
    lines = [
        "ATOM      1  N   ALA A   1       0.000   0.000   0.000  1.00  0.40           N",
        "ATOM      2  CA AALA A   1       1.000   0.000   0.000  0.70                 C",
        "ATOM      3  CA BALA A   1       1.000   0.200   0.000  0.30 80.00           C",
        "ATOM      4  C   ALA A   1       2.000   0.000   0.000  1.00  0.80           C",
        "ATOM      5  H   ALA A   1       0.000   1.000   0.000  1.00 90.00           H",
        "ATOM      6  CA  ALA A   2       4.000   0.000   0.000  1.00",
    ]
    pdb = "\n".join([*lines, "END", ""])
    if suffix == "pdb":
        path.write_text(pdb, encoding="ascii")
    else:
        doc = gemmi.read_pdb_string(pdb).make_mmcif_document()
        col = doc.sole_block().find_loop("_atom_site.B_iso_or_equiv")
        col[1], col[5] = "?", "."
        doc.write_file(str(path))
    cpx = StudioEngine(cache_dir=tmp_path / "cache").store.load(str(path))
    assert cpx.residue_plddt("A", 1) == pytest.approx(60)
    assert cpx.residue_plddt("A", 2) is None


@pytest.mark.browser
def test_sequence_strip_and_download_distinguish_unknown_from_low_confidence(tmp_path: Path):
    if not (STATIC_UI_DIR / "index.html").exists():
        pytest.skip("static_ui is not built")
    path = tmp_path / "case_pred.cif"
    doc = gemmi.read_structure(str(BENCH / "5O45.cif")).make_mmcif_document()
    for row in doc.sole_block().find("_atom_site.", ["auth_asym_id", "label_seq_id", "B_iso_or_equiv"]):
        if row[0] == "B":
            row[2] = {"1": "?", "2": "20", "3": "0", "13": "."}.get(row[1], row[2])
    doc.write_file(str(path))
    engine = StudioEngine(cache_dir=tmp_path / "cache")
    view = engine.open_structure(str(path))
    renderer = HeadlessRenderer(engine)
    try:
        renderer._ensure_started()
        assert renderer._browser is not None
        page = renderer._browser.new_page(viewport={"width": 1540, "height": 1000})
        page.goto(f"http://127.0.0.1:{renderer._port}/", wait_until="networkidle", timeout=40000)
        tiles = page.locator("button[data-res-idx] > span")
        expect(tiles.first).to_have_text("F")
        unknown, twenty, zero = [tiles.nth(i).evaluate("el => getComputedStyle(el).backgroundColor") for i in range(3)]
        assert unknown != twenty == zero
        page.get_by_test_id("btn-science").click()
        with page.expect_download() as download:
            page.get_by_test_id("btn-contacts-csv").click()
        _check_bridge(view, download.value.path().read_text(encoding="utf-8-sig"), None)
    finally:
        renderer.close()
