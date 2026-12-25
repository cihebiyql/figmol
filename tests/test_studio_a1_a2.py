"""Scientific & functional acceptance tests for FigMOL Studio Phase A1 & Phase A2 capabilities."""

from __future__ import annotations

import json
import os
import shutil
import sqlite3
import xml.etree.ElementTree as ET
from pathlib import Path

import numpy as np
import pytest
import yaml
from fastapi.testclient import TestClient
from pydantic import ValidationError

from figmol.adapters.mod_catalog import ModificationCatalogAdapter
from figmol.engine import StudioEngine
from figmol.science.batch_triage import TriageLedger, export_shortlist_fasta, triage_folder
from figmol.science.diff_interactions import compare_interactions
from figmol.science.interactions import ContactRecord, InteractionReport
from figmol.science.peptide_cofold import (
    CyclizationBridgeSpec,
    PeptideDesignSpec,
    PeptideModificationSpec,
    ReceptorChainSpec,
    compile_peptide_cofold,
)
from figmol.server.app import create_app
from figmol.spec.models import CustomSelectionSpec, FigureSpec, LayerStyleSpec

ROOT = Path(__file__).resolve().parents[1]
BENCH = ROOT / "benchmarks"


def _create_synthetic_clean_db(db_dir: Path) -> None:
    """Hermetic synthetic clean-edition SQLite + JSON fixture (no hardcoded local paths!)."""
    db_dir.mkdir(parents=True, exist_ok=True)
    with sqlite3.connect(db_dir / "peptide_chem_mod_db_clean.sqlite") as con:
        con.execute(
            "CREATE TABLE modifications (mod_id TEXT PRIMARY KEY, category TEXT, subcategory TEXT, "
            "method_name_zh TEXT, method_name_en TEXT, chemical_mechanism TEXT, structural_change_or_smiles TEXT, "
            "primary_goal TEXT, validation_level TEXT, quantitative_evidence TEXT, tradeoffs_and_pitfalls TEXT, "
            "representative_molecules TEXT, citation_or_patent_no TEXT, year INTEGER)"
        )
        con.execute("CREATE TABLE source_distillations (source_id TEXT PRIMARY KEY, title TEXT)")
        con.execute(
            "INSERT INTO modifications VALUES (?,?,?,?,?,?,?,?,?,?,?,?,?,?)",
            ("MOD-1", "Backbone", "Aib", "Aib 螺旋稳定", "Aib helix stabilization", "Steric lock", "CC(C)(N)C(=O)O", "Half-life", "Approved Drug", "t1/2 > 24h", "Avoid steric clash", "Semaglutide", "US8129343B2", 2017),
        )
    with sqlite3.connect(db_dir / "peptide_modifications_clean.sqlite") as con:
        con.execute("CREATE TABLE modification_methods (method_id TEXT PRIMARY KEY, name_en TEXT)")
        con.execute(
            "CREATE TABLE verified_structures (struct_key TEXT PRIMARY KEY, source TEXT, code_or_cid TEXT, name TEXT, formula TEXT, mw TEXT, smiles TEXT, inchikey TEXT)"
        )
        con.execute("INSERT INTO modification_methods VALUES ('PM-1', 'N-methylation')")
        con.execute(
            "INSERT INTO verified_structures VALUES ('RCSB:MLE', 'RCSB_PDB_ChemComp_CC0', 'MLE', 'N-METHYLLEUCINE', 'C7 H15 N O2', '145.2', 'CC(C)C[C@H](NC)C(=O)O', 'KEY')"
        )


def test_a1_heterogeneous_multimodel_triage_scale_separation_and_zero_float(tmp_path: Path):
    boltz_dir = tmp_path / "boltz2_run"
    bc_dir = tmp_path / "bindcraft_run"
    chai_dir = tmp_path / "chai1_run"
    ptx_dir = tmp_path / "protenix_run"
    for d in (boltz_dir, bc_dir, chai_dir, ptx_dir):
        d.mkdir()

    shutil.copy2(BENCH / "5O45.cif", boltz_dir / "design_b1_model_0.cif")
    # Include an explicit 0.0 sc_rmsd to prove 0.0 is preserved (not swallowed by `or`!)
    (boltz_dir / "confidence_design_b1_model_0.json").write_text(
        json.dumps({"confidence_score": 0.88, "iptm": 0.86, "ptm": 0.91, "sc_rmsd": 0.0}),
        encoding="utf-8",
    )
    (boltz_dir / "affinity_design_b1.json").write_text(
        json.dumps({"affinity_pred_value": -1.42, "affinity_probability_binary": 0.89}),
        encoding="utf-8",
    )

    shutil.copy2(BENCH / "6M0J.cif", bc_dir / "bc_binder_01.cif")
    (bc_dir / "final_design_stats.csv").write_text(
        "Design,Average_i_pTM,Average_pTM,Average_pLDDT,Average_ShapeComplementarity\n"
        "bc_binder_01,0.82,0.89,87.5,0.71\n",
        encoding="utf-8",
    )

    shutil.copy2(BENCH / "1M17.cif", chai_dir / "pred.model_idx_0.cif")
    np.savez(chai_dir / "scores.model_idx_0.npz", iptm=np.array([0.79]), ptm=np.array([0.85]), aggregate_score=np.array([0.81]))

    shutil.copy2(BENCH / "7C8V.cif", ptx_dir / "ptx_design_sample_0.cif")
    (ptx_dir / "ptx_design_summary_confidence_sample_0.json").write_text(
        json.dumps({"model_version": "protenix-v1", "iptm": 0.84, "ptm": 0.88, "ranking_score": 0.85}),
        encoding="utf-8",
    )

    res = triage_folder(tmp_path, recursive=True, store=StudioEngine(cache_dir=tmp_path / "cache").store)
    assert res["succeeded_count"] == 4
    by_name = {c["name"]: c for c in res["candidates"]}
    assert by_name["design_b1_model_0"]["sc_rmsd"] == 0.0
    assert by_name["design_b1_model_0"]["model_family"] == "boltz2"
    assert by_name["bc_binder_01"]["model_family"] == "bindcraft"
    assert by_name["pred.model_idx_0"]["model_family"] == "chai1"
    assert by_name["ptx_design_sample_0"]["model_family"] == "protenix_v1"

    # Best-first Pareto ordering check
    top_pareto = res["pareto_frontier_paths"][0]
    by_path = {c["path"]: c for c in res["candidates"]}
    assert by_path[top_pareto]["is_pareto_optimal"] is True

    # Veto ledger + Shortlist FASTA excludes vetoed candidate
    ledger = TriageLedger(tmp_path / ".figmol_triage_ledger.json")
    top = res["candidates"][0]
    last = res["candidates"][-1]
    ledger.update(top["path"], decision="accept", starred=True)
    ledger.update(last["path"], decision="veto", reasons=["steric_clash"])
    res2 = triage_folder(tmp_path, recursive=True, store=StudioEngine(cache_dir=tmp_path / "cache").store)
    fasta = export_shortlist_fasta(res2, only_accepted_or_starred=False, top_n=10)
    assert last["name"] not in fasta


def test_a1_delta_interactions_partner_discrimination_and_mutation_detection(tmp_path: Path):
    """Closes Opus P0-5: same receptor residue contacting TWO different partner residues must NOT cross-pair!"""
    eng = StudioEngine(cache_dir=tmp_path / "cache")
    eng.open_structure(str(BENCH / "1M17.cif"), template_id="T2_pocket_2d_split")
    cpx = eng.active_complex
    assert cpx is not None

    # Synthetic reports with CHEMICALLY REAL atom names:
    # WT ASP30.OD1 contacts LYS5.NZ (2.80) & ASP30.OD2 contacts ARG7.NH1 (3.10)
    # Var mutates ASP30 -> GLU30 (side-chain atom changes OD1 -> OE1!) while ARG7 stays ASP30.OD2 (3.10 -> 2.75)
    c_wt_1 = ContactRecord("c1", "HBond", "B", "LYS", 5, 5, "NZ", [0, 0, 0], "A", "ASP", 30, 30, "OD1", [0, 0, 2.8], 2.80)
    c_wt_2 = ContactRecord("c2", "HBond", "B", "ARG", 7, 7, "NH1", [1, 0, 0], "A", "ASP", 30, 30, "OD2", [1, 0, 3.1], 3.10)
    c_var_1 = ContactRecord("c3", "HBond", "B", "ARG", 7, 7, "NH1", [1, 0, 0], "A", "ASP", 30, 30, "OD2", [1, 0, 2.75], 2.75)
    c_var_2 = ContactRecord("c4", "HBond", "B", "LYS", 5, 5, "NZ", [0, 0, 0], "A", "GLU", 30, 30, "OE1", [0, 0, 3.20], 3.20)

    rep_wt = InteractionReport("B", None, "A", "peptide", [c_wt_1, c_wt_2], [], [], {"HBond": 2}, {})
    rep_var = InteractionReport("B", None, "A", "peptide", [c_var_1, c_var_2], [], [], {"HBond": 2}, {})

    diff = compare_interactions(cpx, rep_wt, cpx, rep_var)
    # Two-stage matching MUST pair ASP30.OD1 -> GLU30.OE1 as `mutated` with 0 false gained/lost!
    assert diff["summary"]["status_counts"]["gained"] == 0
    assert diff["summary"]["status_counts"]["lost"] == 0
    assert diff["summary"]["status_counts"]["mutated"] == 1
    by_partner = {d["partner_label"]: d for d in diff["diff_contacts"]}
    assert by_partner["Arg7"]["status"] == "strengthened"
    assert by_partner["Arg7"]["delta_distance"] == -0.35
    assert by_partner["Lys5"]["status"] == "mutated"
    assert "Asp30→Glu30" in by_partner["Lys5"]["receptor_label"]
    assert by_partner["Lys5"]["ref_receptor_atom"] == "OD1"
    assert by_partner["Lys5"]["var_receptor_atom"] == "OE1"
    ET.fromstring(diff["delta_svg"])


def test_a1_2d_layout_override_persists_into_exported_svg_and_hex_color_xss_blocked(tmp_path: Path):
    """Closes Opus P0-8b & P0-9: dragged 2D coords flow into svg_composer; XSS hex color strings are rejected."""
    eng = StudioEngine(cache_dir=tmp_path / "cache")
    payload = eng.open_structure(str(BENCH / "1M17.cif"), template_id="T2_pocket_2d_split")
    pills = payload["interactions"]["layout_2d"]["residue_pills"]
    assert len(pills) > 0
    target_pid = pills[0]["id"]

    p1 = eng.update_layout2d_override(target_pid, 0.72, 0.31)
    assert p1["spec"]["annotations"]["layout_2d_overrides"][target_pid] == {"x": 0.72, "y": 0.31}
    svg_overridden, _ = eng.compose_svg_from_projections(projected_primary={})
    ET.fromstring(svg_overridden)

    eng.import_layout2d_overrides({})
    svg_default, _ = eng.compose_svg_from_projections(projected_primary={})
    assert svg_overridden != svg_default, "Dragged 2D layout override MUST change exported publication SVG!"

    # P0-9: SVG attribute injection via recipe YAML / color fields MUST raise ValidationError
    with pytest.raises(ValidationError):
        CustomSelectionSpec(id="s1", name="bad", residues=["A:1"], color='#fff" onload="alert(1)')
    with pytest.raises(ValidationError):
        LayerStyleSpec(receptor_color='#000" onmouseover="fetch(1)')
    with pytest.raises(ValidationError):
        FigureSpec.model_validate({"layers": {"chain_colors": {"A": "red; onload=evil"}}})


def test_a2_packing_disruption_self_mutation_table_exact_and_developability_normalized(tmp_path: Path):
    """Closes Opus P0-6 (PHE->PRO was 0.0!) and P1-5 (length-normalized PSH)."""
    eng = StudioEngine(cache_dir=tmp_path / "cache")
    eng.open_structure(str(BENCH / "5O45.cif"))

    dev = eng.assess_developability()
    assert "psh_per_exposed_res" in dev["tap_surface_patches"]
    assert dev["tap_surface_patches"]["psh_per_exposed_res"] >= 0.0
    assert "therapeutic_entity_only" in dev["compliance_guard"]["sasa_context"]

    # R2 P0-2: On 6M0J RBD (chain E), paratope NG site ASN501 MUST remain high-severity (NOT masked by ACE2 partner!)
    eng_rbd = StudioEngine(cache_dir=tmp_path / "cache_rbd")
    eng_rbd.open_structure(str(BENCH / "6M0J.cif"))
    dev_rbd = eng_rbd.assess_developability(target_chain="E")
    ng501 = [x for x in dev_rbd["liabilities"] if x["auth_seq_id"] == 501 and x["motif"] == "NG"]
    assert len(ng501) == 1 and ng501[0]["severity"] == "high" and ng501[0]["solvent_exposed"] is True

    scan = eng.scan_ddg_proxy(max_positions=12)
    assert scan["method"] == "interface_packing_disruption_index"
    for pos in scan["positions"]:
        wt1 = pos["wt_aa1"]
        idx_map = pos["packing_disruption_index"]
        if wt1:
            assert idx_map[wt1] == 0.0
            # Verify PHE->PRO is strictly > 0 (was 0.0 under wt_3[:1] bug!)
            if pos["resname"] == "PHE":
                assert idx_map["P"] > 0.0


def test_a2_clean_peptide_db_hermetic_and_cofold_accurate_mw_biln_helm(tmp_path: Path):
    # 1. Empty dir MUST NOT claim is_clean_edition=True (Opus P1-22)
    empty_dir = tmp_path / "empty_db"
    empty_dir.mkdir()
    assert ModificationCatalogAdapter(db_dir=empty_dir).is_clean_edition is False

    # 2. Hermetic synthetic clean DB works identically on ANY CI machine
    syn_dir = tmp_path / "clean_db"
    _create_synthetic_clean_db(syn_dir)
    adapter = ModificationCatalogAdapter(db_dir=syn_dir)
    assert adapter.available is True
    assert adapter.is_clean_edition is True
    st = adapter.stats()
    assert st["compliance"]["commercial_clean_verified"] is True
    assert st["compliance"]["cycpept_rows"] == 0

    # Also test optional local env-var clean DB when configured
    env_db = os.environ.get("FIGMOL_MOD_DB_DIR")
    if env_db and Path(env_db).exists():
        real_st = ModificationCatalogAdapter(db_dir=Path(env_db)).stats()
        assert real_st["compliance"]["commercial_clean_verified"] is True

    # 3. Verify modified peptide MW actually changes with AIB/MLE/custom SMILES, standard HELM/BILN, Sarcosine userCCD & head-to-tail cap guard!
    base_spec = PeptideDesignSpec(name="linear", sequence="ACDEFGHIKLC")
    # R2 P1-8: head_to_tail + terminal caps MUST be rejected as chemically impossible!
    with pytest.raises(ValueError, match="head-to-tail"):
        compile_peptide_cofold(
            PeptideDesignSpec(
                name="bad_cap_cyc",
                sequence="ACDEFGHIKLC",
                n_term_cap="ACE",
                bridges=[CyclizationBridgeSpec(bridge_type="head_to_tail", pos1=1, pos2=11)],
            )
        )

    mod_spec = PeptideDesignSpec(
        name="macro_mod",
        sequence="ACDEFGHIKLC",
        modifications=[
            PeptideModificationSpec(position=2, ccd_code="AIB"),
            PeptideModificationSpec(position=8, custom_smiles="CNCC(=O)O", custom_name="Sarcosine"),
        ],
        bridges=[CyclizationBridgeSpec(bridge_type="head_to_tail", pos1=1, pos2=11)],
        receptors=[ReceptorChainSpec(id="A", sequence="MKTAYIAKQRQISFVKSHFSRQ")],
    )
    res_base = compile_peptide_cofold(base_spec)
    res_mod = compile_peptide_cofold(mod_spec)
    assert res_mod["estimated_mw_da"] != res_base["estimated_mw_da"]
    assert "(1,1)" in res_mod["biln"] and "(1,2)" in res_mod["biln"]
    assert any("X001" in w for w in res_mod["warnings"])

    lin_capped = compile_peptide_cofold(PeptideDesignSpec(name="capped", sequence="ACDEFG", n_term_cap="ACE", c_term_cap="NH2"))
    assert "[ac]" in lin_capped["helm"] and "[am]" in lin_capped["helm"]

    ptx = json.loads(res_mod["protenix_v1_json"])[0]
    assert "left_entity" in ptx["covalent_bonds"][0] and "right_entity" in ptx["covalent_bonds"][0]
    assert "schema_target" not in ptx

    af3 = json.loads(res_mod["af3_json"])
    assert "data_X001" in af3["userCCD"]
    assert "L-peptide linking" in af3["userCCD"]  # Sarcosine MUST now match _GLY_SAR_AA_SMARTS!
    assert "pdbx_leaving_atom_flag" in af3["userCCD"]
    assert " CA " in af3["userCCD"] and " OXT " in af3["userCCD"]
    boltz = yaml.safe_load(res_mod["boltz2_yaml"])
    assert boltz["version"] == 1


def test_a1_a2_fastapi_routes_enforced_with_session_token(tmp_path: Path):
    eng = StudioEngine(cache_dir=tmp_path / "cache")
    eng.open_structure(str(BENCH / "1M17.cif"))
    app = create_app(engine=eng, session_token="test-tok-123")
    client = TestClient(app)

    assert client.get("/api/struct/lint").status_code == 403
    assert client.post("/api/developability", json={}).status_code == 403
    assert client.post("/api/peptide/compile", json={"spec": {}}).status_code == 403

    hdr = {"X-FigMOL-Token": "test-tok-123"}
    assert client.get("/api/struct/lint", headers=hdr).status_code == 200
    assert client.post("/api/developability", json={}, headers=hdr).status_code == 200
    assert client.get("/api/peptide/monomers", headers=hdr).status_code == 200
    assert client.get("/api/plugins/pockets", headers=hdr).status_code == 200
    assert client.post("/api/interactions/diff", json={"variant_path_or_id": str(BENCH / "1M17.cif")}, headers=hdr).status_code == 200
