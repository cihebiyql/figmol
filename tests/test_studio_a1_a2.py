"""Comprehensive acceptance tests for FigMOL Studio Phase A1 & Phase A2 capabilities."""

from __future__ import annotations

import json
import shutil
import xml.etree.ElementTree as ET
from pathlib import Path

import numpy as np
import yaml
from fastapi.testclient import TestClient

from figmol.adapters.mod_catalog import ModificationCatalogAdapter
from figmol.engine import StudioEngine
from figmol.science.batch_triage import TriageLedger, export_shortlist_fasta, triage_folder
from figmol.science.peptide_cofold import (
    CyclizationBridgeSpec,
    PeptideDesignSpec,
    PeptideModificationSpec,
    ReceptorChainSpec,
    compile_peptide_cofold,
)
from figmol.server.app import create_app

ROOT = Path(__file__).resolve().parents[1]
BENCH = ROOT / "benchmarks"
CLEAN_DB_DIR = Path(r"D:\work\蛋白质设计\外部调研\多肽化学修饰数据库_商用合规清洗版")


def test_a1_heterogeneous_multimodel_triage_clustering_pareto_and_ledger(tmp_path: Path):
    # Prepare a heterogeneous directory simulating Boltz-2, BindCraft, Chai-1, and Protenix-v1 outputs
    boltz_dir = tmp_path / "boltz2_run"
    bc_dir = tmp_path / "bindcraft_run"
    chai_dir = tmp_path / "chai1_run"
    ptx_dir = tmp_path / "protenix_run"
    for d in (boltz_dir, bc_dir, chai_dir, ptx_dir):
        d.mkdir()

    shutil.copy2(BENCH / "5O45.cif", boltz_dir / "design_b1_model_0.cif")
    (boltz_dir / "confidence_design_b1_model_0.json").write_text(
        json.dumps({"confidence_score": 0.88, "iptm": 0.86, "ptm": 0.91, "complex_plddt": 89.2}),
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
    fams = res["model_families"]
    assert fams.get("boltz2", 0) >= 1
    assert fams.get("bindcraft", 0) >= 1
    assert fams.get("chai1", 0) >= 1
    assert fams.get("protenix_v1", 0) >= 1
    assert res["epitope_clustering"]["cluster_count"] >= 1
    assert len(res["pareto_frontier_paths"]) >= 1
    assert any(c["is_pareto_optimal"] for c in res["candidates"])

    # Verify persistent Veto / Accept ledger + Shortlist FASTA export for SeqClone
    ledger = TriageLedger(tmp_path / ".figmol_triage_ledger.json")
    top = res["candidates"][0]
    last = res["candidates"][-1]
    ledger.update(top["path"], decision="accept", note="Strong hinge contact", starred=True)
    ledger.update(last["path"], decision="veto", reasons=["steric_clash"], note="Clash in loop")

    res2 = triage_folder(tmp_path, recursive=True, store=StudioEngine(cache_dir=tmp_path / "cache").store)
    by_path = {c["path"]: c for c in res2["candidates"]}
    assert by_path[top["path"]]["decision"] == "accept"
    assert by_path[last["path"]]["decision"] == "veto"
    assert by_path[last["path"]]["veto_reasons"] == ["steric_clash"]

    fasta = export_shortlist_fasta(res2, only_accepted_or_starred=False, top_n=10)
    assert ">" in fasta
    assert last["name"] not in fasta


def test_a1_delta_interactions_and_2d_layout_writeback(tmp_path: Path):
    eng = StudioEngine(cache_dir=tmp_path / "cache")
    eng.open_structure(str(BENCH / "1M17.cif"), template_id="T2_pocket_2d_split")

    # 2D layout override write-back + Undo/Redo
    p1 = eng.update_layout2d_override("pill_A_769", 0.72, 0.31)
    assert p1["spec"]["annotations"]["layout_2d_overrides"]["pill_A_769"] == {"x": 0.72, "y": 0.31}
    p_undo = eng.undo()
    assert "pill_A_769" not in p_undo["spec"]["annotations"]["layout_2d_overrides"]
    p_redo = eng.redo()
    assert "pill_A_769" in p_redo["spec"]["annotations"]["layout_2d_overrides"]

    # Δ-Difference Interaction Diagram (self-comparison -> 0 gained, 0 lost; cross-complex -> changes detected)
    diff_self = eng.compare_with_variant(str(BENCH / "1M17.cif"))
    assert diff_self["summary"]["status_counts"]["gained"] == 0
    assert diff_self["summary"]["status_counts"]["lost"] == 0
    assert diff_self["summary"]["delta_buried_area_a2"] == 0.0
    ET.fromstring(diff_self["delta_svg"])

    diff_cross = eng.compare_with_variant(str(BENCH / "5O45.cif"))
    assert diff_cross["summary"]["status_counts"]["gained"] + diff_cross["summary"]["status_counts"]["lost"] > 0
    ET.fromstring(diff_cross["delta_svg"])


def test_a1_struct_lint_sarif_and_fixer(tmp_path: Path):
    eng = StudioEngine(cache_dir=tmp_path / "cache")
    eng.open_structure(str(BENCH / "synthetic_missing_conn_cyclic.cif"))

    lint_res = eng.lint_active_structure()
    assert lint_res["grade"] in ("A", "B", "C", "D")
    assert 0.0 <= lint_res["score"] <= 100.0
    assert lint_res["sarif"]["version"] == "2.1.0"
    assert lint_res["backends"]["gemmi"] is True
    assert lint_res["backends"]["rdkit"] is True

    fix_res = eng.fix_active_structure(out_dir=tmp_path / "fixed", stem="cleaned_cyc", strip_buffers=True)
    assert Path(fix_res["output_path"]).exists()
    assert fix_res["after"]["score"] >= 0.0


def test_a2_developability_greenlight_and_sap_patent_guard(tmp_path: Path):
    eng = StudioEngine(cache_dir=tmp_path / "cache")
    eng.open_structure(str(BENCH / "5O45.cif"))
    dev = eng.assess_developability()

    assert dev["overall_status"] in ("GREEN", "AMBER", "RED")
    assert "US9922164B2" in dev["compliance_guard"]["sap_patent_avoided"]
    assert dev["compliance_guard"]["gpl_or_noncommercial_used"] is False
    assert dev["physicochem"]["mw_da"] > 1000
    assert "psh_proxy" in dev["tap_surface_patches"]
    assert len(dev["surface_heatmap"]["residues"]) > 0

    pockets = eng.detect_pockets()
    assert pockets["receptor_chain"] is not None
    ddg = eng.scan_ddg_proxy(max_positions=4)
    assert len(ddg["alphabet"]) == 20


def test_a2_clean_peptide_db_mount_and_cofold_compiler_and_audit(tmp_path: Path):
    # Verify real commercial-clean DB mounts cleanly in strictly read-only mode if present on this machine
    if CLEAN_DB_DIR.exists():
        adapter = ModificationCatalogAdapter(db_dir=CLEAN_DB_DIR)
        assert adapter.available is True
        assert adapter.is_clean_edition is True
        st = adapter.stats()
        assert st["merged_modifications"] == 277
        assert st["scout_methods"] == 150
        assert st["verified_structures"] == 98
        assert st["compliance"]["commercial_clean_verified"] is True
        assert st["compliance"]["unimod_bundled"] is False
        assert st["compliance"]["cycpept_rows"] == 0
        monomers = adapter.list_monomers(query="MLE", limit=10)
        assert any(m.get("code_or_cid") == "MLE" for m in monomers)

    # Compile modified + cyclic peptide (with both wwPDB CCD and custom Ketcher SMILES userCCD)
    spec = PeptideDesignSpec(
        name="macro_test",
        peptide_chain_id="B",
        sequence="ACDEFGHIKLC",
        n_term_cap="ACE",
        c_term_cap="NH2",
        modifications=[
            PeptideModificationSpec(position=2, ccd_code="AIB"),
            PeptideModificationSpec(position=5, ccd_code="MLE"),
            PeptideModificationSpec(position=8, custom_smiles="CC(C)C[C@H](NC)C(=O)O", custom_name="NMeLeuCustom"),
        ],
        bridges=[
            CyclizationBridgeSpec(bridge_type="disulfide", pos1=2, pos2=11, atom1="SG", atom2="SG"),
            CyclizationBridgeSpec(bridge_type="head_to_tail", pos1=1, pos2=11),
        ],
        receptors=[ReceptorChainSpec(id="A", sequence="MKTAYIAKQRQISFVKSHFSRQ")],
    )
    compiled = compile_peptide_cofold(spec)
    boltz_parsed = yaml.safe_load(compiled["boltz2_yaml"])
    assert boltz_parsed["version"] == 1
    assert any(s.get("protein", {}).get("cyclic") is True for s in boltz_parsed["sequences"])
    assert len(boltz_parsed["constraints"]) == 1

    ptx_parsed = json.loads(compiled["protenix_v1_json"])
    assert ptx_parsed[0]["schema_target"] == "protenix_v1_apache2"
    af3_parsed = json.loads(compiled["af3_json"])
    assert af3_parsed["dialect"] == "alphafold3"
    assert "userCCD" in af3_parsed and "data_U01" in af3_parsed["userCCD"]
    assert compiled["helm"].startswith("PEPTIDE1{")
    assert "Est_MW_Da" in compiled["cro_synthesis_csv"]

    # 3D chirality & ring-closure audit on synthetic cyclic structure
    eng = StudioEngine(cache_dir=tmp_path / "cache")
    eng.open_structure(str(BENCH / "synthetic_missing_conn_cyclic.cif"))
    audit = eng.audit_active_peptide()
    assert audit["residue_count"] > 0
    assert "chirality_issues" in audit


def test_a1_a2_fastapi_routes_enforced_with_session_token(tmp_path: Path):
    eng = StudioEngine(cache_dir=tmp_path / "cache")
    eng.open_structure(str(BENCH / "1M17.cif"))
    app = create_app(engine=eng, session_token="test-tok-123")
    client = TestClient(app)

    # All new API routes reject missing token with 403
    assert client.get("/api/struct/lint").status_code == 403
    assert client.post("/api/developability", json={}).status_code == 403
    assert client.post("/api/peptide/compile", json={"spec": {}}).status_code == 403

    hdr = {"X-FigMOL-Token": "test-tok-123"}
    assert client.get("/api/struct/lint", headers=hdr).status_code == 200
    assert client.post("/api/developability", json={}, headers=hdr).status_code == 200
    assert client.get("/api/peptide/monomers", headers=hdr).status_code == 200
    assert client.get("/api/plugins/pockets", headers=hdr).status_code == 200
    assert client.post("/api/interactions/diff", json={"variant_path_or_id": str(BENCH / "1M17.cif")}, headers=hdr).status_code == 200
