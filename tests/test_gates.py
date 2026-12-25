"""Self-contained cross-platform 4-Gate acceptance tests for FigMOL (Windows, Linux, macOS)."""

from __future__ import annotations

import asyncio
import hashlib
import json
import sqlite3
import sys
import xml.etree.ElementTree as ET
from pathlib import Path

import gemmi
import pytest
from fastapi.routing import APIRoute
from fastapi.testclient import TestClient
from mcp import ClientSession, StdioServerParameters
from mcp.client.stdio import stdio_client
from PIL import Image

from figmol.adapters.headless_renderer import HeadlessRenderer, build_browser_launch_options
from figmol.engine import StudioEngine, validate_safe_out_dir, validate_safe_stem
from figmol.mcp_server.server import install_mcp_config
from figmol.science.structure import validate_pae_matrix
from figmol.server.app import create_app
from figmol.spec.models import TemplateRecipe

ROOT = Path(__file__).resolve().parents[1]
BENCH = ROOT / "benchmarks"


def _sha256(path: Path) -> str:
    return hashlib.sha256(path.read_bytes()).hexdigest().lower()


def _platform_protected_dir() -> str:
    if sys.platform == "win32":
        return r"C:\Windows\System32"
    if sys.platform == "darwin":
        return "/System"
    return "/etc"


def _create_synthetic_mod_db(db_dir: Path) -> Path:
    """Create a self-contained test SQLite modification database matching the optional adapter schema."""
    db_path = db_dir / "peptide_chem_mod_db.sqlite"
    with sqlite3.connect(db_path) as con:
        con.execute(
            """
            CREATE TABLE modifications (
                mod_id TEXT PRIMARY KEY,
                category TEXT,
                subcategory TEXT,
                method_name_zh TEXT,
                method_name_en TEXT,
                chemical_mechanism TEXT,
                structural_change_or_smiles TEXT,
                synthesis_strategy TEXT,
                primary_goal TEXT,
                secondary_effects TEXT,
                validation_level TEXT,
                quantitative_evidence TEXT,
                tradeoffs_and_pitfalls TEXT,
                representative_molecules TEXT,
                source_type TEXT,
                citation_or_patent_no TEXT,
                year INTEGER,
                source_url TEXT,
                verification_status TEXT,
                notes TEXT
            )
            """
        )
        con.execute(
            """
            CREATE TABLE source_distillations (
                source_id TEXT PRIMARY KEY,
                title TEXT
            )
            """
        )
        rows = [
            (
                "MOD-001",
                "Half-life extension",
                "Lipidation",
                "C18 脂肪二酸-γGlu-2xOEG 侧链脂化",
                "C18 diacid-gammaGlu-2xOEG acylation",
                "Reversible albumin binding",
                "O=C(O)CCCCCCCCCCCCCCCCC(=O)N",
                "SPPS orthogonal Alloc/ivDde deprotection",
                "Half-life extension",
                "Improved protease resistance",
                "Approved Drug",
                "GLP-1 t1/2 extended from ~2 min to ~168 h",
                "Avoid lipidating core receptor-binding residues",
                "Semaglutide",
                "Patent/Drug",
                "US8129343B2",
                2017,
                "https://patents.google.com/patent/US8129343B2",
                "verified",
                "Synthetic fixture entry",
            ),
            (
                "MOD-002",
                "Backbone",
                "N-methylation",
                "骨架选择性 N-甲基化",
                "Selective backbone N-methylation",
                "Hydrogen-bond donor masking for permeability",
                "CN",
                "SPPS Fmoc-N-Me-AA coupling",
                "Oral permeability and protease stability",
                "Conformation locking",
                "Approved Drug",
                "Enhances passive membrane permeability in cyclic peptides",
                "Can disrupt critical intermolecular backbone H-bonds",
                "Cyclosporin A",
                "Literature",
                "10.1021/jm00001a001",
                1993,
                "https://doi.org/10.1021/jm00001a001",
                "verified",
                "Synthetic fixture entry",
            ),
            (
                "MOD-003",
                "Cyclization",
                "Thioether",
                "氯乙酰-半胱氨酸硫醚大环化",
                "Chloroacetyl-Cys thioether macrocyclization",
                "Irreversible thioether ring closure",
                "SCC(=O)N",
                "RaPID / SPPS base-promoted cyclization",
                "Protease resistance and affinity maturation",
                "Redox stability vs disulfide",
                "Clinical",
                "Stable under reducing intracellular conditions",
                "Ring size must match target binding cleft",
                "Peptide-57",
                "Literature",
                "10.1002/anie.201707707",
                2017,
                "https://doi.org/10.1002/anie.201707707",
                "verified",
                "Synthetic fixture entry",
            ),
        ]
        con.executemany(
            "INSERT INTO modifications VALUES (?,?,?,?,?,?,?,?,?,?,?,?,?,?,?,?,?,?,?,?)",
            rows,
        )
        con.commit()
    return db_path


# ==============================================================================
# GATE 1: STRICT SCIENTIFIC CORRECTNESS
# ==============================================================================


def test_gate1_1m17_true_hbond_chemistry_and_erlotinib_2d_aromaticity(tmp_path: Path):
    eng = StudioEngine(cache_dir=tmp_path / "cache")
    payload = eng.open_structure(str(BENCH / "1M17.cif"), template_id="T2_pocket_2d_split")

    ins = payload["inspect"]
    assert ins["source_kind"] == "experimental"
    assert ins["partner_kind"] == "ligand"
    assert ins["default_partner_resname"] == "AQ4"

    contacts = payload["interactions"]["contacts"]
    hbonds = [c for c in contacts if c["kind"] == "HBond"]
    hb_pairs = {(c["partner_atom"], c["receptor_resname"], c["receptor_auth_seq"], c["receptor_atom"]) for c in hbonds}

    # MUST find Erlotinib canonical kinase hinge H-bond to Met769 backbone NH
    assert any(rname == "MET" and rseq == 769 and ratom == "N" for _, rname, rseq, ratom in hb_pairs), (
        f"Missing canonical EGFR Met769 hinge H-bond; got {hb_pairs}"
    )
    # MUST NOT emit chemically impossible acceptor-acceptor O...O fake H-bonds (Pro770.O, Leu694.O)
    assert not any(rname == "PRO" and rseq == 770 and ratom == "O" for _, rname, rseq, ratom in hb_pairs)
    assert not any(rname == "LEU" and rseq == 694 and ratom == "O" for _, rname, rseq, ratom in hb_pairs)

    # WaterBridge MUST expose separate d1/d2 leg distances (never misleading sum > 5 A)
    for wb in [c for c in contacts if c["kind"] == "WaterBridge"]:
        assert wb["distance"] <= 3.45
        assert wb["d1_angstrom"] <= 3.45 and wb["d2_angstrom"] <= 3.45

    # Erlotinib 2D diagram MUST preserve TRUE aromaticity (>=11 aromatic bonds + C#C triple + 3 rings)
    l2d = payload["interactions"]["layout_2d"]
    assert l2d["mode"] == "ligand_2d"
    assert len([b for b in l2d["bonds"] if b["order"] == 1.5]) >= 11
    assert len([b for b in l2d["bonds"] if b["order"] == 3]) >= 1
    assert len(l2d.get("aromatic_rings", [])) >= 3

    cpx = eng.active_complex
    assert cpx is not None
    assert sum(1 for r in cpx.residues if r.is_polymer and r.auth_seq_id != r.label_seq_id) > 50


def test_gate1_methods_strictly_matches_displayed_content(tmp_path: Path):
    eng = StudioEngine(cache_dir=tmp_path / "cache")
    p7 = eng.open_structure(str(BENCH / "1CWA.cif"), template_id="T7_goodsell_illustrative")
    m7 = p7["methods_snippet"].lower()
    assert "flat-shaded" in m7 or "ssao" in m7
    assert "halogen" not in m7 and "cation–π" not in m7 and "cation-pi" not in m7

    p3 = eng.open_structure(str(BENCH / "6M0J.cif"), template_id="T3_surface_physicochem")
    m3 = p3["methods_snippet"].lower()
    assert "formal charge" in m3 and "rather than poisson" in m3

    p6 = eng.open_structure(str(BENCH / "5O45.cif"), template_id="T6_cyclic_modification")
    m6 = p6["methods_snippet"]
    if p6["interactions"]["summary_counts"].get("IMHB", 0) > 0:
        assert "IMHB" in m6
    if p6["interactions"]["summary_counts"].get("WaterBridge", 0) > 0:
        assert "water bridges" in m6.lower()


def test_gate1_cyclic_closure_auto_repair_synthetic_fixture(tmp_path: Path):
    eng = StudioEngine(cache_dir=tmp_path / "cache")
    payload = eng.open_structure(
        str(BENCH / "synthetic_missing_conn_cyclic.cif"), template_id="T6_cyclic_modification"
    )
    ins = payload["inspect"]
    assert len(ins["repaired_cyclic_bonds"]) == 1
    rep = ins["repaired_cyclic_bonds"][0]
    assert rep["repaired"] is True and rep["confidence"] == "high"
    assert 1.1 <= rep["distance_angstrom"] <= 2.1
    assert "restored" in payload["methods_snippet"].lower()
    assert eng.active_complex is not None
    served_txt = eng.active_complex.served_cif_path.read_text(encoding="utf-8")
    assert "_struct_conn" in served_txt and "ps_cov_1" in served_txt


def test_gate1_predicted_plddt_pae_integrity(tmp_path: Path):
    eng = StudioEngine(cache_dir=tmp_path / "cache")
    payload = eng.open_structure(
        str(BENCH / "synthetic_predicted_demo.cif"), template_id="T5_ai_confidence_pae"
    )
    ins = payload["inspect"]
    assert ins["source_kind"] == "predicted"
    assert ins["plddt_detected"] is True
    assert ins["has_pae"] is True
    assert ins["pae_validation"]["valid"] is True
    assert ins["pae_validation"]["diag_max"] <= 0.1
    assert ins["pae_validation"]["max_asymmetry"] <= 0.5

    assert validate_pae_matrix([[10.8, 5.0], [5.0, 9.2]])["valid"] is False

    mvs_str = json.dumps(payload["mvs_primary"])
    assert "#0053D6" in mvs_str and "#FF7D45" in mvs_str
    assert "pLDDT" in payload["methods_snippet"]


def test_gate1_low_plddt_annotation_degradation_and_nonstandard_ccd_casing(tmp_path: Path):
    st = gemmi.read_structure(str(BENCH / "5O45.cif"))
    if "_exptl.method" in st.info:
        del st.info["_exptl.method"]
    st.info["_struct.title"] = "Synthetic Low-Confidence Predicted Fixture (from 5O45)"
    for ch in st[0]:
        for r in ch.get_polymer():
            val = 46.0 if ch.name == "B" else 93.0
            for a in r:
                a.b_iso = val
    low_cif = tmp_path / "synthetic_low_plddt_pred.cif"
    st.make_mmcif_document().write_file(str(low_cif))

    eng = StudioEngine(cache_dir=tmp_path / "cache")
    payload = eng.open_structure(str(low_cif), template_id="T6_cyclic_modification")
    all_labels = [c["partner_label"] for c in payload["interactions"]["contacts"]] + [
        c["receptor_label"] for c in payload["interactions"]["contacts"]
    ]
    assert any("CCS13" in lbl for lbl in all_labels)
    assert not any("Ccs13" in lbl or "Mea2" in lbl for lbl in all_labels)

    w, h = payload["layout_pixels"]["panels"]["primary"][2], payload["layout_pixels"]["panels"]["primary"][3]
    fake_proj = {
        k: [w * (0.25 + 0.5 * ((i * 29) % 100) / 100.0), h * (0.22 + 0.5 * ((i * 47) % 100) / 100.0)]
        for i, k in enumerate(payload["anchors_3d"])
    }
    svg, placed = eng.compose_svg_from_projections(projected_primary=fake_proj)
    assert any(p["text"].endswith("*") for p in placed)
    assert "pLDDT &lt; 70" in svg
    assert "~" in svg and "#D97706" in svg
    assert "flagged as low-confidence" in payload["methods_snippet"]


def test_gate1_superposition_vdw_blocking_geometry_t4(tmp_path: Path):
    eng = StudioEngine(cache_dir=tmp_path / "cache")
    payload = eng.open_structure(
        str(BENCH / "6M0J.cif"),
        template_id="T4_epitope_superposition",
        mobile_path_or_id=str(BENCH / "7C8V.cif"),
    )
    sup = payload["superposition"]
    assert sup is not None
    assert sup["ca_rmsd"] < 1.5
    assert sup["aligned_ca_count"] >= 150
    assert sup["clashing_binder_residues"] >= 5
    assert sup["epitope_overlap_pct"] > 10.0
    assert "van der waals overlap" in payload["methods_snippet"].lower()


# ==============================================================================
# GATE 2: TEMPLATE REPLAY, NL DPI RESPECT, VECTOR SVG & 600 DPI CONSISTENCY
# ==============================================================================


def test_gate2_template_roundtrip_undo_and_nl_dpi_preserved(tmp_path: Path):
    eng = StudioEngine(cache_dir=tmp_path / "cache", user_templates_dir=tmp_path / "tpls")
    eng.open_structure(str(BENCH / "5O45.cif"), template_id="T1_overview_inset")
    p_nl = eng.apply_nl_command("切换为 T2 双拼，配色用色盲友好，600 DPI")
    assert p_nl["spec"]["template_id"] == "T2_pocket_2d_split"
    assert p_nl["spec"]["palette"] == "okabe_ito_safe"
    assert p_nl["spec"]["layout"]["dpi"] == 600

    saved = eng.write_template("lab_custom_okabe", "Custom Okabe Split")
    assert Path(saved["saved_path"]).exists()
    p2 = eng.open_structure(str(BENCH / "1M17.cif"), template_id="lab_custom_okabe")
    assert p2["spec"]["palette"] == "okabe_ito_safe" and p2["spec"]["layout"]["dpi"] == 600

    prev_tpl = eng.spec.template_id
    eng.apply_template("T7_goodsell_illustrative")
    assert eng.spec.template_id == "T7_goodsell_illustrative"
    eng.undo()
    assert eng.spec.template_id == prev_tpl
    eng.redo()
    assert eng.spec.template_id == "T7_goodsell_illustrative"


def test_gate2_svg_vector_editability_and_zero_label_overlap(tmp_path: Path):
    eng = StudioEngine(cache_dir=tmp_path / "cache")
    payload = eng.open_structure(str(BENCH / "5O45.cif"), template_id="T2_pocket_2d_split")
    w, h = payload["layout_pixels"]["panels"]["primary"][2], payload["layout_pixels"]["panels"]["primary"][3]
    fake_proj = {
        k: [w * (0.3 + 0.4 * ((idx * 37) % 100) / 100.0), h * (0.25 + 0.5 * ((idx * 53) % 100) / 100.0)]
        for idx, k in enumerate(payload["anchors_3d"])
    }
    svg, placed = eng.compose_svg_from_projections(projected_primary=fake_proj)

    root = ET.fromstring(svg)
    assert root.tag.endswith("svg")
    texts = [el.text for el in root.iter() if el.tag.endswith("text") and el.text]
    assert len(texts) >= 4 and "Arial" in svg
    for p in placed:
        assert "(" in p["text"] and ")" in p["text"]
    for i in range(len(placed)):
        for j in range(i + 1, len(placed)):
            a, b = placed[i], placed[j]
            ox = (a["bw"] + b["bw"]) * 0.5 - abs(a["x"] - b["x"])
            oy = (a["bh"] + b["bh"]) * 0.5 - abs(a["y"] - b["y"])
            assert not (ox > 0 and oy > 0)


@pytest.mark.browser
def test_gate2_600dpi_four_way_reproducibility_consistency(tmp_path: Path):
    eng = StudioEngine(cache_dir=tmp_path / "cache")
    eng.open_structure(str(BENCH / "1M17.cif"), template_id="T8_pocket_single_col")
    r = HeadlessRenderer(eng)
    try:
        res = r.render_figure_bundle(tmp_path / "out", stem="t8_600", dpi_override=600)
    finally:
        r.close()

    im = Image.open(res["composite_png"])
    png_dpi = round(im.info["dpi"][0])
    recipe = TemplateRecipe.from_yaml(Path(res["recipe_yaml"]).read_text(encoding="utf-8"))
    methods = Path(res["methods_txt"]).read_text(encoding="utf-8")
    prov = json.loads(Path(res["provenance_json"]).read_text(encoding="utf-8"))

    assert png_dpi == 600
    assert recipe.layout.dpi == 600
    assert prov["dpi"] == 600
    assert prov["width_px"] == im.width and prov["height_px"] == im.height
    assert f"600 DPI; {im.width} × {im.height} px" in methods


# ==============================================================================
# GATE 3: REAL STDIO MCP SERVER, SESSION ISOLATION & PATH TRAVERSAL GUARDS
# ==============================================================================


def test_gate3_workbuddy_mcp_installer_preserves_existing(tmp_path: Path):
    cfg = tmp_path / "mcp.json"
    cfg.write_text(json.dumps({"mcpServers": {"other-tool": {"command": "echo", "args": ["ok"]}}}), encoding="utf-8")
    res = install_mcp_config("workbuddy", config_path_override=cfg, dry_run=False)
    assert res["backup_path"] is not None and Path(res["backup_path"]).exists()
    updated = json.loads(cfg.read_text(encoding="utf-8"))
    assert "other-tool" in updated["mcpServers"] and "figmol" in updated["mcpServers"]


def test_gate3_real_stdio_mcp_end_to_end(tmp_path: Path):
    async def _run() -> None:
        params = StdioServerParameters(command=sys.executable, args=["-m", "figmol.mcp_server"])
        async with stdio_client(params) as (read, write), ClientSession(read, write) as session:
            await session.initialize()
            tools_resp = await session.list_tools()
            names = {t.name for t in tools_resp.tools}
            expected = {
                "inspect_structure", "list_templates", "get_state", "undo",
                "apply_template", "write_template", "analyze_interactions",
                "natural_language_edit", "query_modifications", "render_figure",
            }
            assert expected <= names

            r_app = await session.call_tool(
                "apply_template",
                {"path_or_id": str(BENCH / "5O45.cif"), "template_id": "T6_cyclic_modification", "session_id": "sess_a"},
            )
            assert not getattr(r_app, "is_error", False)

            # Pure read-only analyze_interactions
            r_ana = await session.call_tool(
                "analyze_interactions",
                {"path_or_id": str(BENCH / "1M17.cif"), "hbond_cutoff": 2.8, "session_id": "sess_a"},
            )
            assert not getattr(r_ana, "is_error", False)

            # Session isolation
            r_st_b = await session.call_tool("get_state", {"session_id": "sess_b"})
            assert json.loads(r_st_b.content[0].text)["loaded"] is False

            # NL edit + undo
            r_nl = await session.call_tool(
                "natural_language_edit",
                {"instruction": "切换为 T2 双拼，配色 JMC，600 DPI", "session_id": "sess_a"},
            )
            assert not getattr(r_nl, "is_error", False) and "600" in r_nl.content[0].text
            r_un = await session.call_tool("undo", {"session_id": "sess_a"})
            assert not getattr(r_un, "is_error", False) and "T6_cyclic_modification" in r_un.content[0].text

            # Reject protected OS system dir AND stem path traversal ("../escaped")
            r_bad_dir = await session.call_tool(
                "render_figure",
                {"out_dir": _platform_protected_dir(), "stem": "bad", "session_id": "sess_a"},
            )
            assert getattr(r_bad_dir, "is_error", False) or "refused" in r_bad_dir.content[0].text.lower()

            r_bad_stem = await session.call_tool(
                "render_figure",
                {"out_dir": str(tmp_path / "safe_out"), "stem": "../escaped", "session_id": "sess_a"},
            )
            assert getattr(r_bad_stem, "is_error", False) or "invalid" in r_bad_stem.content[0].text.lower()

    asyncio.run(_run())


# ==============================================================================
# GATE 4: SECURITY, SANDBOX, OFFLINE MODE & SELF-CONTAINED READ-ONLY DB CONTRACT
# ==============================================================================


def test_gate4_browser_sandbox_enabled_by_default(monkeypatch: pytest.MonkeyPatch):
    monkeypatch.delenv("FIGMOL_NO_SANDBOX", raising=False)
    opts = build_browser_launch_options()
    assert opts["chromium_sandbox"] is True
    assert "--no-sandbox" not in opts["args"]

    monkeypatch.setenv("FIGMOL_NO_SANDBOX", "1")
    opts_off = build_browser_launch_options()
    assert opts_off["chromium_sandbox"] is False


def test_gate4_stem_and_out_dir_traversal_guards(tmp_path: Path):
    for bad_stem in ("../escape", "..\\escape", "a/b", "a\\b", ".hidden", "", "bad name"):
        with pytest.raises(ValueError):
            validate_safe_stem(bad_stem)
    assert validate_safe_stem("fig2a_600dpi") == "fig2a_600dpi"
    with pytest.raises(ValueError):
        validate_safe_out_dir(_platform_protected_dir())
    for bad_dir in (
        r"\\?\C:\Windows\System32",
        r"\\server\share\out",
        str(Path.home() / ".ssh"),
        str(Path.home() / ".aws"),
        str(Path.home() / ".docker"),
        str(Path.home() / ".config" / "gh"),
    ):
        with pytest.raises(ValueError):
            validate_safe_out_dir(bad_dir)
    ok_dir = validate_safe_out_dir(tmp_path / "figs")
    assert ok_dir == (tmp_path / "figs").resolve()


def test_gate4_fastapi_strict_token_and_path_validation(tmp_path: Path):
    eng = StudioEngine(cache_dir=tmp_path / "cache")
    eng.open_structure(str(BENCH / "1M17.cif"), template_id="T2_pocket_2d_split")
    assert eng.active_complex is not None
    sha_prefix = eng.active_complex.sha256[:16]
    app = create_app(engine=eng, session_token="secret-local-token-xyz")
    client = TestClient(app)

    h_resp = client.get("/api/health")
    assert h_resp.status_code == 200
    assert "loaded" not in h_resp.json()

    checked_routes = 0
    for route in app.routes:
        if not isinstance(route, APIRoute):
            continue
        if not route.path.startswith("/api/") or route.path == "/api/health":
            continue
        url = route.path.replace("{sha_prefix}", sha_prefix).replace("{filename}", "nonexistent.cif")
        for method in route.methods:
            if method in ("HEAD", "OPTIONS"):
                continue
            resp = client.request(method, url)
            assert resp.status_code == 403, f"Unauthenticated {method} {url} returned {resp.status_code}!"
            checked_routes += 1
    assert checked_routes >= 14

    hdr = {"X-FigMOL-Token": "secret-local-token-xyz"}
    assert client.get("/api/structure/not-a-hex-sha!!.cif", headers=hdr).status_code == 400
    assert client.get("/", headers={"Host": "evil.example.com"}).status_code == 400
    # Non-ASCII tokens must cleanly return 403 (never 500 from secrets.compare_digest)
    assert client.get("/api/state?token=中文令牌").status_code == 403
    assert client.get("/api/state", headers={"X-FigMOL-Token": "bad-token"}).status_code == 403
    # Strict same-origin CORS: another localhost port must NOT receive ACAO
    cross_origin = client.get("/", headers={"Origin": "http://localhost:9999"})
    assert "access-control-allow-origin" not in {k.lower() for k in cross_origin.headers}
    assert client.get("/docs").status_code == 404
    assert client.get("/openapi.json").status_code == 404
    assert client.get(f"/api/structure/{sha_prefix}.cif", headers=hdr).status_code == 200
    assert client.get(f"/api/structure/{sha_prefix}.cif?token=secret-local-token-xyz").status_code == 200
    assert client.get("/api/state", headers=hdr).status_code == 200
    bmarks = client.get("/api/benchmarks", headers=hdr)
    assert bmarks.status_code == 200
    assert any(item["name"] == "1M17" for item in bmarks.json()["benchmarks"])

    # Block protected OS dir and stem traversal on /api/export-repro
    assert client.post("/api/export-repro", json={"out_dir": _platform_protected_dir(), "stem": "x"}, headers=hdr).status_code == 400
    assert client.post("/api/export-repro", json={"out_dir": str(tmp_path / "ok"), "stem": "../escape"}, headers=hdr).status_code == 400


def test_gate4_offline_mode_blocks_outbound_pdb_fetch(tmp_path: Path):
    eng = StudioEngine(cache_dir=tmp_path / "cache")
    eng.store.offline = True
    assert eng.open_structure("1M17")["loaded"] is True
    assert eng.open_structure(str(BENCH / "1M17.cif"))["loaded"] is True
    with pytest.raises(RuntimeError, match="Offline mode"):
        eng.store.resolve_source("9ZZZ")


def test_gate4_optional_modification_db_contract_no_private_deps(tmp_path: Path, monkeypatch: pytest.MonkeyPatch):
    # 1. Clean machine with NO modification DB configured: degrades gracefully, leaks NO local paths!
    monkeypatch.delenv("FIGMOL_MOD_DB_DIR", raising=False)
    eng_clean = StudioEngine(cache_dir=tmp_path / "cache1")
    eng_clean.open_structure(str(BENCH / "5O45.cif"))
    stats_clean = eng_clean.mod_catalog.stats()
    assert stats_clean == {"available": False}
    assert "db_dir" not in stats_clean
    res_no_db = eng_clean.query_modifications("B", 1)
    assert res_no_db["db_available"] is False and res_no_db["risk_level"] == "HIGH"

    # 2. Self-contained synthetic SQLite fixture: verifies read-only mode=ro & SHA-256 invariance on every OS/CI!
    db_dir = tmp_path / "mod_db"
    db_dir.mkdir()
    db_file = _create_synthetic_mod_db(db_dir)
    before_sha = _sha256(db_file)

    eng_db = StudioEngine(cache_dir=tmp_path / "cache2", mod_db_dir=db_dir)
    eng_db.open_structure(str(BENCH / "5O45.cif"))
    res_db = eng_db.query_modifications("B", 1, goal="Half-life extension")
    assert res_db["db_available"] is True
    assert len(res_db["recommendations"]) >= 1
    assert "db_dir" not in eng_db.mod_catalog.stats()
    assert _sha256(db_file) == before_sha, "Read-only SQLite file hash mutated!"


# ==============================================================================
# GATE 5: V0.2.0 SCIENTIFIC RIGOR, ΔSASA, ipSAE, BATCH TRIAGE & STANDALONE HTML
# ==============================================================================


def test_gate5_v2_scientific_accuracy_fixes(tmp_path: Path):
    import numpy as np

    from figmol.science.ccd_chemistry import build_rdkit_mol_with_ccd, classify_ligand_atom_chemistry
    from figmol.science.interactions import NO_BACKBONE_NH_RES, _halogen_sigma_hole_ok
    from figmol.science.structure import select_primary_atoms

    # 1. NLE (Norleucine) must NEVER be in the N-methylated no-backbone-NH blacklist
    assert "NLE" not in NO_BACKBONE_NH_RES

    # 2. Chemical typing fixes: sulfonyl S=O is acceptor-only, cyano -C#N is acceptor-only, indole 5-ring NH is donor!
    sulf_atoms = [
        {"atom_name": "S1", "element": "S", "resname": "SLF", "coord": np.array([0.0, 0.0, 0.0]), "nbr_coords": [np.array([1.45, 0.0, 0.0])]},
        {"atom_name": "O1", "element": "O", "resname": "SLF", "coord": np.array([1.45, 0.0, 0.0]), "nbr_coords": [np.array([0.0, 0.0, 0.0])]},
    ]
    m_sulf = build_rdkit_mol_with_ccd(sulf_atoms, resname="SLF")
    classify_ligand_atom_chemistry(sulf_atoms, m_sulf)
    assert sulf_atoms[1]["is_donor"] is False and sulf_atoms[1]["is_acceptor"] is True

    cyano_atoms = [
        {"atom_name": "C1", "element": "C", "resname": "CYN", "coord": np.array([0.0, 0.0, 0.0]), "nbr_coords": [np.array([1.15, 0.0, 0.0])]},
        {"atom_name": "N1", "element": "N", "resname": "CYN", "coord": np.array([1.15, 0.0, 0.0]), "nbr_coords": [np.array([0.0, 0.0, 0.0])]},
    ]
    m_cyn = build_rdkit_mol_with_ccd(cyano_atoms, resname="CYN")
    classify_ligand_atom_chemistry(cyano_atoms, m_cyn)
    assert cyano_atoms[1]["is_donor"] is False and cyano_atoms[1]["is_acceptor"] is True

    # Pyrrole 5-membered ring: planar regular pentagon (~1.37 A bonds) -> single ring N MUST be donor!
    ang5 = [2 * np.pi * k / 5 for k in range(5)]
    rad5 = 1.18
    pyr_atoms = [
        {"atom_name": nm, "element": el, "resname": "PYR", "coord": np.array([rad5 * np.cos(a), rad5 * np.sin(a), 0.0]), "nbr_coords": []}
        for nm, el, a in zip(("N1", "C2", "C3", "C4", "C5"), ("N", "C", "C", "C", "C"), ang5, strict=True)
    ]
    m_pyr = build_rdkit_mol_with_ccd(pyr_atoms, resname="PYR")
    classify_ligand_atom_chemistry(pyr_atoms, m_pyr)
    assert pyr_atoms[0]["is_donor"] is True

    # 3. Halogen σ-hole asymmetry: 115° rejected, 165° accepted
    hal_atom = {"coord": np.array([0.0, 0.0, 0.0]), "nbr_coords": [np.array([-1.75, 0.0, 0.0])]}
    acc_bad = {"coord": np.array([-1.3, 2.8, 0.0]), "nbr_coords": [np.array([-1.3, 4.0, 0.0])]}
    acc_good = {"coord": np.array([3.1, 0.4, 0.0]), "nbr_coords": [np.array([3.1, 1.6, 0.0])]}
    assert _halogen_sigma_hole_ok(hal_atom, acc_bad)[0] is False
    assert _halogen_sigma_hole_ok(hal_atom, acc_good)[0] is True

    # 4. Real PDB 1M17: apolar hydrophobics exclude Asp831/Gly772, Thr766 gatekeeper water bridge found, ΔSASA > 350 Å²
    eng = StudioEngine(cache_dir=tmp_path / "cache")
    eng.open_structure(str(BENCH / "1M17.cif"), template_id="T2_pocket_2d_split")
    assert eng.active_complex is not None
    r1 = eng._compute_interactions(eng.spec, eng.active_complex)
    hy_res = {f"{c.receptor_resname}{c.receptor_auth_seq}" for c in r1.contacts if c.kind == "Hydrophobic"}
    assert "ASP831" not in hy_res and "GLY772" not in hy_res
    wb_res = {f"{c.receptor_resname}{c.receptor_auth_seq}" for c in r1.contacts if c.kind == "WaterBridge"}
    assert "THR766" in wb_res
    assert r1.buried_area_a2 > 350.0 and len(r1.steric_clashes) == 0

    # 5. Real PDB 6M0J: recovers Nature Fig. 3 Gln498-Gln42 (flagged ambiguous_flip), exact ΔSASA > 750 Å², honest angles
    eng.open_structure(str(BENCH / "6M0J.cif"), template_id="T1_overview_inset")
    assert eng.active_complex is not None
    r6 = eng._compute_interactions(eng.spec, eng.active_complex)
    hb_6 = {(c.partner_resname, c.partner_auth_seq, c.receptor_resname, c.receptor_auth_seq): c for c in r6.contacts if c.kind == "HBond"}
    assert ("GLN", 498, "GLN", 42) in hb_6
    assert hb_6[("GLN", 498, "GLN", 42)].evidence_level == "ambiguous_flip"
    assert hb_6[("GLN", 498, "GLN", 42)].angle_deg is None  # no misleading averaged angle on heavy-atom H-bond!
    assert r6.summary_counts.get("SaltBridge") == 1
    assert r6.buried_area_a2 > 750.0

    # 6. Real PDB 5O45 altloc dedup + 1CWA permeability radar (7 N-methylated amides!) + 7C8V IMGT CDRs
    eng.open_structure(str(BENCH / "5O45.cif"), template_id="T6_cyclic_modification")
    assert eng.active_complex is not None and eng.active_complex._gemmi_structure is not None
    for r in eng.active_complex._gemmi_structure[0]["A"]:
        prim = select_primary_atoms(r)
        assert len(prim) == len({a.name for a in prim})
    r5 = eng._compute_interactions(eng.spec, eng.active_complex)
    assert r5.permeability_radar.get("applicable") is True
    assert r5.permeability_radar.get("imhb_shielded_count", 0) >= 1

    eng.open_structure(str(BENCH / "1CWA.cif"), template_id="T6_cyclic_modification")
    assert eng.active_complex is not None
    r_csa = eng._compute_interactions(eng.spec, eng.active_complex)
    assert r_csa.permeability_radar.get("n_methylated_count") == 7

    eng.open_structure(str(BENCH / "7C8V.cif"), template_id="T1_overview_inset")
    assert eng.active_complex is not None
    ch_a = next(c for c in eng.active_complex.chains if c.auth_asym_id == "A")
    assert [c["name"] for c in ch_a.cdr_regions] == ["CDR1", "CDR2", "CDR3"]

    # 7. Auto-computed Dunbrack 2025 ipSAE & pDockQ2 on PAE-bearing structure
    eng.open_structure(str(BENCH / "synthetic_predicted_demo.cif"), template_id="T5_ai_confidence_pae")
    assert eng.active_complex is not None
    cm = eng.active_complex.confidence_metrics
    assert "ipsae_computed" in cm and "pdockq2" in cm and "lis" in cm


def test_gate5_batch_triage_ifp_and_standalone_html(tmp_path: Path):
    from figmol.compiler.html_exporter import export_standalone_interactive_html
    from figmol.mcp_server.server import build_mcp_server
    from figmol.science.batch_triage import export_triage_csv, triage_folder

    # 1. Batch Pose Triage + IFP Heatmap SVG + CSV + anchor_hits ranking boost
    res_no_anc = triage_folder(BENCH)
    res = triage_folder(BENCH, anchor_residues=["Met769"])
    assert res["succeeded_count"] >= 5
    assert len(res["hotspots"]) >= 5
    assert "<svg" in res["ifp_heatmap_svg"] and "Interaction Fingerprint" in res["ifp_heatmap_svg"]
    s_before = next(c["composite_score"] for c in res_no_anc["candidates"] if c["name"] == "1M17")
    s_after = next(c["composite_score"] for c in res["candidates"] if c["name"] == "1M17")
    assert s_after > s_before, "anchor_hits must boost composite_score!"
    csv_txt = export_triage_csv(res)
    assert "buried_area_a2" in csv_txt and "1M17" in csv_txt

    # 2. Single-file offline interactive HTML (accepts str cache_dir, zero external CDN, includes pocket sticks!)
    eng = StudioEngine(cache_dir=str(tmp_path / "cache"))
    eng.open_structure(str(BENCH / "1M17.cif"), template_id="T2_pocket_2d_split")
    html_file = export_standalone_interactive_html(eng, tmp_path / "share_1m17.html")
    html_txt = html_file.read_text(encoding="utf-8")
    from figmol._version import __version__

    assert "<!doctype html>" in html_txt.lower()
    assert "100% Offline Standalone HTML" in html_txt
    assert f"FigMOL v{__version__}" in html_txt and "pocket_atoms" in html_txt
    assert "<script src=" not in html_txt.lower() and "https://" not in html_txt
    assert "<svg" in html_txt and "SCENE =" in html_txt

    # 3. HTTP endpoints /api/batch/triage and /api/export-html protected by session token
    app = create_app(engine=eng, session_token="v2-secret-token")
    client = TestClient(app)
    hdr = {"X-FigMOL-Token": "v2-secret-token"}
    assert client.post("/api/batch/triage", json={}).status_code == 403
    tr_resp = client.post("/api/batch/triage", json={"folder": str(BENCH)}, headers=hdr)
    assert tr_resp.status_code == 200 and tr_resp.json()["succeeded_count"] >= 5
    ht_resp = client.post("/api/export-html", json={"stem": "test_share"}, headers=hdr)
    assert ht_resp.status_code == 200 and "100% Offline Standalone HTML" in ht_resp.text

    # 4. MCP Server exposes all 12 tools (including triage_folder & export_interactive_html)
    mcp = build_mcp_server()
    import asyncio

    tools = asyncio.run(mcp.list_tools())
    tool_names = {t.name for t in tools}
    assert {"triage_folder", "export_interactive_html", "render_figure", "query_modifications"}.issubset(tool_names)
    assert len(tool_names) >= 12


def test_gate6_surface_controls_selections_measurements_and_web_align(tmp_path: Path):
    """Verify v0.3.0 PyMOL core controls: Gaussian/ESP/Hydrophobicity surfaces, Slab/Ortho, within-R selections, free measurements & HTTP align."""
    from figmol.spec.models import SpecPatch

    eng = StudioEngine(cache_dir=tmp_path / "cache")
    eng.open_structure(str(BENCH / "1M17.cif"), template_id="T2_pocket_2d_split")

    # 1. Surface modes + Gaussian + Opacity + Ortho + Slab + NL parsing
    eng.apply_nl_command("高斯表面 疏水表面 正交 切面 30")
    assert eng.spec.layers.surface_type == "gaussian"
    assert eng.spec.layers.receptor_repr == "surface_hydrophobicity"
    assert eng.spec.postprocessing.camera_mode == "orthographic"
    assert eng.spec.postprocessing.clip_near == 30.0

    # 2. PyMOL `within 5.0 Å` selection + custom free distance measurement compiled into MVS & anchors
    eng.select_residues_within(radius_angstrom=5.0, name="Pocket5A", representation="surface", color="#F59E0B", opacity=0.6)
    assert len(eng.spec.layers.custom_selections) == 1
    assert len(eng.spec.layers.custom_selections[0].residues) >= 6

    eng.apply_patch(
        SpecPatch(
            reason="Add free measurement",
            updates={
                "layers": {
                    "custom_measurements": [
                        {
                            "id": "m_test1",
                            "label1": "A:MET769.N",
                            "coord1": [22.0, 0.2, 52.8],
                            "label2": "A:AQ4999.N2",
                            "coord2": [24.2, 1.0, 53.6],
                            "distance": 2.70,
                            "color": "#E11D48",
                        }
                    ]
                }
            },
        )
    )
    payload = eng.build_view_payload()
    assert "meas:m_test1" in payload["anchors_3d"]
    mvs_txt = str(payload["mvs_primary"])
    assert "gaussian" in mvs_txt and "Measure: A:MET769.N" in mvs_txt

    # 3. HTTP endpoints /api/selection/within and /api/superpose (7C8V + 6M0J)
    eng2 = StudioEngine(cache_dir=tmp_path / "cache2")
    eng2.open_structure(str(BENCH / "7C8V.cif"))
    app = create_app(engine=eng2, session_token="v3-tok")
    client = TestClient(app)
    hdr = {"X-FigMOL-Token": "v3-tok"}
    assert client.post("/api/selection/within", json={"radius_angstrom": 5.0}).status_code == 403
    sel_r = client.post("/api/selection/within", json={"name": "Epitope5A", "radius_angstrom": 5.0}, headers=hdr)
    assert sel_r.status_code == 200 and len(sel_r.json()["spec"]["layers"]["custom_selections"]) == 1

    sup_r = client.post("/api/superpose", json={"mobile_path_or_id": str(BENCH / "6M0J.cif")}, headers=hdr)
    assert sup_r.status_code == 200
    assert sup_r.json()["superposition"]["ca_rmsd"] < 1.5
    assert sup_r.json()["spec"]["template_id"] == "T4_epitope_superposition"


def test_gate7_camera_preservation_scenes_contacts_table_and_footprint_surface(tmp_path: Path):
    """v0.3 ergonomics & science: manual camera preservation, scene bookmarks, Supplementary Table S1, footprint surface."""
    from figmol.spec.models import CameraPose, SpecPatch

    eng = StudioEngine(cache_dir=tmp_path / "cache", user_templates_dir=tmp_path / "templates")
    eng.open_structure(str(BENCH / "1M17.cif"), template_id="T2_pocket_2d_split")
    auto_cam = eng.spec.camera
    assert auto_cam is not None and auto_cam.auto_framed

    # 1. A manually orbited camera survives later style edits WITHOUT flooding Undo
    manual = CameraPose(position=[11.0, 22.0, 33.0], target=[1.0, 2.0, 3.0], up=[0.0, 1.0, 0.0], auto_framed=False)
    depth_before = eng.history.depth
    eng.update_camera(manual, record_history=False, return_payload=False)
    assert eng.history.depth == depth_before, "live camera sync must not grow the undo stack"
    assert eng.spec.camera is not None and eng.spec.camera.position == [11.0, 22.0, 33.0]

    payload = eng.apply_patch(SpecPatch(reason="opacity", updates={"layers": {"receptor_surface_opacity": 0.5}}))
    assert payload["spec"]["camera"]["position"] == [11.0, 22.0, 33.0], "style edits must not snap back to auto-frame"
    cam_node = [c for c in payload["mvs_primary"]["root"]["children"] if c["kind"] == "camera"][0]
    assert cam_node["params"]["position"] == [11.0, 22.0, 33.0]

    # Re-opening a structure (and only that) is allowed to auto-frame again
    eng.open_structure(str(BENCH / "1M17.cif"), template_id="T2_pocket_2d_split")
    assert eng.spec.camera is not None and eng.spec.camera.auto_framed
    eng.update_camera(manual, record_history=False, return_payload=False)

    # 2. Scene bookmarks live in the FigureSpec, survive template switches, and persist into YAML
    scene = {"id": "sc_1", "name": "Hinge pocket", "camera": manual.model_dump(mode="json")}
    eng.apply_patch(SpecPatch(reason="save scene", updates={"saved_scenes": [scene]}))
    assert [s.name for s in eng.spec.saved_scenes] == ["Hinge pocket"]
    eng.apply_template("T6_cyclic_modification")
    assert [s.name for s in eng.spec.saved_scenes] == ["Hinge pocket"], "scenes must survive template switches"

    res = eng.write_template(recipe_id="scene_tpl", name="Scene template")
    recipe = TemplateRecipe.from_yaml(res["yaml"])
    assert [s.name for s in recipe.saved_scenes] == ["Hinge pocket"]
    assert recipe.saved_scenes[0].camera.position == [11.0, 22.0, 33.0]

    # 3. Supplementary Table S1 export (CSV / TSV / Markdown) matches the displayed contacts exactly
    eng.apply_template("T2_pocket_2d_split")
    report = eng._compute_interactions(eng.spec, eng.active_complex)
    csv_text = eng.export_contacts_table("csv")
    csv_rows = [r for r in csv_text.strip().splitlines() if r]
    assert len(csv_rows) == len(report.contacts) + 1
    assert csv_rows[0].startswith("#,Type,Partner chain")
    assert "Distance (A)" in csv_rows[0] and "Buried dSASA (A^2)" in csv_rows[0]
    assert "\t" in eng.export_contacts_table("tsv").splitlines()[0]
    md = eng.export_contacts_table("markdown")
    assert md.startswith("**Table S1.**") and md.count("\n|") >= len(report.contacts)
    assert "Met769" in md
    with pytest.raises(ValueError):
        eng.export_contacts_table("xlsx")

    # 4. Interface footprint & B-factor surfaces compile real graded color selectors + honest Methods
    fp = eng.apply_patch(
        SpecPatch(reason="footprint", updates={"layers": {"receptor_repr": "surface_interface", "receptor_surface_opacity": 0.95}})
    )
    mvs_txt = json.dumps(fp["mvs_primary"])
    assert '"type": "surface"' in mvs_txt
    assert "#B91C1C" in mvs_txt or "#EF4444" in mvs_txt, "footprint hot-patch colors must be compiled"
    assert "buried surface area" in fp["methods_snippet"]
    assert "#0F766E" in mvs_txt, "partner must stay contrast-safe against the crimson footprint"

    bf = eng.apply_patch(SpecPatch(reason="bfactor", updates={"layers": {"receptor_repr": "surface_bfactor"}}))
    bf_txt = json.dumps(bf["mvs_primary"])
    assert any(c in bf_txt for c in ("#1D4ED8", "#60A5FA", "#FB923C", "#DC2626"))
    assert "B-factor" in bf["methods_snippet"] or "pLDDT" in bf["methods_snippet"]

    # NL control of the new surfaces stays deterministic and offline
    eng.apply_nl_command("结合表位表面")
    assert eng.spec.layers.receptor_repr == "surface_interface"

    # 5. HTTP surface: cheap live camera sync + contacts table endpoint, both token-protected
    app = create_app(engine=eng, session_token="v4-tok")
    client = TestClient(app)
    hdr = {"X-FigMOL-Token": "v4-tok"}
    assert client.post("/api/interactions/table", json={"fmt": "csv"}).status_code == 403
    tbl = client.post("/api/interactions/table", json={"fmt": "markdown"}, headers=hdr)
    assert tbl.status_code == 200 and tbl.text.startswith("**Table S1.**")
    assert client.post("/api/interactions/table", json={"fmt": "xlsx"}, headers=hdr).status_code == 400

    depth_before = eng.history.depth
    cam_resp = client.post(
        "/api/camera",
        json={"pose": manual.model_dump(mode="json"), "record_history": False},
        headers=hdr,
    )
    assert cam_resp.status_code == 200 and cam_resp.json() == {"ok": True, "recorded_in_history": False}
    assert eng.history.depth == depth_before
    assert eng.spec.camera is not None and eng.spec.camera.position == [11.0, 22.0, 33.0]


def test_gate8_duplicate_ligand_selection_cache_eviction_and_safe_html_table(tmp_path: Path):
    """v0.4 hardening: duplicate-ligand disambiguation, empty-report LRU eviction, XSS-safe HTML table, MCP path guards."""
    from figmol.compiler.html_exporter import export_standalone_interactive_html
    from figmol.spec.models import SpecPatch

    eng = StudioEngine(cache_dir=tmp_path / "cache")
    eng.open_structure(str(BENCH / "1M17.cif"), template_id="T2_pocket_2d_split")
    cpx = eng.active_complex
    assert cpx is not None

    # 1. A ligand copy is addressable by (resname, auth_seq, icode) so duplicates on one chain stay distinguishable
    lig = next(lg for ch in cpx.chains for lg in ch.ligands if lg["heavy_atoms"] >= 6)
    lig_chain = next(ch.auth_asym_id for ch in cpx.chains if lig in ch.ligands)
    eng.apply_patch(
        SpecPatch(
            reason="pick ligand copy",
            updates={
                "partner_chain": lig_chain,
                "partner_resname": lig["resname"],
                "partner_auth_seq": lig["auth_seq_id"],
                "partner_icode": lig.get("icode", ""),
            },
        )
    )
    assert eng.spec.partner_auth_seq == lig["auth_seq_id"], "explicit ligand copy must survive the patch"
    report = eng._compute_interactions(eng.spec, cpx)
    assert report.contacts, "the explicitly selected ligand copy must still produce contacts"
    assert {c.partner_auth_seq for c in report.contacts} == {lig["auth_seq_id"]}

    # Patching only the resname still resets the copy pointer (auto-pick the default copy)
    eng.apply_patch(SpecPatch(reason="reset copy", updates={"partner_resname": lig["resname"]}))
    assert eng.spec.partner_auth_seq is None and eng.spec.partner_icode == ""

    # 2. Empty reports (missing chain pair) must honour LRU eviction instead of growing the cache forever
    rules = eng.spec.interactions.model_copy(deep=True)
    for i in range(80):
        rules.hbond_cutoff = 2.5 + i * 0.01
        eng.interactions.analyze(cpx, rules, receptor_chain="A", partner_chain="ZZ-missing")
    assert len(eng.interactions._cache) <= eng.interactions._max_cache

    # 3. The standalone HTML builds its CONTACTS table with DOM helpers, never raw innerHTML interpolation
    html_txt = export_standalone_interactive_html(eng, tmp_path / "share_safe.html").read_text(encoding="utf-8")
    assert "tbl.innerHTML" not in html_txt
    assert "tbl.replaceChildren(" in html_txt and "textContent" in html_txt

    # 4. Every built-in T1-T8 recipe ships an English description so EN mode leaves zero Chinese behind
    builtin = [r for r in eng.templates.list_recipes() if r.id.startswith("T")]
    assert len(builtin) >= 8
    for r in builtin:
        assert r.description_en, f"{r.id} is missing description_en"
        assert not any("\u4e00" <= c <= "\u9fff" for c in r.description_en), f"{r.id} description_en must be pure English"
    tpl_payload = {t["id"]: t for t in eng.build_view_payload()["templates"]}
    assert tpl_payload["T2_pocket_2d_split"]["description_en"].startswith("The J. Med. Chem.")

    # 5. MCP export_contacts_table keeps every write inside the validated directory
    import figmol.mcp_server.server as mcp_mod

    assert "safe_child_path" in Path(mcp_mod.__file__).read_text(encoding="utf-8")
    with pytest.raises(ValueError):
        validate_safe_stem("../escape")


def test_gate9_v04_diff3d_bioassembly_and_pptx(tmp_path: Path):
    """v0.4.0: 3D Δ-Diff overlay + ΔΔSASA surface, ASU vs BioAssembly 1 toggle, zero-dep editable .pptx & 18 MCP tools."""
    import base64
    import io
    import xml.etree.ElementTree as ET
    import zipfile

    import gemmi
    from PIL import Image

    eng = StudioEngine(cache_dir=tmp_path / "cache")
    eng.open_structure(str(BENCH / "1M17.cif"), template_id="T2_pocket_2d_split")

    # 1. Create a slightly shifted variant of 1M17 so Δ-Diff has real gained/lost/shifted contacts & ΔΔSASA
    st_var = gemmi.read_structure(str(BENCH / "1M17.cif"))
    for ch in st_var[0]:
        for res in ch:
            if res.name == "AQ4":
                for atom in res:
                    atom.pos = gemmi.Position(atom.pos.x + 1.15, atom.pos.y - 0.65, atom.pos.z + 0.4)
    var_path = tmp_path / "1M17_variant.cif"
    st_var.make_mmcif_document().write_file(str(var_path))

    diff_payload = eng.apply_diff_3d_overlay(str(var_path))
    assert diff_payload["active_diff"] is not None
    diff_contacts = diff_payload["active_diff"]["diff_contacts"]
    assert len(diff_contacts) > 0
    assert all(len(d.get("partner_coord", [])) == 3 and len(d.get("receptor_coord", [])) == 3 for d in diff_contacts)
    mvs_txt = json.dumps(diff_payload["mvs_primary"])
    assert "#059669" in mvs_txt or "#DC2626" in mvs_txt, "3D Δ-Diff tubes or ΔΔSASA surface colors missing from MVS"
    assert "Δ-difference contact overlay" in diff_payload["methods_snippet"]
    svg_diff, _ = eng.compose_svg_from_projections(projected_primary={})
    assert "+Gained" in svg_diff and "−Lost" in svg_diff

    # 2. Zero-dependency native editable .pptx (3 slides when active_diff is on, 2 slides when cleared)
    img_buf = io.BytesIO()
    Image.new("RGB", (960, 540), (248, 250, 252)).save(img_buf, format="PNG")
    png_bytes = img_buf.getvalue()

    pptx_3 = eng.export_pptx_slide(png_bytes, out_path=tmp_path / "deck_with_diff.pptx")
    with zipfile.ZipFile(io.BytesIO(pptx_3)) as zf:
        names = set(zf.namelist())
        assert {
            "ppt/slides/slide1.xml",
            "ppt/slides/slide2.xml",
            "ppt/slides/slide3.xml",
            "ppt/notesSlides/notesSlide1.xml",
            "ppt/notesMasters/notesMaster1.xml",
            "ppt/media/image1.png",
        } <= names
        for nm in names:
            if nm.endswith(".xml") or nm.endswith(".rels"):
                ET.fromstring(zf.read(nm))
        # Strictly verify ECMA-376 <a:fmtScheme> minOccurs=3 rule (prevents MS PowerPoint repair dialog!)
        theme_root = ET.fromstring(zf.read("ppt/theme/theme1.xml"))
        ns = {"a": "http://schemas.openxmlformats.org/drawingml/2006/main"}
        for tag in ("fillStyleLst", "lnStyleLst", "effectStyleLst", "bgFillStyleLst"):
            lst = theme_root.find(f".//a:{tag}", ns)
            assert lst is not None and len(list(lst)) >= 3, f"ECMA-376 requires >=3 children in {tag}"
        assert b"notesMaster" in zf.read("ppt/presentation.xml")
        assert b"<a:tbl>" in zf.read("ppt/slides/slide2.xml")
        assert b"DiffTable" in zf.read("ppt/slides/slide3.xml")
        assert "Δ-difference contact overlay" in zf.read("ppt/notesSlides/notesSlide1.xml").decode("utf-8")

    # Reject AlphaFold ID path traversal payloads before cache/HTTP access
    with pytest.raises(ValueError, match="Invalid AlphaFold"):
        eng.store.resolve_source("AF-../../evil")

    cleared = eng.clear_diff_3d_overlay()
    assert cleared["active_diff"] is None
    pptx_2 = eng.export_pptx_slide(png_bytes)
    with zipfile.ZipFile(io.BytesIO(pptx_2)) as zf:
        names2 = set(zf.namelist())
        assert "ppt/slides/slide2.xml" in names2 and "ppt/slides/slide3.xml" not in names2

    # 3. Biological Assembly (ASU vs BioAssembly 1) expansion on a synthetic crystallographic homodimer
    st_dim = gemmi.read_structure(str(BENCH / "1M17.cif"))
    st_dim.assemblies.clear()
    asm = gemmi.Assembly("1")
    gen = gemmi.Assembly.Gen()
    gen.chains = ["A"]
    op1 = gemmi.Assembly.Operator()
    op1.name = "1"
    op1.transform = gemmi.Transform()
    op2 = gemmi.Assembly.Operator()
    op2.name = "2"
    op2.transform = gemmi.Transform(gemmi.Mat33([[-1, 0, 0], [0, 1, 0], [0, 0, -1]]), gemmi.Vec3(80.0, 0.0, 0.0))
    gen.operators.append(op1)
    gen.operators.append(op2)
    asm.generators.append(gen)
    st_dim.assemblies.append(asm)
    dim_cif = tmp_path / "synthetic_homodimer.cif"
    st_dim.make_mmcif_document().write_file(str(dim_cif))

    asu_view = eng.open_structure(str(dim_cif), template_id="T1_overview_inset")
    assert asu_view["inspect"]["has_bioassembly"] is True
    assert asu_view["inspect"]["bioassembly_chain_count"] == 2
    assert asu_view["inspect"]["active_assembly_mode"] == "asu"
    assert len([c for c in asu_view["inspect"]["chains"] if c["polymer_length"] > 0]) == 1

    bio_view = eng.switch_assembly_mode("bioassembly")
    assert bio_view["inspect"]["active_assembly_mode"] == "bioassembly"
    assert len([c for c in bio_view["inspect"]["chains"] if c["polymer_length"] > 0]) == 2
    assert "asm=bioassembly" in json.dumps(bio_view["mvs_primary"])
    assert "BioAssembly 1" in bio_view["methods_snippet"]

    back_asu = eng.switch_assembly_mode("asu")
    assert back_asu["inspect"]["active_assembly_mode"] == "asu"
    assert len([c for c in back_asu["inspect"]["chains"] if c["polymer_length"] > 0]) == 1

    # 4. Token-protected FastAPI endpoints for v0.4.0 features
    app = create_app(engine=eng, session_token="v04-tok")
    client = TestClient(app)
    hdr = {"X-FigMOL-Token": "v04-tok"}
    b64_png = base64.b64encode(png_bytes).decode("ascii")

    assert client.post("/api/assembly", json={"mode": "bioassembly"}).status_code == 403
    assert client.post("/api/diff/overlay-3d", json={"variant_path_or_id": str(var_path)}).status_code == 403
    assert client.post("/api/export-pptx", json={"figure_png_base64": b64_png}).status_code == 403

    r_asm = client.post("/api/assembly", json={"mode": "bioassembly"}, headers=hdr)
    assert r_asm.status_code == 200 and r_asm.json()["inspect"]["active_assembly_mode"] == "bioassembly"
    r_pptx = client.post("/api/export-pptx", json={"figure_png_base64": b64_png, "stem": "group_meeting"}, headers=hdr)
    assert r_pptx.status_code == 200 and r_pptx.content[:4] == b"PK\x03\x04"

    # 5. Verify 18 MCP tools registered (including new export_pptx_slide)
    from figmol.mcp_server.server import build_mcp_server

    mcp = build_mcp_server(default_engine=eng)
    tool_names = set(mcp._tool_manager._tools.keys())
    assert len(tool_names) >= 18
    assert {"export_pptx_slide", "lint_structure", "compare_interactions", "assess_developability", "compile_peptide_cofold"} <= tool_names

    # 6. Chirality regression guard: canonical L-protein (1M17) has 0 chirality inversions, and real D-Ala (1CWA:C:DAL1) is 'D'!
    cpx_1m17 = eng.store.load(str(BENCH / "1M17.cif"))
    assert len(cpx_1m17.chirality_warnings) == 0, f"False chirality warnings on canonical L-protein: {cpx_1m17.chirality_warnings[:3]}"
    cpx_1cwa = eng.store.load(str(BENCH / "1CWA.cif"))
    dal1 = cpx_1cwa.lookup_residue("C", 1)
    assert dal1 is not None and dal1.resname == "DAL" and dal1.chirality == "D"
    assert len(cpx_1cwa.chirality_warnings) == 0
