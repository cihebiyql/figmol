"""A blank PDB chain must remain addressable in the mmCIF delivered to Mol*."""

from __future__ import annotations

import io
import re
import time
from pathlib import Path

import gemmi
import pytest
from fastapi.testclient import TestClient
from PIL import Image
from playwright.sync_api import expect

import figmol
from figmol.adapters.headless_renderer import HeadlessRenderer
from figmol.engine import StudioEngine
from figmol.server.app import create_app
from figmol.spec.models import CameraPose, SpecPatch


def _pdb(tmp_path: Path, *, seqres: bool = False) -> Path:
    lines = ["SEQRES   1      6  ALA ALA ALA ALA ALA ALA"] if seqres else []
    for chain, y in (("A", 0), (" ", 45)):
        for i in range(1, 7):
            lines.append(
                f"ATOM  {len(lines) + 1:5d}  CA  ALA {chain}{i:4d}    "
                f"{3.8 * i:8.3f}{y:8.3f}{0:8.3f}  1.00 80.00           C"
            )
        lines.append("TER")
    path = tmp_path / "blank.pdb"
    path.write_text("\n".join([*lines, "END", ""]), encoding="ascii")
    return path


@pytest.mark.parametrize("seqres", [False, True])
def test_blank_chain_serves_linked_polymer_entities(tmp_path: Path, seqres: bool):
    path = _pdb(tmp_path, seqres=seqres)
    original = path.read_bytes()
    app = create_app(engine=StudioEngine(cache_dir=tmp_path / "cache"))
    with TestClient(app, headers={"X-FigMOL-Token": app.state.session_token}) as client:
        view = client.post("/api/open", json={"path_or_id": str(path)}).raise_for_status().json()
        assert view["inspect"]["default_partner_chains"] == []
        assert view["interactions"]["partner_chain"] is None
        url = view["mvs_primary"]["root"]["children"][0]["params"]["url"]
        block = gemmi.cif.read_string(client.get(url).raise_for_status().content).sole_block()
    assert path.read_bytes() == original
    entities = block.get_mmcif_category("_entity.")
    asym = block.get_mmcif_category("_struct_asym.")
    atoms = block.get_mmcif_category("_atom_site.")
    assert atoms["auth_asym_id"] == ["A"] * 6 + [""] * 6
    assert all(entities["id"]) and len(set(entities["id"])) == 2
    assert entities["type"] == ["polymer", "polymer"]
    by_label = dict(zip(asym["id"], asym["entity_id"], strict=True))
    assert set(atoms["label_entity_id"]) == set(entities["id"])
    assert atoms["label_entity_id"] == [by_label[label] for label in atoms["label_asym_id"]]
    if seqres:
        assert "AAAAAA" in block.get_mmcif_category("_entity_poly.")["pdbx_seq_one_letter_code"]


@pytest.mark.browser
def test_blank_chain_is_visible_and_pickable(tmp_path: Path):
    if not (Path(figmol.__file__).parent / "static_ui" / "index.html").exists():
        pytest.skip("static_ui is not built")
    engine = StudioEngine(cache_dir=tmp_path / "cache")
    engine.open_structure(str(_pdb(tmp_path)))
    # Center the blank chain's straight trace so picking does not depend on the automatic camera.
    engine.update_camera(CameraPose(position=[13.3, 45, 45], target=[13.3, 45, 0]))
    renderer = HeadlessRenderer(engine)
    try:
        renderer._ensure_started()
        assert renderer._browser is not None
        page = renderer._browser.new_page(viewport={"width": 1200, "height": 900})
        errors: list[str] = []
        page.on("pageerror", lambda error: errors.append(str(error)))
        page.on("console", lambda msg: errors.append(msg.text) if msg.type == "error" else None)
        page.goto(f"http://127.0.0.1:{renderer._port}/", wait_until="networkidle", timeout=40000)
        canvas = page.locator(".molstar-host canvas").first
        deadline = time.monotonic() + 10
        while True:
            image = Image.open(io.BytesIO(canvas.screenshot())).convert("L")
            assert not errors
            x, y = image.width // 2, image.height // 2
            if image.crop((x - 20, y - 4, x + 20, y + 4)).getextrema()[0] < 235:
                break
            assert time.monotonic() < deadline, "No polymer rendered at the camera target"
        canvas.click()
        expect(page.get_by_test_id("residue-action-bar").locator("span").first).to_have_text(re.compile(r"^:Ala[1-6]$"))
        assert not errors
    finally:
        renderer.close()


@pytest.mark.browser
def test_blank_chain_pair_buttons_preserve_explicit_selection(tmp_path: Path):
    if not (Path(figmol.__file__).parent / "static_ui" / "index.html").exists():
        pytest.skip("static_ui is not built")
    engine = StudioEngine(cache_dir=tmp_path / "cache")
    engine.open_structure(str(_pdb(tmp_path)))
    renderer = HeadlessRenderer(engine)
    try:
        renderer._ensure_started()
        assert renderer._browser is not None
        page = renderer._browser.new_page(viewport={"width": 1480, "height": 960})
        page.goto(f"http://127.0.0.1:{renderer._port}/", wait_until="networkidle", timeout=40000)
        item = page.get_by_test_id
        item("btn-science").click()

        def select(button: str, receptor: str, partner: str):
            with page.expect_response("**/api/patch") as patch:
                item(button).click()
            view = patch.value.json()
            report = view["interactions"]
            assert (report["receptor_chain"], report["partner_chain"]) == (receptor, partner)
            for role, chain in (("receptor", receptor), ("partner", partner)):
                assert view["spec"][f"{role}_chains"] == [chain]
                if chain == "":
                    assert patch.value.request.post_data_json["updates"][f"{role}_chains"] == [""]
                expect(item(f"{role}-{chain}")).to_have_attribute("aria-pressed", "true")
                expect(page.locator(f'[data-testid^="{role}-"][aria-pressed="true"]')).to_have_count(1)

        select("partner-", "A", "")
        select("receptor-", "", "A")
        select("receptor-A", "A", "")
        select("partner-A", "", "A")
        select("partner-", "A", "")

        # The legacy scalar still clears the partner. The only alternate receptor is the blank chain.
        cleared = engine.apply_patch(SpecPatch(updates={"partner_chain": ""}))
        assert cleared["spec"]["partner_chains"] == []
        assert cleared["interactions"]["partner_chain"] is None
        page.reload(wait_until="networkidle")
        item("btn-science").click()
        expect(item("partner-")).to_have_attribute("aria-pressed", "false")
        select("partner-A", "", "A")
    finally:
        renderer.close()


def _pair_pdb(tmp_path: Path, partner: str) -> Path:
    structure = gemmi.read_structure(str(Path(__file__).resolve().parents[1] / "benchmarks" / "5O45.cif"))
    structure[0]["B"].name = partner
    path = tmp_path / "pair.pdb"
    structure.write_minimal_pdb(str(path))
    return path


@pytest.mark.browser
@pytest.mark.parametrize("partner", ["", "B"], ids=["blank", "named"])
def test_pair_clicks_wait_for_the_previous_selection(tmp_path: Path, partner: str):
    if not (Path(figmol.__file__).parent / "static_ui" / "index.html").exists():
        pytest.skip("static_ui is not built")
    path = _pair_pdb(tmp_path, partner)
    engine = StudioEngine(cache_dir=tmp_path / "cache")
    initial = engine.open_structure(str(path))
    expected_csv = engine.export_contacts_table()
    assert initial["interactions"]["partner_chain"] == partner
    assert initial["interactions"]["contacts"]
    renderer = HeadlessRenderer(engine)
    try:
        renderer._ensure_started()
        assert renderer._browser is not None
        page = renderer._browser.new_page(viewport={"width": 1480, "height": 960})
        page.goto(f"http://127.0.0.1:{renderer._port}/", wait_until="networkidle", timeout=40000)
        item = page.get_by_test_id
        item("btn-science").click()
        page.evaluate("""() => {
            const send = window.fetch;
            window.fetch = async (url, options) => {
                if (url === '/api/patch') {
                    window.patches.push(JSON.parse(options.body).updates);
                    if (window.patches.length === 1) await new Promise(resolve => window.release = resolve);
                }
                return send(url, options);
            };
        }""")

        for first, second in [
            ("partner-A", f"partner-{partner}"),
            (f"receptor-{partner}", "receptor-A"),
            ("partner-A", "receptor-A"),
            (f"receptor-{partner}", f"partner-{partner}"),
        ]:
            # Keep the first patch off the server until both real clicks have happened.
            page.evaluate("window.patches = []")
            item(first).click()
            item(second).click()
            assert page.evaluate("window.patches.length") == 1
            with page.expect_response(
                lambda r: r.url.endswith("/api/patch") and r.request.post_data_json["updates"].get("receptor_chain") == "A"
            ) as last:
                page.evaluate("window.release()")
            assert last.value.json()["interactions"] == initial["interactions"]
            sent = page.evaluate("window.patches")
            assert [(p["receptor_chains"], p["partner_chains"]) for p in sent] == [
                ([partner], ["A"]),
                (["A"], [partner]),
            ]
            expect(item("receptor-A")).to_have_attribute("aria-pressed", "true")
            expect(item(f"partner-{partner}")).to_have_attribute("aria-pressed", "true")

        pair = page.locator("[aria-busy]").filter(has=item("partner-A"))
        page.route("**/api/patch", lambda route: route.fulfill(status=400, body="Selection rejected"), times=1)
        with page.expect_response("**/api/state") as resync:
            item("partner-A").click()
        assert resync.value.json()["interactions"] == initial["interactions"]
        expect(pair).to_have_attribute("aria-busy", "false")

        # A fresh open of the same file must invalidate both the outstanding request and the queued click.
        page.evaluate("window.patches = []")
        item("partner-A").click()
        item(f"partner-{partner}").click()
        assert page.evaluate("window.patches.length") == 1
        assert renderer._session_token is not None
        headers = {"X-FigMOL-Token": renderer._session_token}
        reopened = page.request.post(page.url + "api/open", headers=headers, data={"path_or_id": str(path)})
        assert reopened.ok
        expect(pair).to_have_attribute("aria-busy", "false")
        with page.expect_response("**/api/patch") as stale:
            page.evaluate("window.release()")
        assert stale.value.status == 409
        assert page.evaluate("window.patches.length") == 1
        revision = "x-figmol-structure-revision"
        old_headers = {**headers, revision: stale.value.request.headers[revision]}
        for action in ("undo", "redo"):
            assert page.request.post(page.url + "api/" + action, headers=old_headers).status == 409
        assert page.request.get(page.url + "api/state", headers=headers).json()["interactions"] == initial["interactions"]

        page.reload(wait_until="networkidle")
        item("btn-science").click()
        expect(item("receptor-A")).to_have_attribute("aria-pressed", "true")
        expect(item(f"partner-{partner}")).to_have_attribute("aria-pressed", "true")
        with page.expect_download() as download:
            item("btn-contacts-csv").click()
        assert download.value.path().read_text(encoding="utf-8-sig") == expected_csv
    finally:
        renderer.close()


@pytest.mark.browser
def test_contacts_export_waits_for_the_last_pair_edit(tmp_path: Path):
    if not (Path(figmol.__file__).parent / "static_ui" / "index.html").exists():
        pytest.skip("static_ui is not built")
    engine = StudioEngine(cache_dir=tmp_path / "cache")
    engine.open_structure(str(_pair_pdb(tmp_path, "")))
    expected = b"\xef\xbb\xbf" + engine.export_contacts_table().encode()
    renderer = HeadlessRenderer(engine)
    try:
        renderer._ensure_started()
        assert renderer._browser is not None
        page = renderer._browser.new_page(viewport={"width": 1480, "height": 960})
        page.goto(f"http://127.0.0.1:{renderer._port}/", wait_until="networkidle", timeout=40000)
        item = page.get_by_test_id
        item("btn-science").click()
        page.evaluate("""() => {
            const send = window.fetch;
            window.patchCount = window.tableCount = 0;
            window.fetch = async (url, options) => {
                if (url === '/api/interactions/table') window.tableCount++;
                if (url === '/api/patch') {
                    window.patchCount++;
                    await new Promise(resolve => window.release = resolve);
                }
                return send(url, options);
            };
        }""")
        item("partner-A").click()
        item("partner-").click()
        page.wait_for_function("window.patchCount === 1")
        csv = item("btn-contacts-csv")
        expect(csv).to_be_disabled()
        expect(item("btn-contacts-md")).to_be_disabled()
        # A locator click would wait for the button to become enabled, missing the race.
        box = csv.bounding_box()
        assert box is not None
        page.mouse.click(box["x"] + box["width"] / 2, box["y"] + box["height"] / 2)

        page.evaluate("window.release()")
        page.wait_for_function("window.patchCount === 2")
        expect(item("receptor-")).to_have_attribute("aria-pressed", "true")
        expect(csv).to_be_disabled()
        item("btn-export").click()
        drawer_csv = page.get_by_role("button", name=re.compile(r"S1 · CSV$"))
        expect(drawer_csv).to_be_disabled()
        expect(page.get_by_role("button", name=re.compile(r"S1 · MD$"))).to_be_disabled()
        assert page.evaluate("window.tableCount") == 0

        page.evaluate("window.release()")
        expect(drawer_csv).to_be_enabled()
        with page.expect_download() as download:
            drawer_csv.click()
        assert download.value.path().read_bytes() == expected
        assert page.evaluate("window.tableCount") == 1
        item("btn-science").click()
        expect(item("receptor-A")).to_have_attribute("aria-pressed", "true")
        expect(item("partner-")).to_have_attribute("aria-pressed", "true")
        expect(csv).to_be_enabled()
    finally:
        renderer.close()
