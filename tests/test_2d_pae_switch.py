"""Switch the built Studio between contact maps and PAE without reloading the page."""

from __future__ import annotations

import json
import shutil
from pathlib import Path

import pytest
from playwright.sync_api import expect

import figmol
from figmol.adapters.headless_renderer import HeadlessRenderer
from figmol.engine import StudioEngine

BENCH = Path(__file__).resolve().parents[1] / "benchmarks"


@pytest.mark.browser
@pytest.mark.parametrize("same_bytes", [False, True], ids=["contacts-first", "pae-first-same-cif"])
def test_triage_switches_contact_map_and_pae_in_place(tmp_path: Path, same_bytes: bool):
    if not (Path(figmol.__file__).parent / "static_ui" / "index.html").exists():
        pytest.skip("static_ui is not built")
    folder = tmp_path / "poses"
    folder.mkdir()
    contacts = folder / ("b.cif" if same_bytes else "1M17.cif")
    pae = folder / ("a.cif" if same_bytes else "synthetic_predicted_demo.cif")
    shutil.copyfile(BENCH / "1M17.cif", contacts)
    sidecar = folder / f"{pae.stem}_confidence.json"
    engine = StudioEngine(cache_dir=tmp_path / "cache")
    if same_bytes:
        shutil.copyfile(contacts, pae)
        sidecar.write_text(json.dumps({"ipsae": 0.95, "pae": [[0, 1], [1, 0]]}), encoding="utf-8")
        # Use cold reads so content-only caches cannot mask a layout change for identical CIFs.
        engine.store._max_mem = engine.interactions._max_cache = 0
    else:
        shutil.copyfile(BENCH / pae.name, pae)
        shutil.copyfile(BENCH / sidecar.name, sidecar)

    expected_csv = {}
    for path in (contacts, pae):
        reference = StudioEngine(cache_dir=tmp_path / path.stem)
        reference.open_structure(str(path))
        expected_csv[path] = reference.export_contacts_table()
    assert expected_csv[contacts] != expected_csv[pae]

    start, other = (pae, contacts) if same_bytes else (contacts, pae)
    engine.open_structure(str(start))
    renderer = HeadlessRenderer(engine)
    try:
        renderer._ensure_started()
        assert renderer._browser is not None
        page = renderer._browser.new_page(viewport={"width": 1600, "height": 1100})
        errors: list[str] = []
        page.on("pageerror", lambda error: errors.append(str(error)))
        page.goto(f"http://127.0.0.1:{renderer._port}/", wait_until="networkidle", timeout=40000)
        loaded_at = page.evaluate("performance.timeOrigin")
        item = page.get_by_test_id
        heatmap = page.locator("svg").filter(has_text="Scored Residue")
        diagram = page.locator("svg").filter(has=page.locator("g > title", has_text="Met769"))

        def check_panel(path: Path):
            assert errors == []
            expect(page.locator("header").get_by_text(path.name, exact=True)).to_be_visible()
            expect(item("btn-templates")).to_contain_text("T5" if path == pae else "T2")
            expect(heatmap if path == pae else diagram).to_be_visible()
            expect(diagram if path == pae else heatmap).to_have_count(0)

        check_panel(start)
        item("btn-triage").click()
        item("triage-folder-input").fill(str(folder))
        with page.expect_response("**/api/batch/triage") as scan:
            item("btn-triage-scan").click()
        assert scan.value.json()["succeeded_count"] == 2

        for path in (other, start) * 2:
            candidate = item(f"triage-cand-{path.stem}")
            with page.expect_response("**/api/open") as opened:
                candidate.get_by_text(path.stem, exact=True).click()
            view = opened.value.json()
            assert view["inspect"]["source_name"] == path.name
            assert view["inspect"]["has_pae"] == (path == pae)
            check_panel(path)
            expect(candidate).to_have_attribute("aria-pressed", "true")
            expect(page.locator('[data-testid^="triage-cand-"][aria-pressed="true"]')).to_have_count(1)

            item("btn-science").click()
            with page.expect_download() as download:
                item("btn-contacts-csv").click()
            assert download.value.path().read_text(encoding="utf-8-sig") == expected_csv[path]
            assert page.evaluate("performance.timeOrigin") == loaded_at
            assert errors == []
            item("btn-triage").click()
    finally:
        renderer.close()
