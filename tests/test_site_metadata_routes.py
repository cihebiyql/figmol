"""Regression tests for local FastAPI /robots.txt, /sitemap.xml, HTML metadata, and static showcase."""

from __future__ import annotations

import json
import re
import tomllib
import xml.etree.ElementTree as ET
from pathlib import Path

import pytest
import yaml
from fastapi.testclient import TestClient

import figmol.server.app as server_app
from figmol.engine import StudioEngine

ROOT = Path(__file__).resolve().parents[1]
CANONICAL_URL = "https://cihebiyql.github.io/figmol/"


def test_fastapi_serves_robots_and_sitemap_from_static_ui(
    tmp_path: Path, monkeypatch: pytest.MonkeyPatch
) -> None:
    static_dir = tmp_path / "static_ui"
    static_dir.mkdir()
    (static_dir / "index.html").write_text(
        (ROOT / "web" / "index.html").read_text(encoding="utf-8"), encoding="utf-8"
    )
    (static_dir / "robots.txt").write_text(
        (ROOT / "web" / "public" / "robots.txt").read_text(encoding="utf-8"), encoding="utf-8"
    )
    (static_dir / "sitemap.xml").write_text(
        (ROOT / "web" / "public" / "sitemap.xml").read_text(encoding="utf-8"), encoding="utf-8"
    )
    monkeypatch.setattr(server_app, "STATIC_UI_DIR", static_dir)

    token = "site-meta-test-token"
    app = server_app.create_app(engine=StudioEngine(cache_dir=tmp_path / "cache"), session_token=token)
    client = TestClient(app)

    robots = client.get("/robots.txt")
    assert robots.status_code == 200
    assert robots.headers["content-type"].startswith("text/plain")
    assert "User-agent: *" in robots.text
    assert "Disallow: /api/" in robots.text
    assert "Disallow: /ws" in robots.text
    assert f"Sitemap: {CANONICAL_URL}sitemap.xml" in robots.text
    assert token not in robots.text

    sitemap = client.get("/sitemap.xml")
    assert sitemap.status_code == 200
    assert sitemap.headers["content-type"].startswith("application/xml")
    assert token not in sitemap.text
    root = ET.fromstring(sitemap.text)
    assert root.tag.endswith("urlset")
    locs = [el.text for el in root.findall(".//{http://www.sitemaps.org/schemas/sitemap/0.9}loc") if el.text]
    assert CANONICAL_URL in locs
    assert all(loc.startswith(CANONICAL_URL) for loc in locs)

    index = client.get("/")
    assert index.status_code == 200
    assert f'<meta name="figmol-token" content="{token}" />' in index.text
    assert f'rel="canonical" href="{CANONICAL_URL}"' in index.text
    ld_match = re.search(r'<script type="application/ld\+json">(.*?)</script>', index.text, re.S)
    assert ld_match is not None
    ld_data = json.loads(ld_match.group(1))
    assert ld_data["@type"] == "SoftwareApplication"
    assert ld_data["name"] == "FigMOL"
    assert ld_data["url"] == CANONICAL_URL
    expected_version = tomllib.loads((ROOT / "pyproject.toml").read_text(encoding="utf-8"))["project"]["version"]
    assert ld_data["softwareVersion"] == expected_version
    assert "aggregateRating" not in ld_data
    assert "review" not in ld_data

    # Host-header and same-origin protections still apply to metadata routes
    assert client.get("/robots.txt", headers={"Host": "evil.example.com"}).status_code == 400
    assert client.get("/sitemap.xml", headers={"Host": "evil.example.com"}).status_code == 400
    cross = client.get("/robots.txt", headers={"Origin": "http://localhost:9999"})
    assert "access-control-allow-origin" not in {k.lower() for k in cross.headers}


def test_fastapi_robots_and_sitemap_return_404_when_missing(
    tmp_path: Path, monkeypatch: pytest.MonkeyPatch
) -> None:
    empty_static = tmp_path / "empty_static_ui"
    empty_static.mkdir()
    monkeypatch.setattr(server_app, "STATIC_UI_DIR", empty_static)

    app = server_app.create_app(engine=StudioEngine(cache_dir=tmp_path / "cache"), session_token="tok-404")
    client = TestClient(app)

    assert client.get("/robots.txt").status_code == 404
    assert client.get("/sitemap.xml").status_code == 404


def test_built_static_ui_serves_robots_and_sitemap_when_present(tmp_path: Path) -> None:
    if not (server_app.STATIC_UI_DIR / "index.html").exists():
        pytest.skip("static_ui is not built")

    app = server_app.create_app(engine=StudioEngine(cache_dir=tmp_path / "cache"), session_token="tok-live")
    client = TestClient(app)

    robots = client.get("/robots.txt")
    assert robots.status_code == 200
    assert "Disallow: /api/" in robots.text

    sitemap = client.get("/sitemap.xml")
    assert sitemap.status_code == 200
    root = ET.fromstring(sitemap.text)
    assert root.tag.endswith("urlset")


def test_github_pages_static_showcase_metadata_when_present() -> None:
    site_dir = ROOT / "site"
    if not site_dir.exists():
        pytest.skip("site/ static showcase directory not present in sdist")

    html = (site_dir / "index.html").read_text(encoding="utf-8")
    assert f'rel="canonical" href="{CANONICAL_URL}"' in html
    assert f'property="og:image" content="{CANONICAL_URL}og-card.png"' in html
    ld_match = re.search(r'<script type="application/ld\+json">(.*?)</script>', html, re.S)
    assert ld_match is not None
    ld_data = json.loads(ld_match.group(1))
    graph = ld_data.get("@graph", [])
    graph_by_type = {node.get("@type"): node for node in graph}
    assert {"WebSite", "SoftwareApplication", "SoftwareSourceCode"}.issubset(graph_by_type)

    expected_version = tomllib.loads((ROOT / "pyproject.toml").read_text(encoding="utf-8"))["project"]["version"]
    assert graph_by_type["SoftwareApplication"]["softwareVersion"] == expected_version
    assert graph_by_type["SoftwareSourceCode"]["version"] == expected_version
    for node in graph:
        assert "aggregateRating" not in node
        assert "review" not in node

    cff = yaml.safe_load((ROOT / "CITATION.cff").read_text(encoding="utf-8"))
    assert str(cff["version"]) == expected_version
    date_released = str(cff["date-released"])
    assert re.fullmatch(r"\d{4}-\d{2}-\d{2}", date_released)
    bib_match = re.search(r'<pre id="bibtex-block"[^>]*>(.*?)</pre>', html, re.S)
    assert bib_match is not None
    bib_text = bib_match.group(1)
    assert f"author  = {{{{{cff['authors'][0]['name']}}}}}," in bib_text
    assert f"version = {{{expected_version}}}," in bib_text
    assert f"year    = {{{date_released[:4]}}}," in bib_text
    bib_title_match = re.search(r"title\s*=\s*\{(.+)\},", bib_text)
    assert bib_title_match is not None
    bib_title_plain = bib_title_match.group(1).replace("{", "").replace("}", "")
    assert bib_title_plain == cff["title"]

    robots = (site_dir / "robots.txt").read_text(encoding="utf-8")
    assert f"Sitemap: {CANONICAL_URL}sitemap.xml" in robots

    sitemap_root = ET.fromstring((site_dir / "sitemap.xml").read_text(encoding="utf-8"))
    locs = [el.text for el in sitemap_root.findall(".//{http://www.sitemaps.org/schemas/sitemap/0.9}loc") if el.text]
    assert CANONICAL_URL in locs
    assert f"{CANONICAL_URL}llms.txt" in locs
    assert (site_dir / ".nojekyll").exists()
    assert (site_dir / "og-card.png").exists()
    assert (site_dir / "llms.txt").exists()
    assert (site_dir / "llms.txt").read_text(encoding="utf-8") == (ROOT / "llms.txt").read_text(encoding="utf-8")
