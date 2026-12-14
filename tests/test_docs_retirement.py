"""Retired article URLs stay unavailable even when an old staging tree contains pages."""
import json
from pathlib import Path

from fastapi.testclient import TestClient
from starlette.applications import Starlette
from starlette.routing import Mount

from wimp.api import SiteFiles
from wimp.php_bundle import copy_frontend

ROOT = Path(__file__).resolve().parents[1]


def test_python_static_router_blocks_retired_docs_and_keeps_other_pages(tmp_path):
    roots = json.loads((ROOT / "config/retired-docs.json").read_text())
    for name in [*roots, "release-old/docs", "annotations", "docs-other"]:
        folder = tmp_path / name
        folder.mkdir(parents=True)
        (folder / "index.html").write_text("stale content" if name in roots else "active")
    client = TestClient(Starlette(routes=[Mount("/", app=SiteFiles(directory=tmp_path, html=True))]))
    for name in [*roots, "release-old/docs"]:
        for suffix in ["", "/", "/index.html"]:
            for method in ["GET", "HEAD"]:
                response = client.request(method, "/" + name + suffix, follow_redirects=False)
                assert response.status_code == 404, (method, name, suffix)
                assert "location" not in response.headers
    assert client.get("/annotations/").status_code == 200
    assert client.get("/docs-other/").status_code == 200


def test_frontend_staging_removes_previous_docs_and_excludes_article_assets(tmp_path):
    dist, public = tmp_path / "dist", tmp_path / "public"
    (dist / "_astro").mkdir(parents=True)
    (dist / "_astro/page.12345678.js").write_text("console.log('page')")
    (dist / "_astro/old-docs.12345678.js").write_text("console.log('old article')")
    (dist / "index.html").write_text('<script src="/_astro/page.12345678.js"></script>')
    (dist / "docs").mkdir()
    (dist / "docs/index.html").write_text('<script src="/_astro/old-docs.12345678.js"></script>')
    for name in json.loads((ROOT / "config/retired-docs.json").read_text()):
        (public / name).mkdir(parents=True)
        (public / name / "index.html").write_text("old")
    copy_frontend(dist, public, "test")
    assert (public / "index.html").is_file()
    assert (public / "_astro/page.12345678.js").is_file()
    assert not (public / "_astro/old-docs.12345678.js").exists()
    for name in json.loads((ROOT / "config/retired-docs.json").read_text()):
        assert not (public / name).exists()
