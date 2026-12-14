"""Regression tests for P0 deployment, rollback and documentation-routing guards."""

import ftplib
import gzip
import hashlib
import importlib
import json
import os
import shutil
import sqlite3
import subprocess
import sys
from pathlib import Path

import pytest

ROOT = Path(__file__).resolve().parents[1]


def _import_script(monkeypatch, name):
    monkeypatch.syspath_prepend(str(ROOT / "scripts"))
    sys.modules.pop(name, None)
    return importlib.import_module(name)


class _FakeFTP:
    def __init__(self, files):
        self.files = dict(files)
        self.deleted = []
        self.closed = False

    def connect(self, host, port):
        return None

    def login(self, user, password):
        return None

    def prot_p(self):
        return None

    def retrbinary(self, cmd, callback):
        path = cmd.removeprefix("RETR ")
        if path not in self.files:
            raise ftplib.error_perm(f"550 Missing {path}")
        callback(self.files[path])

    def storbinary(self, cmd, stream):
        path = cmd.removeprefix("STOR ")
        self.files[path] = stream.read()

    def rename(self, src, dst):
        self.files[dst] = self.files.pop(src)

    def sendcmd(self, cmd):
        return "200 OK"

    def delete(self, path):
        self.deleted.append(path)
        self.files.pop(path, None)

    def quit(self):
        self.closed = True

    def close(self):
        self.closed = True


class _FakeResponse:
    def __init__(self, status_code, payload=None):
        self.status_code = status_code
        self._payload = payload or {}

    def raise_for_status(self):
        if self.status_code >= 400:
            raise RuntimeError(f"HTTP {self.status_code}")

    def json(self):
        return self._payload


def test_docs_routes_scopes_consolidated_vs_pre_consolidation_routers(monkeypatch):
    docs_routes = _import_script(monkeypatch, "docs_routes")
    checked = {path.relative_to(ROOT).as_posix(): consolidated
               for path, consolidated in docs_routes.sync_routes(ROOT, write=False)}

    assert checked["hosting/shared/.htaccess"] is False
    assert docs_routes.retired_rules(ROOT) in (ROOT / "hosting/shared/.htaccess").read_text()
    assert checked["hosting/shared/annotation-a07.routes.htaccess"] is True
    assert checked["hosting/shared/annotation-a07-abe0e17.routes.htaccess"] is True
    assert checked["hosting/shared/annotation-a07-replay-20261206.routes.htaccess"] is True
    assert checked["hosting/shared/annotation-a07-five-bd814fc.routes.htaccess"] is True

    for legacy in (
        "hosting/live-public/.htaccess",
        "hosting/shared/annotation-a06.routes.htaccess",
        "hosting/shared/annotation-a07-cd4dd9d.routes.htaccess",
    ):
        assert checked[legacy] is False
        text = (ROOT / legacy).read_text()
        assert docs_routes.BEGIN not in text
        assert docs_routes.END not in text
        assert "/docs/data-sources/ [R=301" not in text


def test_docs_routes_rejects_legacy_redirects_and_activates_consolidated_live_public(monkeypatch, tmp_path):
    docs_routes = _import_script(monkeypatch, "docs_routes")
    (tmp_path / "config").mkdir()
    (tmp_path / "config/docs-redirects.json").write_text((ROOT / "config/docs-redirects.json").read_text())
    shared = tmp_path / "hosting/shared"
    live = tmp_path / "hosting/live-public"
    shared.mkdir(parents=True)
    live.mkdir(parents=True)

    block = docs_routes.generated(tmp_path)
    (shared / ".htaccess").write_text(f"RewriteEngine On\n{block}\n")
    (shared / "new.routes.htaccess").write_text(
        f"RewriteEngine On\n{block}\n"
        "RewriteRule ^docs/(data-sources|materials-and-methods|gene-identifiers-and-orthology)(?:/index\\.html|/)?$ release-new/docs/$1/index.html [END]\n"
    )
    legacy_router = shared / "old.routes.htaccess"
    legacy_router.write_text(
        f"RewriteEngine On\n{block}\n"
        "RewriteRule ^data\\-contract(?:/index\\.html|/)?$ release-old/data-contract/index.html [END]\n"
    )
    live_htaccess = live / ".htaccess"
    live_htaccess.write_text("RewriteEngine On\nRewriteRule ^api/ api/index.php [L]\n")

    with pytest.raises(ValueError, match="Pre-consolidation router"):
        docs_routes.sync_routes(tmp_path, write=False)

    docs_routes.sync_routes(tmp_path, write=True)
    assert docs_routes.BEGIN not in legacy_router.read_text()
    assert "release-old/data-contract/index.html" in legacy_router.read_text()
    assert docs_routes.sync_routes(tmp_path, write=False)

    # Once live-public ships consolidated docs pages, docs_routes automatically requires the redirect block.
    (live / "docs/data-sources").mkdir(parents=True)
    (live / "docs/data-sources/index.html").write_text("<!doctype html>")
    assert docs_routes.uses_consolidated_docs(live_htaccess, live_htaccess.read_text(), tmp_path) is True
    with pytest.raises(ValueError, match="Missing or repeated documentation redirect block"):
        docs_routes.sync_routes(tmp_path, write=False)


def test_router_php_retires_docs_even_if_stale_files_exist(tmp_path):
    php = os.environ.get("PHP_BIN") or shutil.which("php")
    if not php:
        pytest.skip("PHP CLI unavailable in this environment")
    site = tmp_path / "site"
    (site / "docs/data-sources").mkdir(parents=True)
    (site / "docs/data-sources/index.html").write_text("stale article")
    (tmp_path / "retired-docs.json").write_text((ROOT / "config/retired-docs.json").read_text())
    router = tmp_path / "router.php"
    router.write_text((ROOT / "hosting/shared/router.php").read_text())
    for path in ["/docs", "/docs/", "/docs/data-sources/index.html", "/materials-and-methods/orthofinder/",
                 "/data-contract", "/release-old/docs/data-sources/"]:
        code = "$_SERVER['REQUEST_URI']=$argv[1];$_SERVER['DOCUMENT_ROOT']=$argv[2];require $argv[3];echo http_response_code();"
        response = subprocess.run([php, "-r", code, path, str(site), str(router)], capture_output=True, text=True)
        assert response.returncode == 0, response.stderr
        assert response.stdout == "404", path


def test_validate_homology_assets_records_zlib_and_sqlite_errors(monkeypatch, tmp_path):
    mod = _import_script(monkeypatch, "validate_homology_assets")
    source = tmp_path / "source"
    assets = tmp_path / "assets"
    source.mkdir()
    assets.mkdir()

    db_path = source / "evolution.sqlite"
    con = sqlite3.connect(db_path)
    con.execute("CREATE TABLE genes (group_id TEXT, species TEXT, gene TEXT, sequence TEXT)")
    con.execute("INSERT INTO genes VALUES ('OG0000001', 'Zm', 'Zm00001eb000010', 'MAAA')")
    con.execute("INSERT INTO genes VALUES ('OG0000002', 'Zm', 'Zm00001eb000020', 'MCCC')")
    con.commit()
    con.close()

    index_sha = hashlib.sha256(db_path.read_bytes()).hexdigest()
    (source / "release.json").write_text(json.dumps({"run_id": "run-1", "index_sha256": index_sha}))
    (source / "cohort.json").write_text(json.dumps([
        {"species": "Zm", "genes": 2, "reference_id": "v5", "sha256": "s1"},
    ]))
    (assets / "cohort.json").write_text(json.dumps({
        "run_id": "run-1",
        "index_sha256": index_sha,
        "plants": [{"species": "Zm", "genes": 2, "reference_id": "v5", "input_sha256": "s1"}],
    }))

    # OG0000001: corrupt gzip header/stream triggers zlib.error when decompressed.
    og1 = assets / "families/OG000/OG0000001"
    og1.mkdir(parents=True)
    (og1 / "meta.json.gz").write_bytes(b"\x1f\x8b\x08\x00\x00\x00\x00\x00\x00\xffcorrupt-deflate-stream")
    (og1 / "genes.jsonl.gz").write_bytes(gzip.compress(b""))

    # OG0000002: valid gzip files, missing `pairs`/`duplications`/`trees` tables triggers sqlite3.OperationalError.
    og2 = assets / "families/OG000/OG0000002"
    og2.mkdir(parents=True)
    seq_sha = hashlib.sha256(b"MCCC").hexdigest()
    (og2 / "meta.json.gz").write_bytes(gzip.compress(json.dumps({
        "run_id": "run-1", "group_id": "OG0000002", "genes": 1, "tree": None, "alignment_state": "singleton",
    }).encode()))
    (og2 / "genes.jsonl.gz").write_bytes(gzip.compress((json.dumps({
        "species": "Zm", "gene": "Zm00001eb000020", "sequence": "MCCC", "sequence_sha256": seq_sha,
    }) + "\n").encode()))
    (og2 / "pairs.jsonl.gz").write_bytes(gzip.compress(b""))
    (og2 / "duplications.jsonl.gz").write_bytes(gzip.compress(b""))

    out = tmp_path / "receipt.json"
    receipt = mod.check(source, assets, out)
    assert receipt["passed"] is False
    by_group = {entry["group"]: entry["error"] for entry in receipt["errors"]}
    assert set(by_group) == {"OG0000001", "OG0000002"}
    assert "error" in by_group["OG0000001"].lower()
    assert "OperationalError" in by_group["OG0000002"]
