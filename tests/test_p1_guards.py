"""Regression tests for P1 security, performance, validation and FastAPI parity fixes."""

import gzip
import hashlib
import json
import shutil
import sqlite3
import sys
import types
from pathlib import Path

import duckdb
import pyarrow as pa
import pyarrow.parquet as pq
import pytest
from fastapi.testclient import TestClient

from wimp.alias_index import build_alias_index
from wimp.annotation_catalogue import SOURCES
from wimp.annotation_search import search_release, spelling_key, symbol_key
from wimp.api import API_CSP, app
from wimp.php_bundle import copy_runtime
from wimp.relationships import ten_plant_contract
from wimp.service import display_dataset, orient_effects, public_source_name

ROOT = Path(__file__).resolve().parents[1]


def test_htaccess_scopes_security_headers_away_from_api_routes():
    shared = ROOT / "hosting/shared"
    files = [shared / ".htaccess", ROOT / "hosting/live-public/.htaccess", *sorted(shared.glob("*.routes.htaccess"))]
    expected_if = '<If "%{REQUEST_URI} !~ m#^/(?:release-[^/]+/)?(?:api(?:/|$)|healthz/?$|readyz/?$)#">'
    for path in files:
        text = path.read_text()
        assert "Header always unset X-Powered-By" in text, path
        assert expected_if in text, path
        assert text.index("Header always unset X-Powered-By") < text.index(expected_if), path


def test_all_php_entrypoints_set_api_security_headers_and_case_insensitive_hsts():
    entrypoints = [
        ROOT / "hosting/shared/index.php",
        ROOT / "hosting/live-public/api/index.php",
        *sorted((ROOT / "hosting/shared").glob("*.index.php")),
    ]
    for path in entrypoints:
        text = path.read_text()
        assert "header_remove('X-Powered-By');" in text, path
        assert "Content-Security-Policy: default-src 'none'; frame-ancestors 'self'" in text, path
        assert "X-Frame-Options: SAMEORIGIN" in text, path
        assert "Referrer-Policy: strict-origin-when-cross-origin" in text, path
        assert "Permissions-Policy: camera=(), microphone=(), geolocation=()" in text, path
        assert "strtolower((string)($_SERVER['HTTPS'] ?? ''))" in text, path
        assert "$https === 'on' || $https === '1'" in text, path


def test_php_utf8_and_pre_decompression_guards():
    backend = (ROOT / "hosting/shared/backend.php").read_text()
    views = (ROOT / "hosting/shared/views.php").read_text()
    assert "function validUtf8(string $s):bool" in backend
    assert "function charLength(string $s):int" in backend
    assert "if(!validUtf8($s))throw new HttpError(422" in backend
    assert "if(charLength($q)<2)" in views
    assert "if(strlen($q)<2)" not in views
    # Excluded-loci filter must precede observation block accumulation ($wanted/$work).
    excluded_idx = backend.index("if(isset($excluded[$link['gene_id']])")
    work_idx = backend.index("if(!isset($wanted[$block][$slot]) && ++$work>50000)")
    assert excluded_idx < work_idx
    assert "if(isset($audit[$block][$slot]) && $audit[$block][$slot]!==$oid)" in backend
    assert "$statement->execute(array_values($args))" in backend
    assert "decoded($manifest)['relationship_contract']??null" in backend
    assert "getenv('WIMP_DB_USER')" in backend
    assert "getenv('WIMP_DB_PASSWORD')" in backend


def test_alias_index_builder_sha256_and_runtime_copy(tmp_path):
    pack = tmp_path / "release/alias-index.pack"
    pack.parent.mkdir(parents=True)
    digest = build_alias_index([("PGR5",), ("ATP-γ",), ("PGRL1α",)], "rel-1", pack)
    assert digest == hashlib.sha256(pack.read_bytes()).hexdigest()
    with pytest.raises(FileExistsError):
        build_alias_index([("PGR5",)], "rel-1", pack, overwrite=False)
    digest2 = build_alias_index([("PGR5",), ("ATP-γ",)], "rel-1", pack, overwrite=True)
    assert digest2 == hashlib.sha256(pack.read_bytes()).hexdigest()
    assert digest2 != digest

    runtime = tmp_path / "runtime"
    runtime.mkdir()
    copy_runtime(runtime, pack.parent)
    assert (runtime / "alias-index.pack").read_bytes() == pack.read_bytes()

    alias_php = (ROOT / "hosting/shared/alias-index.php").read_text()
    assert "function readExact(" in alias_php
    assert "alias_index_sha256" in alias_php
    assert "hash_equals($expectedHash,$actual)" in alias_php
    assert "($offset<0 || $length<=0 || $length>16000000 || (4+$size+$offset+$length)>$fileSize" in alias_php


def test_validation_hosted_aliases_sql_matches_gamma_and_separator_folding():
    from wimp.identifiers import ALIAS_KEY_SQL, normalized
    if "httpx2" not in sys.modules:
        stub = types.ModuleType("httpx2")
        stub.TransportError = Exception
        stub.HTTPError = Exception
        sys.modules["httpx2"] = stub
        inserted = True
    else:
        inserted = False
    try:
        import wimp.validation_hosted as vh
        assert ALIAS_KEY_SQL in vh.QUERIES["wimp_aliases"]
        with duckdb.connect() as con:
            from wimp.identifiers import register_identifier_key
            register_identifier_key(con)
            con.execute("CREATE TABLE aliases (alias VARCHAR, gene_id VARCHAR, method VARCHAR)")
            samples = [("PGRL1-α", "g1", "curated"), ("ATP-γ", "g2", "curated"), ("ATP Γ", "g3", "curated")]
            con.executemany("INSERT INTO aliases VALUES (?, ?, ?)", samples)
            rows = con.execute(vh.QUERIES["wimp_aliases"]).fetchall()
            keys = {gene: skey for skey, gene, _, _ in rows}
            assert keys == {"g1": normalized("PGRL1-α"), "g2": normalized("ATP-γ"), "g3": normalized("ATP Γ")}
    finally:
        if inserted:
            sys.modules.pop("httpx2", None)
            sys.modules.pop("wimp.validation_hosted", None)


def test_annotation_search_sql_handles_gamma_and_separators(tmp_path):
    db_path = tmp_path / "annotations.sqlite"
    con = sqlite3.connect(db_path)
    con.execute("CREATE TABLE ann_gene (gid INT, gene_id TEXT, species TEXT, component TEXT, description TEXT, swiss TEXT, annotation_source TEXT, names_json TEXT, review INT)")
    con.execute("CREATE TABLE ann_term (tid INT, term TEXT, skey TEXT)")
    con.execute("CREATE TABLE ann_link (gid INT, tid INT, src INT, kind INT, field INT)")
    con.execute("CREATE TABLE ann_word (word TEXT, tid INT)")
    con.execute("CREATE TABLE ann_values (gene_id TEXT, symbol TEXT, symbol_source TEXT, gene_name TEXT, gene_name_source TEXT, swiss_prot_name TEXT, mercator_family TEXT)")
    con.execute("INSERT INTO ann_gene VALUES (1, 'Zm00001d000001', 'Zm', '', 'ATP synthase gamma', '', 'WIMP curated', '[\"ATP-γ\"]', 0)")
    con.execute("INSERT INTO ann_gene VALUES (2, 'Zm00001d000002', 'Zm', '', 'ATP synthase gamma alt', '', 'WIMP curated', '[\"ATPG\"]', 0)")
    con.execute("INSERT INTO ann_term VALUES (1, 'ATP-γ', ?)", (symbol_key("ATP-γ"),))
    con.execute("INSERT INTO ann_term VALUES (2, 'ATP-gamma-2', ?)", (symbol_key("ATP-gamma-2"),))
    con.execute("INSERT INTO ann_link VALUES (1, 1, 0, 0, 1)")
    con.execute("INSERT INTO ann_link VALUES (2, 2, 0, 0, 1)")
    con.execute("INSERT INTO ann_values VALUES ('Zm00001d000001', 'ATP-γ', '', '', '', '', ''), ('Zm00001d000002', 'ATPG', '', '', '', '', '')")
    con.commit()
    con.close()

    hits = search_release(db_path, "ATP gamma", 5)
    assert hits[0]["gene_id"] == "Zm00001d000001"
    assert spelling_key("ATP-γ") == spelling_key("ATP gamma")

    for name in ("annotation-fields-search.sql", "annotation-assembly-aliases.sql"):
        mysql_sql = (ROOT / "hosting/shared" / name).read_text()
        assert "'γ','gamma'" in mysql_sql
        assert "'Γ','gamma'" in mysql_sql
        assert "'-gamma','gamma'" in mysql_sql


def test_fastapi_security_headers_export_forbid_and_gene_column_filtering(synthetic_release, tmp_path, monkeypatch):
    release = tmp_path / "annotated-rel"
    shutil.copytree(synthetic_release, release)
    # Add catalogue-only columns to genes.parquet and bump annotation_index to 2.
    genes = pq.read_table(release / "genes.parquet").to_pylist()
    for row in genes:
        row["symbol_source"] = "internal_src"
        row["gene_name_source"] = "internal_src"
        row["comparisons_evaluated"] = ["a"]
        for src in SOURCES:
            row[src] = "raw"
    pq.write_table(pa.Table.from_pylist(genes), release / "genes.parquet")
    manifest = json.loads((release / "manifest.json").read_text())
    manifest["annotation_index"] = 2
    manifest["source_inputs"] = {
        "thylakoid_scan/work/Zm_genes.tsv": "h1",
        "Datasets/Bezrytczyk et al 2021/Bezrutczyk_2021_re-analysis.xlsx": "h2",
    }
    manifest["bezrutczyk_reanalysis"] = {
        "source_file": "Datasets/Bezrytczyk et al 2021/Bezrutczyk_2021_re-analysis.xlsx",
    }
    (release / "manifest.json").write_text(json.dumps(manifest))

    monkeypatch.setenv("WIMP_RELEASE", str(release))
    monkeypatch.setenv("WIMP_ALLOW_STAGING", "1")
    with TestClient(app, base_url="https://testserver") as client:
        # Security headers on API endpoints + HSTS on https.
        rel_resp = client.get("/api/v1/release")
        assert rel_resp.status_code == 200
        assert rel_resp.headers["x-content-type-options"] == "nosniff"
        assert rel_resp.headers["x-frame-options"] == "SAMEORIGIN"
        assert rel_resp.headers["referrer-policy"] == "strict-origin-when-cross-origin"
        assert rel_resp.headers["permissions-policy"] == "camera=(), microphone=(), geolocation=()"
        assert rel_resp.headers["content-security-policy"] == API_CSP
        assert rel_resp.headers["strict-transport-security"] == "max-age=31536000"
        assert rel_resp.headers["x-request-id"]

        # Scrubbed source_inputs and bezrutczyk_reanalysis paths.
        rel_json = rel_resp.json()
        assert set(rel_json["source_inputs"]) == {"Zm_genes.tsv", "Bezrutczyk_2021_re-analysis.xlsx"}
        assert rel_json["bezrutczyk_reanalysis"]["source_file"] == "Bezrutczyk_2021_re-analysis.xlsx"

        # /api/v1/genes/{id} filters catalogue-only columns on annotation_index >= 2.
        gene_resp = client.get("/api/v1/genes/ZmTest")
        assert gene_resp.status_code == 200
        gene_obj = gene_resp.json()["gene"]
        assert "symbol_source" not in gene_obj
        assert "gene_name_source" not in gene_obj
        assert "comparisons_evaluated" not in gene_obj
        for src in SOURCES:
            assert src not in gene_obj

        # Export endpoints reject unknown body fields and unknown query parameters with 422 JSON.
        for endpoint in ("/api/v1/export", "/api/v2/export"):
            bad_body = client.post(endpoint, json={"identifiers": ["PGR5"], "columns": "bad"})
            assert bad_body.status_code == 422
            assert bad_body.headers["content-type"].startswith("application/json")
            assert "content-disposition" not in bad_body.headers

            bad_query = client.post(f"{endpoint}?bogus=1", json={"identifiers": ["PGR5"]})
            assert bad_query.status_code == 422
            assert bad_query.headers["content-type"].startswith("application/json")
            assert "content-disposition" not in bad_query.headers


def test_fastapi_v2_query_incomplete_plot_labels_returns_503(synthetic_release, tmp_path, monkeypatch):
    monkeypatch.syspath_prepend(str(ROOT / "scripts"))
    from build_plot_labels import write_pack
    from wimp.plot_labels import Label

    release = tmp_path / "bad-labels-rel"
    shutil.copytree(synthetic_release, release)
    manifest = json.loads((release / "manifest.json").read_text())
    # Write a pack missing ZmTest so attach() raises KeyError -> must surface as 503, not 500.
    write_pack(release / "plot-labels.pack", manifest["release_id"], {"OtherGene": Label(code="X")}, "a" * 64, {})

    monkeypatch.setenv("WIMP_RELEASE", str(release))
    monkeypatch.setenv("WIMP_ALLOW_STAGING", "1")
    with TestClient(app) as client:
        resp = client.post("/api/v2/query", json={"identifiers": ["PGR5"]})
        assert resp.status_code == 503


def test_fastapi_homology_status_codes_and_no_overbroad_404_retry(synthetic_release, tmp_path, monkeypatch):
    monkeypatch.delenv("WIMP_HOMOLOGY_ROOT", raising=False)
    release = tmp_path / "hom-rel"
    shutil.copytree(synthetic_release, release)
    manifest = json.loads((release / "manifest.json").read_text())
    contract = ten_plant_contract()
    manifest["relationship_contract"] = contract
    (release / "manifest.json").write_text(json.dumps(manifest))
    pq.write_table(pa.Table.from_pylist([{"gene_id": "ZmTest", "group_id": contract["run_id"] + ":OG0000001"}]),
                   release / "evolution_members.parquet")

    monkeypatch.setenv("WIMP_RELEASE", str(release))
    monkeypatch.setenv("WIMP_ALLOW_STAGING", "1")
    release_id = manifest["release_id"]

    with TestClient(app) as client:
        # 1. Missing cohort.json with relationship_contract -> 503 (matches homology.php:51).
        assert client.get("/api/v2/homology?gene=ZmTest").status_code == 503
        # 2. Overlong gene (>200 chars) on /alignment -> 422 (matches homology.php:72).
        assert client.get(f"/api/v2/homology/alignment?gene={'A' * 201}&release_id={release_id}").status_code == 422

        # 3. Install cohort.json with wrong run_id -> 409 (matches homology.php:59).
        hom = release / "homology"
        (hom / "packs").mkdir(parents=True)
        (hom / "cohort.json").write_text(json.dumps({
            "run_id": "wrong-run", "index_sha256": contract["source_index_sha256"],
            "plants": [{"species": s, "name": s} for s in contract["inference_species"]],
        }))
        assert client.get("/api/v2/homology?gene=ZmTest").status_code == 409

        # 4. Fix cohort.json, create pack 02 (valid) but leave pack 01 (ZmTest's family) missing -> 404,
        #    and supplying fallback group=OG0000002 must NOT silently bypass ZmTest's missing pack!
        (hom / "cohort.json").write_text(json.dumps({
            "run_id": contract["run_id"], "index_sha256": contract["source_index_sha256"],
            "plants": [{"species": s, "name": s} for s in contract["inference_species"]],
        }))
        meta = gzip.compress(json.dumps({"run_id": contract["run_id"], "group_id": "OG0000002", "genes": 1, "alignment_state": "singleton"}).encode())
        genes = gzip.compress((json.dumps({"gene": "ZmTest", "species": "Zm", "aligned": "AA", "sequence": "AA", "sequence_sha256": "s"}) + "\n").encode())
        empty = gzip.compress(b"")
        blob = meta + genes + empty + empty
        (hom / "packs/02.bin").write_bytes(blob)
        off0 = 0
        off1 = len(meta)
        off2 = off1 + len(genes)
        off3 = off2 + len(empty)
        (hom / "packs/02.json").write_text(json.dumps({
            "OG0000002": {
                "meta": {"offset": off0, "bytes": len(meta), "sha256": hashlib.sha256(meta).hexdigest()},
                "genes": {"offset": off1, "bytes": len(genes), "sha256": hashlib.sha256(genes).hexdigest()},
                "pairs": {"offset": off2, "bytes": len(empty), "sha256": hashlib.sha256(empty).hexdigest()},
                "duplications": {"offset": off3, "bytes": len(empty), "sha256": hashlib.sha256(empty).hexdigest()},
            }
        }))
        assert client.get("/api/v2/homology?gene=ZmTest").status_code == 404
        assert client.get("/api/v2/homology?gene=ZmTest&group=OG0000002").status_code == 404
        # Unknown gene with invalid group -> 404 (matches homology.php:126).
        assert client.get("/api/v2/homology?gene=UnknownGene&group=not-a-group").status_code == 404


def test_source_path_scrubbing():
    assert public_source_name("scripts/cache/denton.csv") == "denton.csv"
    assert public_source_name("Datasets/Bezrytczyk et al 2021/Bezrutczyk_2021_re-analysis.xlsx") == "Bezrutczyk_2021_re-analysis.xlsx"
    assert display_dataset({"dataset_id": "bez", "source_file": "Datasets/Bezrytczyk et al 2021/Bezrutczyk_2021_re-analysis.xlsx"})["source_file"] == "Bezrutczyk_2021_re-analysis.xlsx"
    assert orient_effects({"effect_semantics": "direct", "effect": 1.0, "source_file": "scripts/cache/john.csv"})["source_file"] == "john.csv"
