"""Qualify the shared HTTP routes on an isolated MySQL 8.4 or newer service."""
import gzip
import json
import os
import uuid
from contextlib import contextmanager
from pathlib import Path

import pytest

from wimp.relationships import ten_plant_contract

from test_observation_integrity import facts as facts_fixture, restored_php_fixture

facts = facts_fixture


def test_mysql84_http_contract(tmp_path, monkeypatch, facts):
    container = os.environ.get("WIMP_MYSQL84_TEST_CONTAINER")
    if not container:
        pytest.skip("Dedicated MySQL 8.4 or newer service required")
    monkeypatch.syspath_prepend(str(Path(__file__).resolve().parents[1] / "scripts"))
    from observation_restore import RestoreDatabase, serve_candidate
    from package_shared import literal

    db = RestoreDatabase(["docker", "exec", container, "mysql", "-uroot", "-NBr"], os.environ.copy())
    version = db.execute("SELECT VERSION()").split(".")
    assert tuple(map(int, version[:2])) >= (8, 4)
    port = int(os.environ["WIMP_MYSQL84_TEST_PORT"])
    schema_id = uuid.uuid4().hex
    schema = "wimp_fixture_" + schema_id
    family_schema = schema + "_homology"

    @contextmanager
    def serve(php, site, runtime, sock, selected, release, **options):
        assert selected == schema
        monkeypatch.setenv("WIMP_DB_EVIDENCE", f"mysql:host=127.0.0.1;port={port};dbname={schema};charset=utf8mb4")
        monkeypatch.setenv("WIMP_DB_HOMOLOGY", f"mysql:host=127.0.0.1;port={port};dbname={family_schema};charset=utf8mb4")
        with serve_candidate(php, site, runtime, sock, schema, release, **options) as origin:
            yield origin

    fixture = (db, None, os.environ.get("PHP_BIN", "php"), serve, literal, iter([schema_id]))
    try:
        with restored_php_fixture(fixture, tmp_path, facts) as (client, sql):
            search = client.get("/api/v1/search?q=Both")
            assert search.status_code == 200
            assert search.json()["matches"] == ["Both"]
            assert search.headers.get_list("content-security-policy") == ["default-src 'none'; frame-ancestors 'self'"]
            assert search.headers.get("x-content-type-options") == "nosniff"
            assert "x-powered-by" not in search.headers
            bad_utf8 = client.get("/api/v1/search?q=a%FFb")
            assert bad_utf8.status_code == 422
            assert bad_utf8.headers["content-type"].startswith("application/json")
            request = {"identifiers": ["A"], "related": False, "release_id": "fixture"}
            q = client.post("/api/v2/query", json=request)
            assert q.status_code == 200, q.text
            assert {p["effect"] for p in q.json()["evidence"]["results"][0]["points"]} == {-4, 2}
            for version in (1, 2):
                error = client.post(f"/api/v{version}/export?columns=invalid", json=request)
                assert error.status_code == 422
                assert error.headers["content-type"].startswith("application/json")
                assert "content-disposition" not in error.headers

            sql("CREATE TABLE wimp_evolution_members (gene_id VARCHAR(200), group_id VARCHAR(100))")
            contract = ten_plant_contract()
            sql("INSERT INTO wimp_evolution_members VALUES ('A'," + literal(contract["run_id"] + ":OG0000001") + ")")
            cohort = dict(run_id=contract["run_id"], plants=[dict(species=s) for s in contract["inference_species"]],
                          index_sha256=contract["source_index_sha256"])
            sql("UPDATE wimp_release SET manifest=JSON_SET(manifest,'$.relationship_contract',CAST("
                + literal(json.dumps(contract)) + " AS JSON),'$.homology_cohort',CAST("
                + literal(json.dumps(cohort)) + " AS JSON))")
            db.execute(f"CREATE DATABASE {family_schema} CHARACTER SET utf8mb4 COLLATE utf8mb4_bin")
            db.execute(f"CREATE TABLE {family_schema}.wimp_release AS SELECT * FROM {schema}.wimp_release")
            sql(f"CREATE TABLE {family_schema}.wimp_family_frames (family INT PRIMARY KEY,meta BLOB,genes BLOB,pairs BLOB,duplications BLOB)")
            row = dict(gene="A", species="Zm", aligned="AC", sequence="AC", sequence_sha256="fixture")
            frames = [json.dumps({"run_id": contract["run_id"], "group_id": "OG0000001"}), json.dumps(row), "", ""]
            sql(f"INSERT INTO {family_schema}.wimp_family_frames VALUES (1," + ",".join(literal(gzip.compress(f.encode())) for f in frames) + ")")
            family = client.get("/api/v2/homology?gene=A&plants=Zm")
            assert family.status_code == 200, family.text
            assert [(r["gene"], r["alignment_window"]) for r in family.json()["rows"]] == [("A", "AC")]
            sql("UPDATE wimp_release SET manifest=JSON_SET(manifest,'$.relationship_contract.run_id','foreign-run')")
            assert client.get("/api/v2/homology?gene=A&plants=Zm").status_code == 503
    finally:
        db.execute("DROP DATABASE IF EXISTS " + family_schema)
        db.execute("DROP DATABASE IF EXISTS " + schema)
