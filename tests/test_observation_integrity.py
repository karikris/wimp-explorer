"""Exercise shared observations through both HTTP implementations and a disposable native MariaDB."""

import csv
import gzip
import hashlib
import io
import itertools
import json
import os
from pathlib import Path
import shutil
import subprocess
import sys
import tarfile
from contextlib import contextmanager

from fastapi.testclient import TestClient
import httpx2 as httpx
from conftest import weissmann_reference

import pytest

from wimp.adapters import DATASETS, adapt
from wimp.api import app
from wimp.build import write
from wimp.php_bundle import runtime_sources


ROOT = Path(__file__).resolve().parents[1]
SHARED = "chote_ribo:2"
OTHER = "chote_ribo:3"


def packed(value):
    return gzip.compress(json.dumps(value).encode(), mtime=0)


@pytest.fixture(scope="module")
def facts():
    ds = next(d for d in DATASETS if d["dataset_id"] == "chote_ribo")
    ds = dict(ds, species="Zm")
    genes = [dict(gene_id=g, species="Zm", description=g) for g in ("A", "B", "Empty")]
    aliases = [dict(gene_id=g["gene_id"], alias=g["gene_id"], method="native_id") for g in genes]
    aliases.extend(dict(gene_id=g, alias="Both", method="curated_symbol") for g in ("A", "B"))
    points = [adapt(ds, dict(id=f"group{row}", ribo_l2=str(effect), ribo_M_mean="1",
                             ribo_BS_mean=str(2.0**effect), ribo_fdr="0.01", ribo_cutoff="yes"), row)
              for row, effect in ((2, 2), (3, -4))]
    links = [dict(gene_id=g, observation_id=oid, method=method) for g, oid, method in
             (("A", SHARED, "direct"), ("B", SHARED, "crosswalk"), ("A", OTHER, "direct"))]
    translation = dict(feature_id="group2", dataset_id="chote_ribo", effect=-0.5, rna_effect=2.5,
                       ribo_effect=2.0, effect_semantics="XTAIL log2(BS/M TE)", quantity_type="translation_efficiency")
    return dict(dataset=ds, genes=genes, aliases=aliases, points=points, links=links, translation=translation)


@pytest.fixture
def parquet_api(tmp_path, monkeypatch, facts):
    tables = dict(genes=facts["genes"], aliases=facts["aliases"], links=facts["links"],
                  datasets=[facts["dataset"]], translation_effects=[facts["translation"]])
    for table, rows in tables.items():
        write(tmp_path / f"{table}.parquet", rows)
    write(tmp_path / "observations/dataset=chote_ribo/part.parquet", facts["points"])
    (tmp_path / "manifest.json").write_text(json.dumps(dict(release_id="fixture", staging=True)))
    monkeypatch.setenv("WIMP_RELEASE", str(tmp_path))
    monkeypatch.setenv("WIMP_ALLOW_STAGING", "1")
    with TestClient(app) as client:
        yield client


@pytest.fixture(scope="module")
def mariadb(tmp_path_factory):
    basedir = Path(os.environ.get("WIMP_MARIADB_BASEDIR", "/usr"))
    php = os.environ.get("PHP_BIN") or shutil.which("php")
    if not php or not (basedir / "sbin/mariadbd").is_file():
        if "WIMP_MARIADB_BASEDIR" in os.environ:
            pytest.fail("Configured observation fixture requires MariaDB and PHP with pdo_mysql")
        pytest.skip("MariaDB server and PHP CLI needed for native restore fixture")
    with pytest.MonkeyPatch.context() as mp:
        mp.syspath_prepend(str(ROOT / "scripts"))
        from observation_restore import private_mariadb, serve_candidate
        from package_shared import literal
        with private_mariadb(tmp_path_factory.mktemp("mariadb"), basedir) as (db, sock):
            yield db, sock, php, serve_candidate, literal, itertools.count()


@contextmanager
def restored_php_fixture(mariadb, tmp_path, facts, entry="annotation-a07.index.php"):
    db, sock, php, serve, literal, counter = mariadb
    schema = f"wimp_fixture_{next(counter)}"
    db.execute(f"CREATE DATABASE {schema} CHARACTER SET utf8mb4 COLLATE utf8mb4_bin")
    def sql(statement):
        return db.execute(statement, schema)

    shared = ROOT / "hosting/shared"
    sql((shared / "schema.sql").read_text() + (shared / "views-schema.sql").read_text())
    sql("CREATE TABLE wimp_reachable (gene_id VARCHAR(200) PRIMARY KEY, locations MEDIUMBLOB NOT NULL)")

    def insert(table, *values):
        sql(f"INSERT INTO wimp_{table} VALUES (" + ",".join(map(literal, values)) + ")")

    insert("release", "fixture", json.dumps(dict(release_id="fixture", staging=False, prepared_reference=True,
                                                observation_count=2)))
    insert("datasets", "chote_ribo", packed(facts["dataset"]))
    for gene in facts["genes"]:
        g = gene["gene_id"]
        insert("genes", g, "Zm", packed(gene))
        insert("gene_search", g, "Zm", g, "[]", g.lower(), g.lower(), "", None)
        insert("reachable", g, packed({"A": [[1, 0], [2, 0]], "B": [[1, 0]], "Empty": []}[g]))
    for alias in facts["aliases"]:
        insert("aliases", alias["alias"].lower(), alias["gene_id"], alias["method"], alias["alias"])
    for block, point in enumerate(facts["points"], 1):
        insert("observation_blocks", block, 1, packed([point]))
        insert("observations", point["observation_id"], point["dataset_id"], point["species"], block, 0)
    for link in facts["links"]:
        insert("links", link["gene_id"], link["observation_id"], link["method"])
    insert("translation", "group2", packed(facts["translation"]))
    site = tmp_path / "wimp-public/release-annotation-a07"
    (site / "api").mkdir(parents=True)
    shutil.copy(shared / entry, site / "api/index.php")
    runtime = tmp_path / "wimp-private/annotation-a07/runtime"
    runtime.mkdir(parents=True)
    for name, source in runtime_sources().items():
        shutil.copyfile(source, runtime / name)
    with serve(php, site, runtime, sock, schema, "fixture", verify_reachability=True) as origin, httpx.Client(base_url=origin) as client:
        yield client, sql


@pytest.fixture
def php_site(mariadb, tmp_path, facts, request, monkeypatch):
    entry = getattr(request, "param", "annotation-a07.index.php")
    if entry == "index.php":
        monkeypatch.setenv("WIMP_PRIVATE_DIR", str(tmp_path / "wimp-private/annotation-a07/runtime"))
    with restored_php_fixture(mariadb, tmp_path, facts, entry) as site:
        yield site


@pytest.fixture(params=["parquet_api", "php_site"])
def client(request):
    value = request.getfixturevalue(request.param)
    return value[0] if request.param == "php_site" else value


def get(client, path, **body):
    response = client.post("/api/" + path, json=dict(release_id="fixture", **body))
    assert response.status_code == 200, response.text
    if response.headers["content-type"].startswith("text/csv"):
        return list(csv.DictReader(io.StringIO(response.text)))
    return response.json()


@pytest.mark.parametrize("ids", [["A", "B"], ["B", "A"], ["A", "A", "B"], ["B"], ["A"]])
def test_selected_mapping_at_each_export_grain(client, ids):
    body = dict(identifiers=ids, related=False)
    requested = list(dict.fromkeys(ids))
    selected = sorted(requested)
    methods = sorted({"A": "direct", "B": "crosswalk"}[g] for g in selected)
    for endpoint in ("v1/export", "v1/export?columns=full", "v2/export?kind=observations&columns=full"):
        records = [r for r in get(client, endpoint, **body) if r["observation_id"] == SHARED]
        assert len(records) == 1
        row = records[0]
        assert json.loads(row["gene_ids"]) == selected
        assert (float(row["m"]), float(row["bs"]), float(row["effect"])) == (1, 4, 2)
        if "full" in endpoint:
            assert json.loads(row["mapping_methods"]) == methods
            assert json.loads(row["requested_genes"]) == json.loads(row["summary_for"]) == requested
            assert (row["feature_id"], row["source_row"]) == ("group2", "2")
    for path in ("v2/measurements", "v2/export?kind=measurements"):
        result = get(client, path, **body)
        records = result["measurements"] if isinstance(result, dict) else result
        rows = [r for r in records if r["observation_id"] == SHARED]
        assert sorted((r["measurement_id"], float(r["value"])) for r in rows) == [(SHARED+":BS", 4), (SHARED+":M", 1)]
        for r in rows:
            if isinstance(result, dict):
                assert [g["gene_id"] for g in r["source_loci"]] == ["A", "B"]
                assert r["mapping_methods"] == methods
                assert (r["gene_ids"], r["requested_identifiers"]) == (selected, requested)
            else:
                assert (json.loads(r["gene_ids"]), json.loads(r["requested_identifiers"])) == (selected, requested)
    rows = get(client, "v2/export?kind=translation", **body)
    assert len(rows) == 1 and rows[0]["observation_id"] == SHARED + ":TE"
    assert float(rows[0]["effect"]) == -0.5
    assert (json.loads(rows[0]["gene_ids"]), json.loads(rows[0]["requested_identifiers"])) == (selected, requested)
    points = get(client, "v2/evidence", **body)["results"]
    assert all(p["gene_ids"] == [r["input"]] for r in points for p in r["points"] + r["translation_effects"])


@pytest.mark.parametrize("related", [True, False])
def test_healthy_and_empty_scientific_controls(client, related):
    for path in ("v1/evidence", "v2/evidence"):
        r = get(client, path, identifiers=["A"], related=related)["results"][0]
        assert {p["observation_id"]: p["effect"] for p in r["points"]} == {SHARED: 2, OTHER: -4}
        assert r["summary"] == dict(n=2, mean=-1, se=pytest.approx(3, abs=1e-14, rel=0), observation_ids=[SHARED, OTHER])
        for selection in (dict(identifiers=["Empty"]), dict(identifiers=["A"], datasets=[])):
            empty = get(client, path, related=related, **selection)["results"][0]
            assert empty["status"] == "resolved" and empty["points"] == []
            assert empty["summary"] == dict(n=0, mean=None, se=None, observation_ids=[])


def test_php_query_orders_family_loci_and_preserves_query_order(php_site):
    from package_shared import literal
    from wimp.relationships import ten_plant_contract

    client, sql = php_site
    contract = ten_plant_contract()
    group = contract["run_id"] + ":OG0000001"
    family = dict(run_id=contract["run_id"], group_id=group, orthologs=[], duplications=[],
                  genes=[dict(gene_id=gene, species="Zm") for gene in ("Empty", "A", "B")])
    sql("CREATE TABLE wimp_evolution_members (gene_id VARCHAR(200) PRIMARY KEY, group_id VARCHAR(100))")
    sql("CREATE TABLE wimp_evolution_groups (group_id VARCHAR(100) PRIMARY KEY, payload LONGBLOB)")
    sql("INSERT INTO wimp_evolution_members VALUES ('B'," + literal(group) + ")")
    sql("INSERT INTO wimp_evolution_groups VALUES (" + literal(group) + "," + literal(packed(family)) + ")")
    sql("UPDATE wimp_release SET manifest=JSON_MERGE_PATCH(manifest,"
        + literal(json.dumps({"relationship_contract": contract})) + ")")

    for related, expected in [(True, ["A", "B", "Empty"]), (False, ["B"])]:
        rows = get(client, "v2/query", identifiers=["B", "A"], related=related)["evidence"]["results"]
        assert [row["input"] for row in rows] == ["B", "A"]
        assert rows[0]["direct_loci"] == ["B"]
        assert rows[0]["family_loci"] == expected


def test_incomplete_restore_recovers_both_observations(mariadb, tmp_path, facts):
    records = []
    paths = ("v1/evidence", "v2/evidence", "v1/export?columns=full", "v2/export?kind=observations&columns=full")

    def probe(client, phase):
        bodies = {}
        for related in (False, True):
            for path in paths:
                request = dict(release_id="fixture", identifiers=["A"], related=related)
                response = client.post("/api/" + path, json=request)
                record = dict(phase=phase, path=path, request=request, status=response.status_code,
                              content_type=response.headers["content-type"],
                              content_disposition=response.headers.get("content-disposition"),
                              sha256=hashlib.sha256(response.content).hexdigest())
                records.append(record)
                bodies[related, path] = response.content
                if phase == "damaged":
                    assert response.status_code == 503
                    assert record["content_type"].startswith("application/json") and record["content_disposition"] is None
                    assert response.json() == {"detail": "WIMP is unavailable. Check the private configuration and database import."}
                elif "export" in path:
                    assert response.status_code == 200 and record["content_type"].startswith("text/csv")
                    rows = list(csv.DictReader(io.StringIO(response.text)))
                    assert len(rows) == 2
                    record["effects"] = {r["observation_id"]: float(r["effect"]) for r in rows}
                    assert record["effects"] == {SHARED: 2, OTHER: -4}
                else:
                    assert response.status_code == 200
                    summary = record["summary"] = response.json()["results"][0]["summary"]
                    assert summary == dict(n=2, mean=-1, se=pytest.approx(3), observation_ids=[SHARED, OTHER])
            request = dict(release_id="fixture", identifiers=["Empty"], related=related)
            empty = client.post("/api/v2/evidence", json=request)
            assert empty.status_code == 200
            result = empty.json()["results"][0]
            assert result["status"] == "resolved" and result["points"] == []
            assert result["summary"] == dict(n=0, mean=None, se=None, observation_ids=[])
            bodies[related, "empty"] = empty.content
            records.append(dict(phase=phase, path="v2/evidence", request=request, status=empty.status_code,
                                summary=result["summary"], sha256=hashlib.sha256(empty.content).hexdigest()))
        return bodies

    with restored_php_fixture(mariadb, tmp_path / "initial", facts) as (client, sql):
        healthy = probe(client, "healthy")
        assert sql("DELETE FROM wimp_observation_blocks WHERE block_id=2; SELECT ROW_COUNT()") == "1"
        probe(client, "damaged")
    # Build a new empty schema from the original fixture. The removed observation must reappear.
    with restored_php_fixture(mariadb, tmp_path / "recovered", facts) as (client, _):
        assert probe(client, "recovered") == healthy
    (tmp_path / "fixture-recovery.json").write_text(json.dumps(records, indent=2) + "\n")


def test_locus_filters_keep_only_selected_mapping_methods(client):
    for options in (dict(loci=["B"]), dict(excluded_loci=["A"])):
        body = dict(identifiers=["Both"], related=False, include_plant_options=True, **options)
        r = get(client, "v2/availability", **body)
        p, = r["evidence"]["results"][0]["points"]
        assert (p["gene_ids"], p["mapping_methods"]) == (["B"], ["crosswalk"])
        for m in r["measurements"]:
            assert (m["gene_ids"], m["mapping_methods"]) == (["B"], ["crosswalk"])
            assert [g["gene_id"] for g in m["source_loci"]] == ["A", "B"]
        if "loci" in options:
            row, = get(client, "v1/export?columns=full", **body)
            assert (json.loads(row["gene_ids"]), json.loads(row["mapping_methods"])) == (["B"], ["crosswalk"])


@pytest.mark.parametrize("version", ["v1", "v2"])
def test_bad_csv_options_return_json(php_site, version):
    client, _ = php_site
    for query, options in (("columns=bad", {}), ("kind=bad", {}), ("bogus=yes", {}),
                           ("", {"include_plant_options": "invalid"}), ("", {"columns": "bad"})):
        response = client.post(f"/api/{version}/export?{query}", json={"identifiers": ["A"], **options})
        assert response.status_code == 422
        assert response.headers["content-type"].startswith("application/json")
        assert "content-disposition" not in response.headers
        assert response.json()["detail"]


@pytest.mark.parametrize("damage", ["missing_one", "missing_all", "slot", "wrong_id", "count", "invalid_payload",
                                     "missing_index", "collision", "missing_reachable", "wrong_reachable", "short_reachable"])
def test_restore_errors_are_explicit(php_site, facts, damage):
    client, sql = php_site
    mutations = {
        "missing_one": "DELETE FROM wimp_observation_blocks WHERE block_id=2",
        "missing_all": "DELETE FROM wimp_observation_blocks",
        "slot": "UPDATE wimp_observations SET record_index=1 WHERE block_id=2",
        "wrong_id": "UPDATE wimp_observation_blocks SET payload=0x" + packed([facts["points"][0]]).hex() + " WHERE block_id=2",
        "count": "UPDATE wimp_observation_blocks SET record_count=2 WHERE block_id=2",
        "invalid_payload": "UPDATE wimp_observation_blocks SET payload=0x00 WHERE block_id=2",
        "missing_index": "DELETE FROM wimp_observations WHERE block_id=2",
        "collision": "UPDATE wimp_observations SET block_id=1 WHERE block_id=2",
        "missing_reachable": "DELETE FROM wimp_reachable WHERE gene_id='A'",
        "wrong_reachable": "UPDATE wimp_reachable SET locations=0x" + packed([[1, 0], [1, 1]]).hex() + " WHERE gene_id='A'",
        "short_reachable": "UPDATE wimp_reachable SET locations=0x" + packed([[1, 0]]).hex() + " WHERE gene_id='A'",
    }
    sql(mutations[damage])
    for related in (False, True):
        body = dict(identifiers=["A"], related=related)
        if damage.endswith("reachable") and not related:
            assert get(client, "v1/evidence", **body)["results"][0]["summary"]["mean"] == -1
            continue
        for path in ("v1/evidence", "v1/export?format=json", "v1/export", "v2/evidence", "v2/measurements",
                     "v2/query", "v2/availability", "v2/export?kind=observations", "v2/export?kind=measurements",
                     "v2/export?kind=translation"):
            response = client.post("/api/" + path, json=body)
            assert response.status_code == 503, (path, response.text)
            assert response.headers["content-type"].startswith("application/json")
            assert "content-disposition" not in response.headers
            assert set(response.json()) == {"detail"}


def test_prepared_slot_must_belong_to_the_selected_locus(php_site):
    client, sql = php_site
    # This is a real slot containing a valid observation linked only to A.
    sql("UPDATE wimp_reachable SET locations=0x" + packed([[2, 0]]).hex() + " WHERE gene_id='B'")
    assert get(client, "v1/evidence", identifiers=["B"], related=False)["results"][0]["summary"]["mean"] == 2
    response = client.post("/api/v1/evidence", json=dict(identifiers=["B"], related=True))
    assert response.status_code == 503 and set(response.json()) == {"detail"}


def test_optimized_qualification_rejects_incomplete_scientific_archive(tmp_path):
    manifest = tmp_path / "manifest.json"
    manifest.write_text(json.dumps(dict(release_id="fixture", staging=False, files={"genes.parquet": "missing"})))
    archive = tmp_path / "candidate.tar"
    with tarfile.open(archive, "w") as tar:
        tar.add(manifest, "releases/fixture/manifest.json")
    receipt = tmp_path / "receipt.json"
    command = [sys.executable, "-OO", str(ROOT / "scripts/qualify_observation_restore.py"),
               "--release-id", "fixture", "--receipt", str(receipt)]
    for flag in ("science-archive", "serving-archive", "parent-sql", "annotation-sql", "support-sql"):
        command.extend(["--" + flag, str(archive)])
    result = subprocess.run(command, capture_output=True)
    assert result.returncode != 0
    recorded = json.loads(receipt.read_text())
    assert recorded["passed"] is False and recorded["requests"] == []
    assert recorded["error"] == "Missing restored scientific file genes.parquet"


@pytest.mark.parametrize("backend", ["python", "php"])
def test_archived_friso_across_query_orders(backend, monkeypatch):
    from wimp.build import connect

    path = Path(os.environ.get("WIMP_TEST_RELEASE", "releases/current")).resolve()
    if not (path / "manifest.json").is_file() or not weissmann_reference(path):
        pytest.skip("Requires the Weissmann 07 scientific release")
    if backend == "php" and not os.environ.get("WIMP_SHARED_URL"):
        pytest.skip("Requires a candidate PHP endpoint")
    monkeypatch.setenv("WIMP_RELEASE", str(path))
    a, b, alias = "Zm00001d031850", "Zm00001d049883", "Zm00001eb038530"
    with connect(path) as db:
        oid = "friso:456"
        effect, m, bs, source_row = db.execute("SELECT effect,m,bs,source_row FROM observations WHERE observation_id=?",
                                               [oid]).fetchone()
        source = dict(db.execute("SELECT gene_id,method FROM links WHERE observation_id=? ORDER BY gene_id", [oid]).fetchall())
        symbols = dict(db.execute("SELECT gene_id,symbol FROM genes WHERE gene_id IN (?,?) ORDER BY gene_id",
                                  [a, b]).fetchall())
    assert list(source) == [a, b]
    assert symbols == {a: "pgr5", b: "PGR5"}
    api = TestClient(app) if backend == "python" else httpx.Client(base_url=os.environ["WIMP_SHARED_URL"])
    with api:
        for ids in ([a, b], [b, a], [a], [b], [a, b, a], [a, b, alias]):
            body = dict(release_id=path.name, identifiers=ids, datasets=["friso"], related=False)
            requested = list(dict.fromkeys(ids))
            queries = [g for g in requested if g in source]
            selected = sorted(queries)
            response = api.post("/api/v2/export?kind=observations&columns=full", json=body)
            assert response.status_code == 200, response.text
            row, = [r for r in csv.DictReader(io.StringIO(response.text)) if r["observation_id"] == oid]
            assert json.loads(row["gene_ids"]) == selected
            assert json.loads(row["requested_identifiers"]) == [r["selection_id"] for r in json.loads(row["lookup_provenance"])] == requested
            assert json.loads(row["summary_for"]) == json.loads(row["requested_genes"]) == queries
            assert json.loads(row["mapping_methods"]) == sorted({source[g] for g in selected})
            assert (float(row["effect"]), int(row["source_row"])) == (effect, source_row)
            response = api.post("/api/v2/measurements", json=body)
            assert response.status_code == 200, response.text
            rows = [r for r in response.json()["measurements"] if r["observation_id"] == oid]
            assert sorted((r["measurement_id"], r["value"]) for r in rows) == [(oid+":BS", bs), (oid+":M", m)]
            for record in rows:
                assert record["gene_ids"] == selected and record["requested_identifiers"] == requested
                assert [g["gene_id"] for g in record["source_loci"]] == list(source)
                assert {g["gene_id"]: g["symbol"] for g in record["source_loci"]} == symbols


def check_failure_event(response, events, route, failure_class, record):
    import re

    assert response.status_code == 503
    assert response.headers["content-type"].startswith("application/json")
    assert "content-disposition" not in response.headers
    assert response.json() in ({"detail": "WIMP evidence is unavailable."},
                               {"detail": "WIMP is unavailable. Check the private configuration and database import."})
    support_id = response.headers["x-request-id"]
    assert re.fullmatch("[a-f0-9]{32}", support_id)
    event, = [e for e in events if e.get("request_id") == support_id]
    assert set(event) == {"request_id", "status", "elapsed_ms", "release_id", "route", "failure_class"}
    assert (event["status"], event["release_id"], event["route"], event["failure_class"]) == (
        503, "fixture", route, failure_class)
    assert isinstance(event["elapsed_ms"], (int, float)) and event["elapsed_ms"] >= 0
    assert "PRIVATE-FIXTURE" not in json.dumps([dict(response.headers), response.json(), event])
    record("service_failure", json.dumps(dict(response=dict(status=503, support_id=support_id, body=response.json()),
                                              private_event=event)))


@pytest.mark.parametrize("php_site", ["index.php", "annotation-a07.index.php"], indirect=True)
def test_php_readiness_and_private_events(php_site, tmp_path, record_testsuite_property):
    client, sql = php_site
    log = tmp_path / "wimp-private/annotation-a07/php.log"

    def events():
        return [json.loads(line[line.index('{"request_id"'):]) for line in log.read_text().splitlines()
                if '{"request_id"' in line]

    assert client.get("/readyz").json() == {"ok": True, "release_id": "fixture"}
    assert len(get(client, "v1/evidence", identifiers=["A"])["results"][0]["points"]) == 2
    sql("DELETE FROM wimp_observation_blocks WHERE block_id=1")
    assert client.get("/healthz").json() == {"ok": True}
    r = client.get("/readyz")
    check_failure_event(r, events(), "/readyz", "observation_integrity", record_testsuite_property)
    r = client.post("/api/v1/evidence?case=PRIVATE-FIXTURE", headers={"X-Request-ID": "PRIVATE-FIXTURE"},
                    json=dict(identifiers=["A"], release_id="fixture"))
    check_failure_event(r, events(), "/api/v1/evidence", "observation_integrity", record_testsuite_property)
    sql("DROP TABLE wimp_links")
    r = client.get("/readyz")
    check_failure_event(r, events(), "/readyz", "database_unavailable", record_testsuite_property)


def test_parquet_readiness_and_private_events(parquet_api, tmp_path, facts, caplog, record_testsuite_property):
    client = parquet_api

    def events():
        return [json.loads(r.getMessage()) for r in caplog.records if r.name == "wimp.requests"]

    assert client.get("/readyz").json() == {"ok": True, "release_id": "fixture"}
    assert len(get(client, "v1/evidence", identifiers=["A"])["results"][0]["points"]) == 2
    part = tmp_path / "observations/dataset=chote_ribo/part.parquet"
    write(part, facts["points"][:1])  # One valid row and one dangling reference to the omitted row.
    r = client.post("/api/v1/evidence?case=PRIVATE-FIXTURE", json=dict(identifiers=["A"]),
                    headers={"X-Request-ID": "PRIVATE-FIXTURE"})
    check_failure_event(r, events(), "/api/v1/evidence", "observation_integrity", record_testsuite_property)
    part.unlink()
    assert client.get("/healthz").json() == {"ok": True}
    r = client.get("/readyz")
    check_failure_event(r, events(), "/readyz", "observation_integrity", record_testsuite_property)
    write(part, facts["points"])
    (tmp_path / "links.parquet").unlink()
    r = client.get("/readyz")
    check_failure_event(r, events(), "/readyz", "database_unavailable", record_testsuite_property)


def test_selected_observation_boundaries(php_site, facts):
    client, sql = php_site
    # A is linked to 10,001 observations. B shares just one of those observations.
    for start in range(4, 10003, 100):
        batch = [dict(facts["points"][0], observation_id=f"chote_ribo:{i}", feature_id=f"f{i}")
                 for i in range(start, min(start + 100, 10003))]
        sql(f"INSERT INTO wimp_observation_blocks VALUES ({start},{len(batch)},0x{packed(batch).hex()})")
        sql("INSERT INTO wimp_observations VALUES " + ",".join(
            f"('{p['observation_id']}','chote_ribo','Zm',{start},{i})" for i, p in enumerate(batch)))
        sql("INSERT INTO wimp_links VALUES " + ",".join(
            f"('A','{p['observation_id']}','direct')" for p in batch))

    body = dict(identifiers=["Both"], related=False)
    narrowed = dict(body, loci=["B"], datasets=["chote_ribo"])
    for path in ["v2/query", "v2/availability", "v2/export?kind=observations&columns=full"]:
        response = get(client, path, **narrowed, include_plant_options=True)
        if isinstance(response, list):
            assert [(r["observation_id"], json.loads(r["gene_ids"])) for r in response] == [(SHARED, ["B"])]
        else:
            point, = response["evidence"]["results"][0]["points"]
            assert (point["observation_id"], point["gene_ids"], point["mapping_methods"]) == (SHARED, ["B"], ["crosswalk"])
    assert client.post("/api/v1/evidence", json=body).status_code == 422
    for remaining, removed in [(10000, 10002), (9999, 10001)]:
        sql(f"DELETE FROM wimp_links WHERE observation_id='chote_ribo:{removed}'")
        result, = get(client, "v1/evidence", **body)["results"]
        assert {p["observation_id"] for p in result["points"]} == {f"chote_ribo:{i}" for i in range(2, remaining + 2)}


def test_legacy_search_literals_and_ranking(php_site):
    client, sql = php_site
    sql("INSERT INTO wimp_aliases VALUES ('both1','A','native_id','Both1'),"
        "('both_','A','native_id','Both_'),('both%','A','native_id','Both%')")
    for query, expected in [("Both", ["Both", "Both%", "Both1", "Both_"]), ("h_", ["Both_"]),
                            ("h%", ["Both%"]), ("--", []), ("  ", [])]:
        response = client.get("/api/v1/search", params={"q": query})
        assert response.status_code == 200
        assert response.json()["matches"] == expected


def test_parquet_selected_observation_boundaries(parquet_api, facts):
    root = Path(os.environ["WIMP_RELEASE"])
    observations = [*facts["points"], *(dict(facts["points"][0], observation_id=f"chote_ribo:{i}")
                                        for i in range(4, 10003))]
    links = [*facts["links"], *(dict(gene_id="A", observation_id=p["observation_id"], method="direct")
                               for p in observations[2:])]
    write(root / "observations/dataset=chote_ribo/part.parquet", observations)
    write(root / "links.parquet", links)
    body = dict(identifiers=["Both"], related=False)
    assert parquet_api.post("/api/v1/evidence", json=body).status_code == 422
    row, = get(parquet_api, "v2/evidence", **body, excluded_loci=["A"])["results"][0]["points"]
    assert (row["observation_id"], row["gene_ids"], row["mapping_methods"]) == (SHARED, ["B"], ["crosswalk"])
    for count in (10000, 9999):
        links.pop()
        write(root / "links.parquet", links)
        result, = get(parquet_api, "v1/evidence", **body)["results"]
        assert {p["observation_id"] for p in result["points"]} == {f"chote_ribo:{i}" for i in range(2, count + 2)}
