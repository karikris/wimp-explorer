"""Exercise the router contracts with the fixture and with the restored delivery."""
import json
import os
from pathlib import Path
from urllib.parse import urlsplit

import httpx2
import pytest
from fastapi.testclient import TestClient


@pytest.mark.parametrize("profile", ["synthetic-python", "release-python", "prepared-php"])
def test_profile_routes(profile, monkeypatch, synthetic_release):
    from wimp.api import app

    fixture = profile == "synthetic-python"
    php = profile == "prepared-php"
    release = synthetic_release if fixture else Path(os.environ.get("WIMP_TEST_RELEASE", "releases/current"))
    if not (release / "annotations.sqlite").is_file() and not fixture:
        pytest.skip("Requires restored annotation release")
    gene = "ZmTest" if fixture else "Zm00001d021422"
    if php:
        origin = os.environ.get("WIMP_SHARED_URL", "")
        if urlsplit(origin).hostname not in ("localhost", "127.0.0.1", "::1"):
            pytest.skip("Requires disposable prepared PHP service")
        context = httpx2.Client(base_url=origin, timeout=60)
    else:
        monkeypatch.setenv("WIMP_RELEASE", str(release))
        monkeypatch.setenv("WIMP_ALLOW_STAGING", "1")
        context = TestClient(app)
    with context as client:
        meta = client.get("/api/v2/release").json()
        release_id = meta["release_id"]
        packed = Path(os.environ.get("WIMP_HOMOLOGY_ROOT", release / "homology"))
        has_family = php or (not fixture and (packed / "cohort.json").is_file())
        assert meta["service_features"] == dict(prepared_query=php or bool(meta.get("prepared_reference")), homolog_workspace=has_family)
        body = dict(identifiers=["PGR5"], datasets=["denton"], release_id=release_id)
        annotation = 404 if fixture else 200
        gets = {
            "/healthz": 200, "/readyz": 200, "/api/v1/release": 200, "/api/v2/release": 200,
            "/api/v1/search?q=PGR5": 200, "/api/v2/search?q=PGR5": 200, "/api/v1/genes/" + gene: 200,
            "/api/v2/relationships?gene_id=" + gene: annotation, "/api/v2/annotation-review": annotation,
            "/api/v2/homology?gene=" + gene: 200 if has_family else (503 if meta.get("relationship_contract") else 404),
            f"/api/v2/homology/alignment?gene={gene}&release_id={release_id}": 200 if has_family else (503 if meta.get("relationship_contract") else 404),
        }
        posts = {"/api/" + route: 200 for route in (
            "v1/resolve", "v1/evidence", "v1/export", "v2/selection", "v2/evidence", "v2/measurements",
            "v2/availability", "v2/gene-ids", "v2/export?kind=measurements", "v2/export?kind=observations",
            "v2/export?kind=translation")}
        posts["/api/v2/similar-genes"] = annotation
        posts["/api/v2/query"] = 200
        for method, cases in (("GET", gets), ("POST", posts)):
            for path, expected in cases.items():
                r = client.get(path) if method == "GET" else client.post(path, json=body)
                print(profile, release_id, method, path, r.status_code)
                assert r.status_code in (expected if isinstance(expected, tuple) else (expected,)), path
                if r.status_code == 200 and "export" not in path:
                    assert isinstance(r.json(), dict)
                    if path == "/api/v2/availability":
                        assert r.json()["evidence"]["results"][0]["status"] == "resolved"
        assert client.post("/api/v2/availability", json=dict(body, release_id="stale")).status_code == 409
        assert client.post("/api/v2/availability", json=dict(body, datasets=["invalid"])).status_code == 422


def test_observation_partition_readers():
    import hashlib
    import duckdb
    import pyarrow.dataset as ds
    import pyarrow.parquet as pq

    release = Path(os.environ.get("WIMP_TEST_RELEASE", "releases/current"))
    if not (release / "manifest.json").exists():
        pytest.skip("Requires restored Parquet inventory")
    manifest = json.loads((release / "manifest.json").read_text())
    parts = {name: value for name, value in manifest.get("files", {}).items() if name.startswith("observations/")}
    if not any("/nix2026_" in name for name in parts):
        pytest.skip("Requires mixed Nix and historical observation layout")
    columns = ["dataset_id", "observation_id", "effect", "m", "bs"]
    counts = {}
    with duckdb.connect() as con:
        for name, expected_digest in sorted(parts.items()):
            path = release / name
            assert hashlib.sha256(path.read_bytes()).hexdigest() == expected_digest
            table = pq.ParquetFile(path).read(columns=columns).sort_by("observation_id")
            rows = con.sql("SELECT dataset_id,observation_id,effect,m,bs FROM read_parquet(?,hive_partitioning=false) "
                               "ORDER BY observation_id", params=[str(path)]).to_arrow_table()
            assert rows.equals(table)
            dataset = path.parent.name.removeprefix("dataset=")
            assert table["dataset_id"].unique().to_pylist() == [dataset]
            counts[dataset] = counts.get(dataset, 0) + len(table)
            print(name, dataset, len(table), table["effect"].null_count)
        actual = dict(con.execute("SELECT dataset_id,count(*) FROM read_parquet(?, hive_partitioning=false) GROUP BY 1",
                                  [str(release / "observations/*/*.parquet")]).fetchall())
        assert actual == counts
    dataset = ds.dataset(release / "observations", format="parquet", partitioning="hive")
    for name, count in counts.items():
        assert dataset.count_rows(filter=ds.field("dataset_id") == name) == count
    assert sum(counts.values()) == manifest["archive_observation_count"]
    assert sum(counts[k] for k in manifest["public_datasets"]) == manifest["observation_count"]
