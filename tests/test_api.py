import json
import os
import shutil
from pathlib import Path

import pyarrow.parquet as pq
import pytest
from fastapi.testclient import TestClient

RELEASE = Path(os.environ.get("WIMP_TEST_RELEASE", ".local/staging"))


@pytest.fixture
def client(monkeypatch, synthetic_release):
    monkeypatch.setenv("WIMP_RELEASE", str((RELEASE if RELEASE.exists() else synthetic_release).resolve()))
    monkeypatch.setenv("WIMP_ALLOW_STAGING", "1")
    from wimp.api import app

    with TestClient(app) as c:
        yield c


@pytest.mark.parametrize("selection_revision", [None, "2026-12-03-nix-600", "2026-12-03-nix-600-opt-in"])
def test_release_defaults_and_explicit_selections(tmp_path, synthetic_release, monkeypatch, selection_revision):
    from wimp.api import app
    from wimp.build import validate, write
    from wimp.expression_contract import ANNOTATION_SELECTION_REVISION

    release = tmp_path / "archive"
    shutil.copytree(synthetic_release, release)
    source = next(d for d in pq.read_table(release / "datasets.parquet").to_pylist() if d["dataset_id"] == "denton")
    observation = pq.ParquetFile(release / "observations/dataset=denton/part.parquet").read().to_pylist()[0]
    datasets, links = [], []
    # Put the Parquet records in a different order from the public dataset selector.
    for name in ("optional", "retired", "denton"):
        datasets.append(dict(source, dataset_id=name, default_selected=name == "denton"))
        point = dict(observation, observation_id=f"{name}:2", dataset_id=name)
        write(release / f"observations/dataset={name}/part.parquet", [point])
        links.append(dict(observation_id=point["observation_id"], gene_id="ZmTest", method="direct"))
    write(release / "datasets.parquet", datasets)
    write(release / "links.parquet", links)
    manifest = dict(
        release_id="archive", staging=True, files={}, source_inputs={}, archive_dataset_count=3, archive_observation_count=3,
        dataset_count=2, observation_count=2, public_datasets=["denton", "optional"],
        default_datasets=["denton"], retired_datasets=["retired"],
    )
    if selection_revision:
        manifest.update(annotation_index=1, evidence_policy="december-8020", selection_revision=selection_revision)
    (release / "manifest.json").write_text(json.dumps(manifest))
    validate(release)
    monkeypatch.setenv("WIMP_RELEASE", str(release))
    monkeypatch.setenv("WIMP_ALLOW_STAGING", "1")
    with TestClient(app) as api:
        for version in (1, 2):
            response = api.get(f"/api/v{version}/release")
            assert response.status_code == 200
            assert [row["dataset_id"] for row in response.json()["datasets"]] == ["denton", "optional"]
        metadata = api.get("/api/v1/release").json()
        assert metadata["observation_count"] == 2
        defaults = {"denton", "optional"} if selection_revision else {"denton"}
        assert set(metadata["default_datasets"]) == defaults
        assert {d["dataset_id"] for d in metadata["datasets"] if d["default_selected"]} == defaults
        if selection_revision:
            assert metadata["selection_revision"] == ANNOTATION_SELECTION_REVISION
        selections = [({}, defaults), ({"datasets": ["optional"]}, {"optional"}), ({"datasets": []}, set())]
        for selection, expected in selections:
            result = api.post("/api/v1/evidence", json=dict(identifiers=["PGR5"], related=False, **selection))
            assert result.status_code == 200
            assert {p["dataset_id"] for p in result.json()["results"][0]["points"]} == expected


def test_resolution_and_species_filters(client):
    r = client.post("/api/v1/evidence", json={"identifiers": ["PGR5", "unknown_gene"]})
    assert r.status_code == 200
    data = r.json()
    assert data["results"][0]["status"] == "resolved"
    assert data["results"][1]["status"] == "unknown"
    assert data["results"][0]["summary"]["n"] > 0
    filtered = client.post("/api/v1/evidence", json={"identifiers": ["PGR5"], "species": ["Sv"]}).json()
    assert all(p["species"] == "Sv" for p in filtered["results"][0]["points"])
    empty = client.post("/api/v1/evidence", json={"identifiers": ["PGR5"], "datasets": []}).json()
    assert not empty["results"][0]["points"] and empty["results"][0]["summary"]["n"] == 0


def test_gene_id_lookup_accepts_catalogued_loci_and_rejects_symbols(client):
    release = client.get("/api/v2/release").json()["release_id"]
    candidates = client.post("/api/v1/resolve", json={"identifiers": ["PGR5"]}).json()["results"][0]["candidates"]
    gene_id = candidates[0]["gene_id"]
    body = {"release_id": release, "identifiers": ["PGR5", gene_id, "unrecognised-locus", gene_id]}
    response = client.post("/api/v2/gene-ids", json=body)
    assert response.status_code == 200
    assert response.json() == {"release_id": release, "gene_ids": [gene_id, gene_id]}
    for ids in ([], ["a"] * 101, ["A" * 201]):
        assert client.post("/api/v2/gene-ids", json={"identifiers": ids}).status_code == 422
    assert client.post("/api/v2/gene-ids", json={**body, "release_id": "other"}).status_code == 409


def test_exports_and_bad_requests(client):
    body = {"identifiers": ["PGR5", "PGR5"]}
    response = client.post("/api/v1/export", json=body)
    import csv
    import io

    rows = list(csv.DictReader(io.StringIO(response.text)))
    assert rows and len(rows) == len({r["observation_id"] for r in rows})
    assert client.post("/api/v1/evidence", json={"identifiers": ["PGR5"] * 101}).status_code == 422
    assert client.post("/api/v1/evidence", json={"identifiers": ["PGR5"], "datasets": ["aplfq"]}).status_code == 422
    assert client.post("/api/v1/evidence", json={"identifiers": ["PGR5"], "release_id": "stale"}).status_code == 409
    assert client.get("/api/v1/genes/nope").status_code == 404
    assert client.get("/readyz").status_code == 200


def test_retired_2012_entries_cannot_be_selected(client):
    for version in ["v1", "v2"]:
        metadata = client.get(f"/api/{version}/release").json()
        ids = {d["dataset_id"] for d in metadata["datasets"]}
        assert not ids.intersection({"chang_d", "chang_j"})
        assert metadata["dataset_count"] == len(ids)
        for retired in ["chang_d", "chang_j"]:
            assert (
                client.post(f"/api/{version}/evidence", json=dict(identifiers=["PGR5"], datasets=[retired])).status_code
                == 422
            )


def test_request_connection_cleanup_and_parallel_selections(synthetic_release, monkeypatch):
    from concurrent.futures import ThreadPoolExecutor
    import duckdb
    from wimp import api
    from wimp.service import Store

    store = Store(synthetic_release)
    with pytest.raises(RuntimeError, match="interrupted"):
        with store.request_connection():
            connection = store.local.connection
            with store.request_connection():
                assert connection is store.local.connection
                raise RuntimeError("interrupted")
    assert not hasattr(store.local, "connection")
    with pytest.raises(duckdb.Error):
        connection.execute("select 1")

    monkeypatch.setenv("WIMP_RELEASE", str(synthetic_release))
    monkeypatch.setenv("WIMP_ALLOW_STAGING", "1")
    with TestClient(api.app) as client:
        def selected(exclude):
            response = client.post("/api/v2/availability", json=dict(
                identifiers=["PGR5"], include_plant_options=True, excluded_loci=["ZmTest"] if exclude else []))
            response.raise_for_status()
            return response.json()["evidence"]["results"][0]["summary"]["observation_ids"]
        with ThreadPoolExecutor(2) as workers:
            assert list(workers.map(selected, [True, False] * 3)) == [[], ["denton:2"]] * 3
