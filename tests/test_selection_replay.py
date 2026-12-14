"""C15 replay at native HTTP boundaries, checked against the frozen source observations."""
import csv
import hashlib
import io
import json
import math
import os
import statistics
from collections import defaultdict
from pathlib import Path

import httpx2
import pytest
from fastapi.testclient import TestClient

from wimp.api import app
from wimp.build import connect
from wimp.expression_contract import dataset_selection

FIXTURES = Path(__file__).parent / "fixtures"
FIXTURE = json.loads((FIXTURES / "selection-replay.json").read_text())
RELEASE = FIXTURE["release_id"]
candidate_path = Path(os.getenv("WIMP_TEST_RELEASE", "releases/current")) / "manifest.json"
if candidate_path.is_file():
    candidate_manifest = json.loads(candidate_path.read_text())
    if candidate_manifest.get("parent_manifest_sha256") == "d9a40f412f6ce4152d426a3d9850bf9bf5b8cc18d7161dad1e1d7d0608712df4":
        RELEASE = candidate_manifest["release_id"]
ALL = FIXTURE["datasets"]
ACTIVE = "2026-12-05-all-public"
OPT_IN = "2026-12-03-nix-600-opt-in"
OLD_ALL = "2026-12-03-nix-600"


def record(name, value):
    directory = os.getenv("WIMP_SELECTION_EVIDENCE")
    if directory:
        Path(directory).mkdir(parents=True, exist_ok=True)
        (Path(directory) / (name + ".json")).write_text(json.dumps(value, indent=2, ensure_ascii=False) + "\n")


def test_selection_without_historical_fields():
    manifest = {"release_id": "fixture"}
    def resolve(**kw):
        return dataset_selection(manifest, ["quiet", "measured"], ["quiet"], **kw)

    assert resolve() == dict(release_id="fixture", selection_revision=None, selection_mode="default", datasets=["quiet"])
    for ids in ([], ["quiet"], ["quiet", "quiet", "measured"]):
        old = dict(release_id="fixture", datasets=ids)
        assert resolve(replay=old) == resolve(datasets=ids)
        assert resolve(replay=resolve(datasets=ids)) == resolve(datasets=ids)
    with pytest.raises(ValueError, match="unknown"):
        resolve(replay=manifest)


@pytest.fixture(scope="module")
def release():
    path = Path(os.getenv("WIMP_TEST_RELEASE", "releases/current")).resolve()
    if not (path / "manifest.json").exists() or json.loads((path / "manifest.json").read_text())["release_id"] != RELEASE:
        pytest.skip("Requires extracted Weissmann 07 science release")
    return path


@pytest.fixture(scope="module", params=["php", "fastapi"])
def native(request, release):
    if request.param == "php":
        origin = os.getenv("WIMP_SHARED_URL")
        if not origin:
            pytest.skip("Requires the candidate PHP loopback origin")
        with httpx2.Client(base_url=origin, timeout=90) as client:
            assert client.get("/api/v2/release").json()["release_id"] == RELEASE
            yield "php", client
    else:
        with pytest.MonkeyPatch.context() as mp:
            mp.setenv("WIMP_RELEASE", str(release))
            with TestClient(app) as client:
                yield "fastapi", client


def source_rows(db, targets, datasets):
    # DISTINCT removes multiple locus links. Each original observation is one physical record.
    rows = db.execute("""
        SELECT DISTINCT o.observation_id,o.dataset_id,o.effect
        FROM observations o JOIN links l USING(observation_id)
        WHERE l.gene_id IN (SELECT unnest(?)) AND o.dataset_id IN (SELECT unnest(?))
          AND o.summary_eligible AND o.effect_semantics='direct' AND isfinite(o.effect)
          AND o.status NOT IN ('missing','not_detected','censored')
        ORDER BY o.observation_id""", [targets, datasets]).fetchall()
    if "ZemaCp092" in targets:
        # The fixture records the reviewed preferred accession and the visible alternative.
        rows = [r for r in rows if r[0] != "majeran08:113"]
    return rows


def population(rows):
    by_dataset = defaultdict(list)
    for _, ds, effect in rows:
        by_dataset[ds].append(effect)
    values = [statistics.mean(effects) for effects in by_dataset.values()]
    return dict(observation_ids=sorted(r[0] for r in rows), dataset_ids=sorted(by_dataset),
                n=len(values), mean=statistics.mean(values) if values else None,
                se=statistics.stdev(values) / math.sqrt(len(values)) if len(values) > 1 else None)


def assert_population(observed, reference):
    for key in ("observation_ids", "dataset_ids"):
        assert sorted(observed[key]) == reference[key]  # retain multiplicity
    assert observed["n"] == reference["n"]
    for key in ("mean", "se"):
        if reference[key] is None:
            assert observed[key] is None
        else:
            assert observed[key] == pytest.approx(reference[key], rel=0, abs=1e-12)


def post(client, route, body, headers=None):
    response = client.post(route, json=body, headers=headers)
    assert response.status_code == 200, (route, response.text[:300])
    return response


@pytest.mark.parametrize("case", FIXTURE["cases"], ids=lambda c: c["name"])
def test_source_backed_selection_and_export(native, release, case):
    engine, client = native
    query = dict(release_id=RELEASE, identifiers=case["identifiers"], related=False, **case["selection"])
    revision = query.get("selection_revision", ACTIVE)
    ids = sorted(query.get("datasets", [d for d in ALL if revision != OPT_IN or d != "nix2026_ribaq_hl"]))
    provenance = dict(release_id=RELEASE, selection_revision=revision,
                      selection_mode="explicit" if "datasets" in query else "default", datasets=ids)
    replay = dict(identifiers=query["identifiers"], related=False, replay=provenance)
    with connect(release) as db:
        sources = [source_rows(db, [t], ids) for t in case["targets"]]
    expected = [population(rows) for rows in sources]
    log = dict(release_id=RELEASE, request=query, selection_provenance=provenance, canonical_targets=case["targets"],
               expected=expected, responses={}, exports={})
    routes = ["/api/v1/evidence", "/api/v2/evidence"]
    if engine == "php":
        routes.append("/api/v2/query")
    for route in routes:
        raw = post(client, route, query).json()
        assert post(client, route, replay).json() == raw
        assert raw["selection_provenance"] == provenance
        results = raw.get("evidence", raw)["results"]
        observations = []
        for result, target, wanted, rows in zip(results, case["targets"], expected, sources, strict=True):
            assert result["seed_genes"] == [target]
            flags = sorted((p["observation_id"], p["dataset_id"], p["contributes_to_summary"]) for p in result["points"])
            if route == "/api/v2/query":
                # The unfiltered family bundle carries the original rows. The worker sets flags after filtering.
                assert all(ds in ids for _, ds, _ in flags)
                assert set(wanted["observation_ids"]) <= {oid for oid, _, _ in flags}
                observations.append(dict(target=target, source_rows=flags))
                continue
            actual = dict(result["summary"], dataset_ids=sorted({ds for _, ds, used in flags if used}))
            assert_population(actual, wanted)
            assert [(oid, ds) for oid, ds, used in flags if used] == [(oid, ds) for oid, ds, _ in rows]
            observations.append(dict(target=target, flags=flags, **actual))
        log["responses"][route] = observations
    for route in ("/api/v1/export?columns=full", "/api/v2/export?kind=observations&columns=full"):
        response = post(client, route, query)
        assert json.loads(response.headers["X-WIMP-Selection"]) == provenance
        assert response.content == post(client, route, replay).content
        rows = list(csv.DictReader(io.StringIO(response.text)))
        for name, wanted in zip(case["identifiers"], expected, strict=True):
            used = [r for r in rows if name in json.loads(r["summary_for"])]
            assert sorted(r["observation_id"] for r in used) == wanted["observation_ids"]
            assert sorted({r["dataset_id"] for r in used}) == wanted["dataset_ids"]
        if not ids:
            assert len(response.text.splitlines()) == 1
        log["exports"][route] = dict(selection_provenance=provenance, rows=len(rows), sha256=hashlib.sha256(response.content).hexdigest())
    record(engine+"-"+case["name"], log)


def test_download_and_query_envelopes_and_legacy_replay(native):
    engine, client = native
    base = dict(release_id=RELEASE, identifiers=["ndhH"])
    paths = ["/api/v2/selection", "/api/v2/availability", "/api/v2/measurements", "/api/v1/export?format=json",
             "/api/v1/export", "/api/v2/export?kind=measurements", "/api/v2/export?kind=translation"]
    observed = {}
    for route in paths:
        response = post(client, route, dict(base, datasets=[]))
        proof = (json.loads(response.headers["X-WIMP-Selection"]) if "X-WIMP-Selection" in response.headers
                 else response.json()["selection_provenance"])
        assert proof == dict(release_id=RELEASE, selection_mode="explicit", selection_revision=ACTIVE, datasets=[])
        observed[route] = proof
    route = "/api/v2/export?kind=observations&columns=full"
    default = post(client, route, base)
    explicit = post(client, route, dict(base, datasets=ALL))
    assert default.content == explicit.content
    assert json.loads(default.headers["X-WIMP-Selection"])["selection_mode"] == "default"
    assert json.loads(explicit.headers["X-WIMP-Selection"])["selection_mode"] == "explicit"
    for ids in ([], ["denton"], ALL):
        proof = post(client, "/api/v2/evidence", dict(base, replay=dict(release_id=RELEASE, datasets=ids))).json()["selection_provenance"]
        assert proof == dict(release_id=RELEASE, selection_revision=None, selection_mode="explicit", datasets=ids)
    for saved, code, reason in [({"release_id": RELEASE}, 422, "unknown"), ({"release_id": "other"}, 409, "release"),
                                ({"release_id": RELEASE, "selection_revision": "unrecorded"}, 422, "revision")]:
        response = client.post("/api/v2/evidence", json=dict(base, replay=saved))
        assert response.status_code == code and reason in response.json()["detail"].lower()
    record(engine+"-envelopes", observed)


def test_search_resolve_and_deduplicate(native):
    engine, client = native
    log = []
    for group in FIXTURE["normalization"]:
        targets = group["targets"]
        for name in group["inputs"]:
            row, = post(client, "/api/v1/resolve", {"identifiers":[name]}).json()["results"]
            assert row["status"] == group["status"]
            assert sorted({g["gene_id"] for g in row["candidates"]}) == targets
            search = client.get("/api/v2/search", params={"q":name}).json()["matches"]
            assert {r["gene_id"] for r in search[:len(targets)]} == set(targets)
            if group["status"] == "resolved":
                assert all(r["match_term"] == group["symbol"] for r in search[:len(targets)])
            log.append(dict(input=name,status=row["status"],candidates=[(r["gene_id"],r["species"]) for r in row["candidates"]],
                            suggestions=[(r["gene_id"],r["match_term"]) for r in search[:len(targets)]]))
        if group["status"] == "resolved":
            row, = post(client, "/api/v2/evidence", dict(identifiers=group["inputs"], datasets=[], related=False)).json()["results"]
            assert sorted(row["seed_genes"]) == targets
            assert {route["matched_symbol"] for route in row["lookup_provenance"]} == {group["symbol"]}
    record(engine+"-normalization", log)


def test_diagnostic_isolation(native, release, monkeypatch):
    engine, client = native
    monkeypatch.syspath_prepend(str(FIXTURES.parents[1] / "scripts"))
    from qualify_observation_restore import ndhh_control
    calls = []

    def fetch(route, body, headers=None):
        r = post(client, route, body, headers)
        calls.append(dict(route=route, identifiers=body["identifiers"], datasets=body.get("datasets"),
                          header=(headers or {}).get("X-WIMP-Local-Diagnostic","ordinary"),
                          sha256=hashlib.sha256(r.content).hexdigest()))
        return list(csv.DictReader(io.StringIO(r.text))) if "text/csv" in r.headers["content-type"] else r.json()

    reference = ndhh_control(fetch, release, RELEASE)
    for alias in ("ndhH", "ZemaCp092"):
        base = {"identifiers":[alias], "release_id":RELEASE}
        for route in ("/api/v2/evidence","/api/v2/export?kind=observations&columns=full"):
            ordinary = fetch(route, base)
            for mode in ("include","exclude"):
                assert fetch(route, base, {"X-WIMP-Local-Diagnostic":mode}) == ordinary
        assert fetch("/api/v2/evidence", dict(base,datasets=["denton","majeran08"]))["results"][0]["summary"]["n"] == 2
    record(engine+"-diagnostics", dict(release_id=RELEASE, reference=reference, requests=calls))


def source_populations(db):
    import gzip
    samples = {}
    for seed in ("ZemaCp092", "ZemaCp090", "SEVIR.1G000100", "Zm00001d031850"):
        packed = db.execute("""SELECT payload FROM evolution_groups JOIN evolution_members USING(group_id)
                               WHERE gene_id=?""",[seed]).fetchone()
        direct = {seed}
        family = {seed}
        if packed:
            group = json.loads(gzip.decompress(packed[0]))
            family = {g["gene_id"] for g in group["genes"]}
            for edge in group["orthologs"]:
                for a,b in (("source_genes","target_genes"),("target_genes","source_genes")):
                    if seed in edge[a]:
                        direct.update(edge[b])
        scopes = {}
        for key, targets in (("direct", direct),("expanded", family)):
            rows = source_rows(db, sorted(targets), ALL)
            scopes[key] = dict(targets=sorted(targets), **population(rows), rows=rows)
        samples[seed]=scopes
    return samples


def test_worker_references_match_release_rows(release):
    with connect(release) as db:
        observed = source_populations(db)
    assert json.loads(json.dumps(observed)) == FIXTURE["worker_populations"]
    record("source-populations", dict(release_id=RELEASE, manifest_sha256=hashlib.sha256((release/"manifest.json").read_bytes()).hexdigest(),
                                      datasets=ALL,populations=observed))
