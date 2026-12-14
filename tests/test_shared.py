"""PHP summary and optional live MySQL parity checks, without HostPapa credentials."""

import csv
import io
import json
import os
import shutil
import subprocess
from pathlib import Path

import httpx2 as httpx
import pytest

from wimp.service import EFFECT_ORIENTATION, Store, orient_effects, orient_evidence, summary
import importlib.util

_spec = importlib.util.spec_from_file_location("shared_package", Path("scripts/package_shared.py"))
_package = importlib.util.module_from_spec(_spec)
_spec.loader.exec_module(_package)
literal = _package.literal


def test_sql_literals_include_empty_strings_and_binary():
    assert literal("") == "''"
    assert literal(b"\x00\xff") == "0x00ff"
    assert literal(None) == "NULL"
    assert literal("x'\\").startswith("CONVERT(0x")


def test_php_summary_matches_python():
    php = os.environ.get("PHP_BIN") or shutil.which("php")
    if not php:
        pytest.skip("PHP unavailable")
    rows = [
        dict(observation_id=k, dataset_id=d, feature_id=k, m=m, bs=b, effect=e, summary_eligible=ok)
        for k, d, m, b, e, ok in [
            ("a", "one", 2, 4, 1, True),
            ("b", "one", 1, 1, 9, True),
            ("c", "two", 1, 8, 3, True),
            ("d", "three", 1, 2, 5, False),
        ]
    ]
    code = "require 'hosting/shared/backend.php'; echo json_encode(\\Wimp\\Shared\\summary(json_decode(stream_get_contents(STDIN),true)));"
    actual = json.loads(subprocess.check_output([php, "-r", code], input=json.dumps(rows).encode()))
    assert actual == summary(rows)


def test_archived_effects_serve_in_bs_over_m_orientation():
    direct = dict(effect_semantics="direct", effect=2.0, m=2.0, bs=8.0, p=0.01, q=0.02)
    unavailable = dict(effect_semantics="direct", effect=None)
    translation = dict(effect_semantics="XTAIL log2(BS/M TE)", effect=-1.0, rna_effect=0.5, ribo_effect=-0.5)
    marker = dict(effect_semantics="marker", effect=-1.0)
    source = [direct, unavailable, translation, marker]
    expected = [dict(row, log2_BS_over_M=row["effect"]) for row in source[:3]] + [marker]
    assert [orient_effects(row.copy()) for row in source] == expected
    summary_value = dict(n=2, mean=1.25, se=0.75, observation_ids=["a", "b"])
    data = orient_evidence(dict(results=[dict(points=[direct.copy()], summary=summary_value.copy())]))
    assert data["effect_orientation"] == "log2(BS/M)"
    assert data["results"][0]["summary"] == summary_value

    php = os.environ.get("PHP_BIN") or shutil.which("php")
    if php:
        code = (
            "require 'hosting/shared/backend.php'; "
            "echo json_encode(array_map('\\Wimp\\Shared\\orientEffects',"
            "json_decode(stream_get_contents(STDIN),true)));"
        )
        actual = json.loads(subprocess.check_output([php, "-r", code], input=json.dumps(source).encode()))
        assert actual == expected


URL = os.environ.get("WIMP_SHARED_URL")
RELEASE = Path(os.environ.get("WIMP_TEST_RELEASE", "releases/current"))
live = pytest.mark.skipif(not URL or not RELEASE.exists(), reason="Live PHP/MySQL parity server unavailable")


@live
@pytest.mark.parametrize(
    "selection",
    [
        {"identifiers": ["PGR5", "PGRL1alpha", "PGRL1beta"]},
        {"identifiers": ["NdhH", "CURT1A", "NDHO", "NdhM"]},
        {"identifiers": ["PsbS", "VDE", "ZEP", "FtsH1/5", "GR2", "DIC(1/2/3)"]},
        {"identifiers": ["PGR5"], "species": ["Sv"]},
        {"identifiers": ["PGR5"], "datasets": ["friso", "majeran08", "bez"]},
        {"identifiers": ["PGR5"], "datasets": []},
        {"identifiers": ["PGR5"], "loci": []},
        {"identifiers": ["PGR5"], "related": False},
        {"identifiers": ["unknown_gene", "x' OR 1=1 --"]},
        {"identifiers": ["RBCL", "PEPC1"]},
    ],
)
def test_shared_evidence_matches_duckdb(selection):
    expected_store = Store(RELEASE.resolve())
    expected = expected_store.evidence(
        selection["identifiers"],
        selection.get("species", ["Zm", "Sb", "Sv"]),
        selection.get("datasets", [d["dataset_id"] for d in expected_store.datasets if d.get("default_selected") is not False]),
        selection.get("loci"),
        selection.get("related", True),
    )
    response = httpx.post(URL + "/api/v1/evidence", json=selection, timeout=60)
    assert response.status_code == 200, response.text
    actual = response.json()
    assert actual["effect_orientation"] == EFFECT_ORIENTATION
    orient_evidence(expected)
    assert actual["release_id"] == expected["release_id"]
    for a, e in zip(actual["results"], expected["results"], strict=True):
        assert a["status"] == e["status"]
        ap = {p["observation_id"]: p for p in a["points"]}
        ep = {p["observation_id"]: p for p in e["points"]}
        assert ap.keys() == ep.keys()
        for oid, p in ep.items():
            assert ap[oid] == p
        assert a["summary"]["n"] == e["summary"]["n"]
        assert a["summary"]["observation_ids"] == e["summary"]["observation_ids"]
        for field in ("mean", "se"):
            if e["summary"][field] is None:
                assert a["summary"][field] is None
            else:
                assert a["summary"][field] == pytest.approx(e["summary"][field], abs=1e-12)
        assert a.get("mapping_caveat") == e.get("mapping_caveat")
        assert {g["gene_id"] for g in a["genes"]} == {g["gene_id"] for g in e["genes"]}


@live
def test_shared_validation_and_exports():
    assert httpx.get(URL + "/readyz").status_code == 200
    for body, code in [
        ({"identifiers": ["PGR5"] * 101}, 422),
        ({"identifiers": ["PGR5"], "datasets": ["aplfq"]}, 422),
        ({"identifiers": ["PGR5"], "species": ["At"]}, 422),
        ({"identifiers": ["PGR5"], "release_id": "stale"}, 409),
    ]:
        r = httpx.post(URL + "/api/v1/evidence", json=body)
        assert r.status_code == code, r.text
    assert httpx.get(URL + "/api/v1/evidence").status_code == 405
    assert httpx.get(URL + "/api/v1/genes/unknown").status_code == 404
    assert "PGR5" in httpx.get(URL + "/api/v1/search", params={"q": "PGR5"}, timeout=30).json()["matches"]
    data = httpx.post(URL + "/api/v1/export?format=json", json={"identifiers": ["PGR5", "PGR5"]}).json()
    rows = list(
        csv.DictReader(io.StringIO(httpx.post(URL + "/api/v1/export", json={"identifiers": ["PGR5", "PGR5"]}).text))
    )
    assert len(rows) == len({r["observation_id"] for r in rows}) == len(data["results"][0]["points"])


@live
def test_full_shared_observation_roundtrip():
    import gzip
    import struct
    from wimp.build import connect

    php = os.environ.get("PHP_BIN") or shutil.which("php")
    if not php or not os.environ.get("WIMP_SHARED_PRIVATE"):
        pytest.skip("Private local CLI database configuration unavailable")
    con = connect(RELEASE.resolve())
    meta = json.loads((RELEASE / "manifest.json").read_text())
    query = "SELECT observation_id,to_json(o) FROM observations o"
    args = []
    if "public_datasets" in meta:
        query += " WHERE dataset_id IN (SELECT unnest(?))"
        args.append(meta["public_datasets"])
    expected_rows = dict(con.execute(query, args).fetchall())
    expected_count = len(expected_rows)
    expected_refs = {}
    process = subprocess.Popen([php, "tests/shared_stream.php"], stdout=subprocess.PIPE)

    def read_exact(n):
        b = b""
        while len(b) < n:
            chunk = process.stdout.read(n - len(b))
            assert chunk, "Truncated verification stream"
            b += chunk
        return b

    count = 0
    while True:
        block_id, n = struct.unpack("!II", read_exact(8))
        if not n:
            break
        actual = json.loads(gzip.decompress(read_exact(n)))
        for index, row in enumerate(actual):
            oid = row['observation_id']
            # Additive releases append blocks; block creation order is not global ID order.
            assert row == json.loads(expected_rows.pop(oid))
            expected_refs[oid] = [oid,row['dataset_id'],row['species'],block_id,index]
        count += len(actual)
    assert count == expected_count and not expected_rows
    refs = 0
    for line in process.stdout:
        actual = json.loads(line)
        expected = expected_refs.pop(actual[0])
        actual[3] = int(actual[3])
        actual[4] = int(actual[4])
        assert actual == expected
        refs += 1
    assert refs == count and not expected_refs
    assert process.wait(timeout=30) == 0


def test_packaged_chunks_follow_transitive_imports_and_prune_previous_build(tmp_path):
    from wimp.php_bundle import copy_frontend

    dist, public = tmp_path / "dist", tmp_path / "site"
    chunks = dist / "_astro"
    chunks.mkdir(parents=True)
    entry, lazy, orphan = ("entry.abcdefgh.js", "dialog.abcdefgh.js", "unused.abcdefgh.js")
    (dist / "index.html").write_text(f'<script type="module" src="/_astro/{entry}"></script>')
    (chunks / entry).write_text(f'import("./{lazy}");')
    (chunks / lazy).write_text("export default 1")
    (chunks / orphan).write_text("export default 0")
    (public / "_astro").mkdir(parents=True)
    (public / "_astro" / "old.abcdefgh.js").write_text("export default 2")
    copy_frontend(dist, public, "fixture")
    assert {p.name for p in (public / "_astro").iterdir()} == {entry, lazy}
