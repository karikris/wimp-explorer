"""Regression tests binding annotations.sqlite by digest, schema and lookup before readiness/prepared mode."""

import hashlib
import json
from pathlib import Path
import shutil
import sqlite3

from fastapi.testclient import TestClient
import pytest

from wimp.annotation_search import SOURCES, symbol_key
from wimp.api import app
from wimp.build import ReleaseValidationError, validate, write
from wimp.release_inventory import finalize
from wimp.relationships import ten_plant_contract
from wimp.service import EvidenceUnavailable, Store


def _write_plot_labels(path: Path, release_id: str, entries: dict[str, object]) -> None:
    buckets = [{} for _ in range(256)]
    for gene_id, value in entries.items():
        buckets[hashlib.sha256(gene_id.encode()).digest()[0]][gene_id] = value
    payload = bytearray()
    offsets = [0]
    for bucket in buckets:
        payload.extend(json.dumps(bucket, separators=(",", ":")).encode("utf-8"))
        offsets.append(len(payload))
    header = json.dumps(
        {"format": 2, "release_id": release_id, "revision": "a" * 64, "offsets": offsets},
        separators=(",", ":"),
    ).encode("utf-8") + b"\n"
    path.write_bytes(header + bytes(payload))


def _write_annotation_db(
    db_path: Path,
    *,
    with_v3_field: bool = True,
    genes: list[tuple[int, str, str, str, str]] | None = None,
    terms: list[tuple[int, str]] | None = None,
    links: list[tuple[int, int, int, int, int]] | None = None,
) -> None:
    if db_path.exists():
        db_path.unlink()
    genes = genes or [
        (1, "ZmTest", "Zm", "Phosphoenolpyruvate carboxylase 1", '["PEPC1"]'),
        (2, "SvTest", "Sv", "Proton gradient regulation 5", '["PGR5"]'),
    ]
    terms = terms or [
        (1, "ZmTest"),
        (2, "PEPC1"),
        (3, "SvTest"),
        (4, "PGR5"),
    ]
    links = links or [
        (1, 1, SOURCES.index("Locus"), 0, 0),
        (1, 2, SOURCES.index("WIMP curated"), 0, 1),
        (2, 3, SOURCES.index("Locus"), 0, 0),
        (2, 4, SOURCES.index("WIMP curated"), 0, 1),
    ]
    db = sqlite3.connect(db_path)
    try:
        db.executescript("""
            CREATE TABLE ann_gene(gid INTEGER PRIMARY KEY,gene_id TEXT UNIQUE,species TEXT,component TEXT,
              description TEXT,swiss TEXT,annotation_source TEXT,names_json TEXT,review INTEGER);
            CREATE TABLE ann_term(tid INTEGER PRIMARY KEY,term TEXT,skey TEXT);
            CREATE TABLE ann_word(word TEXT,tid INTEGER,PRIMARY KEY(word,tid)) WITHOUT ROWID;
            CREATE TABLE ann_values(gene_id TEXT PRIMARY KEY,display_label TEXT,display_label_source TEXT,
              annotation_review_flags TEXT,comparisons_evaluated TEXT,symbol TEXT,symbol_source TEXT,
              gene_name TEXT,gene_name_source TEXT,swiss_prot_name TEXT,mercator_family TEXT) WITHOUT ROWID;
            CREATE TABLE wimp_maize_v5_models(v5_gene_id TEXT PRIMARY KEY,accepted_symbol TEXT,full_name TEXT,
              raw_symbols TEXT,raw_names TEXT,aliases TEXT) WITHOUT ROWID;
            CREATE TABLE wimp_maize_v5_terms(term_key TEXT,v5_gene_id TEXT,kind INTEGER,term TEXT,
              PRIMARY KEY(term_key,v5_gene_id,kind,term)) WITHOUT ROWID;
            CREATE TABLE wimp_maize_v4_v5(v4_gene_id TEXT,v5_gene_id TEXT,pan_genes INTEGER,maizemine INTEGER,
              pan_forward INTEGER,pan_reverse INTEGER,mine_forward INTEGER,mine_reverse INTEGER,auto_lookup INTEGER,
              mapping_status TEXT,protein_exact INTEGER,PRIMARY KEY(v4_gene_id,v5_gene_id)) WITHOUT ROWID;
        """)
        if with_v3_field:
            db.execute("CREATE TABLE ann_link(gid INTEGER,tid INTEGER,src INTEGER,kind INTEGER,field INTEGER)")
        else:
            db.execute("CREATE TABLE ann_link(gid INTEGER,tid INTEGER,src INTEGER,kind INTEGER)")
        for gid, gene_id, species, desc, names_json in genes:
            db.execute(
                "INSERT INTO ann_gene VALUES(?,?,?,'',?,'','WIMP curated',?,0)",
                (gid, gene_id, species, desc, names_json),
            )
            sym = json.loads(names_json)[0] if json.loads(names_json) else None
            db.execute(
                "INSERT INTO ann_values VALUES(?,?,'WIMP curated','[]','[]',?,'WIMP curated',?,NULL,NULL,NULL)",
                (gene_id, desc, sym, desc),
            )
        for tid, term in terms:
            db.execute("INSERT INTO ann_term VALUES(?,?,?)", (tid, term, symbol_key(term)))
        for gid, tid, src, kind, field in links:
            if with_v3_field:
                db.execute("INSERT INTO ann_link VALUES(?,?,?,?,?)", (gid, tid, src, kind, field))
            else:
                db.execute("INSERT INTO ann_link VALUES(?,?,?,?)", (gid, tid, src, kind))
        db.commit()
    finally:
        db.close()


def _write_unrelated_sqlite(db_path: Path) -> None:
    if db_path.exists():
        db_path.unlink()
    db = sqlite3.connect(db_path)
    try:
        db.execute("CREATE TABLE unrelated_notes(id INTEGER PRIMARY KEY, body TEXT)")
        db.execute("INSERT INTO unrelated_notes VALUES (1, 'wrong database')")
        db.commit()
    finally:
        db.close()


def _prepared_fixture(tmp_path: Path, synthetic_release: Path, *, with_v3_field: bool = True) -> Path:
    release = tmp_path / "prepared-release"
    shutil.copytree(synthetic_release, release)
    write(
        release / "aliases.parquet",
        [
            {"alias": "PEPC1", "gene_id": "ZmTest", "method": "curated_symbol"},
            {"alias": "PGR5", "gene_id": "SvTest", "method": "curated_symbol"},
        ],
    )
    _write_annotation_db(release / "annotations.sqlite", with_v3_field=with_v3_field)
    _write_plot_labels(release / "plot-labels.pack", "prepared-fixture", {"ZmTest": "PEPC1", "SvTest": "PGR5"})

    contract = ten_plant_contract()
    homology = release / "homology"
    homology.mkdir()
    cohort = {
        "run_id": contract["run_id"],
        "index_sha256": contract["source_index_sha256"],
        "plants": [{"species": s, "name": s} for s in contract["inference_species"]],
    }
    (homology / "cohort.json").write_text(json.dumps(cohort))

    manifest = json.loads((release / "manifest.json").read_text())
    manifest.update(
        release_id="prepared-fixture",
        staging=False,
        dataset_count=len(manifest.get("datasets", [])) or 21,
        annotation_index=3,
        relationship_contract=contract,
    )
    # Match actual datasets row count for wimp.build.validate().
    import pyarrow.parquet as pq
    manifest["dataset_count"] = pq.read_table(release / "datasets.parquet").num_rows
    manifest["files"] = finalize(release)
    (release / "manifest.json").write_text(json.dumps(manifest, indent=2))
    return release


@pytest.mark.parametrize("catalogue", [
    {"versions": {"OrthoFinder": "annotation-source-fixture", "RefGen_5": "provider-v5"}},
    {"versions": {"OrthoFinder": ten_plant_contract()["run_id"]}},
    {"display_priority": ["Weissmann 2021"]},
    None,
], ids=["inherited-producer", "ten-plant-producer", "unversioned-catalogue", "no-catalogue"])
def test_annotation_preparation_preserves_producer_and_relationship_provenance(
    tmp_path, synthetic_release, monkeypatch, catalogue,
):
    monkeypatch.syspath_prepend(str(Path(__file__).resolve().parents[1] / "scripts"))
    import annotation_release

    parent = tmp_path / "parent"
    shutil.copytree(synthetic_release, parent)
    write(parent / "datasets.parquet", [{"dataset_id": "denton", "default_selected": True}])
    manifest_path = parent / "manifest.json"
    parent_manifest = json.loads(manifest_path.read_bytes())
    contract = ten_plant_contract()
    parent_manifest.update(relationship_contract=contract, orthology_run="prior-projection",
                           annotation_catalogue={"versions": {"OrthoFinder": "prior-index-producer"}})
    manifest_path.write_text(json.dumps(parent_manifest))
    index = tmp_path / "index"
    index.mkdir()
    _write_annotation_db(index / "annotations.sqlite")
    if catalogue is not None:
        (index / "catalogue.json").write_text(json.dumps(catalogue))

    child = tmp_path / "child"
    annotation_release.prepare(parent, index, child)
    prepared = json.loads((child / "manifest.json").read_bytes())
    assert prepared["relationship_contract"] == contract
    assert prepared["orthology_run"] == contract["run_id"]
    if catalogue is None:
        assert "annotation_catalogue" not in prepared
    else:
        assert prepared["annotation_catalogue"] == catalogue
    assert prepared["files"]["annotations.sqlite"] == hashlib.sha256((index / "annotations.sqlite").read_bytes()).hexdigest()


def test_valid_prepared_release_passes_startup_readiness_and_search(tmp_path, synthetic_release, monkeypatch):
    release = _prepared_fixture(tmp_path, synthetic_release)
    validate(release)
    monkeypatch.setenv("WIMP_RELEASE", str(release))
    monkeypatch.setenv("WIMP_PREPARED_PREVIEW", "1")
    with TestClient(app) as client:
        ready = client.get("/readyz")
        assert ready.status_code == 200
        assert ready.json() == {"ok": True, "release_id": "prepared-fixture"}

        meta = client.get("/api/v2/release")
        assert meta.status_code == 200
        assert meta.json()["prepared_reference"] is True
        assert meta.json()["service_features"]["prepared_query"] is True

        search = client.get("/api/v2/search", params={"q": "PEPC1"})
        assert search.status_code == 200
        assert [m["gene_id"] for m in search.json()["matches"]] == ["ZmTest"]


@pytest.mark.parametrize("rehash_manifest", [False, True], ids=["stale-digest", "matching-digest"])
def test_unrelated_sqlite_schema_fails_startup_readiness_and_validate(
    tmp_path, synthetic_release, monkeypatch, rehash_manifest
):
    release = _prepared_fixture(tmp_path, synthetic_release)
    _write_unrelated_sqlite(release / "annotations.sqlite")
    if rehash_manifest:
        manifest = json.loads((release / "manifest.json").read_text())
        manifest["files"] = finalize(release)
        (release / "manifest.json").write_text(json.dumps(manifest, indent=2))

    # Direct Store readiness must fail closed.
    store = Store(release)
    with pytest.raises(EvidenceUnavailable, match="digest|missing required tables"):
        store.check_readiness()

    # Release validator must reject the wrong schema/digest.
    with pytest.raises(ReleaseValidationError, match="Checksum mismatch|missing required tables"):
        validate(release)

    # Prepared startup must fail rather than advertising prepared_reference=True.
    monkeypatch.setenv("WIMP_RELEASE", str(release))
    monkeypatch.setenv("WIMP_PREPARED_PREVIEW", "1")
    with pytest.raises(RuntimeError, match="annotation index verification failed"), TestClient(app):
        pytest.fail("Wrong annotation SQLite DB must fail prepared startup")

    # Non-prepared startup must also reject a bound wrong annotation DB.
    monkeypatch.delenv("WIMP_PREPARED_PREVIEW", raising=False)
    with pytest.raises(RuntimeError, match="annotation index verification failed"), TestClient(app):
        pytest.fail("Wrong annotation SQLite DB must fail startup")


def test_prepared_mode_requires_annotations_digest_in_manifest(tmp_path, synthetic_release, monkeypatch):
    release = _prepared_fixture(tmp_path, synthetic_release)
    manifest = json.loads((release / "manifest.json").read_text())
    del manifest["files"]["annotations.sqlite"]
    (release / "manifest.json").write_text(json.dumps(manifest, indent=2))

    store = Store(release)
    with pytest.raises(EvidenceUnavailable, match="SHA-256 digest"):
        store.check_readiness()

    monkeypatch.setenv("WIMP_RELEASE", str(release))
    monkeypatch.setenv("WIMP_PREPARED_PREVIEW", "1")
    with pytest.raises(RuntimeError, match="SHA-256 digest"), TestClient(app):
        pytest.fail("Prepared mode must require annotations.sqlite digest")


def test_annotation_schema_version_mismatch_is_rejected(tmp_path, synthetic_release, monkeypatch):
    release = _prepared_fixture(tmp_path, synthetic_release, with_v3_field=False)
    store = Store(release)
    with pytest.raises(EvidenceUnavailable, match="missing columns: field"):
        store.check_readiness()

    monkeypatch.setenv("WIMP_RELEASE", str(release))
    monkeypatch.setenv("WIMP_PREPARED_PREVIEW", "1")
    with pytest.raises(RuntimeError, match="missing columns: field"), TestClient(app):
        pytest.fail("v2 SQLite schema must not qualify as annotation_index=3")


def test_wrong_release_annotation_db_fails_known_lookup_probe(tmp_path, synthetic_release, monkeypatch):
    release = _prepared_fixture(tmp_path, synthetic_release)
    _write_annotation_db(
        release / "annotations.sqlite",
        genes=[(1, "OtherGene", "Zm", "Unrelated gene", '["OTHER1"]')],
        terms=[(1, "OtherGene"), (2, "OTHER1")],
        links=[(1, 1, SOURCES.index("Locus"), 0, 0), (1, 2, SOURCES.index("WIMP curated"), 0, 1)],
    )
    manifest = json.loads((release / "manifest.json").read_text())
    manifest["files"] = finalize(release)
    (release / "manifest.json").write_text(json.dumps(manifest, indent=2))

    store = Store(release)
    with pytest.raises(EvidenceUnavailable, match="Known annotation lookup failed"):
        store.check_readiness()

    monkeypatch.setenv("WIMP_RELEASE", str(release))
    monkeypatch.setenv("WIMP_PREPARED_PREVIEW", "1")
    with pytest.raises(RuntimeError, match="Known annotation lookup failed"), TestClient(app):
        pytest.fail("Annotation DB lacking release genes must fail prepared startup")


def test_runtime_annotation_swap_flips_readyz_and_search_to_503_and_recovers(tmp_path, synthetic_release, monkeypatch):
    release = _prepared_fixture(tmp_path, synthetic_release)
    backup = tmp_path / "annotations.sqlite.orig"
    shutil.copy2(release / "annotations.sqlite", backup)

    monkeypatch.setenv("WIMP_RELEASE", str(release))
    monkeypatch.setenv("WIMP_PREPARED_PREVIEW", "1")
    with TestClient(app) as client:
        assert client.get("/readyz").status_code == 200
        assert client.get("/api/v2/search", params={"q": "PEPC1"}).status_code == 200

        # Swap in an unrelated SQLite file after startup.
        _write_unrelated_sqlite(release / "annotations.sqlite")
        ready = client.get("/readyz")
        assert ready.status_code == 503
        assert ready.json() == {"detail": "WIMP evidence is unavailable."}

        search = client.get("/api/v2/search", params={"q": "PEPC1"})
        assert search.status_code == 503
        assert search.json() == {"detail": "WIMP evidence is unavailable."}

        # Restore the bound index and verify both readiness and search recover.
        shutil.copy2(backup, release / "annotations.sqlite")
        recovered_ready = client.get("/readyz")
        assert recovered_ready.status_code == 200
        assert recovered_ready.json() == {"ok": True, "release_id": "prepared-fixture"}
        recovered_search = client.get("/api/v2/search", params={"q": "PEPC1"})
        assert recovered_search.status_code == 200
        assert [m["gene_id"] for m in recovered_search.json()["matches"]] == ["ZmTest"]


def test_two_valid_annotation_dbs_both_resolving_pepc1_disagreeing_on_release_mapping(
    tmp_path, synthetic_release, monkeypatch
):
    """Two valid v3 DBs both resolve PEPC1 -> ZmTest, but disagree on PGR5/SvTest."""
    release = _prepared_fixture(tmp_path, synthetic_release)
    bound_backup = tmp_path / "bound.annotations.sqlite"
    shutil.copy2(release / "annotations.sqlite", bound_backup)

    # Second valid v3 DB resolves PEPC1 identically, but maps PGR5 to a different locus (SvWrong).
    sibling_db = tmp_path / "sibling.annotations.sqlite"
    _write_annotation_db(
        sibling_db,
        genes=[
            (1, "ZmTest", "Zm", "Phosphoenolpyruvate carboxylase 1", '["PEPC1"]'),
            (2, "SvWrong", "Sv", "Proton gradient regulation 5 (other release)", '["PGR5"]'),
        ],
        terms=[(1, "ZmTest"), (2, "PEPC1"), (3, "SvWrong"), (4, "PGR5")],
        links=[
            (1, 1, SOURCES.index("Locus"), 0, 0),
            (1, 2, SOURCES.index("WIMP curated"), 0, 1),
            (2, 3, SOURCES.index("Locus"), 0, 0),
            (2, 4, SOURCES.index("WIMP curated"), 0, 1),
        ],
    )

    # Startup with the bound DB succeeds, then post-startup replacement with the valid sibling DB
    # must flip BOTH /readyz and /api/v2/search to 503, and restoring the bound DB must recover both.
    monkeypatch.setenv("WIMP_RELEASE", str(release))
    monkeypatch.setenv("WIMP_PREPARED_PREVIEW", "1")
    with TestClient(app) as client:
        assert client.get("/readyz").status_code == 200
        assert [m["gene_id"] for m in client.get("/api/v2/search", params={"q": "PEPC1"}).json()["matches"]] == ["ZmTest"]

        shutil.copy2(sibling_db, release / "annotations.sqlite")
        assert client.get("/readyz").status_code == 503
        assert client.get("/api/v2/search", params={"q": "PEPC1"}).status_code == 503

        shutil.copy2(bound_backup, release / "annotations.sqlite")
        assert client.get("/readyz").status_code == 200
        assert [m["gene_id"] for m in client.get("/api/v2/search", params={"q": "PEPC1"}).json()["matches"]] == ["ZmTest"]
        assert [m["gene_id"] for m in client.get("/api/v2/search", params={"q": "PGR5"}).json()["matches"]] == ["SvTest"]

    # Even if manifest digest were rewritten to match the sibling DB, the release-specific probe
    # still rejects it because PGR5 / SvTest disagrees with the release's genes/aliases.
    shutil.copy2(sibling_db, release / "annotations.sqlite")
    manifest = json.loads((release / "manifest.json").read_text())
    manifest["files"] = finalize(release)
    (release / "manifest.json").write_text(json.dumps(manifest, indent=2))

    store = Store(release)
    with pytest.raises(EvidenceUnavailable, match="Known annotation lookup failed"):
        store.check_readiness()
    with pytest.raises(RuntimeError, match="Known annotation lookup failed"), TestClient(app):
        pytest.fail("Sibling annotation DB disagreeing on release-specific mapping must not qualify")


def test_readyz_caches_full_file_digest_across_repeated_polls_and_rehashes_on_change(
    tmp_path, synthetic_release, monkeypatch
):
    release = _prepared_fixture(tmp_path, synthetic_release)
    backup = tmp_path / "annotations.sqlite.orig"
    shutil.copy2(release / "annotations.sqlite", backup)

    hash_calls = 0
    real_file_digest = hashlib.file_digest

    def counted_file_digest(fileobj, digest, /):
        nonlocal hash_calls
        hash_calls += 1
        return real_file_digest(fileobj, digest)

    monkeypatch.setattr(hashlib, "file_digest", counted_file_digest)
    monkeypatch.setenv("WIMP_RELEASE", str(release))
    monkeypatch.setenv("WIMP_PREPARED_PREVIEW", "1")
    with TestClient(app) as client:
        # Cold startup hashed once.
        assert hash_calls == 1

        # Repeated /readyz and /api/v2/search calls must NOT re-hash the full file.
        for _ in range(10):
            assert client.get("/readyz").status_code == 200
        for _ in range(5):
            assert client.get("/api/v2/search", params={"q": "PEPC1"}).status_code == 200
        assert hash_calls == 1

        # Replacement invalidates the fingerprint and triggers re-verification.
        _write_unrelated_sqlite(release / "annotations.sqlite")
        assert client.get("/readyz").status_code == 503
        assert hash_calls == 2
        assert client.get("/api/v2/search", params={"q": "PEPC1"}).status_code == 503

        # Restoring the bound DB re-hashes once, then caches again for subsequent polls.
        shutil.copy2(backup, release / "annotations.sqlite")
        assert client.get("/readyz").status_code == 200
        recovered_hashes = hash_calls
        for _ in range(5):
            assert client.get("/readyz").status_code == 200
        assert hash_calls == recovered_hashes
