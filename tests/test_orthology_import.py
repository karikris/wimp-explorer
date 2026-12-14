"""Enforce retirement of legacy homology fallbacks and authoritative ten-plant-only serving."""

from __future__ import annotations

import gzip
from contextlib import closing
import json
import os
import subprocess
import shutil
import sqlite3
from pathlib import Path

import pyarrow as pa
import pyarrow.parquet as pq
import pytest

from wimp import api as api_mod
from wimp.build import ReleaseValidationError, build, validate, write
from wimp.relationships import RelationshipIntegrityError, ten_plant_contract
from wimp.service import EvidenceUnavailable, Store


def test_build_rejects_retired_legacy_orthology_argument(tmp_path: Path):
    with pytest.raises(ValueError, match="retired"):
        build(tmp_path / "source", tmp_path / "out", orthology=tmp_path / "legacy-of")


def test_runtime_ignores_retired_parquet_tables_and_serves_ten_plant_contract(
    tmp_path: Path, synthetic_release: Path
):
    """Neither Store nor /api/v1/genes falls back to retired legacy tables; 10-plant relationship_contract works alone."""
    rel = tmp_path / "ten-plant-only"
    shutil.copytree(synthetic_release, rel)
    write(
        rel / "aliases.parquet",
        [
            {"alias": "ZmTest", "gene_id": "ZmTest", "method": "exact"},
            {"alias": "SvTest", "gene_id": "SvTest", "method": "exact"},
        ],
    )

    # Plant stray legacy Parquet files without a relationship_contract: runtime must ignore them completely.
    legacy_members = rel / ("member" + "ships.parquet")
    legacy_rels = rel / ("rela" + "tions.parquet")
    write(legacy_members, [{"gene_id": "ZmTest", "group_id": "OG0000001"}])
    write(
        legacy_rels,
        [{"gene_id": "ZmTest", "related_gene_id": "SvTest", "relation": "1:1", "group_id": "OG0000001"}],
    )

    store = Store(rel, pooled=True)
    api_mod.app.state.store = store
    try:
        ev = store.evidence(["ZmTest"], ["Zm", "Sv", "Sb"], [d["dataset_id"] for d in store.datasets], None)
        res = ev["results"][0]
        assert res["status"] == "resolved"
        assert res["relationships"] == []
        assert res["evolutionary_groups"] == []
        assert [g["gene_id"] for g in res["genes"]] == ["ZmTest"]

        gene_resp = api_mod.gene("ZmTest")
        assert gene_resp["relationships"] == []
        assert gene_resp["typed_relationships"] == []
    finally:
        store.close()
        api_mod.app.state.store = None

    # Now remove legacy files and attach the authoritative 10-plant relationship contract + evolution_* tables.
    legacy_members.unlink()
    legacy_rels.unlink()
    family = {
        "run_id": "deed24c3046dd8c8",
        "group_id": "deed24c3046dd8c8:OG0017354",
        "genes": [
            {"gene_id": "ZmTest", "species": "Zm", "description": "Zm test"},
            {"gene_id": "SvTest", "species": "Sv", "description": "Sv test"},
        ],
        "orthologs": [{"source_genes": ["ZmTest"], "target_genes": ["SvTest"], "relation": "1:1"}],
        "duplications": [],
    }
    pq.write_table(
        pa.Table.from_pylist([{"group_id": family["group_id"], "payload": gzip.compress(json.dumps(family).encode())}]),
        rel / "evolution_groups.parquet",
    )
    pq.write_table(
        pa.Table.from_pylist(
            [
                {"gene_id": "ZmTest", "group_id": family["group_id"], "assigned": True},
                {"gene_id": "SvTest", "group_id": family["group_id"], "assigned": True},
            ]
        ),
        rel / "evolution_members.parquet",
    )
    manifest = json.loads((rel / "manifest.json").read_text(encoding="utf-8"))
    manifest["orthology_run"] = "deed24c3046dd8c8"
    manifest["relationship_contract"] = ten_plant_contract()
    (rel / "manifest.json").write_text(json.dumps(manifest, indent=2), encoding="utf-8")

    store = Store(rel, pooled=True)
    api_mod.app.state.store = store
    try:
        ev = store.evidence(["ZmTest"], ["Zm", "Sv", "Sb"], [d["dataset_id"] for d in store.datasets], None)
        res = ev["results"][0]
        assert res["status"] == "resolved"
        assert {r["related_gene_id"] for r in res["relationships"]} == {"SvTest"}
        assert res["evolutionary_groups"] == [family["group_id"]]

        gene_resp = api_mod.gene("ZmTest")
        assert {r["related_gene_id"] for r in gene_resp["relationships"]} == {"SvTest"}
        assert {r["gene_id"] for r in gene_resp["typed_relationships"]} == {"ZmTest", "SvTest"}
    finally:
        store.close()
        api_mod.app.state.store = None

def invalid_contracts():
    valid = ten_plant_contract()
    species = valid["inference_species"]
    return {
        "null": None,
        "missing_identity": {"inference_species_count": 10},
        "foreign_run": {**valid, "run_id": "other-run"},
        "foreign_index": {**valid, "source_index_sha256": "0" * 64},
        "three_species": {**valid, "inference_species_count": 3, "inference_species": ["Sb", "Sv", "Zm"]},
        "eleven_species": {**valid, "inference_species_count": 11, "inference_species": [*species, "other"]},
        "same_count_foreign_species": {**valid, "inference_species": [*species[:-1], "other"]},
        "duplicate_species": {**valid, "inference_species": [*species[:-1], species[0]]},
        "wrong_count": {**valid, "inference_species_count": 9},
    }


@pytest.mark.parametrize("case,contract", invalid_contracts().items())
def test_validate_and_serve_reject_foreign_or_incomplete_inference(tmp_path, synthetic_release, case, contract):
    release = tmp_path / case
    shutil.copytree(synthetic_release, release)
    manifest = release / "manifest.json"
    manifest.write_text(json.dumps({**json.loads(manifest.read_text()), "relationship_contract": contract}))
    with pytest.raises(ReleaseValidationError, match="ten-plant"):
        validate(release)
    with pytest.raises(RelationshipIntegrityError, match="ten-plant"):
        Store(release)


def test_php_accepts_only_the_same_ten_plant_contract():
    php = os.environ.get("PHP_BIN") or shutil.which("php")
    if not php:
        pytest.skip("PHP unavailable")
    manifests = [{}, {"relationship_contract": ten_plant_contract()}]
    manifests.extend({"relationship_contract": value} for value in invalid_contracts().values())
    code = r"""
        require 'hosting/shared/backend.php';
        $results = [];
        foreach (json_decode(stream_get_contents(STDIN), true) as $manifest) {
            try { \Wimp\Shared\validateRelationshipContract($manifest); $results[] = true; }
            catch (\Wimp\Shared\EvidenceUnavailable $e) { $results[] = false; }
        }
        echo json_encode($results);
    """
    result = subprocess.check_output([php, "-r", code], input=json.dumps(manifests), text=True,
                                     cwd=Path(__file__).resolve().parents[1])
    assert json.loads(result) == [True, True, *([False] * len(invalid_contracts()))]


@pytest.mark.parametrize("member_key,payload_key,payload_run", [
    ("other:OG0000001", "other:OG0000001", "other"),
    ("deed24c3046dd8c8:OG0000001", "deed24c3046dd8c8:OG0000001", "other"),
    ("deed24c3046dd8c8:OG0000001", "deed24c3046dd8c8:OG0000002", "deed24c3046dd8c8"),
])
def test_materialized_family_must_belong_to_declared_run(tmp_path, synthetic_release, member_key, payload_key, payload_run):
    release = tmp_path / "conflicting-family"
    shutil.copytree(synthetic_release, release)
    manifest = release / "manifest.json"
    manifest.write_text(json.dumps({**json.loads(manifest.read_text()), "relationship_contract": ten_plant_contract()}))
    write(release / "evolution_members.parquet", [{"gene_id": "ZmTest", "group_id": member_key}])
    family = dict(group_id=payload_key, run_id=payload_run, genes=[], orthologs=[], duplications=[])
    write(release / "evolution_groups.parquet", [{"group_id": member_key, "payload": gzip.compress(json.dumps(family).encode())}])
    store = Store(release)
    try:
        with pytest.raises(EvidenceUnavailable, match="ten-plant"):
            store.relationship_context(["ZmTest"])
    finally:
        store.close()


def test_publication_preparation_excludes_injected_legacy_tables_and_preserves_core_projection(
    tmp_path, synthetic_release, monkeypatch,
):
    """Exercise both entry points with real temporary Parquet and SQLite data, including poison legacy links."""
    monkeypatch.syspath_prepend(str(Path(__file__).resolve().parents[1] / "scripts"))
    import prepare_relationship_release as preparation
    import validate_relationship_release as validation
    from wimp.build import sha

    base = tmp_path / "base"
    shutil.copytree(synthetic_release, base)
    retired = preparation.RETIRED_ROOT_TABLES
    write(base / "memberships.parquet", [{"gene_id": "ZmTest", "group_id": "poison"}])
    write(base / "relations.parquet", [{"gene_id": "ZmTest", "related_gene_id": "poison"}])
    manifest = json.loads((base / "manifest.json").read_text())
    catalogue = {"versions": {"OrthoFinder": "annotation-source-fixture"}}
    manifest.update(files={name: sha(base / name) for name in retired}, orthology_run="retired-fixture",
                    annotation_catalogue=catalogue,
                    dataset_count=pq.read_table(base / "datasets.parquet").num_rows)
    (base / "manifest.json").write_text(json.dumps(manifest))

    evolution = tmp_path / "indexed"
    evolution.mkdir()
    contract = ten_plant_contract()
    (evolution / "release.json").write_text(json.dumps({
        "run_id": contract["run_id"], "index_sha256": contract["source_index_sha256"],
    }))
    frozen = json.loads((Path(__file__).resolve().parents[1] / "config/ten_plant_reference.json").read_text())
    (evolution / "cohort.json").write_text(json.dumps(frozen["inputs"]))
    with sqlite3.connect(evolution / "evolution.sqlite") as db:
        db.executescript("""
            CREATE TABLE genes(species TEXT,gene TEXT,group_id TEXT,assigned INTEGER);
            INSERT INTO genes VALUES ('Zm','ZmTest','OG0000001',1),('Sv','SvTest','OG0000001',1);
            CREATE TABLE pairs(source TEXT,target TEXT,left_genes TEXT,right_genes TEXT,witness TEXT,group_id TEXT);
            INSERT INTO pairs VALUES ('Zm','Sv','["ZmTest"]','["SvTest"]','fixture','OG0000001');
            CREATE TABLE duplications(node TEXT,support REAL,kind TEXT,left_genes TEXT,right_genes TEXT,group_id TEXT);
            CREATE TABLE trees(tree_json TEXT,group_id TEXT);
        """)
    # Only authentication of this deliberately tiny index is replaced; foreign-contract guards have separate tests.
    monkeypatch.setattr(preparation, "verify_inference_inputs", lambda *_: None)
    output = tmp_path / "publication"
    preparation.prepare(base, evolution, output, None)
    published = json.loads((output / "manifest.json").read_text())
    assert all(not (output / name).exists() and name not in published["files"] for name in retired)
    assert published["orthology_run"] == contract["run_id"]
    assert published["annotation_catalogue"] == catalogue
    with closing(Store(output)) as store:
        context = store.relationship_context(["ZmTest"])
        assert context["gene_ids"] == ["SvTest", "ZmTest"]
        assert {r["related_gene_id"] for r in context["relationships"]} == {"SvTest"}

    php = os.environ.get("PHP_BIN") or shutil.which("php")
    if not php:
        pytest.skip("PHP unavailable for exhaustive native classifier validation")
    report = tmp_path / "validation.json"
    validation.check(output, base, evolution, Path(php), report)
    assert json.loads(report.read_text())["php_python_parity"] is True
    # An output recontaminated after preparation must fail, even when its new digest is recorded.
    shutil.copy2(base / "relations.parquet", output / "relations.parquet")
    published["files"]["relations.parquet"] = sha(output / "relations.parquet")
    (output / "manifest.json").write_text(json.dumps(published))
    with pytest.raises(ValueError, match="retired root-level"):
        validation.check(output, base, evolution, Path(php), report)
