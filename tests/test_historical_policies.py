"""Step 4: Historical release replay, four policy lineages, frozen manifest integrity, and logical comparison tests."""

from __future__ import annotations

import importlib.util
import json
import shutil
import sqlite3
from pathlib import Path

import pyarrow as pa
import pyarrow.parquet as pq
import pytest

from _source_fixture import create_source_fixture
from wimp.build import ReleaseValidationError, build, validate
from wimp.policies import available_policies, load_policy, policy_for_release

ROOT = Path(__file__).resolve().parents[1]


def _load_replay_module():
    path = ROOT / "scripts/replay_retained_science.py"
    spec = importlib.util.spec_from_file_location("_wimp_replay_retained_science", path)
    mod = importlib.util.module_from_spec(spec)
    spec.loader.exec_module(mod)
    return mod


def test_frozen_historical_manifests_bound_externally_without_mutation(tmp_path: Path):
    dec2 = ROOT / "releases/2026-12-02-expression-deed24c3046dd8c8"
    if not (dec2 / "manifest.json").is_file():
        pytest.skip("Local December 2 frozen release not present")

    raw_manifest = json.loads((dec2 / "manifest.json").read_text(encoding="utf-8"))
    assert "science_policy_id" not in raw_manifest
    assert "tausta_section14_unresolved" not in raw_manifest

    pol = policy_for_release(dec2)
    assert pol["policy_id"] == "december-2026-12-02"
    assert pol["lineage"] == "december-expression"
    assert pol["stamp_manifest"] is False

    # Mutating a single byte of a frozen historical manifest breaks its external digest binding.
    tampered = tmp_path / "tampered-dec2"
    tampered.mkdir()
    (tampered / "manifest.json").write_text((dec2 / "manifest.json").read_text(encoding="utf-8") + "\n", encoding="utf-8")
    with pytest.raises(ValueError, match="neither a stamped science_policy_id nor a matching frozen manifest"):
        policy_for_release(tampered)


def test_four_distinct_policy_lineages_produce_expected_scientific_differences(tmp_path: Path):
    assert {"december-2026-12-02", "weissmann-2026-12-04", "phase5-reconciliation", "sprint1-2026-12-07"}.issubset(
        set(available_policies())
    )

    # Add an AF accession row in Denton so Phase 5's exact B73 v3 AF/AY/EF crosswalk is exercised directly.
    fixture = create_source_fixture(
        tmp_path / "source",
        extra_denton_rows=[
            {"id": "AF000001.1_FG001", "M_mean": 30, "BS_mean": 120, "M_se": 1, "BS_se": 2, "n_sig": 4, "min_fdr": 0.001},
        ],
    )
    source = fixture["source"]
    bez_sha = fixture["bez_sha256"]

    releases = {}
    for pid in ("december-2026-12-02", "weissmann-2026-12-04", "phase5-reconciliation", "sprint1-2026-12-07", "publication-2026-12-07"):
        out = tmp_path / f"rel-{pid}"
        build(source, out, staging=True, expected_bez_sha256=bez_sha, policy=pid)
        validate(out)
        releases[pid] = out

    def inspect(rel: Path) -> dict:
        manifest = json.loads((rel / "manifest.json").read_text(encoding="utf-8"))
        tausta = {
            r["feature_id"]: r
            for r in pq.ParquetFile(rel / "observations/dataset=tausta_p9cm/part.parquet").read().to_pylist()
        }
        friso = pq.ParquetFile(rel / "observations/dataset=friso/part.parquet").read().to_pylist()
        borba = pq.ParquetFile(rel / "observations/dataset=borba_10h/part.parquet").read().to_pylist()
        denton = {
            r["feature_id"]: r["observation_id"]
            for r in pq.ParquetFile(rel / "observations/dataset=denton/part.parquet").read().to_pylist()
        }
        af_oid = denton["AF000001.1_FG001"]
        af_links = [
            (r["gene_id"], r["method"])
            for r in pq.ParquetFile(rel / "links.parquet").read().to_pylist()
            if r["observation_id"] == af_oid
        ]
        return {
            "manifest": manifest,
            "tausta_s14": tausta["Zm00001d000001"],
            "friso_features": [r["feature_id"] for r in friso],
            "borba_flipped": [r["sign_flipped"] for r in borba],
            "af_links": af_links,
        }

    dec = inspect(releases["december-2026-12-02"])
    w07 = inspect(releases["weissmann-2026-12-04"])
    p5 = inspect(releases["phase5-reconciliation"])
    s1 = inspect(releases["sprint1-2026-12-07"])
    pub = inspect(releases["publication-2026-12-07"])

    # Historical December 2 & Weissmann-07 lineages: Tausta S14 included, Friso 8.0 raw, Borba legacy_false, no AF crosswalk, unstamped.
    for hist in (dec, w07):
        assert hist["tausta_s14"]["effect"] == 0.0
        assert hist["tausta_s14"]["status"] == "observed"
        assert hist["tausta_s14"]["summary_eligible"] is True
        assert hist["friso_features"] == ["8.0"]
        assert hist["borba_flipped"] == [False]
        assert hist["af_links"] == []
        assert "science_policy_id" not in hist["manifest"]

    # Phase 5 reconciliation (distinct lineage): Tausta S14 excluded, Friso 8.0 raw, Borba sign_flipped=True, AF crosswalk ADDED, stamped.
    assert p5["tausta_s14"]["effect"] is None
    assert p5["tausta_s14"]["status"] == "unavailable"
    assert p5["tausta_s14"]["summary_eligible"] is False
    assert p5["friso_features"] == ["8.0"]
    assert p5["borba_flipped"] == [True]
    assert p5["af_links"] == [("Zm00001d031850", "assembly_crosswalk")]
    assert p5["manifest"]["science_policy_id"] == "phase5-reconciliation"
    assert p5["manifest"]["science_policy_sha256"] == load_policy("phase5-reconciliation")["policy_sha256"]
    assert policy_for_release(releases["phase5-reconciliation"])["policy_id"] == "phase5-reconciliation"

    # Sprint 1 child (distinct lineage): Tausta S14 excluded, Friso normalized "8", Borba sign_flipped=True, NO AF crosswalk, stamped.
    assert s1["tausta_s14"]["effect"] is None
    assert s1["tausta_s14"]["status"] == "unavailable"
    assert s1["tausta_s14"]["summary_eligible"] is False
    assert s1["friso_features"] == ["8"]
    assert s1["borba_flipped"] == [True]
    assert s1["af_links"] == []
    assert s1["manifest"]["science_policy_id"] == "sprint1-2026-12-07"
    assert s1["manifest"]["science_policy_sha256"] == load_policy("sprint1-2026-12-07")["policy_sha256"]

    # Publication candidate: Tausta S14 excluded, Friso "8", Borba sign_flipped=True, AF crosswalk ADDED, stamped.
    assert pub["tausta_s14"]["effect"] is None
    assert pub["friso_features"] == ["8"]
    assert pub["borba_flipped"] == [True]
    assert pub["af_links"] == [("Zm00001d031850", "assembly_crosswalk")]
    assert pub["manifest"]["science_policy_id"] == "publication-2026-12-07"

    # Tampering science_policy_sha256 on a stamped manifest fails both policy_for_release() and validate().
    bad_manifest = dict(pub["manifest"], science_policy_sha256="0" * 64)
    (releases["publication-2026-12-07"] / "manifest.json").write_text(json.dumps(bad_manifest, indent=2))
    with pytest.raises(ValueError, match="science_policy_sha256 mismatch"):
        policy_for_release(releases["publication-2026-12-07"])
    with pytest.raises(ReleaseValidationError, match="science_policy_sha256 mismatch"):
        validate(releases["publication-2026-12-07"])


def test_logical_sqlite_comparator_catches_duplicates_schema_and_null_drift(tmp_path: Path):
    replay = _load_replay_module()

    def make_db(path: Path, rows: list[tuple], *, col_type: str = "TEXT") -> None:
        if path.exists():
            path.unlink()
        db = sqlite3.connect(path)
        try:
            db.execute(f"CREATE TABLE ann_link(gid INTEGER, tid INTEGER, note {col_type})")
            db.executemany("INSERT INTO ann_link VALUES (?, ?, ?)", rows)
            db.commit()
        finally:
            db.close()

    left = tmp_path / "left.sqlite"
    right = tmp_path / "right.sqlite"

    # Same rows in different insertion order must pass.
    make_db(left, [(1, 10, None), (2, 20, "ok")])
    make_db(right, [(2, 20, "ok"), (1, 10, None)])
    report = replay.compare_sqlite_logical(left, right)
    assert report["row_counts"] == {"ann_link": 2}

    # Duplicate row multiplicity drift (which SQLite EXCEPT silently ignores!) MUST fail.
    make_db(right, [(1, 10, None), (2, 20, "ok"), (2, 20, "ok")])
    with pytest.raises(ValueError, match="row multiplicity changed"):
        replay.compare_sqlite_logical(left, right)

    # NULL vs empty string drift MUST fail.
    make_db(right, [(1, 10, ""), (2, 20, "ok")])
    with pytest.raises(ValueError, match="rows or nulls changed"):
        replay.compare_sqlite_logical(left, right)

    # Column schema type drift MUST fail.
    make_db(right, [(1, 10, None), (2, 20, "ok")], col_type="BLOB")
    with pytest.raises(ValueError, match="column schema changed"):
        replay.compare_sqlite_logical(left, right)


def test_logical_release_comparator_catches_schema_nulls_duplicates_and_link_methods(tmp_path: Path):
    replay = _load_replay_module()
    fixture = create_source_fixture(tmp_path / "source")
    base = tmp_path / "rel-base"
    build(fixture["source"], base, staging=True, expected_bez_sha256=fixture["bez_sha256"])

    # Identical release passes logical comparison.
    clone = tmp_path / "rel-clone"
    shutil.copytree(base, clone)
    report = replay.compare_release_logical(base, clone)
    assert report["mode"] == "logical"
    assert report["links_checked"] > 0

    # 1. Duplicate row in links.parquet (exact row multiplicity drift) MUST fail.
    dup = tmp_path / "rel-dup"
    shutil.copytree(base, dup)
    links_tbl = pq.ParquetFile(dup / "links.parquet").read()
    links_rows = links_tbl.to_pylist()
    links_rows.append(dict(links_rows[0]))
    pq.write_table(pa.Table.from_pylist(links_rows, schema=links_tbl.schema), dup / "links.parquet", compression="zstd")
    with pytest.raises(ValueError, match="row count changed"):
        replay.compare_release_logical(base, dup)

    # 2. Same (observation_id, gene_id) pair with changed link method MUST fail.
    bad_method = tmp_path / "rel-bad-method"
    shutil.copytree(base, bad_method)
    links_rows = pq.ParquetFile(bad_method / "links.parquet").read().to_pylist()
    links_rows[0]["method"] = "mutated_method"
    pq.write_table(pa.Table.from_pylist(links_rows, schema=links_tbl.schema), bad_method / "links.parquet", compression="zstd")
    with pytest.raises(ValueError, match="rows, nulls, or multiplicity changed|link records changed"):
        replay.compare_release_logical(base, bad_method)

    # 3. Null vs empty string drift in genes.parquet MUST fail.
    bad_null = tmp_path / "rel-bad-null"
    shutil.copytree(base, bad_null)
    genes_tbl = pq.ParquetFile(bad_null / "genes.parquet").read()
    genes_rows = genes_tbl.to_pylist()
    genes_rows[0]["description"] = None
    pq.write_table(pa.Table.from_pylist(genes_rows, schema=genes_tbl.schema), bad_null / "genes.parquet", compression="zstd")
    with pytest.raises(ValueError, match="null counts changed"):
        replay.compare_release_logical(base, bad_null)

    # 4. Arrow schema column type drift MUST fail.
    bad_schema = tmp_path / "rel-bad-schema"
    shutil.copytree(base, bad_schema)
    obs_path = bad_schema / "observations/dataset=denton/part.parquet"
    obs_tbl = pq.ParquetFile(obs_path).read()
    idx = obs_tbl.schema.get_field_index("source_row")
    casted = obs_tbl.set_column(idx, pa.field("source_row", pa.float64()), obs_tbl["source_row"].cast(pa.float64()))
    pq.write_table(casted, obs_path, compression="zstd")
    with pytest.raises(ValueError, match="Parquet schema changed"):
        replay.compare_release_logical(base, bad_schema)
