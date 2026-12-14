"""Regression guards for P2 functional, scientific, CI and modularisation fixes (#11-#16)."""

from concurrent.futures import ThreadPoolExecutor
import hashlib
import importlib.util
import json
from pathlib import Path
import sqlite3
import sys
import unicodedata

import duckdb
import pyarrow as pa
import pyarrow.parquet as pq
import pytest

from wimp.annotation_catalogue import key as catalogue_key
from wimp.identifiers import ALIAS_KEY_SQL, normalized, register_identifier_key
from wimp.service import Store
from wimp.visualisations import EVIDENCE_METADATA, plot_records

ROOT = Path(__file__).resolve().parents[1]


def _load_script(name: str):
    path = ROOT / "scripts" / f"{name}.py"
    spec = importlib.util.spec_from_file_location(f"_wimp_test_{name}", path)
    module = importlib.util.module_from_spec(spec)
    scripts_dir = str(ROOT / "scripts")
    added = scripts_dir not in sys.path
    if added:
        sys.path.insert(0, scripts_dir)
    try:
        spec.loader.exec_module(module)
    finally:
        if added:
            sys.path.remove(scripts_dir)
    return module


def test_pooled_duckdb_store_concurrency(synthetic_release):
    store = Store(synthetic_release, pooled=True)
    try:
        def worker(i: int):
            ev = store.evidence(["PGR5"], list(EVIDENCE_METADATA["species"]), store.default_datasets, None, True)
            resolved = store.resolve("PGR5")
            return ev["results"][0]["status"], len(ev["results"][0]["points"]), resolved["status"]

        with ThreadPoolExecutor(max_workers=16) as pool:
            outcomes = list(pool.map(worker, range(160)))
        assert all(status == "resolved" and points == 1 and res == "resolved" for status, points, res in outcomes)
    finally:
        store.close()
    assert store._root is None


def test_unicode_lower_json_matches_python_unicode():
    raw = (ROOT / "hosting/shared/unicode-lower.json").read_bytes()
    # This is the shared reference table for published keys across Python, PHP and JavaScript.
    assert hashlib.sha256(raw).hexdigest() == "3e482d67f8b9efc56ae0ed6bac0bbed962babfa833250c384b24c193ad3fc0d4"
    if unicodedata.unidata_version != "16.0.0":
        return
    actual = json.loads(raw)
    expected = {chr(cp): chr(cp).lower() for cp in range(0x80, 0x110000) if chr(cp).lower() != chr(cp)}
    assert actual == expected


def test_normalize_friso_features_syncs_aliases_and_checks_parity(tmp_path):
    mod = _load_script("build_sprint1_candidate")
    obs_dir = tmp_path / "observations" / "dataset=friso"
    obs_dir.mkdir(parents=True)
    pq.write_table(
        pa.Table.from_pylist([
            {"observation_id": "friso:1", "feature_id": "8.0"},
            {"observation_id": "friso:2", "feature_id": "97.0"},
            {"observation_id": "friso:3", "feature_id": "105"},
        ]),
        obs_dir / "part.parquet",
    )
    pq.write_table(
        pa.Table.from_pylist([
            {"alias": "8.0", "gene_id": "ZemaCp032", "method": "source_feature"},
            {"alias": "friso:8.0", "gene_id": "ZemaCp032", "method": "namespaced_source_feature"},
            {"alias": "friso:8", "gene_id": "ZemaCp032", "method": "namespaced_source_feature"},
            {"alias": "97.0", "gene_id": "Zm00001d031850", "method": "source_feature"},
            {"alias": "friso:97.0", "gene_id": "Zm00001d031850", "method": "namespaced_source_feature"},
            {"alias": "other:8.0", "gene_id": "Zm00001d000001", "method": "namespaced_source_feature"},
        ]),
        tmp_path / "aliases.parquet",
    )
    pq.write_table(
        pa.Table.from_pylist([
            {"observation_id": "friso:1", "gene_id": "ZemaCp032", "method": "direct"},
            {"observation_id": "friso:2", "gene_id": "Zm00001d031850", "method": "direct"},
        ]),
        tmp_path / "links.parquet",
    )

    changed = mod.normalize_friso_features(tmp_path, expected_changes=2)
    assert changed == 2
    obs = pq.read_table(obs_dir / "part.parquet").to_pylist()
    assert [row["feature_id"] for row in obs] == ["8", "97", "105"]
    aliases = pq.read_table(tmp_path / "aliases.parquet").to_pylist()
    keys = [(r["alias"], r["gene_id"], r["method"]) for r in aliases]
    assert len(keys) == len(set(keys))
    assert ("friso:8", "ZemaCp032", "namespaced_source_feature") in keys
    assert ("friso:97", "Zm00001d031850", "namespaced_source_feature") in keys
    assert ("other:8.0", "Zm00001d000001", "namespaced_source_feature") in keys
    # Under Sprint 1 policy, bare numeric Friso IDs are not kept as un-namespaced source_feature aliases.
    assert ("8", "ZemaCp032", "source_feature") not in keys
    assert ("97", "Zm00001d031850", "source_feature") not in keys
    assert not any(a in {"8.0", "friso:8.0", "97.0", "friso:97.0"} for a, _, _ in keys)

    # Missing linked namespaced alias must fail verification.
    pq.write_table(
        pa.Table.from_pylist([{"observation_id": "friso:1", "feature_id": "8.0"}]),
        obs_dir / "part.parquet",
    )
    pq.write_table(
        pa.Table.from_pylist([{"alias": "8.0", "gene_id": "ZemaCp032", "method": "source_feature"}]),
        tmp_path / "aliases.parquet",
    )
    pq.write_table(
        pa.Table.from_pylist([{"observation_id": "friso:1", "gene_id": "ZemaCp032", "method": "direct"}]),
        tmp_path / "links.parquet",
    )
    with pytest.raises(ValueError, match="out of sync"):
        mod.normalize_friso_features(tmp_path, expected_changes=1)


def test_normalizer_unification_across_python_and_duckdb():
    samples = [
        ("PGRL1α", "pgrl1alpha"),
        ("PGRL1-alpha", "pgrl1alpha"),
        ("PGRL1_β", "pgrl1beta"),
        ("ATP-γ", "atpgamma"),
        ("ATP Γ", "atpgamma"),
        ("A-alpha-beta", "aalphabeta"),
        ("A-alpha-beta-gamma", "aalphabetagamma"),
        ("  Döring 2016  ", "döring 2016"),
        ("ΟΣ", "ος"), ("İ", "i\u0307"), ("\u1c89", "\u1c8a"), ("\ua7cb", "ɤ"),
        ("É", "é"), ("E\u0301", "e\u0301"),
    ]
    con = duckdb.connect()
    try:
        register_identifier_key(con)
        for raw, expected in samples:
            assert normalized(raw) == expected
            sql_key = con.execute(f"SELECT {ALIAS_KEY_SQL} FROM (SELECT ? AS alias)", [raw]).fetchone()[0]  # noqa: S608
            assert sql_key == expected
    finally:
        con.close()
    assert catalogue_key("PGRL1-α") == catalogue_key("PGRL1alpha")
    assert catalogue_key("ATP-γ") == catalogue_key("ATPgamma")


def test_retired_plot_modes_removed_from_python_and_php():
    retired = (
        "marker_matrix",
        "condition_profile",
        "te_dots",
        "te_heatmap",
        "rna_ribo",
        "abundance_heatmap",
        "uncertainty",
        "sample_dots",
        "targeted_dots",
        "region_dots",
        "region_heatmap",
    )
    data = {
        "results": [
            {
                "status": "resolved",
                "evolutionary_groups": ["OG1"],
                "points": [{"observation_id": "o1", "species": "Zm", "effect": 1.0, "status": "observed", "cluster": "BS", "effect_semantics": "marker"}],
                "translation_effects": [{"observation_id": "t1", "species": "Zm", "effect": 1.0, "status": "observed"}],
            }
        ],
        "comparisons": {"profiles": [], "scatter": [{"observation_id": "s1", "species": "Zm"}]},
    }
    measurements = [
        {
            "measurement_id": "m1",
            "species": "Zm",
            "cell_type": "M",
            "value": 1.0,
            "status": "observed",
            "uncertainty": 0.1,
            "uncertainty_type": "SE",
            "sample_id": "s1",
        }
    ]
    for plot_id in retired:
        assert plot_records(plot_id, data, measurements) == []
    views_php = (ROOT / "hosting/shared/views.php").read_text(encoding="utf-8")
    plot_support_fn = views_php.split("function plotSupportV2", 1)[1].split("function plantOptionSpecies", 1)[0]
    for plot_id in ("abundance_heatmap", "uncertainty", "condition_profile", "marker_matrix", "te_dots", "te_heatmap", "rna_ribo"):
        assert f"'{plot_id}'" not in plot_support_fn


def test_species_and_study_metadata_driven_from_config():
    assert set(EVIDENCE_METADATA["species"]) == set(EVIDENCE_METADATA["speciesCatalog"])
    assert EVIDENCE_METADATA["studyDisplay"]["friso"]["groupPrefix"] == "Group "
    php_sql = (ROOT / "hosting/shared/similar-genes.sql").read_text(encoding="utf-8")
    py_sql = (ROOT / "src/wimp/similar-genes.sql").read_text(encoding="utf-8")
    assert php_sql == py_sql
    assert "__SPECIES__" in php_sql
    assert "('Zm','Sb','Sv')" not in php_sql
    species = list(EVIDENCE_METADATA["species"])
    with sqlite3.connect(":memory:") as db:
        db.executescript("""
            CREATE TABLE ann_gene (gid INTEGER, gene_id TEXT, species TEXT);
            CREATE TABLE ann_term (tid INTEGER, term TEXT);
            CREATE TABLE ann_link (gid INTEGER, src INTEGER, field INTEGER, tid INTEGER);
            INSERT INTO ann_gene VALUES (1,'query','Sv'),(2,'other','Sb'),(3,'outgroup','Os');
            INSERT INTO ann_term VALUES (1,'AT2G15620'),(2,'NIR1');
            INSERT INTO ann_link VALUES (1,6,10,1),(1,6,11,2),(2,6,10,1),(3,6,10,1);
        """)
        lookup = py_sql.replace("__IDS__", "?").replace("__SPECIES__", ",".join("?" for _ in species))
        assert [r[0] for r in db.execute(lookup, (6, 10, 11, "query", *species))] == ["other", "query"]
    backend_php = (ROOT / "hosting/shared/backend.php").read_text(encoding="utf-8")
    assert "'species'=>count(expressionSpecies())" in backend_php
    assert "'species'=>3" not in backend_php
    annotations_astro = (ROOT / "web/src/pages/annotations.astro").read_text(encoding="utf-8")
    assert "evidence-metadata.json" in annotations_astro
    assert "{Zm:'Maize'" not in annotations_astro
    index_astro = (ROOT / "web/src/pages/index.astro").read_text(encoding="utf-8")
    assert "evidence-metadata.json" in index_astro
    gene_labels = (ROOT / "web/src/scripts/gene-labels.ts").read_text(encoding="utf-8")
    assert "evidence-metadata.json" in gene_labels
    assert "dataset_id==='friso'" not in gene_labels


def test_p2_doc_ci_and_deduplication_guards():
    contract = (ROOT / "docs/datasets.md").read_text(encoding="utf-8")
    assert "excludes untested descriptive effects from cross-dataset summaries" in contract
    assert "182 (182.0 in earlier snapshots)" in contract

    excerpts_cfg = (ROOT / "config/docs-evidence-excerpts.json").read_text(encoding="utf-8")
    assert '"const lanczos ="' in excerpts_cfg
    assert '"function logGamma("' not in excerpts_cfg

    hostpapa = (ROOT / "docs/developer/hosting.md").read_text(encoding="utf-8")
    assert "InnoDB" in hostpapa
    assert "\\`" not in hostpapa

    ident_doc = (ROOT / "docs/user-guide.md").read_text(encoding="utf-8")
    assert "γ and gamma" in ident_doc

    index_astro = (ROOT / "web/src/pages/index.astro").read_text(encoding="utf-8")
    assert 'aria-label="DOI for Emms et al. (2026)"' in index_astro

    workflow = (ROOT / ".github/workflows/verify.yml").read_text(encoding="utf-8")
    assert "python scripts/docs_routes.py" in workflow
    assert "hosting/live-public/api/index.php" in workflow
    assert "WIMP_MYSQL84_TEST_PORT" in workflow

    pw_config = (ROOT / "web/playwright.config.ts").read_text(encoding="utf-8")
    assert "name:`${target}-firefox`" in pw_config

    alignment_export = (ROOT / "web/src/scripts/alignment-export.ts").read_text(encoding="utf-8")
    assert "SVG_FONT" in alignment_export
    assert "'sans-serif'" not in alignment_export

    explorer_ts = (ROOT / "web/src/scripts/explorer.ts").read_text(encoding="utf-8")
    homologs_ts = (ROOT / "web/src/scripts/homologs.ts").read_text(encoding="utf-8")
    assert "te_heatmap" not in explorer_ts
    assert "minTextWidth" in explorer_ts
    assert "comparisonController" in explorer_ts and "comparisonController" in homologs_ts
    assert "renderFilterAccordion" in explorer_ts and "renderFilterAccordion" in homologs_ts
