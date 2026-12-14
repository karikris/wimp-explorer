"""Step 5: Cross-study alias integrity, archived-only filtering, Friso scoping, and A-alpha-beta resolver parity."""

from __future__ import annotations

import importlib.util
import json
import subprocess
import sys
from pathlib import Path

import duckdb
import pyarrow as pa
import pyarrow.parquet as pq

from _source_fixture import create_source_fixture
from wimp.annotation_search import spelling_key, symbol_key, words
from wimp.build import build, validate, write
from wimp.identifiers import ALIAS_KEY_SQL, normalized, register_identifier_key
from wimp.service import Store

ROOT = Path(__file__).resolve().parents[1]


def _load_sprint1():
    scripts_dir = str(ROOT / "scripts")
    if scripts_dir not in sys.path:
        sys.path.insert(0, scripts_dir)
    path = ROOT / "scripts/build_sprint1_candidate.py"
    spec = importlib.util.spec_from_file_location("_wimp_sprint1_step5", path)
    mod = importlib.util.module_from_spec(spec)
    spec.loader.exec_module(mod)
    return mod


def test_a_alpha_beta_discrepancy_fixed_end_to_end_through_resolver_and_sql(tmp_path: Path, synthetic_release: Path):
    """Test A-alpha-beta and A-alpha-beta-gamma through Python, DuckDB ALIAS_KEY_SQL, TS, and Store.resolve_many."""
    cases = [
        ("A-alpha-beta", "aalphabeta"),
        ("A_alpha_beta", "a_alphabeta"),
        ("A alpha beta", "aalphabeta"),
        ("A-α-β", "aalphabeta"),
        ("A-alpha-beta-gamma", "aalphabetagamma"),
        ("alpha-beta", "alphabeta"),
    ]
    con = duckdb.connect()
    try:
        register_identifier_key(con)
        for raw, expected in cases:
            assert normalized(raw) == expected
            sql_key = con.execute(
                f"SELECT {ALIAS_KEY_SQL} FROM (VALUES (?)) AS t(alias)",  # noqa: S608 -- fixed SQL constant
                [raw],
            ).fetchone()[0]
            assert sql_key == expected, f"DuckDB ALIAS_KEY_SQL diverged on {raw!r}: {sql_key!r} != {expected!r}"
    finally:
        con.close()

    # End-to-end through Store.resolve_many() with A-alpha-beta stored in aliases.parquet.
    rel = tmp_path / "alpha-beta-release"
    import shutil
    shutil.copytree(synthetic_release, rel)
    write(
        rel / "aliases.parquet",
        [
            {"alias": "A-alpha-beta", "gene_id": "ZmTest", "method": "curated_symbol"},
            {"alias": "A-alpha-beta-gamma", "gene_id": "SvTest", "method": "curated_symbol"},
            {"alias": "ZmTest", "gene_id": "ZmTest", "method": "exact"},
            {"alias": "SvTest", "gene_id": "SvTest", "method": "exact"},
        ],
    )
    store = Store(rel, pooled=True)
    try:
        resolved = store.resolve_many(["A-alpha-beta", "aalphabeta", "A alpha beta", "A-α-β", "A-alpha-beta-gamma"])
        assert [r["status"] for r in resolved] == ["resolved"] * 5
        assert [r["candidates"][0]["gene_id"] for r in resolved] == ["ZmTest", "ZmTest", "ZmTest", "ZmTest", "SvTest"]
    finally:
        store.close()

    # Exact identifier lookup (normalized) remains distinct from search tokenisation (words/symbol_key/spelling_key).
    assert normalized("PHT4;1") == "pht4;1"
    assert symbol_key("PHT4;1") == "pht41"
    assert words("PHT4;1") == ["pht4", "1"]
    assert spelling_key("PHT4;1") == "pht4-1"

    # TypeScript identifierKey() parity check (including A-alpha-beta in unicode-identifier-keys.json).
    ts_check = subprocess.run(["node", str(ROOT / "scripts/validation_visible_csv.mjs")], capture_output=True, text=True)
    assert ts_check.returncode == 0, ts_check.stderr

    # Verify build_annotation_index uses normalized() (not symbol_key()) for curated_name_review.
    index_src = (ROOT / "scripts/build_annotation_index.py").read_text(encoding="utf-8")
    assert 'if r["method"] == "curated_symbol" and normalized(a) in pending:' in index_src


def test_fresh_build_scopes_friso_8_and_filters_archived_only_aliases_preserving_shared(tmp_path: Path):
    """Fresh build: (a) two studies with '8.0' stay isolated; (b) shared public+archived accession preserved; (c) no bare Friso numeric alias."""
    fixture = create_source_fixture(
        tmp_path / "source",
        extra_genes={"Zm": [["8.0", "1", "Non-Friso study feature literally named 8.0"]]},
        extra_denton_rows=[
            {"id": "8.0", "M_mean": 40, "BS_mean": 10, "M_se": 1, "BS_se": 1, "n_sig": 4, "min_fdr": 0.001},
        ],
        extra_friso_rows=[
            {
                "id": "182.0",
                "group": "Zm00001d031850",
                "M_nsaf": 0.004,
                "BS_nsaf": 0.0043,
                "log2": 0.07,
                "acc": "SHARED_AMBIG",
            },
        ],
        extra_li_rows=[
            {"id": "Zm00001d031850", "M_mean": 20, "BS_mean": 10, "acc": "SHARED_ONE;SHARED_AMBIG;ARCH_ONLY_2"},
        ],
    )
    # Also attach SHARED_ONE and SHARED_AMBIG to Calace (public) on SEVIR.1G068400 so:
    # - SHARED_ONE is in Calace (public -> SEVIR.1G068400) AND Li (archived -> Zm00001d031850)
    # - SHARED_AMBIG is in Calace (public -> SEVIR.1G068400), Friso (public -> Zm00001d031850), AND Li (archived -> Zm00001d031850)
    # - ARCH_ONLY_ACC / ARCH_ONLY_2 are ONLY in Li (archived)
    calace_csv = fixture["source"] / "scripts/cache/calace.csv"
    calace_csv.write_text(
        calace_csv.read_text(encoding="utf-8")
        + "Sevir.1G068400,SHARED_ONE;SHARED_AMBIG,0.02,0.03,-1.2,10.0,4.0\n",
        encoding="utf-8",
    )

    out = tmp_path / "fresh-pub"
    build(fixture["source"], out, staging=True, expected_bez_sha256=fixture["bez_sha256"], policy="publication-2026-12-07")
    validate(out)

    aliases = {(r["alias"], r["gene_id"], r["method"]) for r in pq.ParquetFile(out / "aliases.parquet").read().to_pylist()}

    # (a) & (c): Friso 8.0 normalized to "8" and namespaced ONLY as friso:8 — NO bare "8" or "8.0" source_feature for ZemaCp032!
    assert ("friso:8", "ZemaCp032", "namespaced_source_feature") in aliases
    assert ("friso:182", "Zm00001d031850", "namespaced_source_feature") in aliases
    assert ("8", "ZemaCp032", "source_feature") not in aliases
    assert ("8.0", "ZemaCp032", "source_feature") not in aliases
    assert ("182", "Zm00001d031850", "source_feature") not in aliases

    # Non-Friso study's "8.0" remains untouched for its own locus!
    assert ("8.0", "8.0", "source_feature") in aliases
    assert ("denton:8.0", "8.0", "namespaced_source_feature") in aliases

    # (b) Shared public+archived accessions preserve public support and legitimate ambiguity, while archived-only aliases are excluded.
    assert ("SHARED_ONE", "SEVIR.1G068400", "protein_accession") in aliases
    assert ("SHARED_ONE", "Zm00001d031850", "protein_accession") not in aliases
    assert ("SHARED_AMBIG", "SEVIR.1G068400", "protein_accession") in aliases
    assert ("SHARED_AMBIG", "Zm00001d031850", "protein_accession") in aliases
    assert not any(a in {"ARCH_ONLY_ACC", "ARCH_ONLY_2"} for a, _, _ in aliases)

    store = Store(out, pooled=True)
    try:
        res_8_0 = store.resolve("8.0")
        assert res_8_0["status"] == "resolved"
        assert {c["gene_id"] for c in res_8_0["candidates"]} == {"8.0"}

        res_bare_8 = store.resolve("8")
        assert res_bare_8["status"] == "unknown"

        res_friso_8 = store.resolve("friso:8")
        assert "ZemaCp032" in {c["gene_id"] for c in res_friso_8["candidates"]}

        res_shared_one = store.resolve("SHARED_ONE")
        assert res_shared_one["status"] == "resolved"
        assert {c["gene_id"] for c in res_shared_one["candidates"]} == {"SEVIR.1G068400"}

        res_shared_ambig = store.resolve("SHARED_AMBIG")
        assert res_shared_ambig["status"] == "ambiguous"
        assert {c["gene_id"] for c in res_shared_ambig["candidates"]} == {"SEVIR.1G068400", "Zm00001d031850"}

        res_arch_only = store.resolve("ARCH_ONLY_ACC")
        assert res_arch_only["status"] == "unknown"
    finally:
        store.close()


def test_sprint1_child_migration_scopes_friso_rewrite_and_preserves_other_studies_and_shared_accessions(tmp_path: Path):
    """Child migration normalize_friso_features() touches ONLY Friso-linked aliases and drops archived-only aliases."""
    mod = _load_sprint1()

    # Build a miniature parent with Friso "8.0" (ZemaCp032), Majeran08 "8.0" (ZmOther), Calace (public) + Li (archived) accessions.
    for ds, rows in (
        ("friso", [{"observation_id": "friso:1", "feature_id": "8.0", "source_json": json.dumps({"acc": "SHARED_AMBIG"})}]),
        ("majeran08", [{"observation_id": "majeran08:1", "feature_id": "8.0", "source_json": json.dumps({})}]),
        ("calace", [{"observation_id": "calace:1", "feature_id": "Sevir.1G068400", "source_json": json.dumps({"acc": "SHARED_ONE;SHARED_AMBIG"})}]),
        ("li", [{"observation_id": "li:1", "feature_id": "LI_ONLY_FEAT", "source_json": json.dumps({"acc": "SHARED_ONE;ARCH_ONLY_ACC"})}]),
    ):
        part_dir = tmp_path / "observations" / f"dataset={ds}"
        part_dir.mkdir(parents=True)
        pq.write_table(pa.Table.from_pylist(rows), part_dir / "part.parquet")

    pq.write_table(
        pa.Table.from_pylist([
            {"observation_id": "friso:1", "gene_id": "ZemaCp032", "method": "curated_plastid_reference"},
            {"observation_id": "majeran08:1", "gene_id": "ZmOther", "method": "direct_or_crosswalk"},
            {"observation_id": "calace:1", "gene_id": "SEVIR.1G068400", "method": "direct_or_crosswalk"},
            {"observation_id": "li:1", "gene_id": "ZmArchived", "method": "direct_or_crosswalk"},
        ]),
        tmp_path / "links.parquet",
    )
    pq.write_table(
        pa.Table.from_pylist([
            {"alias": "8.0", "gene_id": "ZemaCp032", "method": "source_feature"},
            {"alias": "friso:8.0", "gene_id": "ZemaCp032", "method": "namespaced_source_feature"},
            {"alias": "8.0", "gene_id": "ZmOther", "method": "source_feature"},
            {"alias": "majeran08:8.0", "gene_id": "ZmOther", "method": "namespaced_source_feature"},
            {"alias": "LI_ONLY_FEAT", "gene_id": "ZmArchived", "method": "source_feature"},
            {"alias": "li:LI_ONLY_FEAT", "gene_id": "ZmArchived", "method": "namespaced_source_feature"},
            {"alias": "SHARED_ONE", "gene_id": "SEVIR.1G068400", "method": "protein_accession"},
            {"alias": "SHARED_ONE", "gene_id": "ZmArchived", "method": "protein_accession"},
            {"alias": "SHARED_AMBIG", "gene_id": "SEVIR.1G068400", "method": "protein_accession"},
            {"alias": "SHARED_AMBIG", "gene_id": "ZemaCp032", "method": "protein_accession"},
            {"alias": "ARCH_ONLY_ACC", "gene_id": "ZmArchived", "method": "protein_accession"},
        ]),
        tmp_path / "aliases.parquet",
    )

    changed = mod.normalize_friso_features(tmp_path, expected_changes=1, policy="sprint1-2026-12-07")
    assert changed == 1

    keys = {
        (r["alias"], r["gene_id"], r["method"])
        for r in pq.ParquetFile(tmp_path / "aliases.parquet").read().to_pylist()
    }
    # Friso rewritten cleanly to namespaced friso:8 only (no bare numeric Friso source_feature).
    assert ("friso:8", "ZemaCp032", "namespaced_source_feature") in keys
    assert ("friso:8.0", "ZemaCp032", "namespaced_source_feature") not in keys
    assert ("8.0", "ZemaCp032", "source_feature") not in keys
    assert ("8", "ZemaCp032", "source_feature") not in keys

    # Majeran08's "8.0" -> ZmOther MUST be completely untouched!
    assert ("8.0", "ZmOther", "source_feature") in keys
    assert ("majeran08:8.0", "ZmOther", "namespaced_source_feature") in keys
    assert ("8", "ZmOther", "source_feature") not in keys

    # Shared accessions preserve public evidence & ambiguity; archived-only source_feature/accession dropped.
    assert ("SHARED_ONE", "SEVIR.1G068400", "protein_accession") in keys
    assert ("SHARED_ONE", "ZmArchived", "protein_accession") not in keys
    assert ("SHARED_AMBIG", "SEVIR.1G068400", "protein_accession") in keys
    assert ("SHARED_AMBIG", "ZemaCp032", "protein_accession") in keys
    assert ("ARCH_ONLY_ACC", "ZmArchived", "protein_accession") not in keys
    assert ("LI_ONLY_FEAT", "ZmArchived", "source_feature") not in keys
