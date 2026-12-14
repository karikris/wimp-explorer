"""Rebuild and verify historical or candidate scientific products in exact or logical mode."""

from __future__ import annotations

import argparse
from collections import Counter
import gzip
import hashlib
import json
import math
import shutil
import sqlite3
from pathlib import Path

import pyarrow.parquet as pq

from wimp.policies import load_policy, policy_for_release

RUN = "deed24c3046dd8c8"
DECEMBER = "2026-12-02-expression-" + RUN
PREVIEW = "2026-12-04-annotation-weissmann-07"


def digest(path, uncompressed=False):
    opener = gzip.open if uncompressed else open
    with opener(path, "rb") as stream:
        return hashlib.file_digest(stream, "sha256").hexdigest()


def match(original, rebuilt, uncompressed=False):
    got = digest(rebuilt, uncompressed)
    if got != digest(original, uncompressed):
        raise ValueError(f"Different content in {original.name}")
    return got


def _cell_key(value):
    """Canonical null-, type-, and NaN-preserving key for exact logical row multiplicity comparison."""
    if value is None:
        return ("None",)
    if isinstance(value, bool):
        return ("bool", value)
    if isinstance(value, float):
        if math.isnan(value):
            return ("float", "NaN")
        # Normalize -0.0 to 0.0 while preserving exact float vs int distinction.
        return ("float", 0.0 if value == 0.0 else value)
    if isinstance(value, (int, str, bytes)):
        return (type(value).__name__, value)
    if isinstance(value, (list, tuple)):
        return ("seq", tuple(_cell_key(v) for v in value))
    if isinstance(value, dict):
        return ("dict", tuple(sorted((k, _cell_key(v)) for k, v in value.items())))
    return (type(value).__name__, repr(value))


def _schema_signature(schema) -> list[tuple[str, str, bool]]:
    return [(field.name, str(field.type), field.nullable) for field in schema]


def compare_sqlite_logical(left_db: Path, right_db: Path) -> dict:
    """Compare two SQLite databases by exact table list, column schema, nulls, and multiset row multiplicity."""
    with sqlite3.connect(left_db.resolve().as_uri() + "?mode=ro", uri=True) as left, sqlite3.connect(
        right_db.resolve().as_uri() + "?mode=ro", uri=True
    ) as right:
        left_tables = [r[0] for r in left.execute("SELECT name FROM sqlite_master WHERE type='table' ORDER BY name")]
        right_tables = [r[0] for r in right.execute("SELECT name FROM sqlite_master WHERE type='table' ORDER BY name")]
        if left_tables != right_tables:
            raise ValueError(f"Annotation schema tables changed: {left_tables} vs {right_tables}")

        row_counts: dict[str, int] = {}
        for table in left_tables:
            if not table.isascii() or not table.isidentifier():
                raise ValueError(f"Unexpected SQLite table name: {table!r}")
            left_cols = left.execute(f'PRAGMA table_info("{table}")').fetchall()  # noqa: S608 -- validated table identifier
            right_cols = right.execute(f'PRAGMA table_info("{table}")').fetchall()  # noqa: S608 -- validated table identifier
            if left_cols != right_cols:
                raise ValueError(f"Annotation column schema changed in {table}: {left_cols} vs {right_cols}")

            left_rows = Counter(
                tuple(_cell_key(v) for v in row)
                for row in left.execute(f'SELECT * FROM "{table}"')  # noqa: S608 -- validated table identifier
            )
            right_rows = Counter(
                tuple(_cell_key(v) for v in row)
                for row in right.execute(f'SELECT * FROM "{table}"')  # noqa: S608 -- validated table identifier
            )
            if left_rows != right_rows:
                left_total = sum(left_rows.values())
                right_total = sum(right_rows.values())
                if left_total != right_total:
                    raise ValueError(
                        f"Annotation row multiplicity changed in {table}: {left_total} vs {right_total} rows"
                    )
                raise ValueError(f"Annotation rows or nulls changed in {table}")
            row_counts[table] = sum(left_rows.values())
    return {"checked_tables": left_tables, "row_counts": row_counts}


def compare_parquet_logical(expected_path: Path, rebuilt_path: Path, *, label: str = "") -> dict:
    """Compare two Parquet tables on Arrow schema, nullability, nulls, and exact row multiplicity."""
    expected_table = pq.ParquetFile(expected_path).read()
    rebuilt_table = pq.ParquetFile(rebuilt_path).read()
    name = label or expected_path.name

    exp_sig = _schema_signature(expected_table.schema)
    reb_sig = _schema_signature(rebuilt_table.schema)
    if exp_sig != reb_sig:
        raise ValueError(f"Parquet schema changed in {name}: expected {exp_sig}, got {reb_sig}")

    if expected_table.num_rows != rebuilt_table.num_rows:
        raise ValueError(
            f"Parquet row count changed in {name}: expected {expected_table.num_rows}, got {rebuilt_table.num_rows}"
        )

    columns = expected_table.column_names
    exp_nulls = {c: expected_table[c].null_count for c in columns}
    reb_nulls = {c: rebuilt_table[c].null_count for c in columns}
    if exp_nulls != reb_nulls:
        raise ValueError(f"Parquet null counts changed in {name}: expected {exp_nulls}, got {reb_nulls}")

    exp_bag = Counter(
        tuple(_cell_key(row[c]) for c in columns)
        for row in expected_table.to_pylist()
    )
    reb_bag = Counter(
        tuple(_cell_key(row[c]) for c in columns)
        for row in rebuilt_table.to_pylist()
    )
    if exp_bag != reb_bag:
        raise ValueError(f"Parquet rows, nulls, or multiplicity changed in {name}")
    return {"rows": expected_table.num_rows, "columns": len(columns)}


# These manifest fields affect which measurements and loci a query can return.
# Membership in the projection preserves the distinction between a missing key and JSON null.
SELECTION_FIELDS = (
    "public_datasets", "retired_datasets", "default_datasets", "selection_revision",
    "evidence_policy", "science_policy_id", "science_policy_sha256",
    "tausta_section14_unresolved", "effect_orientation", "annotation_index",
    "curated_name_review", "naming_registry_sha256", "relationship_contract", "orthology_run",
)


# Release names and writer versions can differ in a logical rebuild. The Parquet
# inventory and contents are checked separately. Unknown manifest extensions
# remain in the comparison so a new scientific rule cannot silently pass.
LOGICAL_EXCEPTIONS = {"release_id", "software_versions", "files"}


def release_inputs(root: Path) -> tuple[dict, list[str]]:
    manifest = json.loads((root / "manifest.json").read_text(encoding="utf-8"))
    tables = sorted(
        path.relative_to(root).as_posix()
        for path in root.rglob("*.parquet", recurse_symlinks=True)
        if path.is_file() and path.name != "release_inventory.parquet"
    )
    if "files" in manifest:
        declared = sorted(name for name in manifest["files"] if name.endswith(".parquet") and name != "release_inventory.parquet")
        if tables != declared:
            raise ValueError("Release Parquet inventory differs from its manifest")
    return manifest, tables


def compare_release_logical(expected: Path, rebuilt: Path) -> dict:
    """Compare scientific selection metadata and all scientific Parquet tables, including linked partitions."""
    original_manifest, expected_parquets = release_inputs(expected)
    rebuilt_manifest, rebuilt_parquets = release_inputs(rebuilt)
    keys = sorted((original_manifest.keys() | rebuilt_manifest.keys()) - LOGICAL_EXCEPTIONS)
    changed = [key for key in keys if (key in original_manifest) != (key in rebuilt_manifest)
               or _cell_key(original_manifest.get(key)) != _cell_key(rebuilt_manifest.get(key))]
    if changed:
        raise ValueError(f"Scientific manifest metadata changed: {', '.join(changed)}")
    if expected_parquets != rebuilt_parquets:
        raise ValueError(
            f"Release Parquet inventory differs: expected {expected_parquets}, got {rebuilt_parquets}"
        )
    links = pq.read_schema(expected / "links.parquet")
    for col in ("observation_id", "gene_id", "method"):
        if col not in links.names:
            raise ValueError(f"links.parquet missing required column {col!r}")
    checked: dict[str, dict] = {}
    for rel in expected_parquets:
        original, actual = expected / rel, rebuilt / rel
        if digest(original) == digest(actual):
            metadata = pq.read_metadata(original)
            checked[rel] = {"rows": metadata.num_rows, "columns": len(pq.read_schema(original))}
        else:
            checked[rel] = compare_parquet_logical(original, actual, label=rel)
    return {
        "mode": "logical",
        "selection_metadata": {key: original_manifest[key] for key in SELECTION_FIELDS if key in original_manifest},
        "manifest_fields_checked": keys,
        "manifest_fields_outside_metadata_comparison": sorted(LOGICAL_EXCEPTIONS),
        "parquet_tables_checked": len(checked),
        "links_checked": checked["links.parquet"]["rows"],
        "tables": checked,
    }


def expression(data, out, *, mode="exact", policy=None):
    from build_expression_release import build
    from verify_expression_release import source_checks, workbook_checks

    parent = data / "science/homology" / RUN / "candidate" / ("2026-11-30-ten-plant-" + RUN)
    expected = data / "science/releases" / DECEMBER
    handoff = data / "science/handoff"
    resolved_policy = load_policy(policy) if policy else policy_for_release(expected)

    # The release writer uses hard links. Give it its own writable input on the output filesystem.
    private_parent = out / parent.name
    shutil.copytree(parent, private_parent)
    rebuilt = out / DECEMBER
    build(private_parent, handoff, rebuilt, policy=resolved_policy)

    if mode == "exact":
        files = json.loads((expected / "manifest.json").read_text())["files"]
        for name, sha in files.items():
            if digest(rebuilt / name) != sha:
                raise ValueError(f"Different December partition: {name}")
        return dict(
            mode="exact",
            policy_id=resolved_policy["policy_id"],
            scientific_files=len(files),
            manifest=match(expected / "manifest.json", rebuilt / "manifest.json"),
            **source_checks(private_parent, rebuilt, handoff),
            **workbook_checks(rebuilt, handoff),
        )

    logical = compare_release_logical(expected, rebuilt)
    return dict(
        policy_id=resolved_policy["policy_id"],
        **logical,
        **source_checks(private_parent, rebuilt, handoff),
        **workbook_checks(rebuilt, handoff),
    )


def annotations(data, out, *, mode="exact", policy=None):
    from build_annotation_catalogue import build

    base = data / "science/registry/data/annotations"
    dest = out / "catalogue"
    build(data / "science/releases" / DECEMBER, base / "base", data / "annotations/maize-crosswalk",
          base / "p14", dest)
    expected = data / "previews" / PREVIEW / "catalogue"
    files = sorted(p for p in expected.iterdir() if p.name in {q.name for q in dest.iterdir()})
    evidence = {p.name: match(p, dest / p.name, p.suffix == ".gz") for p in files if p.suffix != ".sqlite"}
    if set(evidence) != {p.name for p in expected.iterdir() if p.is_file() and p.suffix != ".sqlite"}:
        raise ValueError("Incomplete annotation exports")
    sqlite_report = compare_sqlite_logical(dest / "annotations.sqlite", expected / "annotations.sqlite")
    count = sqlite_report["row_counts"].get("ann_values", 0)
    return dict(
        mode=mode,
        policy_id=(load_policy(policy)["policy_id"] if policy else "weissmann-2026-12-04"),
        genes=count,
        checked_tables=sqlite_report["checked_tables"],
        row_counts=sqlite_report["row_counts"],
        exported_digests=evidence,
    )


def homology(data, out, *, mode="exact", policy=None):
    from index_ten_plant_run import index_run
    from validate_homology_assets import check

    run = data / "science/homology" / RUN
    original = run / "candidate"
    dest = out / "native-index"
    index_run(run, dest, "09779733dbe148e26b3ee2f0f438d04c1a4aa634")
    if mode == "exact":
        index = match(original / "evolution/evolution.sqlite", dest / "evolution.sqlite")
    else:
        compare_sqlite_logical(dest / "evolution.sqlite", original / "evolution/evolution.sqlite")
        index = digest(dest / "evolution.sqlite")
    result = check(dest, original / "assets", out / "families.json")
    if not result["passed"] or result["families"] != 39353:
        raise ValueError("Ten-plant families failed validation")
    return dict(mode=mode, index=index, families=result["families"], aligned_genes=result["aligned_genes"])


def nix(data, out, *, mode="exact", policy=None):
    from wimp.nix_workbook import extract

    base = data / "science/releases" / DECEMBER
    expected = base / "nix-workbook"
    dest = out / "nix"
    extract(expected / "Supplementary_Tables_S1-S17.xlsx", dest, base)
    expected_files = sorted(p for p in expected.iterdir() if p.suffix in (".parquet", ".json"))
    if {p.name for p in dest.iterdir()} != {p.name for p in expected_files}:
        raise ValueError("Incomplete Nix workbook output")
    if mode == "exact":
        return {p.name: match(expected / p.name, p) for p in dest.iterdir()}
    report = {}
    for p in sorted(dest.iterdir()):
        if p.suffix == ".parquet":
            report[p.name] = compare_parquet_logical(expected / p.name, p, label=p.name)
        else:
            if json.loads((expected / p.name).read_text()) != json.loads(p.read_text()):
                raise ValueError(f"Logical JSON mismatch in {p.name}")
            report[p.name] = {"json_equal": True}
    return report


if __name__ == "__main__":
    parts = dict(expression=expression, annotations=annotations, homology=homology, nix=nix)
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("component", choices=parts)
    parser.add_argument("data_root", type=Path)
    parser.add_argument("new_output", type=Path)
    parser.add_argument("--mode", choices=("exact", "logical"), default="exact")
    parser.add_argument("--policy", default=None, help="Explicit scientific policy ID from config/science-policies.json")
    args = parser.parse_args()
    if args.mode == "exact" and args.component in {"expression", "nix"}:
        from pyarrow import cpp_version

        # The Parquet footer records the native writer version and is part of the archived SHA-256.
        if cpp_version != "26.0.0":
            parser.error(
                f"December used PyArrow 26.0.0, but the current writer is {cpp_version}. "
                "Rerun with --mode logical in the locked candidate environment. For byte replay use the "
                "separate historical Python environment with native PyArrow 26.0.0 and the retained inputs."
            )
    args.new_output.mkdir(parents=True, exist_ok=False)
    result = parts[args.component](args.data_root.resolve(), args.new_output.resolve(), mode=args.mode, policy=args.policy)
    (args.new_output / "verification.json").write_text(json.dumps(result, indent=2) + "\n")
    print(f"Verified {args.component} ({args.mode})", flush=True)
