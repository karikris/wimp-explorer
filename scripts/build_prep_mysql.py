"""Build an isolated MySQL serving snapshot from the pinned ten-plant release."""

import argparse
import gzip
import hashlib
import json
import os
from pathlib import Path
import re
import subprocess

import pyarrow.parquet as pq

from package_shared import literal
from wimp.alias_index import build_alias_index
from wimp.staging import mysql_identifier
from wimp.build import connect, sha, validate
from wimp.bezrutczyk import WORKBOOK, verify_workbook
from wimp.expression_contract import DECEMBER_2_DEFAULT_DATASETS, PUBLIC_DATASETS

RUN = "deed24c3046dd8c8"
PARENT = "2026-11-30-ten-plant-" + RUN
SPECIES = {"Ag", "Ca", "Cp", "Pn", "Sb", "Si", "Ssp", "Sv", "Tt", "Zm"}


def expression_sql(path):
    """Stream the public projection. Archived observations never enter a serving block."""
    with connect(path) as db:
        db.execute("CREATE TEMP TABLE selectable AS SELECT * FROM datasets WHERE dataset_id IN (SELECT unnest(?))",
                   [sorted(PUBLIC_DATASETS)])
        for key, payload in db.execute("SELECT dataset_id, to_json(d) FROM selectable d").fetchall():
            yield f"INSERT INTO wimp_datasets VALUES ({literal(key)},{literal(gzip.compress(payload.encode(), mtime=0))})"  # noqa: S608 -- new validated preparation schema, fixed tables and encoded release records
        db.execute("SELECT o.observation_id,o.dataset_id,o.species,to_json(o) FROM observations o "
                   "JOIN selectable USING(dataset_id) ORDER BY o.dataset_id,o.observation_id")
        block = 0
        while rows := db.fetchmany(250):
            block += 1
            data = gzip.compress(("[" + ",".join(r[3] for r in rows) + "]").encode(), compresslevel=6, mtime=0)
            yield f"INSERT INTO wimp_observation_blocks VALUES ({block},{len(rows)},{literal(data)})"  # noqa: S608 -- new validated preparation schema, fixed tables and encoded release records
            values = [(*r[:3], block, i) for i, r in enumerate(rows)]
            yield "INSERT INTO wimp_evidence_observations VALUES " + ",".join(  # noqa: S608 -- new validated preparation schema, fixed tables and encoded release records
                "(" + ",".join(map(literal, row)) + ")" for row in values)
        db.execute("SELECT DISTINCT l.gene_id,l.observation_id,l.method FROM links l "
                   "JOIN observations USING(observation_id) JOIN selectable USING(dataset_id) ORDER BY ALL")
        while rows := db.fetchmany(1000):
            yield "INSERT INTO wimp_evidence_links VALUES " + ",".join(  # noqa: S608 -- new validated preparation schema, fixed tables and encoded release records
                "(" + ",".join(map(literal, row)) + ")" for row in rows)
        db.execute("SELECT feature_id,to_json(t) FROM translation_effects t JOIN selectable USING(dataset_id)")
        while rows := db.fetchmany(250):
            yield "INSERT INTO wimp_translation VALUES " + ",".join(  # noqa: S608 -- new validated preparation schema, fixed tables and encoded release records
                f"({literal(key)},{literal(gzip.compress(payload.encode(), mtime=0))})" for key, payload in rows)


def build(mysql, assets, database, release, expression=None, source_root=Path("HANDOFF_M-vs-BS_expression_2026-10-29"),
          homology_database=None, alias_index=None):
    mysql_identifier(database, prefix="wimp_prep_")
    if homology_database is not None:
        mysql_identifier(homology_database, prefix="wimp_prep_")
        if homology_database == database:
            raise ValueError("Choose distinct evidence and homology schemas")
    if not re.fullmatch(r"[0-9a-z][0-9a-z-]{0,99}", release):
        raise ValueError("Invalid preparation release ID")
    verify_workbook(source_root / WORKBOOK)
    if expression is None and "-expression-" in release:
        expression = Path("releases") / release
    frozen = json.loads((Path(__file__).resolve().parents[1] / "config/ten_plant_reference.json").read_text())
    for path, key in (
        (assets / PARENT / "manifest.json", "science_manifest_sha256"),
        (assets / PARENT / "evolution_groups.parquet", "projection_sha256"),
        (assets / "packed/BUILD.json", "homology_build_sha256"),
    ):
        with path.open("rb") as handle:
            digest = hashlib.file_digest(handle, "sha256").hexdigest()
        if digest != frozen[key]:
            raise ValueError(f"Frozen input mismatch: {path.name}")
    if expression is not None:
        validate(expression)
        updated = json.loads((expression / "manifest.json").read_text())
        if (updated["release_id"] != release or updated["parent_manifest_sha256"] != frozen["science_manifest_sha256"]
                or set(updated["public_datasets"]) != PUBLIC_DATASETS or set(updated["default_datasets"]) != DECEMBER_2_DEFAULT_DATASETS
                or sha(expression / "evolution_groups.parquet") != frozen["projection_sha256"]):
            raise ValueError("Expression release does not match the ten-plant contract")
    cli = [
        str(mysql / "root/usr/bin/mariadb"),
        "--no-defaults",
        "--socket=" + str(mysql / "mysql.sock"),
        "-uroot",
        "--batch",
        "--skip-column-names",
        "--raw",
    ]
    env = dict(os.environ, LD_LIBRARY_PATH=str(mysql / "root/usr/lib/x86_64-linux-gnu"))

    def sql(statement):
        return subprocess.check_output(cli, input=statement.encode(), env=env).decode().strip()  # noqa: S603 -- operator-selected local database client, SQL on stdin

    source = "wimp_ten_plant_" + RUN
    cohort = json.loads((assets / "packed/cohort.json").read_text())
    if cohort["run_id"] != RUN or {p["species"] for p in cohort["plants"]} != SPECIES:
        raise ValueError("Unexpected OrthoFinder cohort")
    manifest = json.loads((assets / PARENT / "manifest.json").read_text())
    if (
        cohort["index_sha256"] != frozen["index_sha256"]
        or manifest["relationship_contract"]["source_index_sha256"] != cohort["index_sha256"]
    ):
        raise ValueError("Unexpected relationship projection")
    source_manifest = json.loads(sql(f"SELECT manifest FROM {source}.wimp_release WHERE release_id='{PARENT}'"))  # noqa: S608 -- new validated preparation schema, fixed tables and encoded release records
    if source_manifest["files"] != manifest["files"]:
        raise ValueError("MySQL source does not match frozen release")
    sql(f"CREATE DATABASE {database} CHARACTER SET utf8mb4 COLLATE utf8mb4_bin")

    def run(s):
        return sql(f"USE {database};\n" + s)

    for table in (
        "aliases",
        "gene_search",
        "genes",
        "datasets",
        "observation_blocks",
        "translation",
        "evolution_groups",
        "evolution_members",
        "release",
    ):
        name = "wimp_" + table
        run(f"CREATE TABLE {name} LIKE {source}.{name}")
        if table != "release":
            run(f"ALTER TABLE {name} ROW_FORMAT=COMPRESSED KEY_BLOCK_SIZE=4")
            if expression is not None and table == "aliases":
                selectable = ",".join(literal(k) for k in sorted(PUBLIC_DATASETS))
                run(f"INSERT INTO {name} SELECT * FROM {source}.{name} WHERE method <> 'namespaced_source_feature' "  # noqa: S608 -- new validated preparation schema, fixed tables and encoded release records
                    f"OR SUBSTRING_INDEX(search_key, ':', 1) IN ({selectable})")
            elif expression is None or table not in {"datasets", "observation_blocks", "translation"}:
                run(f"INSERT INTO {name} SELECT * FROM {source}.{name}")  # noqa: S608 -- new validated preparation schema, fixed tables and encoded release records
    if not run("SHOW COLUMNS FROM wimp_gene_search LIKE 'compartment'"):
        run("ALTER TABLE wimp_gene_search ADD compartment VARCHAR(24) NULL")
    genes = pq.read_table((expression or assets / PARENT) / "genes.parquet", columns=["gene_id", "compartment"])
    for batch in genes.to_batches(max_chunksize=1000):
        records = batch.to_pylist()
        for compartment in {r["compartment"] for r in records}:
            keys = ",".join(literal(r["gene_id"]) for r in records if r["compartment"] == compartment)
            run(f"UPDATE wimp_gene_search SET compartment={literal(compartment)} WHERE gene_id IN ({keys})")  # noqa: S608 -- new validated preparation schema, fixed tables and encoded release records
    for dest, original in (("wimp_evidence_observations", "wimp_observations"), ("wimp_evidence_links", "wimp_links")):
        run(f"CREATE TABLE {dest} LIKE {source}.{original}; ALTER TABLE {dest} ROW_FORMAT=COMPRESSED KEY_BLOCK_SIZE=4")
        if expression is None:
            run(f"INSERT INTO {dest} SELECT * FROM {source}.{dest}")  # noqa: S608 -- new validated preparation schema, fixed tables and encoded release records
    if expression is not None:
        manifest = updated
        with subprocess.Popen(cli + [database], stdin=subprocess.PIPE, env=env) as client:  # noqa: S603 -- operator-selected local database client, SQL on stdin
            try:
                for statement in expression_sql(expression):
                    client.stdin.write(statement.encode() + b";\n")
            finally:
                client.stdin.close()
            if client.wait():
                raise RuntimeError("Expression import failed")
        # The public leaf-tip dataset has the same source loci as the other sections.
        run("INSERT INTO wimp_aliases SELECT REPLACE(search_key,'tausta_p4cm:','tausta_p9cm:'),gene_id,method,"  # noqa: S608 -- new validated preparation schema, fixed tables and encoded release records
            f"REPLACE(alias,'tausta_p4cm:','tausta_p9cm:') FROM {source}.wimp_aliases "
            "WHERE method='namespaced_source_feature' AND LEFT(search_key,12)='tausta_p4cm:'")
        count = int(run("SELECT COUNT(*) FROM wimp_evidence_observations"))
        if count != manifest["observation_count"]:
            raise ValueError("Incomplete public observation import")
    manifest.update(
        release_id=release,
        homology_assets_release=release,
        prepared_reference=True,
        homology_cohort=cohort,
        observation_count=int(
            run(
                "SELECT COUNT(*) FROM wimp_evidence_observations WHERE dataset_id NOT IN ("  # noqa: S608 -- new validated preparation schema, fixed tables and encoded release records
                + ",".join(literal(d) for d in manifest["retired_datasets"])
                + ")"
            )
        ),
    )
    if expression is None:
        manifest.pop("parent_manifest_sha256", None)
    manifest["parent_release"] = PARENT
    if homology_database:
        sql(f"CREATE DATABASE {homology_database} CHARACTER SET utf8mb4 COLLATE utf8mb4_bin")
        sql(f"CREATE TABLE {homology_database}.wimp_release LIKE {database}.wimp_release")

    def family_sql(statement):
        return sql(f"USE {homology_database or database};\n" + statement)

    family_sql(
        "CREATE TABLE wimp_family_frames (family INT UNSIGNED PRIMARY KEY, meta MEDIUMBLOB, genes LONGBLOB, pairs LONGBLOB, duplications LONGBLOB) ENGINE=InnoDB ROW_FORMAT=DYNAMIC"
    )
    build = json.loads((assets / "packed/BUILD.json").read_text())
    for name in sorted(build["files"]):
        if not name.startswith("packs/") or not name.endswith(".json"):
            continue
        idx = assets / "packed" / name
        blob = idx.with_suffix(".bin").read_bytes()
        for path, content in [(idx, idx.read_bytes()), (idx.with_suffix(".bin"), blob)]:
            if hashlib.sha256(content).hexdigest() != build["files"]["packs/" + path.name]:
                raise ValueError(f"Unexpected pack content: {path.name}")
        rows = []
        for family, frames in json.loads(idx.read_bytes()).items():
            fields = [str(int(family[2:]))]
            for kind in ("meta", "genes", "pairs", "duplications"):
                frame = frames[kind]
                data = blob[frame["offset"] : frame["offset"] + frame["bytes"]]
                if hashlib.sha256(data).hexdigest() != frame["sha256"]:
                    raise ValueError(f"Invalid frame for {family}: {kind}")
                fields.append("0x" + data.hex())
            rows.append("(" + ",".join(fields) + ")")
        family_sql("INSERT INTO wimp_family_frames VALUES " + ",".join(rows))  # noqa: S608 -- new validated preparation schema, fixed tables and encoded release records
    run(
        "CREATE TABLE wimp_reachable (gene_id VARCHAR(200) PRIMARY KEY, locations MEDIUMBLOB NOT NULL) ENGINE=InnoDB ROW_FORMAT=COMPRESSED KEY_BLOCK_SIZE=4"
    )
    by_gene = {}
    for line in run(
        "SELECT l.gene_id,o.block_id,o.record_index FROM wimp_evidence_links l JOIN wimp_evidence_observations o USING(observation_id)"
    ).splitlines():
        gene, block, index = line.split("\t")
        by_gene.setdefault(gene, set()).add((int(block), int(index)))
    pending = []

    def add(gene, others):
        locations = sorted(set().union(*(by_gene.get(g, set()) for g in {gene, *others})))
        data = gzip.compress(json.dumps(locations, separators=(",", ":")).encode(), mtime=0)
        pending.append("(0x" + gene.encode().hex() + ",0x" + data.hex() + ")")
        if len(pending) >= 200:
            run("INSERT INTO wimp_reachable VALUES " + ",".join(pending))  # noqa: S608 -- new validated preparation schema, fixed tables and encoded release records
            pending.clear()

    indexed = set()
    for batch in pq.ParquetFile(assets / PARENT / "evolution_groups.parquet").iter_batches(batch_size=128):
        for row in batch.to_pylist():
            group = json.loads(gzip.decompress(row["payload"]))
            adjacent = {}
            for edge in group["orthologs"]:
                for g in edge["source_genes"]:
                    adjacent.setdefault(g, set()).update(edge["target_genes"])
            for member in group["genes"]:
                gene = member["gene_id"]
                add(gene, adjacent.get(gene, ()))
                indexed.add(gene)
    for gene in run("SELECT gene_id FROM wimp_genes ORDER BY gene_id").splitlines():
        if gene not in indexed:
            add(gene, ())
    if pending:
        run("INSERT INTO wimp_reachable VALUES " + ",".join(pending))  # noqa: S608 -- new validated preparation schema, fixed tables and encoded release records
    if int(family_sql("SELECT COUNT(*) FROM wimp_family_frames")) != build["families"]:
        raise ValueError("Incomplete family import")
    alias_rows = [(row,) for row in run("SELECT DISTINCT alias FROM wimp_aliases ORDER BY CHAR_LENGTH(alias), alias").splitlines() if row]
    alias_target = alias_index or (assets / f"alias-index-{release}.pack")
    manifest["alias_index_sha256"] = build_alias_index(alias_rows, release, alias_target, overwrite=True)
    manifest["alias_index"] = 1
    manifest["search_compartment"] = True
    publish = f"INSERT INTO wimp_release VALUES ({literal(release)},0x{json.dumps(manifest).encode().hex()})"  # noqa: S608 -- new validated preparation schema, fixed tables and encoded release records
    if homology_database:
        family_sql(publish)
    run(publish)
    print(run("SELECT COUNT(*) FROM wimp_reachable"), "indexed loci")


if __name__ == "__main__":
    from wimp.runtime import check_release_runtime
    check_release_runtime()
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("mysql", type=Path)
    parser.add_argument("assets", type=Path)
    parser.add_argument("database")
    parser.add_argument("release")
    parser.add_argument("--expression", type=Path, help="Validated expression archive for this release")
    parser.add_argument("--source-root", type=Path, default=Path("HANDOFF_M-vs-BS_expression_2026-10-29"))
    parser.add_argument("--homology-database", help="Separate new wimp_prep_ schema for the matching family frames")
    parser.add_argument("--alias-index", type=Path, help="Output path for the release-bound alias-index.pack")
    args = parser.parse_args()
    build(args.mysql.resolve(), args.assets.resolve(), args.database, args.release, args.expression, args.source_root,
          args.homology_database, args.alias_index.resolve() if args.alias_index else None)
