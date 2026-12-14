"""Build an upload-only PHP/MySQL edition from a validated public Parquet release."""

import argparse
import gzip
import json
import shutil
import zipfile
from pathlib import Path

from wimp.staging import php_string
from wimp.identifiers import ALIAS_KEY_SQL, normalized
from wimp.php_bundle import copy_frontend, copy_runtime
from wimp.build import connect, sha, validate


def literal(value):
    if value is None:
        return "NULL"
    if isinstance(value, int):
        return str(value)
    if value == "":
        return "''"
    if isinstance(value, bytes):
        return "0x" + value.hex()
    # Hex UTF-8 literals are independent of SQL escaping and NO_BACKSLASH_ESCAPES.
    return "CONVERT(0x" + str(value).encode().hex() + " USING utf8mb4)"


class Chunks:
    def __init__(self, directory, limit):
        self.directory, self.limit = directory, limit
        self.stream, self.size, self.index = None, 0, 0

    def write(self, statement):
        data = statement.encode()
        compressed_limit = 8 * 1024 * 1024
        if (
            self.stream is None
            or self.size + len(data) > self.limit
            or self.stream.fileobj.tell() + len(data) + 65536 > compressed_limit
        ):
            if self.stream:
                self.stream.close()
            self.index += 1
            self.stream = gzip.open(self.directory / f"{self.index:03d}-data.sql.gz", "wb")
            self.stream.write(b"SET NAMES utf8mb4;\n")
            self.size = 0
        self.stream.write(data)
        self.size += len(data)

    def close(self):
        if self.stream:
            self.stream.close()


def package(release, output, chunk_mib=64, capacity_report=None):
    release = release.resolve()
    validate(release)
    manifest = json.loads((release / "manifest.json").read_text())
    if manifest["staging"] or not manifest["orthology_run"]:
        raise ValueError("Shared-hosting packages require completed public releases")
    capacity = None
    if capacity_report:
        capacity = json.loads(capacity_report.read_text())
        if capacity["release_id"] != manifest["release_id"]:
            raise ValueError("Capacity report is for a different release")
        expected = {
            "base_schema_sha256": "hosting/shared/schema.sql",
            "schema_sha256": "hosting/shared/views-schema.sql",
            "backend_sha256": "hosting/shared/backend.php",
            "views_sha256": "hosting/shared/views.php",
            "registry_sha256": "config/visualisations.json",
        }
        if any(capacity.get(key) != sha(Path(path)) for key, path in expected.items()):
            raise ValueError("Serving implementation changed since capacity verification")
        if (
            max(
                capacity["data_and_indexes_bytes"],
                capacity["data_indexes_free_bytes"],
                capacity["database_filesystem_allocated_bytes"],
            )
            > 400000000
            or capacity["largest_table_filesystem_allocated_bytes"] > 200000000
        ):
            raise ValueError("Installed database lacks required quota headroom")
    if output.exists():
        raise ValueError("Choose a new output directory")
    if not Path("web/dist/index.html").exists():
        raise ValueError("Build the frontend first")
    if not Path("web/dist/gene-catalogue", manifest["release_id"] + ".bin").exists():
        raise ValueError("Build the matching gene catalogue before building the frontend")
    public, private, database = (output / n for n in ("wimp-public", "wimp-private", "database"))
    copy_frontend(Path("web/dist"), public, manifest["release_id"])
    private.mkdir(parents=True)
    database.mkdir()
    (public / "api").mkdir()
    shutil.copy("hosting/shared/index.php", public / "api/index.php")
    shutil.copy("hosting/shared/.htaccess", public / ".htaccess")
    copy_runtime(private, release)
    example = private / "config.example.php"
    example.write_text(example.read_text().replace("'RELEASE_ID_FROM_BUILD_JSON'", php_string(manifest["release_id"])))
    (database / "000-schema.sql").write_text(
        Path("hosting/shared/schema.sql").read_text() + "\n" + Path("hosting/shared/views-schema.sql").read_text()
    )
    shutil.copy("hosting/shared/check-size.sql", output / "check-size.sql")
    con = connect(release, alias_sources=manifest.get("public_datasets"))
    from wimp.alias_index import build_alias_index
    aliases = con.execute(f"SELECT DISTINCT alias FROM (SELECT {ALIAS_KEY_SQL},gene_id,method,min(alias) AS alias "  # noqa: S608 -- offline importer uses fixed projections, integer counts and hex literals
                          "FROM aliases GROUP BY ALL) a ORDER BY length(alias),alias").fetchall()
    manifest["alias_index_sha256"] = build_alias_index(aliases, manifest["release_id"], private / "alias-index.pack")
    manifest["alias_index"] = 1
    chunks = Chunks(database, chunk_mib * 1024 * 1024)
    counts = {}
    blocks = 0
    tables = [
        (
            "wimp_datasets",
            ["dataset_id", "payload"],
            "SELECT dataset_id,to_json(d) FROM datasets d ORDER BY dataset_id",
        ),
        (
            "wimp_genes",
            ["gene_id", "species", "payload"],
            "SELECT gene_id,species,to_json(g) FROM genes g ORDER BY gene_id",
        ),
        (
            "wimp_aliases",
            ["search_key", "gene_id", "method", "alias"],
            f"SELECT {ALIAS_KEY_SQL} search_key,gene_id,method,min(alias) FROM aliases GROUP BY ALL ORDER BY search_key,gene_id,method",  # noqa: S608 -- offline importer uses fixed projections, integer counts and hex literals
        ),
        (
            "wimp_observations",
            ["observation_id", "dataset_id", "species", "payload"],
            "SELECT observation_id,dataset_id,species,to_json(o) FROM observations o ORDER BY observation_id",
        ),
        (
            "wimp_links",
            ["gene_id", "observation_id", "method"],
            "SELECT DISTINCT gene_id,observation_id,method FROM links ORDER BY gene_id,observation_id,method",
        ),
    ]
    for table, columns, sql in tables:
        print("Exporting", table, flush=True)
        cursor = con.execute(sql)
        count = 0
        while rows := cursor.fetchmany(250):
            if table == "wimp_observations":
                blocks += 1
                data = gzip.compress(("[" + ",".join(r[3] for r in rows) + "]").encode(), compresslevel=6, mtime=0)
                chunks.write(f"INSERT INTO wimp_observation_blocks VALUES ({blocks},{len(rows)},{literal(data)});\n")  # noqa: S608 -- offline importer uses fixed projections, integer counts and hex literals
                refs = ",\n".join(
                    "(" + ",".join(literal(v) for v in (*r[:3], blocks, i)) + ")" for i, r in enumerate(rows)
                )
                chunks.write("INSERT INTO wimp_observations VALUES " + refs + ";\n")  # noqa: S608 -- offline importer uses fixed projections, integer counts and hex literals
                count += len(rows)
                continue
            if "payload" in columns:
                index = columns.index("payload")
                rows = [
                    tuple(
                        gzip.compress(v.encode(), compresslevel=6, mtime=0) if i == index else v
                        for i, v in enumerate(row)
                    )
                    for row in rows
                ]
            values = ",\n".join("(" + ",".join(literal(x) for x in row) + ")" for row in rows)
            chunks.write(f"INSERT INTO {table} ({','.join(columns)}) VALUES\n{values};\n")
            count += len(rows)
        counts[table] = count
    # Release-bound search and native XTAIL sidecars.
    rows = con.execute(
        """SELECT g.gene_id,g.species,to_json(g)->>'compartment',coalesce(g.description,''),coalesce(list(DISTINCT a.alias ORDER BY a.alias) FILTER(WHERE a.method='curated_symbol'),[]) FROM genes g LEFT JOIN aliases a USING(gene_id) GROUP BY ALL ORDER BY g.gene_id"""
    ).fetchall()

    def normal(v):
        return normalized(v)

    records = [
        (
            gid,
            sp,
            desc,
            json.dumps(names, ensure_ascii=False),
            normal(gid),
            compartment,
            normal(desc),
            ("|" + "|".join(normal(n) for n in names) + "|") if names else "",
        )
        for gid, sp, compartment, desc, names in rows
    ]
    for start in range(0, len(records), 250):
        chunks.write(
            "INSERT INTO wimp_gene_search (gene_id,species,description,names_json,id_key,compartment,description_key,names_key) VALUES "  # noqa: S608 -- offline importer uses fixed projections, integer counts and hex literals
            + ",".join("(" + ",".join(literal(v) for v in r) + ")" for r in records[start : start + 250])
            + ";\n"
        )
    manifest["search_compartment"] = True
    counts["wimp_gene_search"] = len(records)
    import pyarrow.parquet as pq

    translations = (
        pq.read_table(release / "translation_effects.parquet").to_pylist()
        if (release / "translation_effects.parquet").exists()
        else []
    )
    for start in range(0, len(translations), 250):
        chunks.write(
            "INSERT INTO wimp_translation VALUES "  # noqa: S608 -- offline importer uses fixed projections, integer counts and hex literals
            + ",".join(
                "(" + literal(r["feature_id"]) + "," + literal(gzip.compress(json.dumps(r).encode(), mtime=0)) + ")"
                for r in translations[start : start + 250]
            )
            + ";\n"
        )
    counts["wimp_translation"] = len(translations)
    chunks.close()
    counts["wimp_observation_blocks"] = blocks
    guard = " AND ".join(f"(SELECT COUNT(*) FROM {t})={n}" for t, n in counts.items())  # noqa: S608 -- offline importer uses fixed projections, integer counts and hex literals
    guard += " AND NOT EXISTS(SELECT 1 FROM wimp_observations o LEFT JOIN wimp_observation_blocks b USING(block_id) WHERE b.block_id IS NULL OR o.record_index>=b.record_count)"
    finish = "SET NAMES utf8mb4;\n"
    finish += f"INSERT INTO wimp_release (release_id,manifest) SELECT {literal(manifest['release_id'])},{literal(json.dumps(manifest))} WHERE {guard};\n"
    finish += "SELECT release_id FROM wimp_release;\n"
    for table, n in counts.items():
        finish += f"SELECT {literal(table)} AS table_name, COUNT(*) AS actual, {n} AS expected FROM {table};\n"  # noqa: S608 -- offline importer uses fixed projections, integer counts and hex literals
    (database / "999-finish-and-check.sql").write_text(finish)
    report = dict(
        release_id=manifest["release_id"],
        capacity_verification=capacity or {"status": "unmeasured candidate; do not import on HostPapa yet"},
        table_counts=counts,
        total_uncompressed_sql_bytes=sum(len(gzip.decompress(p.read_bytes())) for p in database.glob("*.gz")),
        import_order=[p.name for p in sorted(database.iterdir())],
        files={str(p.relative_to(output)): sha(p) for p in sorted(output.rglob("*")) if p.is_file()},
    )
    (output / "BUILD.json").write_text(json.dumps(report, indent=2))
    hosting_doc = Path("docs/developer/hosting.md")
    if hosting_doc.exists():
        shutil.copy(hosting_doc, output / "HOSTING.md")
    archive = output.with_suffix(".zip")
    with zipfile.ZipFile(archive, "w", zipfile.ZIP_DEFLATED) as z:
        for p in sorted(output.rglob("*")):
            if p.is_file():
                z.write(p, str(p.relative_to(output)))
    print(archive)
    print(json.dumps({k: v for k, v in report.items() if k != "files"}, indent=2))
    return report


if __name__ == "__main__":
    from wimp.runtime import check_release_runtime
    check_release_runtime()
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--release", type=Path, required=True)
    parser.add_argument("--output", type=Path, default=Path(".local/wimp-hostpapa"))
    parser.add_argument("--chunk-mib", type=int, default=64, choices=range(1, 257))
    parser.add_argument("--capacity-report", type=Path)
    a = parser.parse_args()
    package(a.release, a.output, a.chunk_mib, a.capacity_report)
