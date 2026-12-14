"""Build a release-specific PHP delivery in a disposable, socket-only MariaDB."""

import argparse
from collections import defaultdict
import gzip
import json
import os
from pathlib import Path
import shutil
import subprocess
import struct
import tempfile

import pyarrow.parquet as pq

from build_prep_mysql import expression_sql
from observation_restore import private_mariadb, serve_candidate
from package_serving import package
from package_shared import literal
from wimp.alias_index import build_alias_index
from wimp.build import connect, sha, validate
from wimp.identifiers import ALIAS_KEY_SQL
from wimp.php_bundle import copy_frontend, copy_runtime

ROOT = Path(__file__).resolve().parents[1]
SCHEMA = "wimp_annotations_8022_weissmann_07"


def alias_packs_equal(left, right):
    """Authenticate decoded pages and every gram bitmap despite frame-order differences."""
    def read(path):
        raw = path.read_bytes()
        size, = struct.unpack(">I", raw[:4])
        header = json.loads(raw[4:4+size])
        if set(header) != {"release", "pages", "grams"}:
            raise ValueError("Unexpected alias pack header")
        return header, raw[4+size:]

    def frame(data, position):
        offset, size = position
        if type(offset) is not int or type(size) is not int or min(offset, size) < 0 or offset+size > len(data):
            raise ValueError("Invalid alias pack frame")
        return gzip.decompress(data[offset:offset+size])

    first, first_data = read(left)
    second, second_data = read(right)
    if (first["release"] != second["release"] or len(first["pages"]) != len(second["pages"])
            or first["grams"].keys() != second["grams"].keys()):
        return False
    pairs = [*zip(first["pages"], second["pages"], strict=True),
             *((first["grams"][key], second["grams"][key]) for key in first["grams"])]
    return all(frame(first_data, a) == frame(second_data, b) for a, b in pairs)


def relationship_sql(release):
    """Serve the exact canonical projection and annotation payloads in the scientific inventory."""
    for name, columns in (("evolution_members", ["gene_id", "group_id"]),
                          ("evolution_groups", ["group_id", "payload"])):
        yield f"DELETE FROM wimp_{name}"  # noqa: S608 -- fixed relationship table inventory
        for batch in pq.ParquetFile(release / (name + ".parquet")).iter_batches(batch_size=100, columns=columns):
            values = ["(" + ",".join(literal(row[key]) for key in columns) + ")" for row in batch.to_pylist()]
            yield f"INSERT INTO wimp_{name} VALUES " + ",".join(values)  # noqa: S608 -- hex encoded canonical rows


def prepare(release, baseline_delivery, annotation_data, output):
    validate(release)
    output.mkdir(parents=True, exist_ok=False)
    original = json.loads(baseline_delivery.read_text())
    expected = json.loads((ROOT / "docs/evidence/ten-plant-manuscript/delivery-inputs.json").read_text())
    for key in ("parent_sql", "annotation_sql", "support_sql"):
        if sha(Path(original[key])) != expected[key]["sha256"]:
            raise ValueError(f"Historical SQL input differs: {key}")
    manifest = json.loads((release / "manifest.json").read_text())
    rid = manifest["release_id"]
    site = output / "staging/wimp-public/release-annotation-a07"
    runtime = output / "staging/wimp-private/annotation-a07/runtime"
    site.mkdir(parents=True)
    runtime.mkdir(parents=True)
    copy_frontend(ROOT / "web/dist", site, rid)
    copy_runtime(runtime, release)
    shutil.copytree(annotation_data, site / "annotation-data")
    cohort = runtime / ("homology-" + manifest["homology_assets_release"])
    cohort.mkdir()
    shutil.copyfile(release / "homology/cohort.json", cohort / "cohort.json")
    (site / "api").mkdir(exist_ok=True)
    shutil.copyfile(ROOT / "hosting/shared/annotation-a07.index.php", site / "api/index.php")
    router = output / "candidate.routes.htaccess"
    shutil.copyfile(ROOT / "hosting/shared/annotation-a07-abe0e17.routes.htaccess", router)
    delta = output / "delta.sql.gz"
    with gzip.open(delta, "wt") as sql:
        sql.write("SET NAMES utf8mb4;\n")
        for table in ("wimp_datasets", "wimp_observation_blocks", "wimp_evidence_observations",
                      "wimp_evidence_links", "wimp_translation", "wimp_aliases", "wimp_reachable",
                      "wimp_observation_support", "wimp_release"):
            sql.write(f"DELETE FROM {table};\n")  # noqa: S608 -- fixed table inventory
        for statement in expression_sql(release):
            sql.write(statement + ";\n")
        for statement in relationship_sql(release):
            sql.write(statement + ";\n")
        with connect(release) as db:
            aliases = db.execute(f"SELECT {ALIAS_KEY_SQL} search_key,gene_id,method,min(alias) alias "  # noqa: S608 -- fixed alias key expression
                                 "FROM aliases GROUP BY ALL ORDER BY ALL").fetchall()  # noqa: S608 -- constant expression
        for start in range(0, len(aliases), 1000):
            sql.write("INSERT INTO wimp_aliases VALUES " + ",".join(  # noqa: S608 -- fixed table and hex encoded records
                "(" + ",".join(map(literal, row)) + ")" for row in aliases[start:start+1000]) + ";\n")
    with tempfile.TemporaryDirectory(prefix="wimp-all-maize-php-") as tmp:
        with private_mariadb(Path(tmp), Path(os.environ["WIMP_MARIADB_BASEDIR"])) as (db, sock):
            for key in ("parent_sql", "annotation_sql"):
                db.import_dump(Path(original[key]))
            db.import_dump(Path(original["support_sql"]), SCHEMA)
            previous = json.loads(db.execute("SELECT manifest FROM wimp_release", SCHEMA))
            db.import_dump(delta, SCHEMA)
            by_gene = defaultdict(set)
            for gene, block, slot in db.rows(SCHEMA, "SELECT l.gene_id,o.block_id,o.record_index "
                                           "FROM wimp_evidence_links l JOIN wimp_evidence_observations o USING(observation_id)"):
                by_gene[gene].add((int(block), int(slot)))
            reachable = {g: set(by_gene[g]) for g in pq.read_table(release / "genes.parquet", columns=["gene_id"])[0].to_pylist()}
            for batch in pq.ParquetFile(release / "evolution_groups.parquet").iter_batches(batch_size=100):
                for row in batch.to_pylist():
                    family = json.loads(gzip.decompress(row["payload"]))
                    for edge in family["orthologs"]:
                        for gene in edge["source_genes"]:
                            for target in edge["target_genes"]:
                                reachable[gene].update(by_gene[target])
            with gzip.open(delta, "at") as sql:
                pending = []
                for gene, locations in sorted(reachable.items()):
                    payload = gzip.compress(json.dumps(sorted(locations), separators=(",", ":")).encode(), mtime=0)
                    pending.append("(" + literal(gene) + "," + literal(payload) + ")")
                    if len(pending) == 200:
                        statement = "INSERT INTO wimp_reachable VALUES " + ",".join(pending)  # noqa: S608 -- hex encoded records
                        db.execute(statement, SCHEMA)
                        sql.write(statement + ";\n")
                        pending.clear()
                if pending:
                    statement = "INSERT INTO wimp_reachable VALUES " + ",".join(pending)  # noqa: S608 -- hex encoded records
                    db.execute(statement, SCHEMA)
                    sql.write(statement + ";\n")
                alias_rows = [(r[0],) for r in db.rows(SCHEMA, "SELECT DISTINCT alias FROM wimp_aliases ORDER BY CHAR_LENGTH(alias),alias") if r[0]]
                alias_sha = build_alias_index(alias_rows, rid, runtime / "alias-index.pack", overwrite=True)
                if (release / "alias-index.pack").exists():
                    generated_sha = alias_sha
                    if not alias_packs_equal(release / "alias-index.pack", runtime / "alias-index.pack"):
                        raise ValueError("Existing serving alias pack differs logically")
                    alias_sha = sha(release / "alias-index.pack")
                    shutil.copyfile(release / "alias-index.pack", runtime / "alias-index.pack")
                    (output / "alias-pack-equivalence.json").write_text(json.dumps(
                        {"passed": True, "release_id": rid, "retained_pack_sha256": alias_sha,
                         "generated_pack_sha256": generated_sha, "all_pages_and_gram_bitmaps_equal": True}, indent=2) + "\n")
                else:
                    shutil.copyfile(runtime / "alias-index.pack", release / "alias-index.pack")
                prepared = {**manifest, "prepared_reference": True, "homology_cohort": previous["homology_cohort"],
                            "alias_index": 1, "alias_index_sha256": alias_sha}
                statement = "INSERT INTO wimp_release VALUES (" + literal(rid) + "," + literal(json.dumps(prepared)) + ")"  # noqa: S608 -- hex encoded records
                db.execute(statement, SCHEMA)
                sql.write(statement + ";\n")
            # Build masks with the candidate PHP reader, then append their exact SQL.
            with serve_candidate(os.environ["PHP_BIN"], site, runtime, sock, SCHEMA, rid) as origin:
                subprocess.run([os.environ["PHP_BIN"], ROOT / "scripts/build_observation_support.php", runtime / "config.php"],  # noqa: S603 -- fixed candidate script and private config
                               env=dict(os.environ, WIMP_GATE_DSN=f"mysql:unix_socket={sock};dbname={SCHEMA};charset=utf8mb4",
                                        WIMP_GATE_RELEASE=rid), check=True)  # noqa: S603 -- candidate CLI and private config
                subprocess.run(["node", ROOT / "web/scripts/bake-landing.mjs", origin, site], check=True)  # noqa: S603,S607 -- fixed build tool
                with gzip.open(delta, "at") as sql:
                    for release_id, block, masks in db.rows(SCHEMA, "SELECT release_id,block_id,HEX(masks) FROM wimp_observation_support ORDER BY block_id"):
                        sql.write("INSERT INTO wimp_observation_support VALUES (" + literal(release_id) + "," + str(int(block)) + ",0x" + masks + ");\n")  # noqa: S608 -- integer and database HEX output
                package(site, runtime, ROOT / "web/dist", release / "manifest.json", output / "serving.tar.gz")
    (runtime / "config.php").unlink(missing_ok=True)
    support = output / "support.sql.gz"
    with gzip.open(support, "wb") as out:
        for path in (Path(original["support_sql"]), delta):
            with gzip.open(path, "rb") as stream:
                shutil.copyfileobj(stream, out)
    arguments = {key: original[key] for key in ("parent_sql", "annotation_sql")}
    arguments.update(support_sql=str(support), science_archive=str(output.parent / "science.tar.gz"),
                     serving_archive=str(output / "serving.tar.gz"), router=str(router),
                     restore_receipt=str(output.parent / "restore.json"), output=str(output.parent / "php"))
    (output.parent / "delivery-arguments.json").write_text(json.dumps(arguments, indent=2) + "\n")
    print("Prepared", rid)


if __name__ == "__main__":
    parser = argparse.ArgumentParser(description=__doc__)
    for name in ("release", "baseline-delivery", "annotation-data", "output"):
        parser.add_argument("--" + name, required=True, type=Path)
    prepare(**vars(parser.parse_args()))
