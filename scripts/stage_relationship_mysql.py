"""Rehearse the additive delta in a new local database; never connects to production."""

import argparse
import gzip
import json
import os
from pathlib import Path
import subprocess

from wimp.php_bundle import copy_runtime
from wimp.staging import mysql_identifier, write_local_config


def stage(release, mysql_root, output, database):
    mysql_identifier(database, prefix="wimp_relationship_candidate_")
    manifest = json.loads((release / "manifest.json").read_text())
    env = dict(os.environ, LD_LIBRARY_PATH=str(mysql_root / "root/usr/lib/x86_64-linux-gnu"))
    cmd = [
        str(mysql_root / "root/usr/bin/mariadb"),
        "--no-defaults",
        "--socket=" + str(mysql_root / "mysql.sock"),
        "-u",
        "root",
        "--batch",
        "--skip-column-names",
    ]

    def sql(text):
        return subprocess.check_output(cmd, input=text.encode(), env=env).decode()  # noqa: S603 -- private socket client and validated staging schema

    if manifest["parent_release"] != "2026-11-01-production-views-v1":
        raise ValueError("Unexpected relationship parent release")
    tables = sql("SHOW TABLES FROM wimp_production_views_v1;").split()
    for table in tables:
        mysql_identifier(table, prefix="wimp_")
    sql("CREATE DATABASE " + database + " CHARACTER SET utf8mb4 COLLATE utf8mb4_bin;")
    for table in tables:
        sql(
            f"CREATE TABLE {database}.{table} LIKE wimp_production_views_v1.{table}; INSERT INTO {database}.{table} SELECT * FROM wimp_production_views_v1.{table};"  # noqa: S608 -- mysql_identifier validates staging schema and parent tables
        )
    delta = release / "relationship-package"
    sql("USE " + database + ";" + (delta / "schema.sql").read_text())
    for file in sorted(delta.glob("*-data.sql.gz")):
        print("Importing", file.name, flush=True)
        subprocess.run(cmd + [database], input=gzip.decompress(file.read_bytes()), env=env, check=True)  # noqa: S603 -- private socket client and validated staging schema
    sizes = sql(
        f"SELECT SUM(data_length+index_length+data_free),MAX(data_length+index_length+data_free) FROM information_schema.tables WHERE table_schema='{database}';"  # noqa: S608 -- mysql_identifier validates staging schema and parent tables
    ).split()
    output.mkdir(parents=True, exist_ok=False)
    runtime = output / "runtime"
    runtime.mkdir()
    copy_runtime(runtime, release)
    # Local Unix socket only. No network credential or production configuration.
    write_local_config(runtime / "config.php", mysql_root / "mysql.sock", database, manifest["release_id"])
    physical = list((mysql_root / "data" / database).glob("*.ibd"))
    total_physical = sum(f.stat().st_blocks * 512 for f in physical)
    largest_physical = max(f.stat().st_blocks * 512 for f in physical)
    receipt = dict(
        database=database,
        release_id=manifest["release_id"],
        allocated_bytes=int(sizes[0]),
        largest_table_bytes=int(sizes[1]),
        capacity_gate_passed=int(sizes[0]) <= 400000000 and int(sizes[1]) <= 200000000,
        database_filesystem_allocated_bytes=total_physical,
        largest_table_filesystem_allocated_bytes=largest_physical,
        production_modified=False,
    )
    receipt["capacity_gate_passed"] = (
        receipt["capacity_gate_passed"] and total_physical <= 400000000 and largest_physical <= 200000000
    )
    (output / "capacity.json").write_text(json.dumps(receipt, indent=2))
    print(json.dumps(receipt))


if __name__ == "__main__":
    p = argparse.ArgumentParser(description=__doc__)
    for n in ["release", "mysql-root", "output"]:
        p.add_argument("--" + n, type=Path, required=True)
    p.add_argument("--database", default="wimp_relationship_candidate_v1")
    a = p.parse_args()
    stage(a.release.resolve(), a.mysql_root.resolve(), a.output.resolve(), a.database)
