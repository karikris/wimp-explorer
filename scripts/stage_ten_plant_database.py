"""Stage a successor on a separate local MySQL schema and retain the baseline."""

import argparse
import gzip
import json
import os
from pathlib import Path
import re
import subprocess

PARENT = "wimp_bezrutczyk_reanalysis_20261123"
SIDECARS = {"wimp_evolution_members", "wimp_evolution_groups"}


def stage(action, mysql_root, database, release=None):
    if not re.fullmatch(r"wimp_ten_plant_[a-f0-9]{16}", database):
        raise ValueError("Use a new local wimp_ten_plant_<run_id> database")
    cmd = [
        str(mysql_root / "root/usr/bin/mariadb"),
        "--no-defaults",
        "--protocol=socket",
        "--socket=" + str(mysql_root / "mysql.sock"),
        "-u",
        "root",
        "--batch",
        "--skip-column-names",
        "--raw",
    ]
    env = dict(os.environ, LD_LIBRARY_PATH=str(mysql_root / "root/usr/lib/x86_64-linux-gnu"))

    def sql(statement):
        return subprocess.check_output(cmd, input=statement.encode(), env=env, text=False).decode().rstrip("\n")  # noqa: S603 -- private socket client and validated ten-plant schema

    objects = [line.split("\t") for line in sql(f"SHOW FULL TABLES FROM {PARENT};").splitlines()]
    if any(not re.fullmatch(r"wimp_[a-z0-9_]+", name) for name, _ in objects):
        raise ValueError("Unexpected parent object name")
    if action == "clone":
        sql(f"CREATE DATABASE {database} CHARACTER SET utf8mb4 COLLATE utf8mb4_bin;")
        for name, kind in objects:
            if kind == "BASE TABLE" and name not in SIDECARS:
                sql(
                    f"CREATE TABLE {database}.{name} LIKE {PARENT}.{name};"  # noqa: S608 -- restricted staging schema and validated parent object names
                    f"INSERT INTO {database}.{name} SELECT * FROM {PARENT}.{name};"
                )
        for name, kind in objects:
            if kind == "VIEW":
                create = sql(f"SHOW CREATE VIEW {PARENT}.{name};").split("\t")[-3]
                sql(f"USE {database}; " + create.replace(f"`{PARENT}`.", f"`{database}`."))
        print(json.dumps(dict(database=database, cloned=True)), flush=True)
        return
    if release is None:
        raise ValueError("--release is required for install")
    manifest = json.loads((release / "manifest.json").read_text())
    contract = manifest["relationship_contract"]
    if (
        manifest["parent_release"] != "2026-11-23-bezrutczyk-reanalysis-v1"
        or database != "wimp_ten_plant_" + contract["run_id"]
        or contract["inference_species_count"] != 10
    ):
        raise ValueError("Release does not match the isolated ten-plant database")
    package = release / "relationship-package"
    sql(f"USE {database}; " + (package / "schema.sql").read_text())
    for file in sorted(package.glob("*-data.sql.gz")):
        print(f"Importing {file.name}", flush=True)
        with gzip.open(file, "rb") as stream:
            subprocess.run(cmd + [database], input=stream.read(), env=env, check=True)  # noqa: S603 -- private socket client and validated ten-plant schema
    preserved = []
    for name, kind in objects:
        if kind == "BASE TABLE" and name not in SIDECARS | {"wimp_release"}:
            wanted, actual = sql(f"CHECKSUM TABLE {PARENT}.{name}, {database}.{name} EXTENDED;").splitlines()
            if wanted.split("\t")[1] != actual.split("\t")[1]:
                raise ValueError(f"Clone checksum differs for {name}")
            preserved.append(name)
    print(
        json.dumps(dict(database=database, release_id=manifest["release_id"], preserved_tables=preserved)), flush=True
    )


if __name__ == "__main__":
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("action", choices=("clone", "install"))
    parser.add_argument("--mysql-root", type=Path, required=True)
    parser.add_argument("--database", required=True)
    parser.add_argument("--release", type=Path)
    args = parser.parse_args()
    stage(args.action, args.mysql_root.resolve(), args.database, args.release)
