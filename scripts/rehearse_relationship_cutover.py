"""Rehearse the exact hosted import helper, including idempotent chunks and runtime rollback."""

import argparse
import json
import os
import shutil
import subprocess
from pathlib import Path

from wimp.build import sha
from wimp.staging import mysql_identifier, write_local_config


def rehearse(package, plan_file, mysql_root, php, output, database):
    mysql_identifier(database, prefix="wimp_relationship_candidate_")
    plan = json.loads(plan_file.read_text())
    output.mkdir(parents=True, exist_ok=False)
    private = output / "runtime"
    shutil.copytree(package / "wimp-private", private)
    shutil.copytree(package / "database-delta", private / "relationship-import")
    shutil.copyfile(plan_file, private / "relationship-plan.json")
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

    def sql(statement):
        return subprocess.check_output(cmd, input=statement.encode(), env=env).decode()  # noqa: S603 -- isolated database and PHP qualification clients

    tables = sql("SHOW TABLES FROM wimp_production_views_v1;").split()
    for table in tables:
        mysql_identifier(table, prefix="wimp_")
        if table not in plan["baseline_counts"]:
            raise ValueError("Unexpected baseline table")
    sql("CREATE DATABASE " + database + " CHARACTER SET utf8mb4 COLLATE utf8mb4_bin;")
    for table in tables:
        sql(
            f"CREATE TABLE {database}.{table} LIKE wimp_production_views_v1.{table}; INSERT INTO {database}.{table} SELECT * FROM wimp_production_views_v1.{table};"  # noqa: S608 -- mysql_identifier validates schema and inherited tables
        )
    def configure(release):
        write_local_config(private / "config.php", mysql_root / "mysql.sock", database, release)

    configure(plan["from_release"])
    env.update(WIMP_RELATIONSHIP_PRIVATE=str(private), WIMP_RELATIONSHIP_PLAN_SHA256=sha(plan_file))
    helper = package / "operations/relationship_maintenance.php"
    records = []

    def op(action, **kwargs):
        process = subprocess.run(  # noqa: S603 -- isolated database and PHP qualification clients
            [str(php), str(helper)],
            capture_output=True,
            text=True,
            env=dict(env, WIMP_RELATIONSHIP_ACTION=action, **kwargs),
            check=False,
        )
        if process.returncode:
            raise RuntimeError(process.stdout + process.stderr)
        record = json.loads(process.stdout)
        records.append(record)
        return record

    before = op("inspect")
    op("backup")
    op("backup")
    op("prepare")
    for part in plan["chunks"]:
        first = op("import", WIMP_RELATIONSHIP_PART=part)
        again = op("import", WIMP_RELATIONSHIP_PART=part)
        if first["counts"] != again["counts"]:
            raise ValueError("Repeated import changed row counts")
    verified = op("verify")
    if verified["observation_blocks_sha256"] != before["observation_blocks_sha256"]:
        raise ValueError("Observation blocks changed after import")
    for asset in plan["assets"]:
        if not op("verify-assets", WIMP_RELATIONSHIP_ASSET=asset)["verified"]:
            raise ValueError("Asset verification failed")
    # Test a partial runtime switch then restore the entire saved configuration.
    configure(plan["to_release"])
    if op("verify")["counts"] != verified["counts"]:
        raise ValueError("Cutover row counts differ")
    configure(plan["from_release"])
    if op("inspect")["observation_blocks_sha256"] != before["observation_blocks_sha256"]:
        raise ValueError("Rollback observation digest differs")
    physical = [f.stat().st_blocks * 512 for f in (mysql_root / "data" / database).glob("*.ibd")]
    if not physical or sum(physical) > 400000000 or max(physical) > 200000000 or not verified["capacity_gate_passed"]:
        raise ValueError("Rehearsal exceeded capacity limits")
    receipt = dict(
        passed=True,
        release_id=plan["to_release"],
        plan_sha256=sha(plan_file),
        helper_sha256=sha(helper),
        original_observation_blocks_unchanged=True,
        idempotent_chunks=True,
        runtime_config_rollback=True,
        database_filesystem_allocated_bytes=sum(physical),
        largest_table_filesystem_allocated_bytes=max(physical),
        operations=records,
    )
    (output / "receipt.json").write_text(json.dumps(receipt, indent=2) + "\n")
    print("Passed exact cutover rehearsal", sum(physical), max(physical))
    return receipt


if __name__ == "__main__":
    p = argparse.ArgumentParser(description=__doc__)
    for name in ["package", "plan", "mysql-root", "php", "output"]:
        p.add_argument("--" + name, type=Path, required=True)
    p.add_argument("--database", default="wimp_relationship_candidate_cutover_v1")
    a = p.parse_args()
    rehearse(
        a.package.resolve(), a.plan.resolve(), a.mysql_root.resolve(), a.php.resolve(), a.output.resolve(), a.database
    )
