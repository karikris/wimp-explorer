"""Package the expression projection and fingerprint shared OrthoFinder tables for a hosted release."""
import argparse
import base64
import gzip
import hashlib
import json
from pathlib import Path
import re
import struct
import subprocess

from wimp.expression_contract import ARCHIVED_DATASETS

# The first fields form the primary key. Explicit ordering is shared with the release verifier.
TABLES = {
    "datasets": ("dataset_id,payload", "dataset_id"),
    "observation_blocks": ("block_id,record_count,payload", "block_id"),
    "evidence_observations": ("observation_id,dataset_id,species,block_id,record_index", "observation_id"),
    "evidence_links": ("gene_id,observation_id,method", "gene_id,observation_id,method"),
    "reachable": ("gene_id,locations", "gene_id"),
    "translation": ("feature_id,payload", "feature_id"),
    "aliases": ("search_key,gene_id,method,alias", "search_key,gene_id,method"),
    "evolution_groups": ("group_id,payload", "group_id"),
    "evolution_members": ("gene_id,group_id", "BINARY gene_id,group_id"),
    "family_frames": ("family,meta,genes,pairs,duplications", "family"),
    "genes": ("gene_id,species,payload", "gene_id"),
    "gene_search": ("gene_id,species,description,names_json,id_key,description_key,names_key", "gene_id"),
}
EXPRESSION = ("datasets", "observation_blocks", "evidence_observations", "evidence_links", "reachable", "translation")


def table_receipt(mysql, database, table, output=None, where=""):
    columns, order = TABLES[table]
    expr = ",".join(f"IFNULL(HEX(CAST({c} AS BINARY)),'-')" for c in columns.split(","))
    sql = f"SELECT {expr} FROM wimp_{table}{where} ORDER BY {order}"  # noqa: S608 -- TABLES projection and fixed release filters
    digest = hashlib.sha256()
    count = size = 0
    lines, chunks = [], []

    def flush():
        raw = gzip.compress(b"\n".join(lines) + b"\n", compresslevel=6, mtime=0)
        name = f"{table}-{len(chunks):04d}.gz"
        (output / name).write_bytes(raw)
        chunks.append(dict(file=name, rows=len(lines), sha256=hashlib.sha256(raw).hexdigest()))
        lines.clear()

    with subprocess.Popen([mysql, "--quick", database, "-e", sql], stdout=subprocess.PIPE) as proc:  # noqa: S603 -- operator-selected local client with validated preparation schemas
        for record in proc.stdout:
            fields = []
            for field in record.rstrip(b"\n").split(b"\t"):
                value = None if field == b"-" else bytes.fromhex(field.decode("ascii"))
                digest.update(struct.pack(">I", 0xffffffff if value is None else len(value)))
                if value is not None:
                    digest.update(value)
                if output:
                    fields.append(b"-" if value is None else base64.b64encode(value))
            count += 1
            if output:
                row = b"\t".join(fields)
                if lines and (size + len(row) > 2_000_000 or len(lines) >= 12000):
                    flush()
                    size = 0
                lines.append(row)
                size += len(row) + 1
        if proc.wait():
            raise RuntimeError(f"Local MySQL read failed for {table}")
    if lines:
        flush()
    return dict(rows=count, sha256=digest.hexdigest(), chunks=chunks)


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--mysql", type=Path, required=True, help="Local batch-mode mysql client wrapper")
    parser.add_argument("--database", required=True)
    parser.add_argument("--parent-database", required=True)
    parser.add_argument("--output", type=Path, required=True)
    args = parser.parse_args()
    if not all(re.fullmatch(r"wimp_prep_[a-z0-9_]+", name) for name in (args.database, args.parent_database)):
        parser.error("Expected local preparation schemas")
    args.output.mkdir(parents=True, exist_ok=False)
    rollback = args.output / "parent"
    rollback.mkdir()
    mysql = str(args.mysql.resolve())
    manifest = subprocess.check_output([mysql, args.database, "-e", "SELECT manifest FROM wimp_release"]).strip()  # noqa: S603 -- operator-selected local client with validated preparation schemas
    (args.output / "manifest.json").write_bytes(manifest)
    parent_id = subprocess.check_output([mysql, args.parent_database, "-e", "SELECT release_id FROM wimp_release"]).decode().strip()  # noqa: S603 -- operator-selected local client with validated preparation schemas
    plan = dict(release=json.loads(manifest)["release_id"], parent=parent_id, manifest_sha256=hashlib.sha256(manifest).hexdigest(),
                tables={}, previous={}, alias_delta={})
    for table in TABLES:
        plan["tables"][table] = table_receipt(mysql, args.database, table, args.output if table in EXPRESSION else None)
        if table in EXPRESSION or table == "aliases":
            keep = table in ("datasets", "observation_blocks", "reachable", "translation")
            plan["previous"][table] = table_receipt(mysql, args.parent_database, table, rollback if keep else None)
        print(table, plan["tables"][table]["rows"], flush=True)
    plan["alias_delta"] = table_receipt(mysql, args.database, "aliases", args.output,
                                       where=" WHERE method='namespaced_source_feature' AND LEFT(search_key,12)='tausta_p9cm:'")
    archived = ",".join(f"'{key}'" for key in sorted(ARCHIVED_DATASETS))
    retired = f" WHERE method='namespaced_source_feature' AND SUBSTRING_INDEX(search_key,':',1) IN ({archived})"
    plan["retired_aliases"] = table_receipt(mysql, args.parent_database, "aliases", where=retired)
    previous_count = plan["previous"]["aliases"]["rows"]
    if not (previous_count + plan["alias_delta"]["rows"] - plan["retired_aliases"]["rows"] == plan["tables"]["aliases"]["rows"]):
        raise ValueError("Validation failed: previous_count + plan['alias_delta']['rows'] - plan['retired_aliases']['rows'] == plan['tables']['aliases']['rows']")
    (args.output / "plan.json").write_text(json.dumps(plan, separators=(",", ":")))


if __name__ == "__main__":
    main()
