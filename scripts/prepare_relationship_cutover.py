"""Bind additive SQL chunks and private assets to the inspected production parent."""

import argparse
import gzip
import json
import re
from pathlib import Path

from wimp.build import sha


def prepare(package, inspected, output):
    build = json.loads((package / "BUILD.json").read_text())
    old = json.loads(inspected.read_text())
    baseline = old["counts"]
    if old["release_id"] != build["parent_release"]:
        raise ValueError("Cutover parent release mismatch")
    if {"wimp_evolution_members", "wimp_evolution_groups"} & baseline.keys():
        raise ValueError("Evolution tables already present in parent")
    for name, digest in build["files"].items():
        if sha(package / name) != digest:
            raise ValueError(f"Package checksum mismatch for {name}")
    manifest = None
    counts = {**baseline, "wimp_evolution_members": 0, "wimp_evolution_groups": 0}
    chunks = {}
    for path in sorted((package / "database-delta").glob("*-data.sql.gz")):
        before = dict(counts)
        for statement in gzip.decompress(path.read_bytes()).decode().split(";\n"):
            if not statement.strip():
                continue
            if statement == "SET NAMES utf8mb4":
                continue
            match = re.match(
                r"^INSERT INTO (wimp_evolution_members|wimp_evolution_groups|wimp_release) VALUES ", statement
            )
            if not match:
                raise ValueError("Unexpected SQL in relationship delta")
            table = match[1]
            # SQL literals are null, numbers, or hex CONVERT expressions; top-level rows are ),(.
            text = statement[match.end() :]
            counts[table] += text.count("),(") + 1
            if table == "wimp_release":
                fields = re.findall(r"CONVERT\(0x([0-9a-fA-F]+) USING utf8mb4\)", text)
                if len(fields) != 2:
                    raise ValueError("Expected a release ID and a manifest")
                manifest = json.loads(bytes.fromhex(fields[1]))
        chunks[path.name] = dict(sha256=sha(path), before=before, after=dict(counts))
    if not manifest or manifest["release_id"] != build["release_id"]:
        raise ValueError("Cutover release mismatch")
    for name, digest in old["manifest"]["files"].items():
        if manifest["files"][name] != digest:
            raise ValueError(f"Parent file checksum changed for {name}")
    if counts["wimp_evolution_members"] != 111776 or counts["wimp_evolution_groups"] != 39402:
        raise ValueError("Unexpected evolution table row counts")
    assets = {
        name.removeprefix("wimp-private/"): digest
        for name, digest in build["files"].items()
        if name.startswith("wimp-private/homology-")
    }
    schema = [line + ";" for line in (package / "database-delta/schema.sql").read_text().split(";") if line.strip()]
    plan = dict(
        from_release=old["release_id"],
        to_release=build["release_id"],
        run_id=manifest["relationship_contract"]["run_id"],
        baseline_counts=baseline,
        target_counts=counts,
        schema=schema,
        chunks=chunks,
        assets=assets,
        parent_manifest=old["manifest"],
        local_capacity=build["capacity_verification"],
    )
    output.write_text(json.dumps(plan, indent=2) + "\n")
    return plan


if __name__ == "__main__":
    p = argparse.ArgumentParser(description=__doc__)
    for name in ["package", "inspected", "output"]:
        p.add_argument("--" + name, type=Path, required=True)
    a = p.parse_args()
    r = prepare(a.package.resolve(), a.inspected.resolve(), a.output.resolve())
    print(r["from_release"], "->", r["to_release"], len(r["chunks"]))
