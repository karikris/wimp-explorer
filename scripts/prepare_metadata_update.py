"""Prepare a guarded, additive name/link update without reimporting observations."""

import argparse
import json
from pathlib import Path

from package_shared import literal
from wimp.build import connect, validate
from wimp.identifiers import ALIAS_KEY_SQL


def prepare(old, new, output):
    validate(old)
    validate(new)
    baseline = json.loads((old / "manifest.json").read_text())
    target = json.loads((new / "manifest.json").read_text())
    allowed = {"aliases.parquet", "links.parquet", "curation.parquet"}
    if baseline["release_id"] == target["release_id"] or target["staging"]:
        raise ValueError("Require distinct, completed releases")
    if {k: v for k, v in baseline["files"].items() if k not in allowed} != {
        k: v for k, v in target["files"].items() if k not in allowed
    }:
        raise ValueError("This metadata-only update cannot change measurements, genes or orthology")
    con = connect(new)
    statements, counts_before, counts_after = [], {}, {}
    queries = [
        ("wimp_aliases", "aliases", f"""SELECT {ALIAS_KEY_SQL} search_key,
            gene_id,method,min(alias) alias FROM {{source}} GROUP BY ALL"""),  # noqa: S608 -- constant alias-key SQL expression, no user input
        ("wimp_links", "links", "SELECT DISTINCT gene_id,observation_id,method FROM {source}"),
    ]
    try:
        for table, source, query in queries:
            before = set(con.execute(query.format(source="read_parquet(?)"), [str(old / (source + ".parquet"))]).fetchall())
            after = set(con.execute(query.format(source=source)).fetchall())
            if before - after:
                raise ValueError(f"{source} update is not additive")
            counts_before[table], counts_after[table] = len(before), len(after)
            additions = sorted(after - before)
            if additions:
                values = ",".join("(" + ",".join(literal(v) for v in row) + ")" for row in additions)
                statements.append(f"INSERT INTO {table} VALUES {values}")  # noqa: S608 -- fixed additive tables and encoded literals
        statements.append("INSERT INTO wimp_release VALUES (" + literal(target["release_id"]) + ","  # noqa: S608 -- fixed additive tables and encoded literals
                          + literal(json.dumps(target)) + ")")
    finally:
        con.close()
    plan = dict(from_release=baseline["release_id"], to_release=target["release_id"],
                baseline_counts=counts_before, target_counts=counts_after, statements=statements)
    output.parent.mkdir(parents=True, exist_ok=True)
    output.write_text(json.dumps(plan, indent=2))
    print(json.dumps({k: v for k, v in plan.items() if k != "statements"}, indent=2))


if __name__ == "__main__":
    p = argparse.ArgumentParser(description=__doc__)
    p.add_argument("--from-release", type=Path, required=True)
    p.add_argument("--to-release", type=Path, required=True)
    p.add_argument("--output", type=Path, required=True)
    a = p.parse_args()
    prepare(a.from_release.resolve(), a.to_release.resolve(), a.output)
