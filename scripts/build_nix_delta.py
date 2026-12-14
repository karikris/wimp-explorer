"""Build a bounded append-only MySQL update, retaining baseline observation blocks."""

import argparse
import gzip
import importlib.util
import json
from pathlib import Path

from wimp.build import connect, sha, validate
from wimp.identifiers import ALIAS_KEY_SQL

spec = importlib.util.spec_from_file_location("packager", Path("scripts/package_shared.py"))
packager = importlib.util.module_from_spec(spec)
spec.loader.exec_module(packager)
literal = packager.literal
TABLES = [
    "wimp_release",
    "wimp_datasets",
    "wimp_genes",
    "wimp_aliases",
    "wimp_observation_blocks",
    "wimp_observations",
    "wimp_links",
    "wimp_memberships",
    "wimp_relations",
]


def build(base, release, inspection, output):
    validate(base)
    validate(release)
    host = json.loads(inspection.read_text())
    baseline = host["counts"]
    if not (host["release_id"] == base.name and set(baseline) == set(TABLES)):
        raise ValueError("Validation failed: host['release_id'] == base.name and set(baseline) == set(TABLES)")
    if not (baseline["wimp_observations"] == 469995 and baseline["wimp_datasets"] == 19):
        raise ValueError("Validation failed: baseline['wimp_observations'] == 469995 and baseline['wimp_datasets'] == 19")
    if output.exists():
        raise ValueError("Choose a new delta plan")
    changes = []

    def insert(table, columns, rows, replace=False):
        for offset in range(0, len(rows), 250):
            batch = rows[offset : offset + 250]
            values = ",".join("(" + ",".join(literal(v) for v in row) + ")" for row in batch)
            changes.append(
                ("REPLACE" if replace else "INSERT")  # noqa: S608 -- offline patch uses fixed tables, integer block IDs and hex-encoded literals
                + " INTO "
                + table
                + " ("
                + ",".join(columns)
                + ") VALUES "
                + values
                + ";"
            )

    with connect(base) as old, connect(release) as db:
        # Exact native keys, not approximate homologs; no old gene/alias/link is removed.
        for table, columns, sql in [
            (
                "wimp_genes",
                ["gene_id", "species", "payload"],
                "select gene_id,species,to_json(g) from genes g where gene_id not in(select unnest(?)) order by gene_id",
            ),
            (
                "wimp_aliases",
                ["search_key", "gene_id", "method", "alias"],
                f"select {ALIAS_KEY_SQL} search_key,gene_id,method,min(alias) from aliases where gene_id not in(select unnest(?)) group by all order by search_key,gene_id,method",  # noqa: S608 -- constant alias-key SQL expression, no user input
            ),
        ]:
            ids = [r[0] for r in old.execute("select gene_id from genes").fetchall()]
            rows = db.execute(sql, [ids]).fetchall()
            if table == "wimp_genes":
                rows = [(g, s, gzip.compress(p.encode(), mtime=0)) for g, s, p in rows]
                added_genes = [r[0] for r in rows]
            insert(table, columns, rows)
        rows = db.execute(
            "select observation_id,dataset_id,species,to_json(o) from observations o where dataset_id='nix2026_cl' order by observation_id"
        ).fetchall()
        block = baseline["wimp_observation_blocks"]
        block_ids = []
        for offset in range(0, len(rows), 250):
            batch = rows[offset : offset + 250]
            block += 1
            block_ids.append(block)
            insert(
                "wimp_observation_blocks",
                ["block_id", "record_count", "payload"],
                [(block, len(batch), gzip.compress(("[" + ",".join(r[3] for r in batch) + "]").encode(), mtime=0))],
            )
            insert(
                "wimp_observations",
                ["observation_id", "dataset_id", "species", "block_id", "record_index"],
                [(r[0], r[1], r[2], block, i) for i, r in enumerate(batch)],
            )
        insert(
            "wimp_links",
            ["gene_id", "observation_id", "method"],
            db.execute(
                "select distinct gene_id,observation_id,method from links where observation_id like 'nix2026_cl:%' order by gene_id,observation_id,method"
            ).fetchall(),
        )
        insert(
            "wimp_datasets",
            ["dataset_id", "payload"],
            [
                (i, gzip.compress(p.encode(), mtime=0))
                for i, p in db.execute("select dataset_id,to_json(d) from datasets d order by dataset_id").fetchall()
            ],
            True,
        )
        manifest = json.loads((release / "manifest.json").read_text())
        insert("wimp_release", ["release_id", "manifest"], [(release.name, json.dumps(manifest))])
        target = dict(baseline)
        target.update(
            wimp_datasets=20,
            wimp_genes=manifest["gene_count"],
            wimp_observations=473322,
            wimp_observation_blocks=block,
            wimp_release=baseline["wimp_release"] + 1,
        )
        for table, sql in [
            (
                "wimp_aliases",
                f"select count(*) from (select {ALIAS_KEY_SQL},gene_id,method from aliases group by all)",  # noqa: S608 -- constant alias-key SQL expression, no user input
            ),
            ("wimp_links", "select count(*) from(select distinct * from links)"),
        ]:
            target[table] = db.execute(sql).fetchone()[0]
    rollback = [
        "DELETE FROM wimp_links WHERE observation_id LIKE 'nix2026_cl:%'",
        "DELETE FROM wimp_observations WHERE dataset_id='nix2026_cl'",
        "DELETE FROM wimp_observation_blocks WHERE block_id IN (" + ",".join(map(str, block_ids)) + ")",  # noqa: S608 -- offline patch uses fixed tables, integer block IDs and hex-encoded literals
        "DELETE FROM wimp_aliases WHERE gene_id IN (" + ",".join(map(literal, added_genes)) + ")",  # noqa: S608 -- offline patch uses fixed tables, integer block IDs and hex-encoded literals
        "DELETE FROM wimp_genes WHERE gene_id IN (" + ",".join(map(literal, added_genes)) + ")",  # noqa: S608 -- offline patch uses fixed tables, integer block IDs and hex-encoded literals
        "DELETE FROM wimp_datasets WHERE dataset_id='nix2026_cl'",
        "DELETE FROM wimp_release WHERE release_id=" + literal(release.name),  # noqa: S608 -- offline patch uses fixed tables, integer block IDs and hex-encoded literals
    ]
    plan = dict(
        from_release=base.name,
        to_release=release.name,
        baseline_counts=baseline,
        target_counts=target,
        baseline_manifest_sha256=sha(base / "manifest.json"),
        target_manifest_sha256=sha(release / "manifest.json"),
        added_block_ids=block_ids,
        statements=changes,
        rollback_statements=rollback,
    )
    output.write_text(json.dumps(plan, separators=(",", ":")) + "\n")
    return dict(bytes=output.stat().st_size, statements=len(changes), target_counts=target, sha256=sha(output))


if __name__ == "__main__":
    p = argparse.ArgumentParser(description=__doc__)
    for n in ["base", "release", "inspection", "output"]:
        p.add_argument("--" + n, type=Path, required=True)
    a = p.parse_args()
    print(json.dumps(build(a.base.resolve(), a.release.resolve(), a.inspection, a.output), indent=2))
