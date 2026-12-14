"""Export the exact alias changes and served contributor identities for a pair of releases."""

import argparse
import csv
import gzip
import io
import json
from collections import Counter
from pathlib import Path

import duckdb

from capture_scientific_baseline import SENTINEL_QUERIES
from wimp.release_inventory import digest
from wimp.service import Store


def compare_aliases(before, after, destination):
    columns = "alias, gene_id, method"
    # EXCEPT ALL preserves duplicates across release files. Materialize only the delta in Python batches.
    delta = f"SELECT {columns} FROM read_parquet(?) EXCEPT ALL SELECT {columns} FROM read_parquet(?)"  # noqa: S608 -- fixed columns, bound paths
    counts = {}
    with (duckdb.connect() as db, destination.open("wb") as raw,
          gzip.GzipFile(filename="", mode="wb", fileobj=raw, mtime=0) as compressed,
          io.TextIOWrapper(compressed, encoding="utf-8", newline="") as fh):
        writer = csv.writer(fh)
        writer.writerow(["change", "alias", "gene_id", "method"])
        for change, left, right in (("removed", before, after), ("added", after, before)):
            cur = db.execute(f"SELECT * FROM ({delta}) ORDER BY ALL", [str(left), str(right)])  # noqa: S608 -- fixed query, bound paths
            counts[change] = Counter()
            while batch := cur.fetchmany(4096):
                writer.writerows((change, *row) for row in batch)
                counts[change].update(row[2] for row in batch)
    return counts


def query_snapshot(store, query, datasets):
    result = store.evidence([query], ["Sb", "Sv", "Zm"], datasets, None, related=False)["results"][0]
    summary = result["summary"]
    contributing = sorted(
        (p["observation_id"], p["dataset_id"], sorted(p["gene_ids"]))
        for p in result["points"] if p.get("contributes_to_summary")
    )
    if sorted(summary["observation_ids"]) != [oid for oid, _, _ in contributing]:
        raise ValueError(f"Returned summary and contributor flags differ for {query}")
    return {
        "status": result["status"], "seed_genes": sorted(result.get("seed_genes", [])),
        "ambiguity_candidates": sorted({r["gene_id"] for r in result.get("candidates", [])}),
        "mean": summary["mean"], "se": summary["se"], "n": summary["n"], "contributors": contributing,
    }


def compare(before, after, output, queries):
    if before.resolve() == after.resolve():
        raise ValueError("Supply distinct before and after release directories")
    aliases = []
    manifests = []
    for root in (before, after):
        manifest_file = root / "manifest.json"
        manifest = json.loads(manifest_file.read_text())
        table = root / "aliases.parquet"
        if digest(table) != manifest["files"]["aliases.parquet"]:
            raise ValueError(f"Alias checksum differs from the manifest of {root.name}")
        aliases.append(table)
        manifests.append({"release_id": manifest["release_id"], "manifest_sha256": digest(manifest_file)})
    output.mkdir(parents=True, exist_ok=False)
    changes = compare_aliases(*aliases, output / "alias-changes.csv.gz")
    original = Store(before, pooled=True)
    try:
        candidate = Store(after, pooled=True)
        try:
            common = sorted(set(original.default_datasets) & set(candidate.default_datasets))
            results = []
            for query in dict.fromkeys(queries):
                for mode in ("served_defaults", "common_defaults"):
                    left = original.default_datasets if mode == "served_defaults" else common
                    right = candidate.default_datasets if mode == "served_defaults" else common
                    old = query_snapshot(original, query, left)
                    new = query_snapshot(candidate, query, right)
                    results.append(dict(query=query, mode=mode, changed=old != new, before=old, after=new))
            defaults = {"before": original.default_datasets, "after": candidate.default_datasets, "common": common}
        finally:
            candidate.close()
    finally:
        original.close()
    report = dict(before=manifests[0], after=manifests[1], aliases_by_change_and_method=changes,
                  alias_ledger_sha256=digest(output / "alias-changes.csv.gz"), datasets=defaults, queries=results)
    (output / "comparison.json").write_text(json.dumps(report, indent=2, allow_nan=False) + "\n")
    return report


if __name__ == "__main__":
    parser = argparse.ArgumentParser(description=__doc__)
    for name in ("before", "after", "output"):
        parser.add_argument("--" + name, type=Path, required=True)
    parser.add_argument("--query", action="append", default=[], help="Additional identifier to compare (repeatable)")
    args = parser.parse_args()
    compare(args.before, args.after, args.output, [*SENTINEL_QUERIES, *args.query])
