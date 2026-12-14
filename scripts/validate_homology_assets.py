"""Audit every public family against the immutable inference index and protein inputs."""

import argparse
import gzip
import hashlib
import json
import sqlite3
import zlib
from collections import Counter
from pathlib import Path


def check(source, assets, output):
    release = json.loads((source / "release.json").read_text())
    with (source / "evolution.sqlite").open("rb") as stream:
        if not (hashlib.file_digest(stream, "sha256").hexdigest() == release["index_sha256"]):
            raise ValueError("Validation failed: hashlib.file_digest(stream, 'sha256').hexdigest() == release['index_sha256']")
    cohort = json.loads((assets / "cohort.json").read_text())
    source_cohort = json.loads((source / "cohort.json").read_text())
    if not (cohort["run_id"] == release["run_id"] and cohort["index_sha256"] == release["index_sha256"]):
        raise ValueError("Validation failed: cohort['run_id'] == release['run_id'] and cohort['index_sha256'] == release['index_sha256']")
    if not ({
        (r["species"], r["genes"], r["reference_id"], r["input_sha256"]) for r in cohort["plants"]
    } == {
        (r["species"], r["genes"], r["reference_id"], r["sha256"]) for r in source_cohort
    }):
        raise ValueError('Packed cohort differs from the frozen inputs')
    db = sqlite3.connect(f"file:{source / 'evolution.sqlite'}?mode=ro", uri=True)
    db.row_factory = sqlite3.Row
    expected = {r[0] for r in db.execute("select distinct group_id from genes where species in ('Zm','Sb','Sv')")}
    actual = {p.name for p in (assets / "families").glob("*/*")}
    if not (expected == actual):
        raise ValueError('Family inventory does not reconcile')
    stats = Counter()
    errors = []
    pending = []
    for group in sorted(expected):
        directory = assets / "families" / group[:5] / group
        try:
            meta = json.load(gzip.open(directory / "meta.json.gz", "rt"))
            genes = [json.loads(line) for line in gzip.open(directory / "genes.jsonl.gz", "rt")]
            originals = {
                (r["species"], r["gene"]): r for r in db.execute("select * from genes where group_id=?", (group,))
            }
            if not (set(originals) == {(r["species"], r["gene"]) for r in genes}):
                raise ValueError("Validation failed: set(originals) == {(r['species'], r['gene']) for r in genes}")
            if not (meta["run_id"] == release["run_id"] and meta["group_id"] == group and meta["genes"] == len(genes)):
                raise ValueError("Validation failed: meta['run_id'] == release['run_id'] and meta['group_id'] == group and (meta['genes'] == len(genes))")
            if not (all(
                r["sequence"] == originals[(r["species"], r["gene"])]["sequence"]
                and hashlib.sha256(r["sequence"].encode()).hexdigest() == r["sequence_sha256"]
                for r in genes
            )):
                raise ValueError("Validation failed: all((r['sequence'] == originals[r['species'], r['gene']]['sequence'] and hashlib.sha256(r['sequence'].encode()).hexdigest() == r['sequence_sha256'] for r in genes))")
            for name in ["pairs", "duplications"]:
                rows = [json.loads(line) for line in gzip.open(directory / (name + ".jsonl.gz"), "rt")]
                wanted = [dict(r) for r in db.execute("select * from " + name + " where group_id=?", (group,))]  # noqa: S608 -- fixed frame table list and bound group argument
                if not (rows == wanted):
                    raise ValueError(name + ' source differs')
            native = db.execute("select tree_json from trees where group_id=?", (group,)).fetchone()
            if not (meta["tree"] == (json.loads(native[0]) if native else None)):
                raise ValueError("Validation failed: meta['tree'] == (json.loads(native[0]) if native else None)")
            if meta["tree"]:

                def leaves(node):
                    return set().union(*(leaves(c) for c in node["children"])) if node["children"] else {node["label"]}

                if not (leaves(meta["tree"]) == {r["species"] + "_" + r["gene"] for r in genes}):
                    raise ValueError('Tree leaves do not reconcile')
                stats["native_trees"] += 1
            if meta["alignment_state"] == "available":
                if not (all(isinstance(r["aligned"], str) for r in genes)):
                    raise ValueError("Validation failed: all((isinstance(r['aligned'], str) for r in genes))")
                if not (len({len(r["aligned"]) for r in genes}) == 1):
                    raise ValueError("Validation failed: len({len(r['aligned']) for r in genes}) == 1")
                if not (all(r["aligned"].replace("-", "") == r["sequence"] for r in genes)):
                    raise ValueError('Original residue lost')
                patterns = {}
                for r in genes:
                    patterns.setdefault(r["sequence_sha256"], set()).add(r["aligned"])
                if not (all(len(p) == 1 for p in patterns.values())):
                    raise ValueError('Identical proteins have inconsistent alignment positions')
                stats["aligned_genes"] += len(genes)
                stats["aligned_families"] += 1
            elif meta["alignment_state"] == "singleton":
                if not (len(genes) == 1):
                    raise ValueError('Validation failed: len(genes) == 1')
                stats["singletons"] += 1
            else:
                pending.append(group)
            stats["families"] += 1
            stats["genes"] += len(genes)
        except (OSError, ValueError, RuntimeError, KeyError, EOFError, TypeError, zlib.error, sqlite3.Error) as error:
            errors.append({"group": group, "error": repr(error)})
        if (len(errors) + stats["families"]) % 5000 == 0:
            print(dict(stats), len(errors), len(pending), flush=True)
    receipt = dict(
        stats,
        run_id=release["run_id"],
        index_sha256=release["index_sha256"],
        errors=errors,
        pending=pending,
        passed=not errors and not pending,
    )
    output.write_text(json.dumps(receipt, indent=2) + "\n")
    print(dict(stats), len(errors), len(pending), flush=True)
    return receipt


if __name__ == "__main__":
    p = argparse.ArgumentParser(description=__doc__)
    for name in ["source", "assets", "output"]:
        p.add_argument("--" + name, type=Path, required=True)
    a = p.parse_args()
    r = check(a.source.resolve(), a.assets.resolve(), a.output.resolve())
    raise SystemExit(0 if r["passed"] else 1)
