"""Build versioned private homolog assets and an explicit full-alignment repair queue."""

import argparse
import gzip
import hashlib
import json
import sqlite3
from pathlib import Path


def fasta(path):
    rows = {}
    key = None
    for line in path.open():
        if line.startswith(">"):
            key = line[1:].strip()
            rows[key] = ""
        else:
            rows[key] += line.strip()
    return rows


def build(source, output, native=None):
    m = json.loads((source / "release.json").read_text())
    if native is None:
        native = Path(json.loads((source / "native.json").read_text())["result"])
    with (source / "evolution.sqlite").open("rb") as stream:
        if not (hashlib.file_digest(stream, "sha256").hexdigest() == m["index_sha256"]):
            raise ValueError("Validation failed: hashlib.file_digest(stream, 'sha256').hexdigest() == m['index_sha256']")
    output.mkdir(parents=True, exist_ok=False)
    db = sqlite3.connect(f"file:{source / 'evolution.sqlite'}?mode=ro", uri=True)
    db.row_factory = sqlite3.Row
    groups = [r[0] for r in db.execute("select distinct group_id from genes where species in ('Zm','Sb','Sv')")]
    names = {r["species"]: r["name"] for r in json.loads((source / "plan.json").read_text())["plants"]}
    cohort = [
        dict(
            species=r["species"],
            name=names[r["species"]],
            genes=r["genes"],
            reference_id=r["reference_id"],
            input_sha256=r["sha256"],
        )
        for r in json.loads((source / "cohort.json").read_text())
    ]
    (output / "cohort.json").write_text(
        json.dumps(dict(run_id=m["run_id"], plants=cohort, index_sha256=m["index_sha256"]))
    )
    queued = []
    stats = {"families": 0, "genes": 0, "native_alignment_valid": 0, "raw_sequence_only": 0}
    for group in groups:
        genes = [
            dict(r)
            for r in db.execute(
                "select species,gene,sequence,sequence_sha256 from genes where group_id=? order by species,gene",
                (group,),
            )
        ]
        rows = {}
        path = native / "MultipleSequenceAlignments" / (group + ".fa")
        if path.exists():
            candidate = fasta(path)
            patterns = {}
            if (
                set(candidate) == {r["species"] + "_" + r["gene"] for r in genes}
                and len({len(v) for v in candidate.values()}) == 1
                and all(candidate[r["species"] + "_" + r["gene"]].replace("-", "") == r["sequence"] for r in genes)
            ):
                for r in genes:
                    patterns.setdefault(r["sequence_sha256"], set()).add(candidate[r["species"] + "_" + r["gene"]])
                if all(len(v) == 1 for v in patterns.values()):
                    rows = candidate
        directory = output / "families" / group[:5] / group
        directory.mkdir(parents=True)
        if not rows and len(genes) > 1:
            queued.append(dict(group=group, genes=len(genes), reason="missing_or_non_integral_native_alignment"))
        with gzip.open(directory / "genes.jsonl.gz", "wt") as f:
            for r in genes:
                key = r["species"] + "_" + r["gene"]
                r["aligned"] = rows.get(key)
                f.write(json.dumps(r, separators=(",", ":")) + "\n")
        with gzip.open(directory / "pairs.jsonl.gz", "wt") as f:
            for r in db.execute("select * from pairs where group_id=?", (group,)):
                f.write(json.dumps(dict(r), separators=(",", ":")) + "\n")
        with gzip.open(directory / "duplications.jsonl.gz", "wt") as f:
            for r in db.execute("select * from duplications where group_id=?", (group,)):
                f.write(json.dumps(dict(r), separators=(",", ":")) + "\n")
        tree = db.execute("select tree_json from trees where group_id=?", (group,)).fetchone()
        meta = dict(
            run_id=m["run_id"],
            group_id=group,
            genes=len(genes),
            alignment_state="available" if rows else "singleton" if len(genes) == 1 else "repair_pending",
            alignment_source="native_integrity_verified" if rows else None,
            tree=json.loads(tree[0]) if tree else None,
            support_semantics="Native OrthoFinder duplication support; not bootstrap support",
        )
        with gzip.open(directory / "meta.json.gz", "wt") as f:
            json.dump(meta, f, separators=(",", ":"))
        stats["families"] += 1
        stats["genes"] += len(genes)
        stats["native_alignment_valid"] += len(genes) if rows else 0
        stats["raw_sequence_only"] += len(genes) if not rows else 0
        if stats["families"] % 1000 == 0:
            print(stats, flush=True)
    (output / "repair-queue.json").write_text(json.dumps(queued))
    (output / "receipt.json").write_text(
        json.dumps(dict(stats, run_id=m["run_id"], repair_families=len(queued)), indent=2)
    )
    print(stats, len(queued))


if __name__ == "__main__":
    p = argparse.ArgumentParser()
    p.add_argument("--source", type=Path, required=True)
    p.add_argument("--output", type=Path, required=True)
    p.add_argument("--native", type=Path, help="Location of the retained native Results_cohort directory")
    a = p.parse_args()
    build(a.source.resolve(), a.output.resolve(), a.native.resolve() if a.native else None)
