"""Exhaustive native-index and PHP/Python classification parity, plus immutable evidence checks."""

import argparse
import gzip
import hashlib
import json
from pathlib import Path
import sqlite3
import subprocess

import pyarrow.parquet as pq
from wimp.relationships import classify
from wimp.build import sha, validate
from prepare_relationship_release import RETIRED_ROOT_TABLES, is_relationship_artifact


def check(release, base, evolution, php, output):
    validate(release)
    manifest = json.loads((release / "manifest.json").read_text())
    if any((release / name).exists() or name in manifest.get("files", {}) for name in RETIRED_ROOT_TABLES):
        raise ValueError("Publication output contains retired root-level relationship tables")
    previous = json.loads((base / "manifest.json").read_text())
    preserved = {name: digest for name, digest in previous["files"].items() if not is_relationship_artifact(name)}
    for name, digest in preserved.items():
        if sha(release / name) != digest:
            raise ValueError("Changed source artifact: " + name)
    db = sqlite3.connect((evolution / "evolution.sqlite").resolve().as_uri() + "?mode=ro", uri=True)
    expected = {}
    lines = []
    groups = 0
    genes = 0
    for batch in pq.ParquetFile(release / "evolution_groups.parquet").iter_batches(batch_size=100):
        for row in batch.to_pylist():
            p = json.loads(gzip.decompress(row["payload"]))
            group = p["group_id"].split(":", 1)[1]
            native_genes = {
                (s, g)
                for s, g in db.execute(
                    "select species,gene from genes where group_id=? and species in ('Zm','Sb','Sv')", (group,)
                )
            }
            if not ({(r["species"], r["gene_id"]) for r in p["genes"]} == native_genes):
                raise ValueError("Validation failed: {(r['species'], r['gene_id']) for r in p['genes']} == native_genes")
            native_orthos = {}
            native_paralogs = {}
            for s, t, left_json, right_json in db.execute(
                "select source,target,left_genes,right_genes from pairs where group_id=?", (group,)
            ):
                for a in json.loads(left_json):
                    if (s, a) not in native_genes:
                        continue
                    native_orthos.setdefault(a, set()).update(
                        g for g in json.loads(right_json) if (t, g) in native_genes
                    )
            for left_json, right_json in db.execute(
                "select left_genes,right_genes from duplications where group_id=?", (group,)
            ):

                def core(values, native_genes=native_genes):
                    return [g.split("_", 1)[1] for g in json.loads(values) if tuple(g.split("_", 1)) in native_genes]

                left, right = core(left_json), core(right_json)
                for a in left:
                    native_paralogs.setdefault(a, set()).update(right)
                for a in right:
                    native_paralogs.setdefault(a, set()).update(left)
            for g in p["genes"]:
                seed = g["gene_id"]
                actual = classify(p, seed)
                wanted = {
                    a: "query"
                    if a == seed
                    else "ortholog"
                    if a in native_orthos.get(seed, set())
                    else "paralog"
                    if a in native_paralogs.get(seed, set())
                    else "family_member_unresolved"
                    for _, a in native_genes
                }
                if not ({r["gene_id"]: r["relationship_type"] for r in actual} == wanted):
                    raise ValueError(seed)
                signature = json.dumps(
                    [[r["gene_id"], r["relationship_type"]] for r in actual], separators=(",", ":")
                ).encode()
                expected[seed] = hashlib.sha256(signature).hexdigest()
                genes += 1
            lines.append(json.dumps(p, separators=(",", ":")))
            groups += 1
    code = "require 'hosting/shared/relationships.php';while(($line=fgets(STDIN))!==false){$p=json_decode($line,true);foreach($p['genes'] as $g){$rows=\\Wimp\\Shared\\classifyFamily($p,$g['gene_id']);$signature=array_map(fn($r)=>[$r['gene_id'],$r['relationship_type']],$rows);echo json_encode(['gene'=>$g['gene_id'],'hash'=>hash('sha256',json_encode($signature))]).\"\\n\";}}"
    result = subprocess.run(  # noqa: S603 -- repository validation helper with separate arguments
        [str(php), "-r", code],
        input=("\n".join(lines) + "\n").encode(),
        stdout=subprocess.PIPE,
        stderr=subprocess.PIPE,
        check=True,
    )
    got = {r["gene"]: r["hash"] for r in map(json.loads, result.stdout.splitlines())}
    if not (got == expected):
        raise ValueError('Validation failed: got == expected')
    db.close()
    report = dict(
        passed=True,
        genes=genes,
        families=groups,
        native_index_parity=True,
        php_python_parity=True,
        preserved_source_artifacts=len(preserved),
        release_id=manifest["release_id"],
        manifest_sha256=sha(release / "manifest.json"),
    )
    output.write_text(json.dumps(report, indent=2))
    print(json.dumps(report))


if __name__ == "__main__":
    p = argparse.ArgumentParser(description=__doc__)
    for name in ["release", "base", "evolution", "php", "output"]:
        p.add_argument("--" + name, type=Path, required=True)
    a = p.parse_args()
    check(a.release, a.base, a.evolution, a.php, a.output)
