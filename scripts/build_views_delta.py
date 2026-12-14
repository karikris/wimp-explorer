"""Add source-verified plot/search sidecars without rewriting production evidence."""

import argparse
import gzip
import json
from pathlib import Path

from package_shared import literal
from wimp.build import connect, sha
from wimp.identifiers import normalized, validate


def build(source, target, output):
    validate(source)
    validate(target)
    before = json.loads((source / "manifest.json").read_text())
    after = json.loads((target / "manifest.json").read_text())
    if not (after["parent_release"] == before["release_id"]):
        raise ValueError("Validation failed: after['parent_release'] == before['release_id']")
    # Every original artifact is identical. Only the manifest and TE sidecar are new.
    for name, digest in before["files"].items():
        if not (sha(target / name) == digest):
            raise ValueError(name)
    con = connect(target)
    rows = con.execute("""SELECT g.gene_id,g.species,coalesce(g.description,''),
      coalesce(list(DISTINCT a.alias ORDER BY a.alias) FILTER(WHERE a.method='curated_symbol'),[])
      FROM genes g LEFT JOIN aliases a USING(gene_id) GROUP BY ALL ORDER BY g.gene_id""").fetchall()

    search = [
        (
            gid,
            species,
            desc,
            json.dumps(names, ensure_ascii=False),
            normalized(gid),
            normalized(desc),
            "|" + "|".join(normalized(n) for n in names) + "|" if names else "",
        )
        for gid, species, desc, names in rows
    ]
    import pyarrow.parquet as pq

    translations = pq.read_table(target / "translation_effects.parquet").to_pylist()
    if not (len(translations) == 9476):
        raise ValueError('Validation failed: len(translations) == 9476')
    statements = []
    for table, values in [
        ("wimp_gene_search", search),
        (
            "wimp_translation",
            [
                (r["feature_id"], gzip.compress(json.dumps(r, ensure_ascii=False).encode(), mtime=0))
                for r in translations
            ],
        ),
    ]:
        for offset in range(0, len(values), 250):
            statements.append(
                "INSERT INTO "  # noqa: S608 -- offline dump encodes values with literal()
                + table
                + (" (gene_id,species,description,names_json,id_key,description_key,names_key)" if table == "wimp_gene_search" else "")
                + " VALUES "
                + ",".join("(" + ",".join(literal(v) for v in row) + ")" for row in values[offset : offset + 250])
                + ";"
            )
    statements.append(
        "INSERT INTO wimp_release VALUES (" + literal(after["release_id"]) + "," + literal(json.dumps(after)) + ");"  # noqa: S608 -- offline dump encodes values with literal()
    )
    output.mkdir(parents=True, exist_ok=False)
    (output / "sidecars.sql.gz").write_bytes(gzip.compress(("\n".join(statements) + "\n").encode(), mtime=0))
    evidence = dict(
        from_release=before["release_id"],
        to_release=after["release_id"],
        datasets=after["dataset_count"],
        observations=after["observation_count"],
        genes=after["gene_count"],
        preserved_artifacts=len(before["files"]),
        search_rows=len(search),
        translation_rows=len(translations),
        translation_validation=after["translation_validation"],
        statements_sha256=sha(output / "sidecars.sql.gz"),
    )
    (output / "SOURCE.json").write_text(json.dumps(evidence, indent=2) + "\n")
    (output / "plan.json").write_text(
        json.dumps(
            dict(
                from_release=before["release_id"],
                to_release=after["release_id"],
                statements=statements,
                search_rows=len(search),
                translation_rows=len(translations),
            ),
            separators=(",", ":"),
        )
    )
    (output / "plan.json").chmod(0o600)
    con.close()
    return evidence


if __name__ == "__main__":
    p = argparse.ArgumentParser(description=__doc__)
    for flag in ["source", "target", "output"]:
        p.add_argument("--" + flag, type=Path, required=True)
    a = p.parse_args()
    print(json.dumps(build(a.source.resolve(), a.target.resolve(), a.output), indent=2))
