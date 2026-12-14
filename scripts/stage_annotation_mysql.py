"""Create an isolated local candidate database; share immutable expression tables through read-only views."""

import argparse
import json
import re
import sqlite3
import subprocess
from pathlib import Path

from package_shared import literal
from wimp.alias_index import build_alias_index
from wimp.staging import mysql_identifier
from wimp.annotation_catalogue import NAME_COLUMNS, SOURCES

SCHEMA = {
    "ann_gene": "gid INT PRIMARY KEY,gene_id VARCHAR(200) UNIQUE,species CHAR(2),component TEXT,description TEXT,swiss TEXT,annotation_source VARCHAR(100),names_json TEXT,review TINYINT",
    "ann_term": "tid INT PRIMARY KEY,term TEXT,skey TEXT,INDEX(skey(64))",
    "ann_link": "gid INT,tid INT,src TINYINT,kind TINYINT,PRIMARY KEY(gid,tid,src),INDEX(tid,kind,gid,src)",
    "ann_word": "word VARCHAR(250),tid INT,PRIMARY KEY(word,tid)",
    "ann_edge": "a VARCHAR(200),b VARCHAR(200),PRIMARY KEY(a,b)",
}

CATALOGUE_COLUMNS = [
    *SOURCES,
    "display_label",
    "display_label_source",
    "annotation_review_flags",
    "comparisons_evaluated",
]
V5_SCHEMA = {
    "wimp_maize_v5_models": "v5_gene_id VARCHAR(32) PRIMARY KEY,accepted_symbol TEXT,full_name TEXT,raw_symbols JSON,raw_names JSON,aliases JSON",
    "wimp_maize_v5_terms": "term_key VARCHAR(255),v5_gene_id VARCHAR(32),kind TINYINT,term VARCHAR(255),PRIMARY KEY(term_key,v5_gene_id,kind,term)",
    "wimp_maize_v4_v5": "v4_gene_id VARCHAR(32),v5_gene_id VARCHAR(32),pan_genes TINYINT,maizemine TINYINT,pan_forward SMALLINT,pan_reverse SMALLINT,mine_forward SMALLINT,mine_reverse SMALLINT,auto_lookup TINYINT,mapping_status VARCHAR(24),protein_exact TINYINT NULL,PRIMARY KEY(v4_gene_id,v5_gene_id),INDEX(v5_gene_id,v4_gene_id)",
}


def stage(client, source, target, release, directory, candidate, alias_index=None):
    mysql_identifier(source)
    mysql_identifier(target)
    if source == target:
        raise ValueError("Use a new candidate database")

    if not re.fullmatch(r"[a-zA-Z0-9_-]{1,100}", release):
        raise ValueError("Invalid release identifier")

    if "/" in str(client):
        client = str(Path(client).resolve())

    def sql(query, db=None, cwd=None):
        return subprocess.check_output([client, "--local-infile=1", *([db] if db else []), "-e", query], text=True, cwd=cwd)  # noqa: S603 -- local staging database client and validated target schema

    manifest = json.loads((candidate / "manifest.json").read_text())
    if manifest["release_id"] != release or not manifest.get("annotation_index"):
        raise ValueError("Candidate manifest does not identify the annotation release")
    inherited = sql("SHOW TABLES", source).split()
    for table in inherited:
        mysql_identifier(table)
    sql(f"CREATE DATABASE {target} CHARACTER SET utf8mb4 COLLATE utf8mb4_bin")
    db = sqlite3.connect(directory / "annotations.sqlite")
    v2 = manifest["annotation_index"] >= 2
    tables = SCHEMA | (V5_SCHEMA if v2 else {})
    columns = CATALOGUE_COLUMNS
    if manifest["annotation_index"] >= 3:
        tables["ann_link"] += ",field TINYINT NOT NULL"
        columns = [*columns, *NAME_COLUMNS]
    if v2:
        tables["ann_values"] = "gene_id VARCHAR(200) PRIMARY KEY," + ",".join(k + " TEXT NULL" for k in columns)
    for table, definition in tables.items():
        compression = " KEY_BLOCK_SIZE=4" if table == "ann_term" else ""
        sql(f"CREATE TABLE {table} ({definition}) ENGINE=InnoDB ROW_FORMAT=COMPRESSED{compression}", target)
        file = directory / (table + ".bulk")
        with file.open("w") as f:
            for r in db.execute("SELECT * FROM " + table):  # noqa: S608 -- validated schema names, catalogue columns and encoded metadata
                f.write(
                    "\t".join(
                        r"\N"
                        if v is None
                        else str(v).replace("\\", "\\\\").replace("\t", "\\t").replace("\n", "\\n").replace("\r", "\\r")
                        for v in r
                    )
                    + "\n"
                )
        sql(f"LOAD DATA LOCAL INFILE '{file.name}' INTO TABLE {table} CHARACTER SET utf8mb4", target, cwd=directory)
        expected = db.execute("SELECT COUNT(*) FROM " + table).fetchone()[0]  # noqa: S608 -- validated schema names, catalogue columns and encoded metadata
        if int(sql("SELECT COUNT(*) FROM " + table, target)) != expected:  # noqa: S608 -- validated schema names, catalogue columns and encoded metadata
            raise ValueError(table)
        file.unlink()
    for table in inherited:
        if table == "wimp_release" or v2 and table == "wimp_gene_search":
            continue
        sql(f"CREATE VIEW {table} AS SELECT * FROM {source}.{table}", target)  # noqa: S608 -- validated schema names, catalogue columns and encoded metadata
    if v2:
        sql(f"CREATE TABLE wimp_gene_search LIKE {source}.wimp_gene_search", target)
        types = {
            "annotation_review_flags": "JSON",
            "comparisons_evaluated": "JSON",
            "display_label_source": "VARCHAR(64)",
        }
        sql(
            "ALTER TABLE wimp_gene_search "
            + ",".join(f"ADD {k} {types.get(k, 'TEXT')} NULL" for k in columns)
            + ",ADD INDEX annotation_source_idx(display_label_source,gene_id)",
            target,
        )
        sql(
            f"""INSERT INTO wimp_gene_search (gene_id,species,description,names_json,id_key,description_key,names_key,{",".join(columns)}) SELECT g.gene_id,g.species,COALESCE(a.display_label,g.gene_id),g.names_json,
            g.id_key,LOWER(COALESCE(a.display_label,g.gene_id)),g.names_key,{",".join("a." + k for k in columns)}
            FROM {source}.wimp_gene_search g JOIN ann_values a USING(gene_id)""",  # noqa: S608 -- validated schema names, catalogue columns and encoded metadata
            target,
        )
        if sql("SHOW COLUMNS FROM wimp_gene_search LIKE 'compartment'", target):
            sql(f"UPDATE wimp_gene_search g JOIN {source}.wimp_gene_search p USING(gene_id) SET g.compartment=p.compartment", target)  # noqa: S608 -- validated schema names, catalogue columns and encoded metadata
        if int(sql("SELECT COUNT(*) FROM wimp_gene_search", target)) != 118932:
            raise ValueError("Candidate catalogue does not cover the parent")
        sql("DROP TABLE ann_values", target)
        del tables["ann_values"]
        tables["wimp_gene_search"] = ""
    alias_rows = [(row,) for row in sql("SELECT DISTINCT alias FROM wimp_aliases ORDER BY CHAR_LENGTH(alias), alias", target).splitlines() if row]
    alias_sha = build_alias_index(alias_rows, release, alias_index or (directory / "alias-index.pack"), overwrite=True)
    sql(f"CREATE TABLE wimp_release LIKE {source}.wimp_release", target)
    sql(
        f"""INSERT INTO wimp_release SELECT {literal(release)},JSON_SET(manifest,'$.release_id',{literal(release)},
      '$.homology_assets_release',coalesce(json_unquote(json_extract(manifest,'$.homology_assets_release')),release_id),
      '$.annotation_index',1,'$.alias_index',1,'$.alias_index_sha256',{literal(alias_sha)}) FROM {source}.wimp_release""",  # noqa: S608 -- validated schema names, catalogue columns and encoded metadata
        target,
    )
    fields = json.dumps(manifest["files"]).encode().hex()
    sql(
        f"""UPDATE wimp_release SET manifest=JSON_SET(manifest,'$.files',JSON_EXTRACT(CONVERT(UNHEX('{fields}') USING utf8mb4),'$'),
        '$.parent_release',{literal(manifest["parent_release"])},'$.parent_manifest_sha256',{literal(manifest["parent_manifest_sha256"])})""",  # noqa: S608 -- validated schema names, catalogue columns and encoded metadata
        target,
    )
    if v2:
        patch = {
            k: manifest[k]
            for k in (
                "annotation_catalogue",
                "annotation_index",
                "evidence_policy",
                "selection_revision",
                "default_datasets",
            )
        }
        for key in ("orthology_run", "relationship_contract"):
            if key in manifest:
                patch[key] = manifest[key]
        data = json.dumps(patch).encode().hex()
        sql(
            f"UPDATE wimp_release SET manifest=JSON_MERGE_PATCH(manifest,CONVERT(UNHEX('{data}') USING utf8mb4))",  # noqa: S608 -- validated schema names, catalogue columns and encoded metadata
            target,
        )
    sql("ANALYZE TABLE " + ",".join(tables), target)
    print(
        sql(
            f"SELECT table_name, data_length,index_length FROM information_schema.tables WHERE table_schema='{target}' AND table_name LIKE 'ann_%'"  # noqa: S608 -- validated schema names, catalogue columns and encoded metadata
        )
    )


if __name__ == "__main__":
    p = argparse.ArgumentParser()
    for name in ["client", "source", "target", "release"]:
        p.add_argument(name)
    p.add_argument("directory", type=Path)
    p.add_argument("candidate", type=Path)
    p.add_argument("--alias-index", type=Path)
    stage(**vars(p.parse_args()))
