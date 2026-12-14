"""Portable search queries for a release's annotation index."""

import hashlib
import hmac
import json
import re
import sqlite3
from contextlib import closing
from functools import lru_cache
from pathlib import Path

import pyarrow.parquet as pq

from .identifiers import normalized
from .visualisations import EVIDENCE_METADATA

SOURCES = [
    "WIMP curated",
    "Nix",
    "Weissmann 2021",
    "Locus",
    "Source identifier",
    "Mercator4",
    "Arabidopsis best hit",
    "Swiss-Prot",
    "Assembly",
    "MaizeGDB v4",
    "RefGen_5",
    "OrthoFinder",
]
# Stored field numbers also break ties between equally good text matches.
MATCH_FIELDS = (
    "id", "symbol", "alias", "gene_name", "arabidopsis_agi", "arabidopsis_symbol",
    "mercator_family", "swiss_prot_name", "arabidopsis_description", "literature_name",
    "assembly_description", "mercator_term", "orthology_name",
)


def words(text):
    return re.findall(r"[^\W_]+", normalized(text))


def symbol_key(text):
    if re.fullmatch(r"[0-9]+(?:\.[0-9]+)+", text.strip()):
        return text.strip()
    return " ".join(words(re.sub(r"[.;_-]", "", text)))


def spelling_key(text):
    return re.sub(r"[.;_-]", "-", normalized(text))


def canonical_prefix(key):
    for pattern, namespace in ((r"zm00001d(\d*)", "Zm00001d"), (r"sevir(\d*(?:g\d*)?)", "SEVIR."),
                               (r"sobic(\d*(?:g\d*)?)", "Sobic.")):
        if match := re.fullmatch(pattern, key):
            return namespace + match[1].upper()
    return None


@lru_cache
def query_template(name):
    return Path(__file__).with_name(name).read_text()


def search_sql(query, limit, typed=False):
    key = symbol_key(query)
    tokens = [key] if "." in key else sorted(set(words(query)))
    if not key or not tokens:
        return None
    marks = ",".join("?" for _ in tokens)
    template = query_template("annotation-fields-search.sql" if typed else "annotation-search.sql")
    sql = template.replace("__WORDS__", marks).replace("__LIMIT__", str(int(limit)))

    # Upper bound increments the final ASCII/Unicode character of the prefix.
    upper = key[:-1] + chr(ord(key[-1]) + 1)
    args = [key, *([spelling_key(query)] if typed else []), key, upper, *tokens, len(tokens)]
    return sql, args if typed else [*args, query]


def suggestion_fields(db, rows):
    """Fetch just the ranked or explicitly selected loci in one catalogue lookup."""
    selected = {}
    for row in rows:
        if row.get("mapping_status") != "reference_only":
            selected.setdefault(row["gene_id"], []).append(row)
    ids = list(selected)
    for start in range(0, len(ids), 500):
        batch = ids[start:start + 500]
        sql = query_template("suggestion-fields.sql").replace("__CATALOGUE__", "ann_values")
        sql = sql.replace("__IDS__", ",".join("?" for _ in batch))
        for fields in db.execute(sql, [MATCH_FIELDS.index("mercator_family"), *batch]):
            for row in selected[fields["gene_id"]]:
                row.update(fields)
    return rows


def group_suggestions(lists, memberships):
    """Use the release's native family memberships and the ranking within each request."""
    missing = {row["gene_id"] for rows in lists for row in rows if "orthogroup_id" not in row}
    families = {}
    if missing and memberships.is_file():
        selected = pq.read_table(memberships, columns=["gene_id", "group_id"],
                                 filters=[("gene_id", "in", sorted(missing))])
        families = {r["gene_id"]: r["group_id"].rsplit(":", 1)[-1] for r in selected.to_pylist()}
    for rows in lists:
        anchors = {}
        for row in rows:
            gene = row["gene_id"]
            family = row.setdefault("orthogroup_id", families.get(gene))
            row["orthologue_anchor"] = anchors.setdefault(family, gene) if family else gene


def similar_gene_matches(path: Path, identifiers):
    species = list(EVIDENCE_METADATA["species"])
    sql = (
        query_template("similar-genes.sql")
        .replace("__IDS__", ",".join("?" for _ in identifiers))
        .replace("__SPECIES__", ",".join("?" for _ in species))
    )
    args = [SOURCES.index("Arabidopsis best hit"), MATCH_FIELDS.index("arabidopsis_agi"), MATCH_FIELDS.index("arabidopsis_symbol")]
    with closing(sqlite3.connect(f"file:{path}?mode=ro", uri=True)) as db:
        db.row_factory = sqlite3.Row
        db.create_function("wimp_spelling", 1, spelling_key)
        rows = [dict(r) for r in db.execute(sql, [*args, *identifiers, *species])]
    group_suggestions([rows], path.with_name("evolution_members.parquet"))
    for row in rows:
        del row["orthologue_anchor"]
    return rows


def search_release(path: Path, query, limit):
    memberships = path.with_name("evolution_members.parquet")
    with closing(sqlite3.connect(f"file:{path}?mode=ro", uri=True)) as db:
        db.row_factory = sqlite3.Row
        db.create_function("wimp_spelling", 1, spelling_key)
        typed = any(r["name"] == "field" for r in db.execute("PRAGMA table_info(ann_link)"))
        assembly = db.execute("SELECT 1 FROM sqlite_master WHERE name='wimp_maize_v5_models'").fetchone()
        key = symbol_key(query)
        if assembly and (key == "zm00001e" or key.startswith("zm00001eb")):
            from .assembly_lookup import resolve
            result = resolve(db, query)
            rows = [c for c in result["candidates"] if c["resolved_wimp_id"]][:limit] if result else []
            group_suggestions([rows], memberships)
            return suggestion_fields(db, rows) if typed else rows
        stmt = search_sql(query, limit, typed)
        if not stmt:
            return []
        sql, args = stmt
        rows = []
        if typed and (prefix := canonical_prefix(args[0])):
            ids = query_template("annotation-id-prefix.sql").replace("__LIMIT__", str(int(limit)))
            rows = [dict(r) for r in db.execute(ids, (prefix, prefix + "\uffff", args[0], args[0]))]
        ids_only = len(rows) == limit
        if not ids_only:
            rows = [dict(r) for r in db.execute(sql.replace("__PHASE__", "0"), args)]
        if typed and len(rows) < limit:
            seen = {r["gene_id"] for r in rows}
            descriptions = db.execute(sql.replace("__PHASE__", "1"), args)
            rows.extend(dict(r) for r in descriptions if r["gene_id"] not in seen)
            rows = rows[:limit]
        if assembly and not ids_only:
            spelling = spelling_key(query)
            sql = query_template("annotation-assembly-aliases.sql").replace("__LIMIT__", str(int(limit)))
            aliases = db.execute(sql, [key, spelling, key, key[:-1] + chr(ord(key[-1]) + 1)]).fetchall()
            if aliases:
                def rank(r):
                    return (r["tier"], typed and spelling_key(r["term"]) != spelling,
                            r["field"] if typed else 0, r["src"], r["gene_id"])
                by_locus = {}
                for hit in sorted(rows + [dict(r) for r in aliases], key=rank):
                    by_locus.setdefault(hit["gene_id"], hit)
                rows = list(by_locus.values())[:limit]
        for r in rows:
            r["names"] = json.loads(r.pop("names_json"))
            r["match_source"] = SOURCES[r.pop("src")]
            if typed:
                r["match_field"] = MATCH_FIELDS[r["field"]]
            r.pop("field", None)
            r["match_term"] = r.pop("term")
            r["match_type"] = ["exact symbol", "symbol prefix", "description"][r.pop("tier")]
        group_suggestions([rows], memberships)
        if typed:
            suggestion_fields(db, rows)
        return rows


def resolve_search(path, query, pending=False):
    """Use ranked fields for free text and the full assembly crosswalk for explicit models."""
    from .assembly_lookup import resolve_file
    if query.strip().lower().startswith("zm00001eb"):
        return resolve_file(path, query) or dict(input=query, status="unknown", candidates=[])
    hits = search_release(path, query, 12)
    if not hits:
        return None
    exact = [r for r in hits if r["match_type"] == "exact symbol"]
    if not pending and len(exact) == 1:
        return dict(input=query, status="resolved", candidates=exact)
    return dict(input=query, status="ambiguous", candidates=hits)


def enrich_resolutions(path, resolutions):
    with closing(sqlite3.connect(f"file:{path}?mode=ro", uri=True)) as db:
        db.row_factory = sqlite3.Row
        db.create_function("wimp_spelling", 1, spelling_key)
        lists = [r["candidates"] for r in resolutions]
        suggestion_fields(db, [row for rows in lists for row in rows])
        group_suggestions(lists, path.with_name("evolution_members.parquet"))


_V1_SCHEMA = {
    "ann_gene": {"gid", "gene_id", "species", "component", "description", "swiss", "annotation_source", "names_json", "review"},
    "ann_term": {"tid", "term", "skey"},
    "ann_link": {"gid", "tid", "src", "kind"},
    "ann_word": {"word", "tid"},
}
_V2_SCHEMA = {
    "ann_values": {
        "gene_id", "display_label", "display_label_source", "annotation_review_flags",
        "comparisons_evaluated", "symbol", "symbol_source", "gene_name", "gene_name_source",
        "swiss_prot_name", "mercator_family",
    },
    "wimp_maize_v5_models": {"v5_gene_id", "accepted_symbol", "full_name", "raw_symbols", "raw_names", "aliases"},
    "wimp_maize_v5_terms": {"term_key", "v5_gene_id", "kind", "term"},
    "wimp_maize_v4_v5": {"v4_gene_id", "v5_gene_id", "pan_genes", "maizemine", "auto_lookup", "mapping_status", "protein_exact"},
}


def _required_schema(version: int) -> dict[str, set[str]]:
    schema = {table: set(cols) for table, cols in _V1_SCHEMA.items()}
    if version >= 2:
        for table, cols in _V2_SCHEMA.items():
            schema[table] = set(cols)
    if version >= 3:
        schema["ann_link"].add("field")
    return schema


def _verify_annotation_digest(db_path: Path, manifest: dict, *, require_digest: bool) -> None:
    files = manifest.get("files") if isinstance(manifest.get("files"), dict) else {}
    expected = files.get("annotations.sqlite")
    if expected is None:
        if require_digest:
            raise ValueError("Release manifest is missing an annotations.sqlite SHA-256 digest")
        return
    if not isinstance(expected, str) or not re.fullmatch(r"[0-9a-f]{64}", expected):
        raise ValueError("Release manifest has an invalid annotations.sqlite SHA-256 digest")
    with db_path.open("rb") as handle:
        actual = hashlib.file_digest(handle, "sha256").hexdigest()
    if not hmac.compare_digest(actual, expected):
        raise ValueError("Annotation index digest does not match release manifest")


def _verify_annotation_schema(db_path: Path, version: int) -> None:
    schema = _required_schema(version)
    non_empty = ("ann_gene", "ann_term", "ann_link") + (("ann_values",) if version >= 2 else ())
    try:
        with closing(sqlite3.connect(f"file:{db_path}?mode=ro", uri=True)) as db:
            tables = {r[0] for r in db.execute("SELECT name FROM sqlite_master WHERE type='table'")}
            missing_tables = sorted(set(schema) - tables)
            if missing_tables:
                raise ValueError(f"Annotation index is missing required tables: {', '.join(missing_tables)}")
            for table, required_cols in schema.items():
                actual_cols = {r[1] for r in db.execute(f"PRAGMA table_info({table})")}  # noqa: S608 -- fixed schema table names
                missing_cols = sorted(required_cols - actual_cols)
                if missing_cols:
                    raise ValueError(f"Annotation table {table} is missing columns: {', '.join(missing_cols)}")
            for table in non_empty:
                if db.execute(f"SELECT 1 FROM {table} LIMIT 1").fetchone() is None:  # noqa: S608 -- fixed schema table names
                    raise ValueError(f"Annotation table {table} is empty")
    except sqlite3.Error as exc:
        raise ValueError(f"Annotation index is unreadable: {exc}") from exc


def annotation_file_fingerprint(db_path: Path) -> tuple[int, int, int, int, int, bytes]:
    """Cheap stat + boundary-sample fingerprint to detect replacement without hashing large indexes on every poll."""
    st = db_path.stat()
    hasher = hashlib.sha256()
    with db_path.open("rb") as handle:
        if st.st_size <= 16384:
            hasher.update(handle.read())
        else:
            hasher.update(handle.read(4096))
            handle.seek(st.st_size // 2)
            hasher.update(handle.read(4096))
            handle.seek(st.st_size - 4096)
            hasher.update(handle.read(4096))
    return (st.st_dev, st.st_ino, st.st_size, st.st_mtime_ns, st.st_ctime_ns, hasher.digest())


def verify_annotation_index(
    release_path: Path,
    manifest: dict,
    *,
    probes: list[tuple[str, set[str]]] | None = None,
    require_digest: bool = True,
    check_digest: bool = True,
    check_schema: bool = True,
) -> None:
    """Bind annotations.sqlite to the release by digest, versioned schema and known lookup."""
    version = manifest.get("annotation_index", 0)
    if not isinstance(version, int) or isinstance(version, bool) or version < 1:
        raise ValueError("Release does not declare a valid annotation index version")
    db_path = release_path / "annotations.sqlite"
    if not db_path.is_file():
        raise ValueError("Missing release annotation index")
    if check_digest:
        _verify_annotation_digest(db_path, manifest, require_digest=require_digest)
    if check_schema:
        _verify_annotation_schema(db_path, version)
    if probes is not None:
        if not probes:
            raise ValueError("No known annotation lookup probe available for release")
        try:
            for term, expected_gene_ids in probes:
                hits = search_release(db_path, term, 12)
                if not hits or not any(row.get("gene_id") in expected_gene_ids for row in hits):
                    raise ValueError(f"Known annotation lookup failed for {term!r}")
        except (sqlite3.Error, json.JSONDecodeError, KeyError, IndexError, TypeError) as exc:
            raise ValueError(f"Annotation index lookup failed: {exc}") from exc
