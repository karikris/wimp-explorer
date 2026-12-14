"""Compare every automatic v5 query with its December v4 evidence on two local servers."""

import argparse
import csv
import hashlib
import io
import json
import sqlite3
import statistics
import subprocess
import time
from collections import Counter
from concurrent.futures import ThreadPoolExecutor
from pathlib import Path
from urllib.parse import urlencode
if __package__:
    from .http_reader import request as Request, urlopen
else:
    from http_reader import request as Request, urlopen

from wimp.staging import mysql_identifier
from wimp.annotation_catalogue import DISPLAY_PRIORITY, SOURCES
from wimp.annotation_search import MATCH_FIELDS, search_release
from wimp.expression_contract import ANNOTATION_SELECTION_REVISION, DEFAULT_DATASETS, PUBLIC_DATASETS

FIELDS = (
    "observation_id",
    "feature_id",
    "species",
    "dataset_id",
    "gene_ids",
    "source_json",
    "source_file",
    "source_row",
    "effect",
    "effect_semantics",
    "m",
    "bs",
    "m_se",
    "bs_se",
    "p",
    "q",
    "significance",
    "status",
    "contributes_to_summary",
)
MFIELDS = (
    "measurement_id",
    "observation_id",
    "source_identifier",
    "feature_id",
    "dataset_id",
    "gene_ids",
    "cell_type",
    "value",
    "unit",
    "uncertainty",
    "n",
    "status",
)


def require(condition, message):
    if not condition:
        raise ValueError(message)


def http(base, path, ids=None, as_csv=False, *, datasets=None):
    if not base.startswith(("http://", "https://")) or not path.startswith("/"):
        raise ValueError("Expected an HTTP(S) preview origin and absolute route")
    body = {"identifiers": ids}
    if datasets is not None:
        body["datasets"] = sorted(datasets)
    req = Request(
        base + path,
        data=None if ids is None else json.dumps(body).encode(),
        headers={"Content-Type": "application/json"},
    )
    with urlopen(req, timeout=120) as resp:
        if as_csv:
            return list(csv.DictReader(io.TextIOWrapper(resp, encoding="utf-8")))
        return json.load(resp)


def project(rows, fields):
    return {r[fields[0]]: tuple(r.get(k) for k in fields[1:]) for r in rows}


def compare(actual, expected):
    for k in ("status", "seed_genes", "direct_loci", "family_loci", "summary"):
        if actual.get(k) != expected.get(k):
            raise ValueError((actual["input"], k, actual.get(k), expected.get(k)))
    for field in ("points", "translation_effects"):
        if project(actual.get(field, []), FIELDS) != project(expected.get(field, []), FIELDS):
            raise ValueError((actual["input"], field))


def verify_search_fields(index, reverse, preview):
    cases = [
        ("Zm00001d045462", "Zm00001d045462", "id"),
        ("PGR5", "Zm00001d031850", "symbol"),
        ("cl33905_1b", "Zm00001d000011", "alias"),
        ("SbDCT4", "Sobic.004G035500", "alias"),
        ("waxy1", "Zm00001d045462", "gene_name"),
        ("nldr1", "Zm00001d007602", "symbol"),
        ("bbx7", "Zm00001d046925", "alias"),
        ("AT3G26570", "SEVIR.1G220000", "arabidopsis_agi"),
        ("PHT2;1", "SEVIR.1G220000", "arabidopsis_symbol"),
        ("(1 of 1) PTHR46083:SF5 - STARCH SYNTHASE 3, CHLOROPLASTIC_AMYLOPLASTIC",
         "Zm00001d000002", "arabidopsis_description"),
        ("Lactoylglutathione lyase", "Zm00001d000011", "swiss_prot_name"),
        ("ND4L/NQO11", "ZeamMp012", "mercator_family"),
        ("Zm00001eb387090", "Zm00001d046599", "id"),
        ("Zm00001eb193660", "Zm00001d052164", "id"),
        ("nir1", "Zm00001d032085", "arabidopsis_symbol"),
        ("AL1", "Sobic.009G115950", "arabidopsis_symbol"),
        ("AHT", "SEVIR.2G257500", "mercator_family"),
    ]
    fields = ("gene_id", "species", "symbol", "gene_name", "swiss_prot_name", "mercator_family",
              "match_field", "match_source", "match_type", "match_term", "orthologue_anchor", "orthogroup_id", "mapping_status")
    def signature(rows):
        return [tuple(r.get(f) for f in fields) for r in rows]

    for query, gene, role in cases:
        rows = http(preview, "/api/v2/search?" + urlencode({"q": query, "limit": 12}))["matches"]
        require(len({r["gene_id"] for r in rows}) == len(rows), "Duplicate annotation search result")
        require(not any(r["gene_id"].lower().startswith("zm00001eb") for r in rows), "Unexpected v5 identifier in canonical search results")
        require(any(r["gene_id"] == gene and r["match_field"] == role for r in rows), "Missing expected search match")
        for source in (index, reverse):
            require(signature(rows) == signature(search_release(source, query, 12)), "Python and PHP search results differ")
        families = {r["gene_id"]: r["orthogroup_id"] for r in rows}
        if query == "nir1":
            require(families == {
                "SEVIR.1G338000": "OG0019513", "Sobic.004G309300": "OG0019513", "Zm00001d018161": "OG0019513",
                "Zm00001d052164": "OG0019513", "Zm00001d052165": "OG0019513",
                "Zm00001d032085": "OG0021153", "Zm00001d049977": "OG0021153",
            }, "nir1 family mismatch")
        if query == "AL1":
            require(families["Sobic.009G115950"] == families["Sobic.009G116000"] == "OG0013695", "AL1 family mismatch")
        if query == "AHT":
            require(families["SEVIR.2G257500"] == families["SEVIR.2G257600"] == "OG0024712", "AHT family mismatch")
    for query in ("Zm00001e", "Zm00001eb387", "Zm00001eb000030"):
        require(http(preview, "/api/v2/search?" + urlencode({"q": query}))["matches"] == [], "Unapproved v5 prefix returned by PHP")
        require(search_release(index, query, 12) == search_release(reverse, query, 12) == [], "Unapproved v5 prefix returned by Python")
    id_prefixes = {"zm00001D": "Zm00001d", "Sobic00": "Sobic.00", "SEVIR.1g": "SEVIR.1G"}
    with sqlite3.connect(f"file:{index}?mode=ro", uri=True) as db:
        for query, prefix in id_prefixes.items():
            rows = http(preview, "/api/v2/search?" + urlencode({"q": query}))["matches"]
            expected = db.execute(
                "SELECT gene_id FROM ann_gene WHERE gene_id>=? AND gene_id<? ORDER BY gene_id LIMIT 12",
                (prefix, prefix + "\uffff"),
            ).fetchall()
            require([r["gene_id"] for r in rows] == [r[0] for r in expected], "Canonical prefix catalogue mismatch")
            require(signature(rows) == signature(search_release(index, query, 12)), "Canonical prefix search fields differ")
    return {"queries": len(cases), "fields_tested": sorted({role for _, _, role in cases}),
            "canonical_id_prefixes": list(id_prefixes),
            "compared": ["PHP/MySQL", "Python/SQLite", "reverse-order Python/SQLite"]}


def run(index, reverse, reference, preview, out, workers, client):
    reference_meta = http(reference, "/api/v2/release")
    if reference_meta.get("release_id") != "2026-12-02-expression-deed24c3046dd8c8":
        raise ValueError("The reference must serve the frozen December expression release")
    result = {"reference": reference_meta["release_id"]}
    m = http(preview, "/api/v2/release")
    result["preview"] = m["release_id"]
    if (set(m["public_datasets"]) != PUBLIC_DATASETS or set(reference_meta["public_datasets"]) != PUBLIC_DATASETS
            or set(m["default_datasets"]) != DEFAULT_DATASETS or m["selection_revision"] != ANNOTATION_SELECTION_REVISION):
        raise ValueError("Unexpected public catalogue or preview default selection")
    db = sqlite3.connect(index)
    db.execute("ATTACH DATABASE ? AS reversed", (str(reverse),))
    for table in ("ann_values", "wimp_maize_v4_v5", "wimp_maize_v5_models", "wimp_maize_v5_terms"):
        for left, right in (("main", "reversed"), ("reversed", "main")):
            if db.execute(
                f"SELECT 1 FROM (SELECT * FROM {left}.{table} EXCEPT SELECT * FROM {right}.{table}) LIMIT 1"  # noqa: S608 -- fixed catalogues and validated MySQL identifiers
            ).fetchone():
                raise ValueError("Import-order drift: " + table)
    result["import_order_loci"] = db.execute("SELECT COUNT(*) FROM ann_values").fetchone()[0]
    result["catalogue"] = dict(db.execute("SELECT species,COUNT(*) FROM ann_gene GROUP BY species"))
    if m["annotation_index"] >= 3:
        require(m["annotation_catalogue"]["search_fields"] == list(MATCH_FIELDS), "Annotation search field registry differs")
        result["global_search"] = verify_search_fields(index, reverse, preview)
    priority = [SOURCES[c] for c in DISPLAY_PRIORITY]
    require(m["annotation_catalogue"]["display_priority"] == priority, "Annotation display priority differs")
    require(m["annotation_catalogue"]["evidence_only"] == {}, "Unexpected evidence-only annotations")
    literature = db.execute(
        "SELECT gene_id,weissmann_annotation,display_label,display_label_source "
        "FROM ann_values WHERE weissmann_annotation IS NOT NULL ORDER BY gene_id"
    ).fetchall()
    require(len(literature) == 8, "Literature review count differs")
    for gene, symbol, label, source in literature:
        review = http(preview, "/api/v2/annotation-review?" + urlencode({"gene": gene}))["rows"]
        require(len(review) == 1 and review[0]["weissmann_annotation"] == symbol, "Reviewed symbol differs")
        require((review[0]["display_label"], review[0]["display_label_source"]) == (label, source), "Reviewed display label differs")
        require((label, source) == (symbol, "Weissmann 2021"), "Unexpected display-label provenance")
        published = ("Zm" if gene.startswith("Zm") else "Sb") + symbol
        for spelling in (published, symbol):
            hits = http(preview, "/api/v2/search?" + urlencode({"q": spelling, "limit": 50}))["matches"]
            require(gene in {hit["gene_id"] for hit in hits}, "Literature search omitted reviewed gene")
    result["display_priority"] = priority
    result["searchable_weissmann_loci"] = len(literature)
    pairs = db.execute(
        "SELECT v4_gene_id,v5_gene_id FROM wimp_maize_v4_v5 WHERE auto_lookup=1 ORDER BY v4_gene_id"
    ).fetchall()
    if len(pairs) != len({p[0] for p in pairs}) or len(pairs) != len({p[1] for p in pairs}) or len(pairs) != 26308:
        raise ValueError("Bidirectional cardinality")
    pairs_by_v4 = dict(pairs)
    result["named_cases"] = {}

    def lookup(q):
        return http(preview, "/api/v1/resolve", [q])["results"][0]

    for query, status in [
        ("wx1", "resolved"),
        ("PEPC1", "resolved"),
        ("pep1", "resolved"),
        ("PGR5", "resolved"),
        ("Zm00001eb193660", "ambiguous"),
        ("rbcL", "resolved"),
        ("Zm00001eb999999", "unknown"),
    ]:
        row = lookup(query)
        if row["status"] != status:
            raise ValueError((query, row))
        result["named_cases"][query] = [c["gene_id"] for c in row["candidates"]]
    require(result["named_cases"]["PEPC1"] == result["named_cases"]["pep1"] == ["Zm00001d046170"], "PEPC1 resolution differs")
    require({"Zm00001d031850", "Zm00001d049883"} <= set(result["named_cases"]["PGR5"]), "PGR5 resolution differs")
    require(len(result["named_cases"]["Zm00001eb193660"]) == 2, "Ambiguous v5 lookup count differs")
    for v4 in result["named_cases"]["Zm00001eb193660"]:
        explicit = lookup("Zm00001eb193660@" + v4)
        require(explicit["status"] == "resolved"
            and explicit["resolved_wimp_ids"] == [v4]
            and explicit["mapping_status"] == "explicit_selection", "Explicit v4 selection differs")
    for q in ["Zm00001d031850", "Zm00001d049883"]:
        require(lookup(pairs_by_v4[q])["resolved_wimp_ids"] == [q], "Selected v5 lookup differs")
    for name, query in [
        (
            "v5_only",
            "SELECT v5_gene_id FROM wimp_maize_v5_models m WHERE NOT EXISTS(SELECT 1 FROM wimp_maize_v4_v5 e WHERE e.v5_gene_id=m.v5_gene_id) ORDER BY 1 LIMIT 1",
        ),
        (
            "conflicting_reciprocal",
            "SELECT v5_gene_id FROM wimp_maize_v4_v5 WHERE mapping_status='source_conflict' AND pan_forward=1 AND mine_forward=1 AND pan_reverse=1 AND mine_reverse=1 ORDER BY 1 LIMIT 1",
        ),
        (
            "bz1",
            "SELECT e.v5_gene_id FROM wimp_maize_v5_terms t JOIN wimp_maize_v4_v5 e USING(v5_gene_id) WHERE term_key='bz1' AND auto_lookup=0 ORDER BY 1 LIMIT 1",
        ),
    ]:
        (v5,) = db.execute(query).fetchone()
        resolution = lookup(v5)
        require(resolution["status"] == ("reference_only" if name == "v5_only" else "ambiguous"), "Reference mapping status differs")
        result["named_cases"][name] = {
            "model": v5,
            "status": resolution["status"],
            "candidates": [r["gene_id"] for r in resolution["candidates"]],
        }
    for path in ["/api/v2/query", "/api/v2/evidence", "/api/v2/measurements"]:
        pair = ["Zm00001eb378140", "Zm00001d045462"]
        both = http(preview, path, pair)
        base = http(reference, path, [pair[1]], datasets=DEFAULT_DATASETS)
        if path.endswith("query"):
            compare(both["evidence"]["results"][0], base["evidence"]["results"][0])
            require(len(both["evidence"]["results"]) == 1, "Duplicate query evidence")
        elif path.endswith("evidence"):
            compare(both["results"][0], base["results"][0])
            require(len(both["results"]) == 1, "Duplicate evidence result")
        else:
            require(project(both["measurements"], MFIELDS) == project(base["measurements"], MFIELDS), "Measurements differ")
            require(set(both["measurements"][0]["requested_identifiers"]) == set(pair), "Measurement identifiers differ")
    for kind in ["observations", "measurements", "translation"]:
        query = ["Zm00001eb378140", "Zm00001d045462"]
        exported = http(preview, "/api/v2/export?kind=" + kind + "&columns=full", query, True)
        old = http(reference, "/api/v2/export?kind=" + kind + "&columns=full", query[1:], True, datasets=DEFAULT_DATASETS)
        idfield = "measurement_id" if kind == "measurements" else "observation_id"
        require([(r[idfield], r.get("feature_id"), r.get("effect"), r.get("value")) for r in exported] == [
            (r[idfield], r.get("feature_id"), r.get("effect"), r.get("value")) for r in old
        ], "Exported measurements differ")
        for r in exported:
            require(set(json.loads(r["requested_identifiers"])) == set(query), "Exported identifiers differ")
    # December v1 supplies individual observations. Its v2 diamond is the numerical baseline.
    for datasets in (None, PUBLIC_DATASETS, PUBLIC_DATASETS - {"nix2026_ribaq_hl"}):
        selected = PUBLIC_DATASETS if datasets is None else datasets
        current = http(preview, "/api/v2/evidence", ["PGR5"], datasets=datasets)["results"][0]
        raw = http(reference, "/api/v1/evidence", ["PGR5"], datasets=selected)["results"][0]
        previous = http(reference, "/api/v2/evidence", ["PGR5"], datasets=selected)["results"][0]
        require(project(current["points"], FIELDS) == project(raw["points"], FIELDS), "Observation values differ")
        require(current["summary"]["observation_ids"] == raw["summary"]["observation_ids"], "Summary contributors differ")
        diamond = {k: current["summary"][k] for k in ("n", "mean", "se")}
        require(diamond == {k: previous["summary"][k] for k in diamond}, "Summary statistics differ")
        require(diamond["n"] == (12 if "nix2026_ribaq_hl" in selected else 11), "Summary dataset count differs")
        if datasets is None:
            result["PGR5_diamond"] = diamond
    # Bind inventory and physical storage to the release behind the HTTP endpoint.
    dbname = subprocess.check_output(  # noqa: S603 -- operator-selected database client and validated schema names
        [client, "-e", "SELECT table_schema FROM information_schema.tables WHERE table_name='wimp_maize_v5_models'"],
        text=True,
    ).split()
    name = next(
        n
        for n in map(mysql_identifier, dbname)
        if subprocess.check_output([client, n, "-e", "SELECT release_id FROM wimp_release"], text=True).strip()  # noqa: S603 -- operator-selected database client and validated schema names
        == m["release_id"]
    )

    def sql(q):
        return subprocess.check_output([client, name, "-e", q], text=True).strip()  # noqa: S603 -- operator-selected database client and validated schema names

    result["public_observations"] = dict(
        (sp, int(n))
        for sp, n in (
            line.split("\t")
            for line in sql("SELECT species,COUNT(*) FROM wimp_evidence_observations GROUP BY species").splitlines()
        )
    )
    require(result["public_observations"]["Zm"] == 244836 and sum(result["public_observations"].values()) == 344746, "Public observation counts differ")
    result["mysql_tables"] = {
        table: dict(data=int(data), indexes=int(idx), free=int(free))
        for table, data, idx, free in (
            line.split("\t")
            for line in sql(
                "SELECT table_name,data_length,index_length,data_free FROM information_schema.tables WHERE table_schema=DATABASE() AND table_type='BASE TABLE' ORDER BY table_name"
            ).splitlines()
        )
    }
    fields = [col[1] for col in db.execute("PRAGMA table_info(ann_values)")]
    sql_fields = ",".join("IFNULL(HEX(" + mysql_identifier(field) + "),'~')" for field in fields)
    query = "SELECT " + sql_fields + " FROM wimp_gene_search ORDER BY gene_id"  # noqa: S608 -- fixed catalogues and validated MySQL identifiers
    native = hashlib.sha256()
    with subprocess.Popen([client, name, "-e", query], stdout=subprocess.PIPE) as proc:  # noqa: S603 -- operator-selected database client and validated schema names
        for line in proc.stdout:
            native.update(line)
        if proc.wait():
            raise ValueError("MySQL catalogue verification failed")
    portable = hashlib.sha256()
    for row in db.execute("SELECT * FROM ann_values ORDER BY gene_id"):
        portable.update(("\t".join("~" if x is None else x.encode().hex().upper() for x in row) + "\n").encode())
    if native.digest() != portable.digest():
        raise ValueError("MySQL and portable annotation fields differ")
    result["all_mysql_annotation_columns_sha256"] = native.hexdigest()
    parent = sql(
        "SELECT VIEW_DEFINITION FROM information_schema.views WHERE table_schema=DATABASE() AND table_name='wimp_reachable'"
    )
    import re

    expression_db = re.search(r"from `([a-z0-9_]+)`\.`wimp_reachable`", parent, re.I)[1]

    def allocation(schema, extra=""):
        mysql_identifier(schema)
        row = sql(
            f"SELECT SUM(data_length+index_length),SUM(data_free) FROM information_schema.tables WHERE table_schema='{schema}' AND table_type='BASE TABLE' "  # noqa: S608 -- fixed catalogues and validated MySQL identifiers
            + extra
        )
        return [int(v) for v in row.split("\t")]

    old, free = allocation(expression_db, "AND table_name NOT IN ('wimp_gene_search','wimp_release')")
    candidate, candidate_free = allocation(name)
    result["storage_bytes"] = dict(
        candidate_data_and_indexes=candidate,
        candidate_free=candidate_free,
        consolidated_data_and_indexes=old + candidate,
        consolidated_with_free=old + free + candidate + candidate_free,
    )
    times = []
    for _ in range(4):
        for q in ["wx1", "pep1", "Zm00001eb193660", "VIH", "PHT2;1", "PGR5", "NdhH", "PPDK"]:
            start = time.perf_counter()
            http(preview, "/api/v2/search?" + urlencode({"q": q}))
            times.append((time.perf_counter() - start) * 1000)
    result["search_ms"] = {
        "n": len(times),
        "median": round(statistics.median(times), 2),
        "p95": round(sorted(times)[int(0.95 * len(times))], 2),
    }
    if m["annotation_index"] >= 3:
        medians = {}
        for q in ("Zm00001d", "Sobic00", "SEVIR.1G", "kinase", "protein"):
            samples = []
            for _ in range(3):
                start = time.perf_counter()
                http(preview, "/api/v2/search?" + urlencode({"q": q}))
                samples.append((time.perf_counter() - start) * 1000)
            medians[q] = round(statistics.median(samples), 2)
        result["broad_search_median_ms"] = medians

    def batch(chunk):
        old, new = zip(*chunk, strict=True)
        actual = http(preview, "/api/v2/evidence", list(new), datasets=PUBLIC_DATASETS)["results"]
        expected = http(reference, "/api/v2/evidence", list(old), datasets=PUBLIC_DATASETS)["results"]
        if len(actual) != len(expected) or len(actual) != len(chunk):
            raise ValueError("Missing query")
        count = Counter()
        for (a, b), r, e in zip(chunk, actual, expected, strict=True):
            compare(r, e)
            require(r["input"] == b and r["seed_genes"] == [a] and r["lookup_provenance"][0]["mapping_status"] == "approved", "Approved lookup provenance differs")
            count.update(
                approved_queries=1,
                returned_observations=len(r["points"]),
                translation_results=len(r["translation_effects"]),
            )
        return count

    chunks = [pairs[i : i + 24] for i in range(0, len(pairs), 24)]
    counts = Counter()
    with ThreadPoolExecutor(max_workers=workers) as pool:
        for i, tally in enumerate(pool.map(batch, chunks)):
            counts.update(tally)
            if i % 100 == 0:
                print(dict(counts), flush=True)
    result["exhaustive_http_comparison"] = dict(counts)
    out.write_text(json.dumps(result, indent=2) + "\n")
    print(json.dumps(dict(counts)), flush=True)


if __name__ == "__main__":
    p = argparse.ArgumentParser(description=__doc__)
    for n in ("index", "reverse", "out"):
        p.add_argument(n, type=Path)
    p.add_argument("--preview", default="http://127.0.0.1:8022")
    p.add_argument("--reference", required=True, help="URL of a temporary restore of the December expression release")
    p.add_argument("--client", default=".local/prep/mysql")
    p.add_argument("--workers", type=int, default=3)
    run(**vars(p.parse_args()))
