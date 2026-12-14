"""Qualify the 8022 scientific archive and hosted PHP/SQL candidate on an empty private instance."""

import argparse
import csv
import gzip
import hashlib
import io
import json
import math
import os
import re
import shutil
import subprocess
import sys
import tarfile
import tempfile
from collections import defaultdict
from contextlib import contextmanager
from datetime import datetime, timezone
from pathlib import Path
from statistics import mean, stdev
from urllib.error import HTTPError
if __package__:
    from .http_reader import request as Request, urlopen
else:
    from http_reader import request as Request, urlopen

import pyarrow.parquet as pq

from observation_restore import private_mariadb, serve_candidate
from wimp.build import connect
from wimp.release_archive import restore_science

LOCI = ("Zm00001d031850", "Zm00001d049883")
SHARED = "friso:456"
OBSERVATION_PATHS = (
    "/api/v1/evidence", "/api/v1/export?format=json", "/api/v1/export?columns=full",
    "/api/v2/evidence", "/api/v2/measurements", "/api/v2/query", "/api/v2/availability",
    "/api/v2/export?kind=observations&columns=full", "/api/v2/export?kind=measurements",
    "/api/v2/export?kind=translation",
)


def require(condition, message):
    if not condition:
        raise ValueError(message)


def digest(path):
    with path.open("rb") as stream:
        return hashlib.file_digest(stream, "sha256").hexdigest()


def extract(path, destination):
    destination.mkdir()
    with tarfile.open(path) as archive:
        names = set()
        for item in archive.getmembers():
            name = Path(item.name)
            require(name.parts and name.parts[0] in {"public", "runtime"} and ".." not in name.parts
                    and name.as_posix() == item.name and item.name not in names
                    and (item.isreg() or item.isdir()), f"Unexpected serving archive member {item.name!r}")
            require(name.name != "config.php", "Serving archive contains local configuration")
            names.add(item.name)
        archive.extractall(destination, filter="data")


def reconcile(db, schema, release, manifest):
    """Match every physical record to its index and the archive, then rebuild each locus's expected reachability."""
    served = json.loads(db.execute("SELECT manifest FROM wimp_release", schema))
    require(served["release_id"] == manifest["release_id"] and served["files"] == manifest["files"]
            and served["prepared_reference"] is True, "Serving manifest does not identify this scientific archive")
    public = manifest["public_datasets"]
    with connect(release) as science:
        records = {oid: (dataset, species) for oid, dataset, species in science.execute(
            "SELECT observation_id, dataset_id, species FROM observations WHERE dataset_id IN (SELECT unnest(?))",
            [public]).fetchall()}
        genes = {row[0] for row in science.execute("SELECT gene_id FROM genes").fetchall()}
        links = set(science.execute("SELECT DISTINCT gene_id, observation_id, method FROM links "
                                    "JOIN observations USING (observation_id) WHERE dataset_id IN (SELECT unnest(?))",
                                    [public]).fetchall())
    require(len(records) == manifest["observation_count"] == served["observation_count"], "Observation count mismatch")
    locations = {}
    indexed = {}
    for oid, ds, species, block, slot in db.rows(schema,
            "SELECT observation_id,dataset_id,species,block_id,record_index FROM wimp_evidence_observations"):
        key = (int(block), int(slot))
        require(records.get(oid) == (ds, species) and key not in indexed and oid not in locations,
                f"Invalid canonical observation index for {oid} at {key}")
        indexed[key] = oid
        locations[oid] = key
    require(len(indexed) == len(records), "Incomplete canonical observation index")
    blocks = 0
    for block, size, payload in db.rows(schema, "SELECT block_id,record_count,HEX(payload) FROM wimp_observation_blocks"):
        items = json.loads(gzip.decompress(bytes.fromhex(payload)))
        require(isinstance(items, list) and len(items) == int(size), f"Invalid record count for block {block}")
        for slot, item in enumerate(items):
            oid = item["observation_id"]
            require(indexed.pop((int(block), slot), None) == oid
                    and records[oid] == (item["dataset_id"], item["species"]), f"Block {block}, slot {slot} differs from index")
        blocks += 1
    require(not indexed, f"{len(indexed)} indexed observation slots were absent from the restore")
    by_gene = defaultdict(set)
    link_count = len(links)
    for gene, oid, method in db.rows(schema, "SELECT gene_id,observation_id,method FROM wimp_evidence_links"):
        require((gene, oid, method) in links, f"Unexpected restored link for {gene}, {oid}")
        links.remove((gene, oid, method))
        by_gene[gene].add(locations[oid])
    require(not links, f"{len(links)} scientific links absent from restore")

    # The prepared index covers each seed plus its direct orthologues. An empty entry is valid.
    expected = {g: set(by_gene[g]) for g in genes}
    families = pq.ParquetFile(release / "evolution_groups.parquet")
    for batch in families.iter_batches(batch_size=100, columns=["payload"]):
        for packed in batch.column(0).to_pylist():
            group = json.loads(gzip.decompress(packed))
            for edge in group["orthologs"]:
                for source in edge["source_genes"]:
                    for target in edge["target_genes"]:
                        expected[source].update(by_gene[target])
    reachable_slots = 0
    for gene, payload in db.rows(schema, "SELECT gene_id,HEX(locations) FROM wimp_reachable"):
        pairs = json.loads(gzip.decompress(bytes.fromhex(payload)))
        require(isinstance(pairs, list) and all(isinstance(p, list) and len(p) == 2 and
                all(type(v) is int for v in p) for p in pairs), f"Invalid prepared locations for {gene}")
        actual = set(map(tuple, pairs))
        require(len(actual) == len(pairs) and expected.pop(gene, None) == actual, f"Prepared locations differ for {gene}")
        reachable_slots += len(actual)
    require(not expected, f"{len(expected)} loci missing from prepared index")
    return dict(observations=len(records), blocks=blocks, links=link_count, prepared_loci=len(genes),
                prepared_locations=reachable_slots), locations


def fetch(origin, path, body, requests, expected=200, phase="healthy", headers=None):
    request = Request(origin + path, json.dumps(body).encode(), {"Content-Type": "application/json", **(headers or {})})
    try:
        response = urlopen(request, timeout=60)
    except HTTPError as exc:
        response = exc
    with response:
        raw = response.read()
        media_type = response.headers.get_content_type()
        requests.append(dict(phase=phase, path=path, body=body, status=response.status, content_type=media_type,
                             content_disposition=response.headers.get("Content-Disposition"),
                             bytes=len(raw), sha256=hashlib.sha256(raw).hexdigest()))
        if headers:
            requests[-1]["headers"] = headers
        require(response.status == expected, f"{path} returned {response.status}, expected {expected}")
        if expected == 503:
            require(media_type == "application/json" and json.loads(raw) == {
                "detail": "WIMP is unavailable. Check the private configuration and database import."
            }
                    and not response.headers.get("Content-Disposition"), f"Partial success or download on {path}")
        if media_type == "text/csv":
            return list(csv.DictReader(io.StringIO(raw.decode())))
        require(media_type == "application/json", f"Wrong response type on {path}")
        return json.loads(raw)


def ndhh_control(post, release, release_id):
    """Compare the API to original, locus-linked Parquet observations using independent arithmetic."""
    canonical = "ZemaCp092"
    preferred, alternate = "majeran08:114", "majeran08:113"
    selected_ids = ["bez:ZemaCp092", "denton:37673", preferred]
    with connect(release) as db:
        rows = db.execute(
            "SELECT DISTINCT o.observation_id,o.feature_id,o.effect FROM observations o JOIN links l USING(observation_id) "
            "WHERE l.gene_id=? AND o.summary_eligible AND o.dataset_id IN ('bez','denton','majeran08')",
            [canonical]).fetchall()
    values = {oid: (feature, effect) for oid, feature, effect in rows}
    require(set(values) == {*selected_ids, alternate} and values[preferred][0] == "NP_043093"
            and values[alternate][0] == "TC294644", "Unexpected NdhH source observations")

    def expected(ids):
        effects = [values[oid][1] for oid in ids]
        return dict(observation_ids=ids, n=len(ids), mean=mean(effects) if effects else None,
                    se=stdev(effects)/math.sqrt(len(effects)) if len(effects) > 1 else None)

    def check(summary, ids):
        reference = expected(ids)
        require(sorted(summary["observation_ids"]) == sorted(ids) and summary["n"] == reference["n"],
                f"NdhH contributors differ: {summary}")
        for key in ("mean", "se"):
            actual, wanted = summary[key], reference[key]
            require(actual is None if wanted is None else actual is not None and
                    math.isclose(actual, wanted, rel_tol=0, abs_tol=1e-12), f"NdhH {key} differs: {summary}")

    aliases = [[canonical], ["ndhH"], ["NdhH"], ["NP_043093"], ["TC294644"], ["GRMZM5G853723"],
               ["ndhH", canonical], [canonical, "ndhH"]]
    for names, datasets in [(names, None) for names in aliases] + [([canonical], ["denton", "majeran08"]),
                                                                   ([canonical], ["majeran08"]), ([canonical], [])]:
        body = dict(identifiers=names, related=False, release_id=release_id)
        if datasets is not None:
            body["datasets"] = datasets
        ids = [oid for oid in selected_ids if datasets is None or oid.split(":")[0] in datasets]
        for path in ("/api/v1/evidence", "/api/v2/evidence"):
            result, = post(path, body)["results"]
            require(result["seed_genes"] == [canonical], f"Unexpected resolution for {names}")
            check(result["summary"], ids)
            require(sorted(p["observation_id"] for p in result["points"] if p["contributes_to_summary"]) == sorted(ids),
                    f"NdhH point flags differ for {names}")
            require(all(p["dataset_id"] == p["observation_id"].split(":")[0] for p in result["points"]),
                    f"Incorrect NdhH point dataset for {names}")
            if preferred in ids:
                require(any(p["observation_id"] == alternate and p["effect"] == values[alternate][1]
                            for p in result["points"]), "Alternative Majeran source row lost")
            if path == "/api/v2/evidence":
                diag = result["local_diagnostic"]
                baseline = [oid for oid in ids if not oid.startswith("bez:")]
                check(diag["baseline_summary"], baseline)
                require(diag["baseline_dataset_values"] == {oid.split(":")[0]: values[oid][1] for oid in baseline},
                        "Baseline per-dataset values disagree with selected source observations")
        for path in ("/api/v1/export?columns=full", "/api/v2/export?kind=observations&columns=full"):
            records = post(path, body)
            require(all(r["dataset_id"] == r["observation_id"].split(":")[0] for r in records),
                    f"Incorrect NdhH CSV dataset for {names}")
            require(sorted(r["observation_id"] for r in records if json.loads(r["summary_for"])) == sorted(ids),
                    f"NdhH CSV contributors differ for {names}")
            if preferred in ids:
                source, = [r for r in records if r["observation_id"] == alternate]
                require(float(source["effect"]) == values[alternate][1], "Raw alternate missing from NdhH export")

    body = dict(identifiers=[canonical], release_id=release_id)
    for path in ("/api/v2/evidence", "/api/v2/availability", "/api/v2/export?kind=observations&columns=full"):
        ordinary = post(path, body)
        for header in ("include", "exclude"):
            require(post(path, body, {"X-WIMP-Local-Diagnostic": header}) == ordinary,
                    f"Legacy request header changed scientific output on {path}")
    return dict(canonical=canonical, source=values, selected=expected(selected_ids), without_bez=expected(selected_ids[1:]))


def healthy(origin, release, release_id, requests):
    with connect(release) as db:
        expected = db.execute("SELECT feature_id,effect,m,bs,source_row FROM observations WHERE observation_id=?",
                              [SHARED]).fetchone()
        associations = db.execute("SELECT DISTINCT gene_id,method FROM links WHERE observation_id=? ORDER BY ALL",
                                  [SHARED]).fetchall()
        source = dict(db.execute("SELECT l.gene_id, list(DISTINCT o.observation_id ORDER BY o.observation_id) "
                                 "FROM links l JOIN observations o USING(observation_id) WHERE o.dataset_id='friso' "
                                 "AND o.summary_eligible AND l.gene_id IN (SELECT unnest(?)) GROUP BY l.gene_id",
                                 [list(LOCI)]).fetchall())
        effects = dict(db.execute("SELECT observation_id,effect FROM observations WHERE dataset_id='friso'").fetchall())
    require(expected and {r[0] for r in associations} == set(LOCI), "Missing Friso shared-locus scientific control")
    feature, effect, m, bs, source_row = expected
    first_v5 = "Zm00001eb038530"
    for ids in ([*LOCI], list(reversed(LOCI)), [LOCI[0]], [LOCI[1]], [LOCI[0], LOCI[0], LOCI[1]], [*LOCI, first_v5]):
        body = dict(release_id=release_id, identifiers=ids, datasets=["friso"], related=False)
        requested = list(dict.fromkeys(ids))
        queries = [g for g in requested if g != first_v5]  # This v5 lookup coalesces with the first v4 locus.
        selected = sorted(queries)
        methods = sorted({method for g, method in associations if g in selected})
        for path in ("/api/v1/evidence", "/api/v2/evidence"):
            data = fetch(origin, path, body, requests)
            require(data["release_id"] == release_id and [r["input"] for r in data["results"]] == queries,
                    f"Wrong evidence requests on {path}")
            for r in data["results"]:
                ids_in_mean = source[r["input"]]
                s = r["summary"]
                require(r["status"] == "resolved" and s["n"] == 1 and s["se"] is None
                        and sorted(s["observation_ids"]) == ids_in_mean and
                        math.isclose(s["mean"], mean(effects[k] for k in ids_in_mean), rel_tol=0, abs_tol=1e-14),
                        f"Wrong scientific summary for {r['input']}")
                points = [p for p in r["points"] if p["observation_id"] == SHARED]
                require(len(points) == 1 and points[0]["effect"] == effect and points[0]["gene_ids"] == [r["input"]],
                        "Per-query Friso point differs from the source")
        for path in ("/api/v1/export", "/api/v1/export?columns=full", "/api/v2/export?kind=observations&columns=full"):
            rows = [r for r in fetch(origin, path, body, requests) if r["observation_id"] == SHARED]
            require(len(rows) == 1 and json.loads(rows[0]["gene_ids"]) == selected and
                    json.loads(rows[0]["requested_identifiers"]) == requested and float(rows[0]["effect"]) == effect,
                    f"Wrong Friso observation on {path}")
            if "columns=full" in path:
                r = rows[0]
                require(json.loads(r["mapping_methods"]) == methods and json.loads(r["summary_for"]) == queries
                        and json.loads(r["requested_genes"]) == queries and r["feature_id"] == feature
                        and [route["selection_id"] for route in json.loads(r["lookup_provenance"])] == requested
                        and int(r["source_row"]) == source_row, f"Wrong Friso provenance on {path}")
        for path in ("/api/v2/measurements", "/api/v2/export?kind=measurements"):
            result = fetch(origin, path, body, requests)
            rows = result["measurements"] if isinstance(result, dict) else result
            rows = [r for r in rows if r["observation_id"] == SHARED]
            require(len(rows) == 2 and {r["cell_type"] for r in rows} == {"M", "BS"}, "Wrong Friso measurement grain")
            for r in rows:
                fields = [r[k] for k in ("gene_ids", "requested_identifiers")]
                if isinstance(result, list):
                    fields = [json.loads(value) for value in fields]
                else:
                    require([g["gene_id"] for g in r["source_loci"]] == sorted(LOCI)
                            and r["mapping_methods"] == methods, "Wrong Friso source mapping")
                require(fields == [selected, requested] and r["measurement_id"] == SHARED + ":" + r["cell_type"]
                        and float(r["value"]) == {"M": m, "BS": bs}[r["cell_type"]], "Wrong Friso measurement")
    empty = fetch(origin, "/api/v2/evidence", dict(body, identifiers=[LOCI[0]], datasets=[]), requests)["results"][0]
    require(empty["status"] == "resolved" and empty["points"] == [] and
            empty["summary"] == dict(n=0, mean=None, se=None, observation_ids=[]), "Wrong healthy empty result")
    return dict(observation_id=SHARED, source_row=source_row, feature_id=feature, effect=effect, m=m, bs=bs,
                summary_by_locus={g: mean(effects[k] for k in ids) for g, ids in source.items()})


def comparison_fallback(db, schema, origin, body, locations, requests):
    path = "/api/v2/query"
    phase = "comparison_support"
    data = fetch(origin, path, body, requests, phase=phase)
    seed_blocks = {locations[p["observation_id"]][0] for r in data["evidence"]["results"] for p in r["points"]}
    coverage = data["comparison_hits"] + data["comparison_family_members"]
    peers = sorted({r[2] for member in coverage for r in member["coverage"] if locations[r[2]][0] not in seed_blocks})
    require(peers, "No comparison-only block available for the restore control")
    peer = peers[0]
    block = int(locations[peer][0])
    require(re.fullmatch(r"[\w-]+", body["release_id"], re.ASCII), "Invalid fixture release ID")
    mask_where = f"WHERE release_id='{body['release_id']}' AND block_id={block}"
    removed = db.execute(f"DELETE FROM wimp_observation_support {mask_where}; SELECT ROW_COUNT()", schema)  # noqa: S608 -- validated fixture release and integer block in disposable restore
    require(removed == "1", "Missing healthy observation-support control")
    fallback = fetch(origin, path, body, requests, phase=phase)
    for field in ("comparison_hits", "comparison_family_members"):
        require(fallback[field] == data[field], "Block fallback changed scientific coverage for " + field)
    db.execute(f"DELETE FROM wimp_observation_blocks WHERE block_id={block}", schema)  # noqa: S608 -- validated fixture release and integer block in disposable restore
    fetch(origin, path, dict(body, include_comparison_support=False), requests, phase=phase)
    fetch(origin, path, body, requests, expected=503, phase=phase)
    return dict(seed=body["identifiers"][0], peer_observation=peer, block=block)


@contextmanager
def restored_candidate(args, work, receipt):
    """Import the ordered original dumps into a new socket-only instance and serve the archived PHP."""
    work.mkdir()
    release, manifest = restore_science(args.science_archive, work / "science", args.release_id)
    receipt["science_manifest_sha256"] = digest(release / "manifest.json")
    receipt["scientific_files"] = len(manifest["files"])
    extract(args.serving_archive, work / "serving")
    site = work / "wimp-public" / "release-annotation-a07"
    runtime = work / "wimp-private" / "annotation-a07" / "runtime"
    site.parent.mkdir()
    runtime.parent.mkdir(parents=True)
    (work / "serving/public").rename(site)
    (work / "serving/runtime").rename(runtime)
    receipt["runtime_sha256"] = {p.name: digest(p) for p in (site / "api/index.php", *sorted(runtime.glob("*.php")))}
    receipt["php_version"] = subprocess.check_output([args.php, "-r", "echo PHP_VERSION;"], text=True)  # noqa: S603 -- configured PHP interpreter with constant version probe
    with private_mariadb(work, args.mariadb_basedir) as (db, sock):
        receipt["database_version"] = db.execute("SELECT VERSION()")
        db.import_dump(args.parent_sql)
        db.import_dump(args.annotation_sql)
        db.import_dump(args.support_sql, args.schema)
        receipt["reconciliation"], locations = reconcile(db, args.schema, release, manifest)
        with serve_candidate(args.php, site, runtime, sock, args.schema, args.release_id) as origin:
            with urlopen(origin + "/readyz", timeout=10) as response:
                readiness = json.load(response)
            require(readiness == {"ok": True, "release_id": args.release_id}, "Restored PHP release is not ready")
            receipt["readiness"] = readiness
            yield release, db, sock, origin, locations


def qualify(args, work, receipt):
    artifacts = {"science": args.science_archive, "serving": args.serving_archive, "parent_sql": args.parent_sql,
                 "annotation_sql": args.annotation_sql, "support_sql": args.support_sql}
    receipt["artifacts"] = {k: {"file": p.name, "sha256": digest(p)} for k, p in artifacts.items()}
    requests = receipt["requests"]
    comparison = dict(release_id=args.release_id, identifiers=["SEVIR.1G338000"], related=True,
                      include_context_markers=True, include_comparison_support=True)
    with restored_candidate(args, work / "initial", receipt) as (release, db, _, origin, locations):
        receipt["ndhh"] = ndhh_control(lambda path, body, headers=None: fetch(origin, path, body, requests, headers=headers),
                                       release, args.release_id)
        receipt["healthy"] = healthy(origin, release, args.release_id, requests)
        fetch(origin, "/api/v2/query", comparison, requests)
        affected = []
        for related in (False, True):
            body = dict(release_id=args.release_id, identifiers=[LOCI[0]], datasets=["friso"], related=related)
            for path in OBSERVATION_PATHS:
                fetch(origin, path, body, requests)
                affected.append((path, body))
        baseline = list(requests)
        block = int(locations[SHARED][0])
        deleted = db.execute(f"DELETE FROM wimp_observation_blocks WHERE block_id={block}; SELECT ROW_COUNT()", args.schema)  # noqa: S608 -- validated fixture release and integer block in disposable restore
        require(deleted == "1", "Expected to remove exactly one referenced block from the private restore")
        receipt["removed_block"] = block
        for path, body in affected:
            fetch(origin, path, body, requests, expected=503, phase="damaged")

    # No state from the damaged database participates in the second import.
    recovered = receipt["recovery"] = {}
    with restored_candidate(args, work / "recovered", recovered) as (_, db, _, origin, locations):
        for field in ("reconciliation", "science_manifest_sha256", "scientific_files", "runtime_sha256"):
            require(receipt[field] == recovered[field], f"Fresh restore differs in {field}")
        recovered["byte_identical_responses"] = 0
        for prior in baseline:
            result = fetch(origin, prior["path"], prior["body"], requests, phase="recovered",
                               headers=prior.get("headers"))
            for field in ("status", "content_type", "content_disposition", "bytes", "sha256"):
                require(requests[-1][field] == prior[field], f"Recovered {field} differs on {prior['path']} for {prior['body']}")
            recovered["byte_identical_responses"] += 1
            if prior["path"] == "/api/v2/evidence" and prior["body"]["identifiers"] == list(LOCI):
                recovered["summaries"] = {r["input"]: r["summary"] for r in result["results"]}
        # Exercise this independent comparison-only fallback after capturing the intact recovery.
        receipt["comparison_fallback"] = comparison_fallback(db, args.schema, origin, comparison, locations, requests)
    require(all(digest(p) == receipt["artifacts"][k]["sha256"] for k, p in artifacts.items()), "Candidate changed during rehearsal")


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    for name in ("science-archive", "serving-archive", "parent-sql", "annotation-sql", "support-sql", "receipt"):
        parser.add_argument("--" + name, type=Path, required=True)
    parser.add_argument("--release-id", required=True)
    parser.add_argument("--schema", default="wimp_annotations_8022_weissmann_07")
    parser.add_argument("--php", default=os.environ.get("PHP_BIN") or shutil.which("php") or "php")
    parser.add_argument("--mariadb-basedir", type=Path, default=Path(os.environ.get("WIMP_MARIADB_BASEDIR", "/usr")))
    args = parser.parse_args()
    if not re.fullmatch(r"[a-z0-9][a-z0-9-]*", args.release_id) or not re.fullmatch(r"[a-z0-9_]+", args.schema):
        parser.error("Invalid release ID or schema")
    script = Path(__file__).resolve()
    sources = (script, script.with_name("observation_restore.py"), script.with_name("package.py"),
               script.parents[1] / "src/wimp/release_archive.py", script.parents[1] / "src/wimp/build.py")
    receipt = dict(passed=False, release_id=args.release_id, schema=args.schema, requests=[],
                   started_utc=datetime.now(timezone.utc).isoformat(), python_optimization=sys.flags.optimize,
                   verifier_sha256={p.name: digest(p) for p in sources})
    with args.receipt.open("x") as stream:
        json.dump(receipt, stream)
    try:
        with tempfile.TemporaryDirectory(prefix="wimp-restore-") as tmp:
            qualify(args, Path(tmp), receipt)
        receipt["passed"] = True
    except Exception as exc:
        receipt["error"] = str(exc)
        raise
    finally:
        receipt["finished_utc"] = datetime.now(timezone.utc).isoformat()
        tmp = args.receipt.with_suffix(args.receipt.suffix + ".tmp")
        tmp.write_text(json.dumps(receipt, indent=2) + "\n")
        tmp.replace(args.receipt)


if __name__ == "__main__":
    from wimp.runtime import check_release_runtime
    check_release_runtime()
    main()
