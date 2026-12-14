"""Bounded, authenticated, full hosted comparison; credentials/extracts stay local."""

import base64
import csv
import ftplib
import gzip
import hashlib
import io
import json
import math
import secrets
import ssl
import time
from pathlib import Path

import httpx2 as httpx

from .build import connect
from .identifiers import ALIAS_KEY_SQL
from .resources import packaged_sha256, packaged_text
from .service import EFFECT_ORIENTATION, Store, orient_evidence
from .visualisations import EVIDENCE_METADATA


QUERIES = {
    "wimp_datasets": "SELECT dataset_id,to_json(d) payload FROM datasets d ORDER BY dataset_id",
    "wimp_genes": "SELECT gene_id,species,to_json(g) payload FROM genes g ORDER BY gene_id",
    "wimp_aliases": f"SELECT {ALIAS_KEY_SQL} search_key,gene_id,method,min(alias) alias FROM aliases GROUP BY ALL ORDER BY search_key,gene_id,method",  # noqa: S608 -- constant alias-key SQL expression, no user input
    "wimp_links": "SELECT DISTINCT gene_id,observation_id,method FROM links ORDER BY gene_id,observation_id,method",
    "wimp_observations": """SELECT observation_id,dataset_id,species,
      1+((row_number() OVER(ORDER BY observation_id)-1)//250) block_id,
      (row_number() OVER(ORDER BY observation_id)-1)%250 record_index FROM observations ORDER BY observation_id""",
    "wimp_observation_blocks": "SELECT to_json(o) payload FROM observations o ORDER BY observation_id",
}


def same(left, right):
    """JSON-semantic comparison: strict types except equivalent numeric encodings."""
    if isinstance(left, dict) and isinstance(right, dict):
        return left.keys() == right.keys() and all(same(left[k], right[k]) for k in left)
    if isinstance(left, list) and isinstance(right, list):
        return len(left) == len(right) and all(same(a, b) for a, b in zip(left, right, strict=True))
    if isinstance(left, bool) or isinstance(right, bool):
        return type(left) is type(right) and left == right
    return left == right


def request(client, url, **kwargs):
    # These endpoints only read data, so a broken connection can safely retry.
    for attempt in range(3):
        try:
            result = client.post(url, **kwargs)
            result.raise_for_status()
            return result
        except httpx.TransportError:
            if attempt == 2:
                raise
            time.sleep(0.5)


def compare_table(con, table, pages):
    cursor = con.execute(QUERIES[table])
    fields = [d[0] for d in cursor.description]
    count = 0
    mismatches = 0
    first_mismatches = []
    digest = hashlib.sha256()
    for rows in pages:
        for record in rows:
            if table == "wimp_observation_blocks":
                decoded = json.loads(gzip.decompress(base64.b64decode(record["payload"])))
                expected = [json.loads(r[0]) for r in cursor.fetchmany(250)]
                ok = (
                    same(decoded, expected)
                    and int(record["record_count"]) == len(decoded)
                    and int(record["block_id"]) == count // 250 + 1
                )
                units = len(decoded)
                canonical = decoded
            else:
                row = cursor.fetchone()
                expected = dict(zip(fields, row, strict=True)) if row is not None else None
                actual = dict(record)
                if "payload" in actual:
                    actual["payload"] = json.loads(gzip.decompress(base64.b64decode(actual["payload"])))
                    if expected is not None:
                        expected["payload"] = json.loads(expected["payload"])
                for name in ("block_id", "record_index"):
                    if name in actual:
                        actual[name] = int(actual[name])
                ok = same(actual, expected)
                units = 1
                canonical = actual
            if not ok:
                mismatches += 1
                if len(first_mismatches) < 10:
                    first_mismatches.append(count)
            digest.update(
                json.dumps(canonical, sort_keys=True, separators=(",", ":"), ensure_ascii=False).encode() + b"\n"
            )
            count += units
    remaining = cursor.fetchone() is not None
    return dict(
        status="Pass" if not mismatches and not remaining else "Fail",
        compared_records=count,
        mismatch_records_or_blocks=mismatches,
        missing_trailing_records=remaining,
        first_mismatch_offsets=first_mismatches,
        hosted_semantic_sha256=digest.hexdigest(),
    )


def hosted_audit(release, credentials, origin, output):
    config = json.loads(Path(credentials).read_text())
    token = secrets.token_urlsafe(32)
    name = "wimp-validation-" + secrets.token_hex(12) + ".php"
    remote = "/public_html/api/" + name
    endpoint = "https://plantenergy.com.au/api/" + name
    manifest = json.loads((release / "manifest.json").read_text())
    result = dict(status="Not run", origin=origin, helper_removed=False, tables={}, public_api_cases=[])
    membership_records = []
    con = connect(release)
    ftp = ftplib.FTP_TLS(context=ssl.create_default_context(), timeout=60)  # noqa: S321 -- explicit FTPS with certificate verification and protected data channel
    installed = False
    try:
        ftp.connect(config["host"], config["port"])
        ftp.login(config["username"], config["password"])
        ftp.prot_p()
        body = (
            packaged_text("validation_hosted.php", "scripts/validation_hosted.php")
            .replace("TOKEN_HASH", hashlib.sha256(token.encode()).hexdigest())
        )
        ftp.storbinary("STOR " + remote, io.BytesIO(body.encode()))
        installed = True
        with httpx.Client(timeout=55, headers={"X-Validation-Token": token}) as client:
            unauthorized = httpx.post(endpoint, timeout=30)
            if unauthorized.status_code != 404:
                raise ValueError("Audit helper accepts unauthorized requests")
            before = request(client, endpoint).json()
            if before["manifest"] != manifest:
                raise ValueError("Hosted manifest differs from archived release")
            if before["backend_sha256"] != packaged_sha256("php_shared/backend.php", "hosting/shared/backend.php"):
                raise ValueError("Hosted PHP implementation differs from the audited code")
            result["backend_sha256"] = before["backend_sha256"]
            result["initial_counts"] = before["counts"]
            for table in QUERIES:
                print("Hosted audit:", table, flush=True)

                def pages(table=table):
                    offset = 0
                    while offset < before["counts"][table]:
                        page = request(client, endpoint, params={"table": table, "offset": offset}).json()
                        if (
                            page["release_id"] != manifest["release_id"]
                            or not page["rows"]
                            or page["next_offset"] <= offset
                        ):
                            raise ValueError("Release changed or hosted stream truncated")
                        yield page["rows"]
                        offset = page["next_offset"]
                    if offset != before["counts"][table]:
                        raise ValueError("Hosted table count changed")

                result["tables"][table] = compare_table(con, table, pages())
            after = request(client, endpoint).json()
            if after != before:
                raise ValueError("Hosted release or counts changed during comparison")
        store = Store(release)
        with httpx.Client(timeout=60) as public:
            selections = [
                dict(identifiers=["PGR5", "RBCL", "PEPC1", "NdhH"]),
                dict(identifiers=["PGR5"], species=["Sv"]),
                dict(identifiers=["PGR5"], datasets=[]),
                dict(identifiers=["PGR5"], loci=[]),
                dict(identifiers=["PGR5", "PGR5"], related=False),
                dict(identifiers=["unknown_gene"]),
            ]
            for selection in selections:
                selection["release_id"] = manifest["release_id"]
                actual = request(public, origin + "/api/v1/evidence", json=selection).json()
                expected = store.evidence(
                    selection["identifiers"],
                    selection.get("species", list(EVIDENCE_METADATA["species"])),
                    selection.get("datasets", [d["dataset_id"] for d in store.datasets]),
                    selection.get("loci"),
                    selection.get("related", True),
                )
                if actual.get("effect_orientation") == EFFECT_ORIENTATION:
                    orient_evidence(expected)
                ok = actual["release_id"] == expected["release_id"] and len(actual["results"]) == len(
                    expected["results"]
                )
                for a, e in zip(actual["results"], expected["results"], strict=True):
                    ok &= a["status"] == e["status"] and same(
                        {r["observation_id"]: r for r in a["points"]}, {r["observation_id"]: r for r in e["points"]}
                    )
                    ok &= (
                        a["summary"]["n"] == e["summary"]["n"]
                        and a["summary"]["observation_ids"] == e["summary"]["observation_ids"]
                    )
                    for field in ("mean", "se"):
                        av, ev = a["summary"][field], e["summary"][field]
                        ok &= (
                            (av is ev)
                            if ev is None
                            else av is not None and math.isclose(av, ev, abs_tol=1e-12, rel_tol=1e-12)
                        )
                rows = list(
                    csv.DictReader(io.StringIO(request(public, origin + "/api/v1/export", json=selection).text))
                )
                ids = {p["observation_id"] for r in expected["results"] for p in r["points"]}
                ok &= len(rows) == len(ids) and {r["observation_id"] for r in rows} == ids
                # The CSV summary_for field must include exactly those requests
                # whose API membership records include each observation.
                membership = {oid: [] for oid in ids}
                for r in expected["results"]:
                    for oid in r["summary"]["observation_ids"]:
                        membership[oid].append(r["input"])
                for row in rows:
                    ok &= json.loads(row["summary_for"]) == membership[row["observation_id"]]
                for row in rows:
                    membership_records.append(
                        dict(
                            case=len(result["public_api_cases"]) + 1,
                            observation_id=row["observation_id"],
                            dataset_id=row["dataset_id"],
                            requested_genes=row["requested_genes"],
                            summary_for=row["summary_for"],
                        )
                    )
                result["public_api_cases"].append(
                    dict(selection=selection, status="Pass" if ok else "Fail", csv_rows=len(rows))
                )
        passed = all(t["status"] == "Pass" for t in result["tables"].values()) and all(
            c["status"] == "Pass" for c in result["public_api_cases"]
        )
        result["status"] = "Pass" if passed else "Fail"
    except (OSError, ValueError, KeyError, httpx.HTTPError, ftplib.Error) as exc:
        result.update(status="Fail", error=str(exc))
    finally:
        if installed:
            try:
                # Reconnect: the bounded full audit can outlive FTP's idle timer.
                try:
                    ftp.quit()
                except ftplib.all_errors:
                    pass
                ftp = ftplib.FTP_TLS(context=ssl.create_default_context(), timeout=45)  # noqa: S321 -- explicit FTPS with certificate verification and protected data channel
                ftp.connect(config["host"], config["port"])
                ftp.login(config["username"], config["password"])
                ftp.prot_p()
                ftp.delete(remote)
                result["helper_removed"] = (
                    httpx.post(endpoint, headers={"X-Validation-Token": token}, timeout=30).status_code == 404
                )
            except (httpx.HTTPError, *ftplib.all_errors):
                result["helper_removed"] = False
        try:
            ftp.quit()
        except ftplib.all_errors:
            pass
        con.close()
    if not result["helper_removed"]:
        result["status"] = "Fail"
    with (output / "hosted-membership.csv").open("w", newline="") as h:
        fields = ["case", "observation_id", "dataset_id", "requested_genes", "summary_for"]
        writer = csv.DictWriter(h, fieldnames=fields)
        writer.writeheader()
        writer.writerows(membership_records)
    result["transformations"] = {
        "aliases": "lowercase and Greek normalization; one row per (search_key,gene,method), minimum spelling",
        "links_memberships_relations": "distinct primary-key rows",
        "payloads": "lossless gzip JSON; semantic equality, all original fields",
        "observation_lookup": "250 rows per block, observation_id sort order",
        "release_history": "current manifest checked exactly; older release markers are allowed",
    }
    return result
