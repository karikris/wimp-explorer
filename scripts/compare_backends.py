"""Source-backed cross-backend comparison between native Python and prepared PHP/MariaDB serving stacks."""

from __future__ import annotations

import argparse
import csv
from contextlib import closing
from decimal import Decimal
import hashlib
import io
import json
import math
from pathlib import Path
from urllib.request import Request, urlopen

import pyarrow.parquet as pq

from wimp.adapters import CALACE_CORRECTIONS
from wimp.build import connect
from wimp.exports import COMPACT_FIELDS
from wimp.expression_contract import dataset_selection
from wimp.identifiers import ALIAS_KEY_SQL, normalized
from wimp.service import EFFECT_COLUMN, Store, december_summary, export_semantics
from wimp.visualisations import EVIDENCE_METADATA


class BackendHttpClient:
    """Minimal loopback HTTP JSON/CSV client with zero extra dependencies."""

    def __init__(self, base_url: str, timeout: float = 30.0):
        if not base_url.startswith(("http://", "https://")):
            raise ValueError(f"Unsupported backend origin scheme: {base_url!r}")
        self.base_url = base_url.rstrip("/")
        self.timeout = timeout

    def get_json(self, path: str) -> dict:
        req = Request(self.base_url + path, method="GET")  # noqa: S310 -- http(s) scheme validated in __init__
        with urlopen(req, timeout=self.timeout) as resp:  # noqa: S310 -- http(s) scheme validated in __init__
            if resp.status != 200:
                raise ValueError(f"GET {path} returned HTTP {resp.status}")
            return json.loads(resp.read().decode("utf-8"))

    def post_json(self, path: str, body: dict) -> dict:
        data = json.dumps(body).encode("utf-8")
        req = Request(  # noqa: S310 -- http(s) scheme validated in __init__
            self.base_url + path,
            data=data,
            headers={"Content-Type": "application/json"},
            method="POST",
        )
        with urlopen(req, timeout=self.timeout) as resp:  # noqa: S310 -- http(s) scheme validated in __init__
            if resp.status != 200:
                raise ValueError(f"POST {path} returned HTTP {resp.status}")
            return json.loads(resp.read().decode("utf-8"))

    def post_csv(self, path: str, body: dict) -> tuple[str, dict[str, str]]:
        data = json.dumps(body).encode("utf-8")
        req = Request(  # noqa: S310 -- http(s) scheme validated in __init__
            self.base_url + path,
            data=data,
            headers={"Content-Type": "application/json"},
            method="POST",
        )
        with urlopen(req, timeout=self.timeout) as resp:  # noqa: S310 -- http(s) scheme validated in __init__
            if resp.status != 200:
                raise ValueError(f"POST {path} returned HTTP {resp.status}")
            headers = {k.lower(): v for k, v in resp.headers.items()}
            return resp.read().decode("utf-8"), headers


def _load_release_truth(release: Path) -> dict:
    manifest = json.loads((release / "manifest.json").read_text(encoding="utf-8"))
    links_by_obs: dict[str, list[str]] = {}
    for row in pq.ParquetFile(release / "links.parquet").read().to_pylist():
        links_by_obs.setdefault(row["observation_id"], []).append(row["gene_id"])
    for oid in links_by_obs:
        links_by_obs[oid] = sorted(set(links_by_obs[oid]))

    obs_by_id: dict[str, dict] = {}
    obs_by_ds: dict[str, list[dict]] = {}
    for part in sorted(release.glob("observations/*/*.parquet")):
        for row in pq.ParquetFile(part).read().to_pylist():
            entry = dict(row)
            entry["gene_ids"] = links_by_obs.get(entry["observation_id"], [])
            if entry["observation_id"] in obs_by_id:
                raise ValueError(f"Duplicate source observation {entry['observation_id']}")
            obs_by_id[entry["observation_id"]] = entry
            obs_by_ds.setdefault(entry["dataset_id"], []).append(entry)

    return {"release": release, "manifest": manifest, "links_by_obs": links_by_obs, "obs_by_id": obs_by_id, "obs_by_ds": obs_by_ds}


def _close_or_equal(a, b, tol: float = 1e-9) -> bool:
    if a is None or b is None:
        return a is b
    if isinstance(a, (int, float)) and isinstance(b, (int, float)) and not isinstance(a, bool) and not isinstance(b, bool):
        return math.isclose(float(a), float(b), rel_tol=tol, abs_tol=tol)
    return a == b


def _normalize_points(result: dict) -> dict[str, dict]:
    by_oid = {}
    for p in result.get("points", []):
        by_oid[p["observation_id"]] = p
    return by_oid


def _compare_evidence_results(left_client, right_client, payload: dict) -> tuple[dict, dict]:
    left = left_client.post_json("/api/v2/evidence", payload)
    right = right_client.post_json("/api/v2/evidence", payload)
    if payload.get("release_id") and left.get("release_id") != payload["release_id"]:
        raise ValueError("Evidence response belongs to a different candidate release")
    if left.get("release_id") != right.get("release_id"):
        raise ValueError(f"Release ID mismatch between backends: {left.get('release_id')} vs {right.get('release_id')}")
    if len(left["results"]) != len(right["results"]):
        raise ValueError("Backend result count mismatch")
    return left, right


def check_contributor_ids(left_client, right_client, truth: dict, identifier: str) -> dict:
    """Compare contributor IDs, resolved loci, and December summary means across both backends and Parquet truth."""
    public = truth["manifest"]["public_datasets"]
    with connect(truth["release"], alias_sources=public) as con:
        genes = {row[0] for row in con.execute(
            f"SELECT DISTINCT gene_id FROM aliases WHERE {ALIAS_KEY_SQL} = ?",  # noqa: S608 -- fixed repository SQL fragment
            [normalized(identifier)],
        ).fetchall()}
    if not genes:
        raise ValueError(f"Contributor probe {identifier!r} needs a release-backed alias or gene ID")
    # An explicit list makes the source comparison independent of runtime selection defaults.
    payload = {"identifiers": [identifier], "related": False, "datasets": public,
               "release_id": truth["manifest"]["release_id"]}
    left, right = _compare_evidence_results(left_client, right_client, payload)
    lr = left["results"][0]
    rr = right["results"][0]
    if lr["status"] != rr["status"]:
        raise ValueError(f"Status mismatch for {identifier}: {lr['status']} vs {rr['status']}")

    l_contrib = sorted(lr["summary"]["observation_ids"])
    r_contrib = sorted(rr["summary"]["observation_ids"])
    if l_contrib != r_contrib:
        raise ValueError(f"Contributor ID mismatch for {identifier}: {l_contrib} vs {r_contrib}")
    if not _close_or_equal(lr["summary"].get("mean"), rr["summary"].get("mean")):
        raise ValueError(f"Summary mean mismatch for {identifier}: {lr['summary']} vs {rr['summary']}")

    if lr["status"] != "resolved" or any(set(result["seed_genes"]) != genes for result in (lr, rr)):
        raise ValueError(f"Resolved loci differ from Parquet aliases for {identifier}")
    # Derive the expected set from all source links, including rows omitted by both servers.
    source_rows = []
    for dataset in public:
        for row in truth["obs_by_ds"].get(dataset, []):
            loci = genes.intersection(row["gene_ids"])
            if loci:
                source_rows.append(dict(row, gene_ids=sorted(loci)))
    expected_summary = december_summary(source_rows)
    if not expected_summary["observation_ids"] or l_contrib != sorted(expected_summary["observation_ids"]):
        raise ValueError(f"Contributor IDs differ from Parquet truth for {identifier}")
    if not _close_or_equal(lr["summary"].get("mean"), expected_summary.get("mean")):
        raise ValueError(
            f"Backend summary mean {lr['summary'].get('mean')} differs from Parquet truth {expected_summary.get('mean')}"
        )
    return {"identifier": identifier, "contributors": l_contrib, "mean": lr["summary"].get("mean")}


def check_reversed_friso_locus_order(left_client, right_client, truth: dict, friso_feature_id: str) -> dict:
    """Verify multi-locus Friso observations preserve exact deterministic locus order even when queried in reversed order."""
    friso_rows = [r for r in truth["obs_by_ds"].get("friso", []) if str(r["feature_id"]) == str(friso_feature_id)]
    if not friso_rows:
        raise ValueError(f"Friso feature {friso_feature_id!r} not found in release Parquet truth")
    target_row = friso_rows[0]
    expected_genes = sorted(target_row["gene_ids"])
    if len(expected_genes) < 2:
        raise ValueError(f"Friso feature {friso_feature_id!r} requires >=2 linked loci to test locus order")

    oid = target_row["observation_id"]
    forward_payload = {"identifiers": expected_genes, "datasets": ["friso"], "related": False}
    reversed_payload = {"identifiers": list(reversed(expected_genes)), "datasets": ["friso"], "related": False}

    # Verify /api/v2/evidence returns identical per-result gene_ids and feature_id across both backends.
    left, right = _compare_evidence_results(left_client, right_client, reversed_payload)
    observed_genes: set[str] = set()
    for lr, rr in zip(left["results"], right["results"], strict=True):
        l_pt = _normalize_points(lr).get(oid)
        r_pt = _normalize_points(rr).get(oid)
        if not l_pt or not r_pt:
            raise ValueError(f"Friso observation {oid} missing from backend query response for {lr['input']}")
        if l_pt.get("gene_ids") != r_pt.get("gene_ids"):
            raise ValueError(f"Friso locus order differs between backends for {oid}: {l_pt.get('gene_ids')} vs {r_pt.get('gene_ids')}")
        if str(l_pt["feature_id"]) != str(target_row["feature_id"]) or str(r_pt["feature_id"]) != str(target_row["feature_id"]):
            raise ValueError(f"Friso feature_id mismatch for {oid}")
        observed_genes.update(l_pt.get("gene_ids", []))
    if sorted(observed_genes) != expected_genes:
        raise ValueError(f"Friso locus set differs from Parquet truth for {oid}: {sorted(observed_genes)} vs {expected_genes}")

    # Verify merged CSV export preserves deterministic sorted gene_ids order even when queried in reversed locus order.
    l_fwd_csv, _ = left_client.post_csv("/api/v2/export?kind=observations", forward_payload)
    l_rev_csv, _ = left_client.post_csv("/api/v2/export?kind=observations", reversed_payload)
    r_rev_csv, _ = right_client.post_csv("/api/v2/export?kind=observations", reversed_payload)
    l_fwd_rows = list(csv.DictReader(io.StringIO(l_fwd_csv)))
    l_rev_rows = list(csv.DictReader(io.StringIO(l_rev_csv)))
    r_rev_rows = list(csv.DictReader(io.StringIO(r_rev_csv)))
    l_fwd_row = next((r for r in l_fwd_rows if r.get("observation_id") == oid), None)
    l_rev_row = next((r for r in l_rev_rows if r.get("observation_id") == oid), None)
    r_rev_row = next((r for r in r_rev_rows if r.get("observation_id") == oid), None)
    if not l_fwd_row or not l_rev_row or not r_rev_row:
        raise ValueError(f"Friso observation {oid} missing from merged observations CSV export")
    def _parse_gene_ids_cell(cell: str | None) -> list[str]:
        if not cell:
            return []
        if cell.startswith("["):
            return json.loads(cell)
        return [item.strip() for item in cell.split(";") if item.strip()]

    l_fwd_genes = _parse_gene_ids_cell(l_fwd_row.get("gene_ids"))
    l_rev_genes = _parse_gene_ids_cell(l_rev_row.get("gene_ids"))
    r_rev_genes = _parse_gene_ids_cell(r_rev_row.get("gene_ids"))
    if l_rev_genes != r_rev_genes or l_rev_genes != l_fwd_genes:
        raise ValueError(
            f"Friso merged locus order drifted under reversed query for {oid}: "
            f"left_fwd={l_fwd_genes!r}, left_rev={l_rev_genes!r}, right_rev={r_rev_genes!r}"
        )
    if l_rev_genes != expected_genes:
        raise ValueError(f"Friso merged gene_ids {l_rev_genes!r} != expected {expected_genes!r}")
    return {"observation_id": oid, "feature_id": target_row["feature_id"], "gene_ids": expected_genes}


def check_one_sided_abundance(left_client, right_client, truth: dict, gene_id: str, dataset_id: str,
                              observation_id: str | None = None) -> dict:
    """Verify M_only / BS_only observations retain abundances, report status, and are excluded from summary."""
    candidates = [
        r for r in truth["obs_by_ds"].get(dataset_id, [])
        if gene_id in r["gene_ids"] and r.get("status") in {"M_only", "BS_only"}
        and (observation_id is None or r["observation_id"] == observation_id)
    ]
    if not candidates:
        raise ValueError(f"No one-sided (M_only/BS_only) Parquet observation found for {gene_id} in {dataset_id}")
    src = candidates[0]
    oid = src["observation_id"]

    payload = {"identifiers": [gene_id], "datasets": [dataset_id], "related": False}
    left, right = _compare_evidence_results(left_client, right_client, payload)
    l_pt = _normalize_points(left["results"][0]).get(oid)
    r_pt = _normalize_points(right["results"][0]).get(oid)
    if not l_pt or not r_pt:
        raise ValueError(f"One-sided observation {oid} missing from backend response")
    for field in ("status", "m", "bs", "effect", "contributes_to_summary"):
        if not _close_or_equal(l_pt.get(field), r_pt.get(field)):
            raise ValueError(f"One-sided field {field!r} mismatch for {oid}: {l_pt.get(field)} vs {r_pt.get(field)}")
    for field in ("m", "bs", "effect"):
        if not _close_or_equal(l_pt.get(field), src[field]):
            raise ValueError(f"One-sided field {field} differs from Parquet truth for {oid}")
    if l_pt["status"] != src["status"] or l_pt.get("contributes_to_summary") is not False:
        raise ValueError(f"One-sided observation {oid} has invalid status or leaked into summary")
    return {"observation_id": oid, "status": l_pt["status"], "m": l_pt.get("m"), "bs": l_pt.get("bs")}


def check_nix_exclusions(left_client, right_client, truth: dict, gene_id: str, dataset_id: str = "nix2026_ribaq_ml") -> dict:
    """Verify Nix T1 QC-flagged or untested rows are excluded from summary and consistent across backends."""
    rows = [r for r in truth["obs_by_ds"].get(dataset_id, []) if gene_id in r["gene_ids"]]
    if not rows:
        raise ValueError(f"No Nix Parquet rows found for {gene_id} in {dataset_id}")

    payload = {"identifiers": [gene_id], "datasets": [dataset_id], "related": False, "include_qc": False}
    left, right = _compare_evidence_results(left_client, right_client, payload)
    lr = left["results"][0]
    rr = right["results"][0]
    if sorted(lr["summary"]["observation_ids"]) != sorted(rr["summary"]["observation_ids"]):
        raise ValueError(f"Nix exclusion contributor mismatch for {gene_id}")

    l_pts = _normalize_points(lr)
    r_pts = _normalize_points(rr)
    if set(l_pts) != set(r_pts):
        raise ValueError(f"Nix observation set mismatch for {gene_id}: {set(l_pts)} vs {set(r_pts)}")

    expected_ids = {row["observation_id"] for row in rows}
    if set(l_pts) != expected_ids:
        raise ValueError(f"Nix observation set differs from Parquet truth for {gene_id}")
    excluded_count = 0
    for src in rows:
        oid = src["observation_id"]
        raw = json.loads(src["source_json"])
        t1 = (raw.get("qc_tier") or src.get("qc_tier")) == "T1"
        excluded = t1 or src.get("summary_eligible") is False
        excluded_count += excluded
        for point, result in ((l_pts[oid], lr), (r_pts[oid], rr)):
            if t1 and (point.get("contributes_to_summary") is not False or point.get("effect_display_eligible") is not False):
                raise ValueError(f"Nix T1 observation {oid} was not withheld when include_qc=false")
            if excluded and (point.get("contributes_to_summary") is not False or oid in result["summary"]["observation_ids"]):
                raise ValueError(f"Nix untested/ineligible observation {oid} leaked into summary")
    if not excluded_count:
        raise ValueError(f"Nix probe {gene_id!r} does not exercise a source-backed exclusion")
    return {"gene_id": gene_id, "dataset_id": dataset_id, "observations_checked": len(l_pts)}


def check_five_documented_wimp_q_value_rescalings(left_client, right_client, truth: dict, feature_ids: list[str] | None = None) -> dict:
    """Verify the five documented WIMP q-value rescalings in Calace match Parquet truth across both backends."""
    calace_rows = truth["obs_by_ds"].get("calace", [])
    expected_rows = []
    for row in calace_rows:
        raw = json.loads(row["source_json"]) if row.get("source_json") else {}
        key = (str(row["feature_id"]).upper(), raw.get("acc"))
        if key in CALACE_CORRECTIONS:
            if feature_ids is None or row["feature_id"] in feature_ids or row["feature_id"].upper() in {f.upper() for f in feature_ids}:
                expected_rows.append((row, CALACE_CORRECTIONS[key]))
    if not expected_rows:
        raise ValueError("No documented WIMP q-value rescaling rows found in Calace Parquet truth")

    checked = []
    for src, raw_q in expected_rows:
        gid = src["gene_ids"][0] if src["gene_ids"] else src["feature_id"]
        payload = {"identifiers": [gid], "datasets": ["calace"], "related": False}
        left, right = _compare_evidence_results(left_client, right_client, payload)
        oid = src["observation_id"]
        l_pt = _normalize_points(left["results"][0]).get(oid)
        r_pt = _normalize_points(right["results"][0]).get(oid)
        if not l_pt or not r_pt:
            raise ValueError(f"Calace rescaled observation {oid} missing from backend response")
        expected_q = raw_q / 1000.0
        for label, pt in (("left", l_pt), ("right", r_pt)):
            if not _close_or_equal(pt.get("q"), expected_q):
                raise ValueError(f"{label} backend q mismatch for {oid}: {pt.get('q')} != {expected_q}")
            if not _close_or_equal(pt.get("p"), src.get("p")) or not _close_or_equal(pt.get("effect"), src.get("effect")):
                raise ValueError(f"{label} backend altered source p/effect on rescaled Calace row {oid}")
            if pt.get("significance") != "not_significant":
                raise ValueError(f"{label} backend altered significance on rescaled Calace row {oid}: {pt.get('significance')}")
        checked.append({"observation_id": oid, "feature_id": src["feature_id"], "accession": json.loads(src["source_json"])["acc"],
                        "raw_q": raw_q, "rescaled_q": expected_q})
    return {"checked_count": len(checked), "rows": checked}


def _csv_source(truth: dict, payload: dict) -> tuple[dict, dict]:
    """Read the default direct-view contract locally and derive its physical rows from Parquet."""
    if payload.get("related") is not False or set(payload) - {"identifiers", "related", "release_id", "datasets"}:
        raise ValueError("CSV qualification requires a direct identifier probe with default or explicit datasets")
    if payload.get("release_id", truth["manifest"]["release_id"]) != truth["manifest"]["release_id"]:
        raise ValueError("CSV request belongs to a different candidate release")
    with closing(Store(truth["release"])) as store:
        selection = dataset_selection(store.manifest, store.public_dataset_ids, store.default_datasets, payload.get("datasets"))
        datasets = {ds["dataset_id"] for ds in store.datasets if ds["assay"] != "Marker"}
        resolutions = store.resolve_many(payload["identifiers"])
        loci = {gene["gene_id"] for result in resolutions if result["status"] == "resolved" for gene in result["candidates"]}

    expected = {}
    for dataset in datasets.intersection(selection["datasets"]):
        for row in truth["obs_by_ds"].get(dataset, []):
            matched = loci.intersection(row["gene_ids"])
            if not matched or row["species"] not in EVIDENCE_METADATA["species"]:
                continue
            values = {field: row.get(field) for field in ("m", "m_se", "bs", "bs_se", "effect")}
            values.update(q_value=row.get("q"))
            values[EFFECT_COLUMN] = row["effect"] if row["effect_semantics"] in {"direct", "XTAIL log2(BS/M TE)"} else None
            expected[row["observation_id"]] = {
                "dataset_id": dataset, "species": row["species"], "gene_ids": sorted(matched),
                "effect_semantics": export_semantics(row), "status": row.get("status") or "",
                **{key: Decimal(str(value)) if value is not None else "" for key, value in values.items()},
            }
    if not expected:
        raise ValueError("CSV qualification needs a nonempty source-backed selection")
    return selection, expected


def check_csv_selection_replay(left_client, right_client, payload: dict, truth: dict) -> dict:
    """Compare a real selection to release rows, then replay its exact bytes independently on each reader."""
    expected_selection, expected_rows = _csv_source(truth, payload)
    left_csv, left_headers = left_client.post_csv("/api/v2/export?kind=observations", payload)
    right_csv, right_headers = right_client.post_csv("/api/v2/export?kind=observations", payload)

    def records(data):
        reader = csv.DictReader(io.StringIO(data))
        fields = reader.fieldnames or []
        if not set(COMPACT_FIELDS).issubset(fields) or len(set(fields)) != len(fields):
            raise ValueError("CSV export header is incomplete or ambiguous")
        rows = {}
        for row in reader:
            if None in row or None in row.values() or not row["observation_id"] or row["observation_id"] in rows:
                raise ValueError("CSV export rows differ or contain an incomplete or duplicate observation")
            # PHP and Python use different JSON whitespace and number spelling in CSV cells.
            for key in ("gene_ids", "requested_identifiers", "resolved_wimp_ids", "v5_gene_ids", "mapping_status", "lookup_provenance"):
                if key in row and row[key]:
                    row[key] = json.loads(row[key])
            for key in ("m", "m_se", "bs", "bs_se", "effect", EFFECT_COLUMN, "q_value"):
                if key in row and row[key]:
                    row[key] = Decimal(row[key])
            rows[row["observation_id"]] = row
        if not rows:
            raise ValueError("CSV selection replay needs at least one observation")
        return fields, rows

    fields, left_rows = records(left_csv)
    right_fields, right_rows = records(right_csv)
    if fields != right_fields:
        raise ValueError("CSV export header differs between backends")
    if left_rows != right_rows:
        raise ValueError("CSV export rows differ between backends")

    if left_rows.keys() != expected_rows.keys():
        raise ValueError("CSV observation IDs differ from release Parquet")
    for oid, expected in expected_rows.items():
        for key, value in expected.items():
            if left_rows[oid][key] != value:
                raise ValueError(f"CSV {key} differs from release Parquet for {oid}")

    def provenance(headers):
        raw = headers.get("x-wimp-selection")
        if not raw:
            raise ValueError("CSV export missing X-WIMP-Selection")
        selection = json.loads(raw)
        if selection != expected_selection or any(row["release_id"] != selection["release_id"] for row in left_rows.values()):
            raise ValueError("X-WIMP-Selection differs from release dataset policy or row identity")
        return selection

    selection = provenance(left_headers)
    if provenance(right_headers) != selection:
        raise ValueError("X-WIMP-Selection differs between backends")
    replay_payload = {k: v for k, v in payload.items() if k not in {"datasets", "selection_revision"}}
    replay_payload["replay"] = selection
    for client, original in ((left_client, left_csv), (right_client, right_csv)):
        replay_csv, replay_headers = client.post_csv("/api/v2/export?kind=observations", replay_payload)
        if replay_csv != original or provenance(replay_headers) != selection:
            raise ValueError("CSV selection replay drifted from original export")
    return {"header_columns": len(fields), "data_rows": len(left_rows), "replayed": True, "selection": selection,
            "source_datasets": sorted({row["dataset_id"] for row in expected_rows.values()})}


def compare_backends(
    release: Path,
    left_client,
    right_client,
    *,
    contributor_id: str = "PEPC1",
    friso_feature: str = "8",
    one_sided_gene: str | None = None,
    one_sided_dataset: str | None = None,
    one_sided_observation: str | None = None,
    nix_gene: str | None = None,
    nix_dataset: str = "nix2026_ribaq_ml",
    calace_features: list[str] | None = None,
    csv_identifiers: list[str] | None = None,
) -> dict:
    truth = _load_release_truth(release)
    manifest = truth["manifest"]
    for client in (left_client, right_client):
        metadata = client.get_json("/api/v2/release")
        if (metadata.get("release_id") != manifest["release_id"] or not manifest.get("files")
                or metadata.get("files") != manifest["files"]):
            raise ValueError("Served release ID or file inventory differs from candidate manifest")
    report: dict[str, object] = {
        "release_id": manifest["release_id"],
        "science_manifest_sha256": hashlib.sha256((release / "manifest.json").read_bytes()).hexdigest(),
        "contributor_ids": check_contributor_ids(left_client, right_client, truth, contributor_id),
        "reversed_friso_locus_order": check_reversed_friso_locus_order(left_client, right_client, truth, friso_feature),
        "five_documented_wimp_q_value_rescalings": check_five_documented_wimp_q_value_rescalings(
            left_client, right_client, truth, calace_features
        ),
    }
    csv_payload = {"identifiers": csv_identifiers or [contributor_id], "related": False, "release_id": manifest["release_id"]}
    default_csv = check_csv_selection_replay(left_client, right_client, csv_payload, truth)
    report["csv_selection_replay"] = default_csv
    report["csv_explicit_selection_replay"] = check_csv_selection_replay(
        left_client, right_client, {**csv_payload, "datasets": default_csv["source_datasets"][:1]}, truth,
    )
    if one_sided_observation is not None:
        if one_sided_gene is not None or one_sided_dataset is not None:
            raise ValueError("Supply the one-sided observation ID alone, or the gene and dataset together")
        source = truth["obs_by_id"][one_sided_observation]
        one_sided_dataset = source["dataset_id"]
        if not source["gene_ids"]:
            raise ValueError(f"One-sided observation has no linked locus: {one_sided_observation}")
        one_sided_gene = source["gene_ids"][0]
    if one_sided_gene and one_sided_dataset:
        report["one_sided_abundance"] = check_one_sided_abundance(
            left_client, right_client, truth, one_sided_gene, one_sided_dataset, one_sided_observation
        )
    if nix_gene:
        report["nix_exclusions"] = check_nix_exclusions(left_client, right_client, truth, nix_gene, nix_dataset)
    report["passed"] = "one_sided_abundance" in report and "nix_exclusions" in report
    return report


def require_rescaling_coverage(report: dict) -> None:
    rows = report["five_documented_wimp_q_value_rescalings"]["rows"]
    keys = [(str(row["feature_id"]).upper(), row["accession"]) for row in rows]
    if sorted(keys) != sorted(CALACE_CORRECTIONS):
        raise ValueError("Candidate does not cover each documented Calace rescaling exactly once")


def main() -> int:
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--release", type=Path, required=True)
    parser.add_argument("--native-origin", required=True, help="Native wheel FastAPI origin (e.g. http://127.0.0.1:8001)")
    parser.add_argument("--prepared-origin", required=True, help="Prepared PHP/MariaDB origin (e.g. http://127.0.0.1:8002)")
    parser.add_argument("--contributor-id", default="PEPC1")
    parser.add_argument("--friso-feature", default="8")
    parser.add_argument("--one-sided-gene", required=True)
    parser.add_argument("--one-sided-dataset", required=True)
    parser.add_argument("--nix-gene", required=True)
    parser.add_argument("--nix-dataset", default="nix2026_ribaq_ml")
    parser.add_argument("--output", type=Path, default=None)
    args = parser.parse_args()

    if args.native_origin.rstrip("/") == args.prepared_origin.rstrip("/"):
        parser.error("Supply two distinct origins for the native and restored PHP servers")
    result = compare_backends(
        args.release.resolve(),
        BackendHttpClient(args.native_origin),
        BackendHttpClient(args.prepared_origin),
        contributor_id=args.contributor_id,
        friso_feature=args.friso_feature,
        one_sided_gene=args.one_sided_gene,
        one_sided_dataset=args.one_sided_dataset,
        nix_gene=args.nix_gene,
        nix_dataset=args.nix_dataset,
    )
    require_rescaling_coverage(result)
    result.update(native_origin=args.native_origin, prepared_origin=args.prepared_origin)
    rendered = json.dumps(result, indent=2) + "\n"
    if args.output is not None:
        args.output.parent.mkdir(parents=True, exist_ok=True)
        args.output.write_text(rendered, encoding="utf-8")
    print(rendered)
    return 0


if __name__ == "__main__":
    raise SystemExit(main())
