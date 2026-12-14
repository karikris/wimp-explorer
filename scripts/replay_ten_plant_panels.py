"""Capture the ten-plant manuscript API queries, or verify the original captured responses."""

import argparse
import hashlib
import json
import math
from pathlib import Path

from http_reader import http_url, request, urlopen
from reproduce_methods_example import calculate, matches_methods

EVIDENCE = Path(__file__).resolve().parents[1] / "docs/evidence/ten-plant-manuscript"
POINT_FIELDS = ("observation_id", "dataset_id", "feature_id", "gene_ids", "species", "m", "bs", "effect",
                "metric", "source_file", "source_row", "summary_eligible", "contributes_to_summary", "effect_semantics")


def require_record(actual, expected, field):
    """Check identifiers, nulls, flags and list order exactly; allow numerical round-off."""
    if isinstance(expected, dict) and isinstance(actual, dict) and actual.keys() == expected.keys():
        for key, value in expected.items():
            require_record(actual[key], value, f"{field}.{key}")
    elif isinstance(expected, list) and isinstance(actual, list) and len(actual) == len(expected):
        for i, (left, right) in enumerate(zip(actual, expected, strict=True)):
            require_record(left, right, f"{field}[{i}]")
    elif type(expected) in (float, int) and type(actual) in (float, int):
        if actual == expected or (type(expected) is float and math.isclose(actual, expected, rel_tol=1e-12, abs_tol=1e-14)):
            return
        raise ValueError(f"{field}: expected {expected!r}, observed {actual!r}")
    elif type(expected) is not type(actual) or actual != expected:
        raise ValueError(f"{field} differs from the deposited record")


def release_manifest(release, expected):
    raw = (release / "manifest.json").read_bytes()
    if hashlib.sha256(raw).hexdigest() != expected["manifest_sha256"]:
        raise ValueError("Scientific manifest SHA-256 differs from the ten-plant manuscript release")
    return json.loads(raw)


def read_response(origin, query):
    body = query["request"]
    req = request(origin + query["path"], method=query["method"],
                  data=json.dumps(body).encode() if body is not None else None,
                  headers={"Accept": "application/json", "Content-Type": "application/json"})
    with urlopen(req, timeout=60) as response:
        if response.status != 200:
            raise ValueError(f"{query['path']} returned HTTP {response.status}")
        return response.read()


def panel_values(data, reference):
    release_id = reference["release_id"]
    metadata = data["release.json"]
    for name, payload in data.items():
        if payload.get("release_id") != release_id:
            raise ValueError(f"Unexpected release ID in {name}")
    for name in ("petc-evidence.json", "abundance-evidence.json"):
        payload = data[name]
        query = reference["queries"][name]["request"]
        selection = {"release_id": release_id, "selection_revision": metadata["selection_revision"],
                     "selection_mode": "explicit", "datasets": query["datasets"]}
        require_record(payload["selection_provenance"], selection, f"{name}.selection")
        if payload["staging"] is not False or payload["effect_orientation"] != "log2(BS/M)":
            raise ValueError(f"Unexpected staging flag or effect orientation in {name}")
        results = payload["results"]
        if [r["input"] for r in results] != query["identifiers"] or any(
            r["status"] != "resolved" or r["seed_genes"] != [r["input"]] for r in results
        ):
            raise ValueError(f"Unexpected manuscript locus resolution in {name}")

    petc, = data["petc-evidence.json"]["results"]
    stats = calculate(petc)
    stats.update(visible_points=len(petc["points"]),
                 excluded_points=[p["observation_id"] for p in petc["points"] if not p["contributes_to_summary"]],
                 datasets_without_contributors=sorted(set(reference["queries"]["petc-evidence.json"]["request"]["datasets"])
                                                      - set(stats["datasets"]["means"])),
                 matches_printed_methods=matches_methods(stats))
    abundance = []
    for row in data["abundance-evidence.json"]["results"]:
        points = []
        for point in row["points"]:
            fields = {key: point[key] for key in POINT_FIELDS}
            fields["source_file"] = Path(fields["source_file"]).name
            points.append(fields)
        abundance.append({"locus": row["input"], "points": points, "summary": row["summary"]})

    gene = data["orthology-gene.json"]
    target = reference["ortholog"]
    if gene["gene"]["gene_id"] != target["gene_id"]:
        raise ValueError("Unexpected orthology query gene")
    edge, = [r for r in gene["relationships"]
             if r["gene_id"] == target["gene_id"] and r["related_gene_id"] == target["related_gene_id"]]
    typed, = [r for r in gene["typed_relationships"]
              if r["source_gene"] == target["gene_id"] and r["gene_id"] == target["related_gene_id"]]
    if (typed["relationship_type"] != "ortholog" or typed["ortholog_types"] != ["1:1"]
            or typed["group_id"] != target["group_id"] or typed["run_id"] != target["group_id"].split(":")[0]):
        raise ValueError("Unexpected typed relationship or inference provenance")
    return {"petc": stats, "abundance": abundance, "ortholog": edge}


def replay(args):
    reference = json.loads((EVIDENCE / "panel-values.json").read_bytes())
    historical_identity = {k: reference[k] for k in ("release_id", "manifest_sha256")}
    transformations = []
    candidate_sha = getattr(args, "manifest_sha256", None)
    if candidate_sha:
        if not args.release or args.captures:
            raise ValueError("Candidate replay requires a local release and live origin")
        manifest = release_manifest(args.release, {"manifest_sha256": candidate_sha})
        reference["release_id"] = manifest["release_id"]
        reference["manifest_sha256"] = candidate_sha
        if manifest.get("science_policy_id"):
            from wimp.policies import policy_for_release
            if policy_for_release(args.release)["friso_numeric_ids"] == "normalized_integer":
                for row in reference["petc"]["contributors"]:
                    feature = row["feature_id"]
                    if row["dataset_id"] == "friso" and feature.endswith(".0") and feature[:-2].isdigit():
                        row["feature_id"] = feature[:-2]
                        transformations.append({"dataset_id": "friso", "old_feature_id": feature, "new_feature_id": feature[:-2]})
        for query in reference["queries"].values():
            if query["request"] and "release_id" in query["request"]:
                query["request"]["release_id"] = manifest["release_id"]
    manifest = release_manifest(args.release, reference) if args.release else None
    origin = http_url(args.origin.rstrip("/")) if args.origin else None
    args.output.mkdir(parents=True, exist_ok=False)
    data, responses = {}, {}
    for name, query in reference["queries"].items():
        raw = (args.captures / name).read_bytes() if args.captures else read_response(origin, query)
        info = {"response_bytes": len(raw), "response_sha256": hashlib.sha256(raw).hexdigest()}
        original = all(query[key] == value for key, value in info.items())
        if args.captures and not original:
            raise ValueError(f"Archived response differs from the original inventory: {name}")
        (args.output / name).write_bytes(raw)
        responses[name] = {**info, "path": query["path"], "method": query["method"], "request": query["request"],
                           "matches_original_bytes": original}
        data[name] = json.loads(raw)
    if manifest is not None and data["release.json"]["files"] != manifest["files"]:
        raise ValueError("Served file inventory differs from the authenticated scientific release")
    observed = panel_values(data, reference)
    for key, value in observed.items():
        require_record(value, reference[key], key)
    report = {"release_id": reference["release_id"], "manifest_sha256": reference["manifest_sha256"],
              "mode": "original-captures" if args.captures else "fresh-api", "origin": origin,
              "metadata_transformations": transformations, "historical_reference": historical_identity, "queries": responses, **observed, "passed": True}
    with (args.output / "capture.json").open("x", encoding="utf-8") as out:
        json.dump(report, out, indent=2, allow_nan=False)
        out.write("\n")


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    source = parser.add_mutually_exclusive_group(required=True)
    source.add_argument("--origin", help="Isolated prepared server for the cleanup release")
    source.add_argument("--captures", type=Path, help="Original panel-captures directory from the retained host run")
    parser.add_argument("--release", type=Path, help="Scientific release with the frozen manifest (required with --origin)")
    parser.add_argument("--manifest-sha256", help="Explicit digest for a distinct candidate; retains the historical numerical targets")
    parser.add_argument("--output", type=Path, required=True, help="New directory for raw responses and computed results")
    args = parser.parse_args()
    if args.origin and not args.release:
        parser.error("--origin requires --release")
    replay(args)
    print(f"Verified the manuscript panel values in {args.output / 'capture.json'}")


if __name__ == "__main__":
    main()
