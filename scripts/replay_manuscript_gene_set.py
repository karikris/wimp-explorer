"""Replay the December 8 manuscript loci offline; preserve unresolved figure selections."""

import argparse
from collections import defaultdict
from contextlib import closing
from datetime import datetime, timezone
import hashlib
import json
import math
from pathlib import Path
import re
import statistics
import subprocess

from reproduce_methods_example import STUDY, statistics_for
from wimp.toolchain import executable


ROOT = Path(__file__).resolve().parents[1]
DEFAULT_SPEC = ROOT / "config/manuscript-gene-set-20261208.json"
SPEC_ID = "wimp-manuscript-2026-12-08"
SOURCE_DOCUMENT = {
    "filename": "WIMP v2.docx", "bytes": 384022,
    "sha256": "d4fd90f57691bc161d103f6b2a1c44732ba50b1f3a0fe52e4ecee608719fb888",
}
SHA256 = re.compile(r"[0-9a-f]{64}")
PRINTED_NUMBER = re.compile(r"-?\d+\.\d+")


def digest(path):
    return hashlib.sha256(path.read_bytes()).hexdigest()


def finite_number(value):
    return type(value) in (int, float) and math.isfinite(value)


def load_spec(path):
    from wimp.expression_contract import PUBLIC_DATASETS

    raw = path.read_bytes()
    spec = json.loads(raw)
    selection = spec.get("selection", {})
    expected = dict(species=["Zm", "Sb", "Sv"], datasets=sorted(PUBLIC_DATASETS), related=True,
                    relationship_scope="direct_orthologs", effect_orientation="log2(BS/M)",
                    evidence_policy="december-8020", selection_mode="explicit")
    if spec.get("schema_version") != 1 or spec.get("spec_id") != SPEC_ID or selection != expected:
        raise ValueError("Unsupported manuscript spec or all-public/direct-orthologue selection")
    source = spec.get("source_document")
    if not isinstance(source, dict) or any(source.get(key) != value for key, value in SOURCE_DOCUMENT.items()):
        raise ValueError("Source document identity differs from the authenticated manuscript")
    genes = spec.get("genes", [])
    loci = [row.get("locus") for row in genes]
    if (len(genes) != 11 or len(set(loci)) != len(loci)
            or not all(isinstance(locus, str) and locus for locus in loci)
            or [row.get("figure") for row in genes].count("1") != 3
            or [row.get("figure") for row in genes].count("2") != 8):
        raise ValueError("Manuscript spec must identify three Figure 1 and eight distinct Figure 2 loci")
    for row in genes:
        expected_identity = "confirmed_from_embedded_figure" if row["figure"] == "1" else "explicit_in_manuscript"
        if row.get("identity_status") != expected_identity:
            raise ValueError("Figure identity confirmation differs from the manuscript evidence")
        claim = row.get("printed_claim")
        if not isinstance(claim, dict):
            raise ValueError("Every locus in this manuscript spec requires its confirmed all-data printed claim")
        if (claim.get("scope") != "all-public-direct-orthologues"
                or not set(claim) <= {"scope", "n", "mean", "p", "figure_p"}
                or "p" not in claim or ("n" in claim) != ("mean" in claim)
                or ("n" in claim and (type(claim["n"]) is not int or claim["n"] < 1))
                or ("mean" in claim and (not isinstance(claim["mean"], str)
                                          or not PRINTED_NUMBER.fullmatch(claim["mean"])))):
            raise ValueError("Unsupported printed manuscript claim")
        for field in ("p", "figure_p"):
            if field not in claim:
                continue
            p = claim[field]
            if (not isinstance(p.get("value"), str) or not PRINTED_NUMBER.fullmatch(p["value"])
                    or p.get("operator") not in {"eq", "lt"} or not 0 <= float(p["value"]) <= 1):
                raise ValueError("Unsupported printed manuscript probability")
    if (sum("n" in row["printed_claim"] for row in genes) != 5
            or sum("figure_p" in row["printed_claim"] for row in genes) != 1):
        raise ValueError("Fixed manuscript coverage requires five n/mean claims and the separate RCA figure probability")
    return spec, hashlib.sha256(raw).hexdigest()


def calculate_locus(result, locus, request):
    """Recompute the selected dataset means without changing contributor policy."""
    if (result.get("input") != locus or result.get("status") != "resolved"
            or result.get("seed_genes") != [locus] or result.get("evidence_policy") != "december-8020"):
        raise ValueError(f"Locus did not resolve uniquely under the expected policy: {locus}")
    contributors, seen, grouped = [], set(), defaultdict(list)
    for point in result["points"]:
        oid = point.get("observation_id")
        if not isinstance(oid, str) or not oid or oid in seen:
            raise ValueError(f"Missing or duplicate observation ID for {locus}: {oid}")
        seen.add(oid)
        if point.get("dataset_id") not in request["datasets"] or point.get("species") not in request["species"]:
            raise ValueError(f"Observation falls outside the recorded selection: {oid}")
        if type(point.get("contributes_to_summary")) is not bool:
            raise ValueError(f"Missing contributor decision: {oid}")
        if not point["contributes_to_summary"]:
            continue
        if (not finite_number(point.get("effect")) or point.get("effect_semantics") != "direct"
                or point.get("summary_eligible") is not True or not point.get("gene_ids")
                or point.get("log2_BS_over_M") != point["effect"]):
            raise ValueError(f"Ineligible, nonfinite or incorrectly oriented contributor: {oid}")
        grouped[point["dataset_id"]].append(point["effect"])
        contributors.append(dict(point))
    served = result["summary"]
    ids = served["observation_ids"]
    if (not isinstance(ids, list) or not all(isinstance(oid, str) and oid for oid in ids)
            or len(ids) != len(set(ids)) or sorted(ids) != sorted(row["observation_id"] for row in contributors)):
        raise ValueError(f"Summary membership differs from displayed contributors: {locus}")
    values = statistics_for({dataset: statistics.mean(xs) for dataset, xs in sorted(grouped.items())})
    if type(served["n"]) is not int or served["n"] != values["n"]:
        raise ValueError(f"Dataset denominator differs from served summary: {locus}")
    for field in ("mean", "se"):
        actual, expected = served[field], values[field]
        if expected is None:
            valid = actual is None
        else:
            valid = finite_number(actual) and math.isclose(actual, expected, rel_tol=1e-12, abs_tol=1e-14)
        if not valid:
            raise ValueError(f"Independent {field} differs from served summary: {locus}")
    groups = defaultdict(list)
    for dataset, mean in values["means"].items():
        groups[STUDY.get(dataset, dataset)].append(mean)
    return dict(contributors=contributors, datasets=values, served_summary=served,
                study_groups=statistics_for({group: statistics.mean(xs) for group, xs in sorted(groups.items())}),
                excluded_observations=[dict(point) for point in result["points"]
                                       if not point["contributes_to_summary"]],
                excluded_observation_ids=sorted(seen - set(ids)))


def compare_printed(values, claim):
    if claim is None:
        return {"status": "not_asserted", "reason": "No confirmed all-dataset numerical claim in this spec"}
    details = {}
    if "n" in claim:
        details["n"] = {"printed": claim["n"], "calculated": values["n"], "matches": values["n"] == claim["n"]}
    for field in ("mean", "p", "figure_p"):
        if field not in claim:
            continue
        printed = claim[field] if field == "mean" else claim[field]["value"]
        operator = "eq" if field == "mean" else claim[field]["operator"]
        actual = values["p" if field == "figure_p" else field]
        precision = len(printed.partition(".")[2])
        matches = finite_number(actual) and (
            format(actual, f".{precision}f") == printed if operator == "eq" else actual < float(printed)
        )
        details[field] = dict(printed=printed, operator=operator, calculated=actual, matches=matches)
    return {"status": "match_at_printed_precision" if all(r["matches"] for r in details.values()) else "mismatch",
            "scope": "manuscript_numerical_consistency_only", "checks": details}


def calculate_response(evidence, spec, request, selection_revision):
    selection = evidence.get("selection_provenance", {})
    expected_selection = dict(release_id=request["release_id"], selection_revision=selection_revision,
                              selection_mode="explicit", datasets=request["datasets"])
    if (evidence.get("release_id") != request["release_id"] or evidence.get("staging") is not False
            or evidence.get("effect_orientation") != spec["selection"]["effect_orientation"]
            or selection != expected_selection or request["related"] is not True
            or request["datasets"] != spec["selection"]["datasets"]
            or request["species"] != spec["selection"]["species"]
            or request["identifiers"] != [row["locus"] for row in spec["genes"]]):
        raise ValueError("Response release, orientation or explicit selection identity differs")
    if [row.get("input") for row in evidence["results"]] != request["identifiers"]:
        raise ValueError("Response has missing, duplicated or unexpected requested loci")
    output = []
    for entry, result in zip(spec["genes"], evidence["results"], strict=True):
        calculated = calculate_locus(result, entry["locus"], request)
        output.append({**entry, **calculated,
                       "printed_comparison": compare_printed(calculated["datasets"], entry.get("printed_claim"))})
    return output


def code_identity():
    identity = {"script_sha256": digest(Path(__file__)), "git_commit": None, "git_dirty": None}
    try:
        git = executable("git")
    except FileNotFoundError:
        return identity
    head = subprocess.run([git, "-C", str(ROOT), "rev-parse", "HEAD"], capture_output=True, text=True, check=False)  # noqa: S603 -- absolute tool path and fixed repository arguments
    if head.returncode == 0:
        identity["git_commit"] = head.stdout.strip()
        state = subprocess.run([git, "-C", str(ROOT), "status", "--porcelain"], capture_output=True, text=True, check=False)  # noqa: S603 -- absolute tool path and fixed repository arguments
        identity["git_dirty"] = bool(state.stdout) if state.returncode == 0 else None
    return identity


def evidence_for(store, request, origin=None):
    from wimp.service import orient_evidence

    if origin:
        from replay_ten_plant_panels import read_response
        return json.loads(read_response(origin, {"path": "/api/v2/evidence", "method": "POST", "request": request}))
    return orient_evidence(store.evidence(request["identifiers"], request["species"], request["datasets"],
                                          None, related=True, family_bundle=False))


def replay(release, expected_manifest, spec_path=DEFAULT_SPEC, origin=None):
    from wimp.build import validate
    from wimp.expression_contract import dataset_selection
    from wimp.service import Store

    if not SHA256.fullmatch(expected_manifest):
        raise ValueError("Expected manifest SHA-256 must be 64 lowercase hexadecimal characters")
    spec, spec_digest = load_spec(spec_path)
    release = release.resolve()
    manifest_path = release / "manifest.json"
    if digest(manifest_path) != expected_manifest:
        raise ValueError("Scientific manifest does not match the explicitly expected SHA-256")
    manifest = json.loads(manifest_path.read_bytes())
    if (manifest.get("staging") is not False or manifest.get("evidence_policy") != "december-8020"
            or not isinstance(manifest.get("selection_revision"), str) or not manifest["selection_revision"]
            or manifest.get("relationship_contract", {}).get("default_scope") != "direct_orthologs"):
        raise ValueError("A non-staging dataset-weighted release with a direct-orthologue contract is required")
    validate(release)
    chosen = spec["selection"]
    with closing(Store(release)) as store:
        if set(store.public_dataset_ids) != set(chosen["datasets"]):
            raise ValueError("Release public dataset cohort differs from the fixed manuscript selection")
        provenance = dataset_selection(store.manifest, store.public_dataset_ids, store.default_datasets,
                                       datasets=chosen["datasets"])
        serving_selection_revision = store.manifest["selection_revision"]
        request = dict(identifiers=[row["locus"] for row in spec["genes"]], species=chosen["species"],
                       datasets=provenance["datasets"], related=True, loci=None, excluded_loci=[],
                       release_id=manifest["release_id"], family_bundle=False)
        evidence = evidence_for(store, request, origin)
        if not origin:
            evidence["selection_provenance"] = provenance
    if digest(manifest_path) != expected_manifest:
        raise ValueError("Scientific manifest changed during replay")
    results = calculate_response(evidence, spec, request, serving_selection_revision)
    claims = [row["printed_comparison"] for row in results if row.get("printed_claim") is not None]
    return dict(schema_version=1, generated_utc=datetime.now(timezone.utc).isoformat(),
                status="calculation_validated", manuscript_numerical_agreement="not_established_for_all_figures",
                confirmed_claims_match=bool(claims) and all(row["status"] == "match_at_printed_precision" for row in claims),
                asserted_loci=len(claims),
                source_spec_id=spec["spec_id"], source_spec_sha256=spec_digest, source_document=spec["source_document"],
                source_document_check="Identity authenticated during the prior manuscript audit; this command does not reread the DOCX",
                origin=origin, manifest_sha256=expected_manifest, release_id=manifest["release_id"], code=code_identity(),
                manifest_selection_revision=manifest["selection_revision"],
                serving_selection_revision=serving_selection_revision,
                request=request, selection_provenance=evidence["selection_provenance"],
                relationship_contract=manifest["relationship_contract"], effect_orientation=evidence["effect_orientation"],
                results=results, unresolved=spec["limitations"])


def main(argv=None):
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--release", required=True, type=Path)
    parser.add_argument("--manifest-sha256", required=True)
    parser.add_argument("--origin", help="Independent HTTP reader; local release remains the authenticated input")
    parser.add_argument("--spec", type=Path, default=DEFAULT_SPEC)
    parser.add_argument("--output", required=True, type=Path, help="New JSON report outside the immutable release")
    args = parser.parse_args(argv)
    if args.output.exists() or args.output.is_symlink():
        raise FileExistsError(args.output)
    if args.output.resolve().is_relative_to(args.release.resolve()):
        raise ValueError("Report output must be outside the immutable scientific release")
    report = replay(args.release, args.manifest_sha256, args.spec, args.origin)
    args.output.parent.mkdir(parents=True, exist_ok=True)
    with args.output.open("x", encoding="utf-8") as handle:
        json.dump(report, handle, indent=2, allow_nan=False)
        handle.write("\n")
    return 0 if report["confirmed_claims_match"] else 1


if __name__ == "__main__":
    raise SystemExit(main())
