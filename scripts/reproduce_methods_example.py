"""Recalculate the PetC dataset and study-group example in the WIMP paper (docs/developer/reproducing-results.md)."""

import argparse
from collections import defaultdict
from contextlib import closing
import hashlib
import json
import math
from pathlib import Path
import statistics


LOCUS = "SEVIR.1G016600"
STUDY = {
    "chote_rna": "Chotewutmontri and Barkan", "chote_ribo": "Chotewutmontri and Barkan",
    "nix2026_ribaq_ml": "Nix", "nix2026_ribaq_hl": "Nix",
}
# These six values are transcribed from the statistical summaries paragraph.
# Compare at its printed precision; retain full precision in the output.
METHODS = {"datasets": (13, "-0.439", "0.1650"), "study_groups": (11, "-0.433", "0.1663")}


def statistics_for(means):
    from scipy.stats import ttest_1samp

    values = list(means.values())
    n = len(values)
    mean = statistics.mean(values) if values else None
    se = statistics.stdev(values) / math.sqrt(n) if n > 1 else None
    p = float(ttest_1samp(values, popmean=0, alternative="two-sided").pvalue) if se else None
    return {"n": n, "mean": mean, "se": se, "p": p, "means": means}


def calculate(result):
    if result.get("status") != "resolved" or result.get("seed_genes") != [LOCUS]:
        raise ValueError("PetC did not resolve uniquely to the manuscript locus")
    if result.get("evidence_policy") != "december-8020":
        raise ValueError("The selected release does not use the Methods dataset-weighted summary")
    observations = []
    ids = set()
    by_dataset = defaultdict(list)
    for row in result["points"]:
        if not row["contributes_to_summary"]:
            continue
        oid = row["observation_id"]
        effect = row["effect"]
        if oid in ids or isinstance(effect, bool) or not isinstance(effect, (float, int)) or not math.isfinite(effect):
            raise ValueError(f"Duplicate contributor or invalid effect at {oid}")
        if row["effect_semantics"] != "direct" or not row["summary_eligible"]:
            raise ValueError(f"Ineligible manuscript contributor at {oid}")
        ids.add(oid)
        by_dataset[row["dataset_id"]].append(effect)
        observations.append({key: row[key] for key in ("dataset_id", "observation_id", "feature_id", "gene_ids", "effect")})
    summary_ids = result["summary"]["observation_ids"]
    if sorted(ids) != sorted(summary_ids):
        raise ValueError("Displayed contributors differ from the summary membership")
    means = {ds: statistics.mean(ys) for ds, ys in sorted(by_dataset.items())}
    datasets = statistics_for(means)
    served = result["summary"]
    if served["n"] != datasets["n"]:
        raise ValueError("Dataset denominator differs from the served summary")
    for field in ("mean", "se"):
        expected, actual = datasets[field], served[field]
        if expected != actual and (expected is None or actual is None or
                                    not math.isclose(expected, actual, rel_tol=1e-12, abs_tol=1e-14)):
            raise ValueError(f"Independent dataset {field} differs from the served summary")
    grouped = defaultdict(list)
    for ds, value in means.items():
        grouped[STUDY.get(ds, ds)].append(value)
    return {
        "contributors": observations,
        "datasets": datasets,
        "study_groups": statistics_for({k: statistics.mean(v) for k, v in grouped.items()}),
    }


def matches_methods(stats):
    for unit, (n, mean, p) in METHODS.items():
        row = stats[unit]
        if row["n"] != n or row["mean"] is None or row["p"] is None:
            return False
        if format(row["mean"], ".3f") != mean or format(row["p"], ".4f") != p:
            return False
    return True


def from_release(release):
    from wimp.service import Store
    from wimp.visualisations import EVIDENCE_METADATA

    species = list(EVIDENCE_METADATA["species"])
    with closing(Store(release.resolve())) as store:
        datasets = list(store.default_datasets)
        evidence = store.evidence([LOCUS], species, datasets, None, related=True)
    return evidence, {
        "release_id": evidence["release_id"],
        "manifest_sha256": hashlib.sha256((release / "manifest.json").read_bytes()).hexdigest(),
        "query": {"identifiers": [LOCUS], "related": True, "species": species, "datasets": datasets},
    }


def from_snapshot(folder):
    capture = json.loads((folder / "capture.json").read_bytes())
    raw = (folder / "api-v1-evidence.json").read_bytes()
    digest = hashlib.sha256(raw).hexdigest()
    if capture["schema_version"] != 1 or capture["response_sha256"] != digest or capture["response_bytes"] != len(raw):
        raise ValueError("PetC response differs from the saved capture")
    evidence = json.loads(raw)
    query = capture["request"]
    selection = evidence["selection_provenance"]
    if (query["identifiers"] != [LOCUS] or query["related"] is not True or query["species"] != ["Zm", "Sb", "Sv"]
            or evidence["staging"] is not False or evidence["effect_orientation"] != "log2(BS/M)"
            or query["release_id"] != evidence["release_id"] or selection["release_id"] != query["release_id"]
            or selection["selection_mode"] != "explicit" or selection["datasets"] != query["datasets"]
            or capture["selection_revision"] != selection["selection_revision"]):
        raise ValueError("PetC snapshot release or selection differs from the saved request")
    return evidence, {
        "release_id": evidence["release_id"], "query": query, "selection_revision": selection["selection_revision"],
        "response_sha256": digest, "captured_on": capture["captured_on"], "endpoint": capture["endpoint"],
    }


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    source = parser.add_mutually_exclusive_group(required=True)
    source.add_argument("--release", type=Path, help="Prepared scientific release directory")
    source.add_argument("--snapshot", type=Path, help="Directory with capture.json and the original API response")
    parser.add_argument("--output", type=Path, required=True, help="New JSON file for this exact run")
    args = parser.parse_args()
    evidence, provenance = from_snapshot(args.snapshot) if args.snapshot is not None else from_release(args.release)
    result, = evidence["results"]
    stats = calculate(result)
    report = {**provenance, **stats, "matches_printed_methods": matches_methods(stats)}
    args.output.parent.mkdir(parents=True, exist_ok=True)
    with args.output.open("x", encoding="utf-8") as out:
        out.write(json.dumps(report, indent=2, allow_nan=False) + "\n")
    if not report["matches_printed_methods"]:
        raise SystemExit(f"PetC differs from the printed Methods. Inspect {args.output}.")


if __name__ == "__main__":
    main()
