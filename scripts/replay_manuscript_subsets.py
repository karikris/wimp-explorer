"""Replay explicit species/assay claims without inferring ambiguous selections."""

import argparse
from contextlib import closing
import json
from pathlib import Path

from replay_manuscript_gene_set import calculate_locus, code_identity, compare_printed, digest, load_spec, DEFAULT_SPEC, evidence_for
from verify_bezrutczyk_workbook import verify as verify_workbook


CLAIMS = [
    ("RER4-3-Setaria", "SEVIR.3G264600", ["Sv"], None, {"mean": "3.49", "p": {"operator": "lt", "value": "0.001"}}),
    ("RER4-3-maize-sorghum", "SEVIR.3G264600", ["Zm", "Sb"], None,
     {"mean": "-1.18", "p": {"operator": "eq", "value": "0.015"}}),
    ("RER4-5-maize-sorghum", "SEVIR.5G464900", ["Zm", "Sb"], None,
     {"mean": "4.13", "p": {"operator": "eq", "value": "0.003"}}),
    ("RER4-5-Setaria", "SEVIR.5G464900", ["Sv"], None,
     {"mean": "-0.14", "p": {"operator": "eq", "value": "0.87"}}),
    ("CRD1-proteomics", "SEVIR.5G037900", ["Zm", "Sb", "Sv"], "Protein",
     {"mean": "1.88", "p": {"operator": "eq", "value": "0.073"}}),
    ("CRD1-bulk-RNA", "SEVIR.5G037900", ["Zm", "Sb", "Sv"], "bulk-RNA",
     {"mean": "0.45", "p": {"operator": "eq", "value": "0.42"}}),
]
DETECTION = {
    "SEVIR.9G420000": {"M": "61", "BS": "30"},
    "SEVIR.1G220000": {"M": "0.2", "BS": "59"},
    "SEVIR.9G133900": {"M": "0.7", "BS": "57"},
    "Zm00001d027854": {"M": "0.8", "BS": "9"},
}


def assay_datasets(datasets, assay):
    if assay is None:
        return sorted(row["dataset_id"] for row in datasets)
    return sorted(row["dataset_id"] for row in datasets
                  if (row["assay"] == "RNA" and row.get("dataset_type") != "single_cell_rna"
                      if assay == "bulk-RNA" else row["assay"] == assay))


def detection_check(rows, expected):
    result = []
    for row in rows:
        checks = {}
        for cell, printed in expected.items():
            fraction = row[f"{cell}_pct_cells_detected"]
            count = row[f"{cell}_cells_detected"]
            denominator = 54 if cell == "BS" else 3988
            valid = (type(fraction) in (int, float) and 0 <= fraction <= 1
                     and type(count) is int and 0 <= count <= denominator)
            if not valid:
                raise ValueError("Invalid workbook detection fraction or cell count")
            precision = len(printed.partition(".")[2])
            checks[cell] = {"fraction": fraction, "cells_detected": count, "denominator": denominator,
                            "fraction_from_cell_count": count / denominator,
                            "count_fraction_rounding_agrees": abs(fraction - count / denominator) <= 0.0005 + 1e-12,
                            "count_fraction_absolute_tolerance": 0.0005,
                            "percent": fraction * 100, "printed_percent": printed,
                            "matches": format(fraction * 100, f".{precision}f") == printed}
        result.append({"workbook_row": row, "checks": checks})
    return {"binding": "single_direct_locus" if len(result) == 1 else "unresolved_direct_locus_count",
            "rows": result}


def replay(release, expected_manifest, workbook_path, origin=None):
    from wimp.bezrutczyk import read_workbook
    from wimp.build import validate
    from wimp.service import Store

    if digest(release / "manifest.json") != expected_manifest:
        raise ValueError("Scientific manifest differs from the expected SHA-256")
    manifest = json.loads((release / "manifest.json").read_bytes())
    if manifest.get("staging") is not False:
        raise ValueError("A frozen scientific release is required")
    validate(release)
    spec, spec_sha = load_spec(DEFAULT_SPEC)
    workbook = verify_workbook(workbook_path)
    primary = {row["Gene_ID_B73v4"]: {"source_row": line, **row} for line, row in read_workbook(workbook_path)}
    subsets, detections, individual_effects = [], {}, {}
    with closing(Store(release)) as store:
        if set(store.public_dataset_ids) != set(spec["selection"]["datasets"]):
            raise ValueError("Public dataset cohort differs from manuscript specification")
        for claim_id, locus, species, assay, printed in CLAIMS:
            datasets = assay_datasets(store.datasets, assay)
            request = dict(identifiers=[locus], species=species, datasets=datasets, related=True,
                           release_id=manifest["release_id"], family_bundle=False)
            evidence = evidence_for(store, request, origin)
            calculated = calculate_locus(evidence["results"][0], locus, request)
            subsets.append({"claim_id": claim_id, "request": request, **calculated,
                            "printed_comparison": compare_printed(calculated["datasets"], printed)})
        for locus in [*DETECTION, "Sobic.005G231500"]:
            request = dict(identifiers=[locus], species=["Zm", "Sb", "Sv"], datasets=sorted(store.public_dataset_ids),
                           related=True, release_id=manifest["release_id"], family_bundle=False)
            evidence = evidence_for(store, request, origin)
            result = evidence["results"][0]
            individual_effects[locus] = result["points"]
            if locus in DETECTION:
                ids = sorted({gene for point in result["points"] if point["dataset_id"] == "bez"
                              for gene in point["gene_ids"]})
                if any(gene not in primary for gene in ids):
                    raise ValueError("Bezrutczyk observation is absent from the authenticated workbook")
                detections[locus] = detection_check([primary[gene] for gene in ids], DETECTION[locus])
    if digest(release / "manifest.json") != expected_manifest:
        raise ValueError("Scientific manifest changed during replay")
    return {
        "schema_version": 1, "status": "calculation_validated", "complete_manuscript_coverage": False,
        "origin": origin, "release_id": manifest["release_id"], "manifest_sha256": expected_manifest, "code": code_identity(),
        "source_document": spec["source_document"], "source_spec_sha256": spec_sha,
        "workbook_sha256": workbook["source"]["sha256"], "subsets": subsets,
        "detections": detections, "individual_effects": individual_effects,
        "unresolved": [
            "LCAA mean/p-value selection requires the original author selector; no filter search was performed.",
            "RER4 absolute-expression claims require within-assay thresholds and interpretation; ratios alone are insufficient.",
            "Direct-orthologue mapping is explicit; multiple single-cell loci do not establish the intended manuscript locus.",
            "Workbook import and numerical replay do not establish raw-to-workbook generation.",
            "Workbook detection fractions retain their original precision; count agreement is reported at three decimals.",
        ],
    }


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--release", required=True, type=Path)
    parser.add_argument("--manifest-sha256", required=True)
    parser.add_argument("--origin", help="Independent HTTP reader for the authenticated release")
    parser.add_argument("--workbook", required=True, type=Path)
    parser.add_argument("--output", required=True, type=Path)
    args = parser.parse_args()
    if args.output.resolve().is_relative_to(args.release.resolve()):
        raise ValueError("Keep evidence outside the frozen release")
    if args.output.exists():
        raise FileExistsError(args.output)
    report = replay(args.release, args.manifest_sha256, args.workbook, args.origin)
    with args.output.open("x") as handle:
        json.dump(report, handle, indent=2, allow_nan=False)
        handle.write("\n")
    # A successful calculation is separate from agreement and complete coverage.
    return 0


if __name__ == "__main__":
    raise SystemExit(main())
