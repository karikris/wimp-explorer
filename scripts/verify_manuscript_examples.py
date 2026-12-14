"""Replay the published John, Majeran and direct-orthology examples from original WIMP API responses."""

import argparse
import hashlib
import json
from pathlib import Path


REFERENCE_RUN = "deed24c3046dd8c8"
SOURCE = "SEVIR.1G000100"
TARGET = "Sobic.003G328100"
JOHN = {
    "SEVIR.4G143500": (52132, 1819, -4.84),
    "SEVIR.3G276100": (96.7, 3987, 5.37),
}


def response(folder, capture, name):
    entry = capture["responses"][name]
    raw = (folder / name).read_bytes()
    if hashlib.sha256(raw).hexdigest() != entry["response_sha256"] or len(raw) != entry["response_bytes"]:
        raise ValueError(f"Saved response differs from capture for {name}")
    data = json.loads(raw)
    if data["release_id"] != capture["release_id"]:
        raise ValueError(f"Release differs for {name}")
    return data


def verify(folder):
    capture = json.loads((folder / "capture.json").read_bytes())
    evidence = response(folder, capture, "abundance-evidence.json")
    gene = response(folder, capture, "orthology-gene.json")
    query = capture["responses"]["abundance-evidence.json"]["request"]
    selection = evidence["selection_provenance"]
    loci = [*JOHN, "ZemaCp092"]
    if (capture["schema_version"] != 1 or evidence["staging"] is not False or evidence["effect_orientation"] != "log2(BS/M)"
            or query["identifiers"] != loci or query["datasets"] != ["john", "majeran08"] or query["related"] is not False
            or query["species"] != ["Zm", "Sb", "Sv"] or query["release_id"] != capture["release_id"]
            or selection["release_id"] != capture["release_id"] or selection["selection_mode"] != "explicit"
            or selection["selection_revision"] != capture["selection_revision"] or selection["datasets"] != query["datasets"]):
        raise ValueError("Abundance example release or selection differs from the manuscript query")
    if [r["input"] for r in evidence["results"]] != loci:
        raise ValueError("Unexpected loci in the response")
    result = {r["input"]: r for r in evidence["results"]}
    for locus, row in result.items():
        if row["status"] != "resolved" or row["seed_genes"] != [locus]:
            raise ValueError(f"Unexpected locus resolution for {locus}")

    john = {}
    for locus, expected in JOHN.items():
        point, = result[locus]["points"]
        summary = result[locus]["summary"]
        m, bs, effect = point["m"], point["bs"], point["effect"]
        printed = (round(m, 0 if locus == "SEVIR.4G143500" else 1), round(bs), round(effect, 2))
        if (point["dataset_id"] != "john" or point["species"] != "Sv" or point["gene_ids"] != [locus]
                or point["metric"] != "CPM" or point["feature_id"] != locus or printed != expected
                or point["contributes_to_summary"] is not True or summary["observation_ids"] != [point["observation_id"]]
                or summary["n"] != 1 or summary["mean"] != effect):
            raise ValueError(f"John abundance or fitted effect differs for {locus}")
        john[locus] = {key: point[key] for key in ("observation_id", "dataset_id", "m", "bs", "metric", "effect")}

    maize = result["ZemaCp092"]
    rows = maize["points"]
    by_feature = {p["feature_id"]: p for p in rows}
    if (len(rows) != 2 or set(by_feature) != {"NP_043093", "TC294644"}
            or any(p["dataset_id"] != "majeran08" or p["gene_ids"] != ["ZemaCp092"] for p in rows)):
        raise ValueError("Majeran feature membership differs for ZemaCp092")
    selected = by_feature["NP_043093"]
    if (selected["contributes_to_summary"] is not True or by_feature["TC294644"]["contributes_to_summary"] is not False
            or maize["summary"]["observation_ids"] != [selected["observation_id"]]
            or maize["summary"]["n"] != 1 or maize["summary"]["mean"] != selected["effect"]):
        raise ValueError("Majeran contributor differs for ZemaCp092")

    group = REFERENCE_RUN + ":OG0017354"
    edge, = [r for r in gene["relationships"] if r["gene_id"] == SOURCE and r["related_gene_id"] == TARGET]
    typed, = [r for r in gene["typed_relationships"] if r["source_gene"] == SOURCE and r["gene_id"] == TARGET]
    if (gene["gene"]["gene_id"] != SOURCE or edge["relation"] != "1:1" or edge["group_id"] != group
            or typed["run_id"] != REFERENCE_RUN or typed["group_id"] != group or typed["relationship_type"] != "ortholog"
            or typed["ortholog_types"] != ["1:1"]):
        raise ValueError("Manuscript direct ortholog differs from capture")
    return {
        "release_id": capture["release_id"], "captured_on": capture["captured_on"], "john": john,
        "majeran08": {name: {k: p[k] for k in ("observation_id", "effect", "contributes_to_summary")}
                     for name, p in sorted(by_feature.items())},
        "ortholog": edge, "response_sha256": {k: e["response_sha256"] for k, e in capture["responses"].items()},
        "matches_manuscript": True,
    }


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--snapshot", required=True, type=Path)
    parser.add_argument("--output", required=True, type=Path, help="New file for independently verified values")
    args = parser.parse_args()
    report = verify(args.snapshot)
    args.output.parent.mkdir(parents=True, exist_ok=True)
    with args.output.open("x", encoding="utf-8") as output:
        json.dump(report, output, indent=2, allow_nan=False)
        output.write("\n")


if __name__ == "__main__":
    main()
