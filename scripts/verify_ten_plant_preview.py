"""Check run identity, the public cohort and preservation of direct evidence on localhost."""

import argparse
import json
from pathlib import Path
from urllib.error import HTTPError
from urllib.parse import urlencode
if __package__:
    from .http_reader import request as Request, urlopen
else:
    from http_reader import request as Request, urlopen

from effect_orientation_checks import ARCHIVE_ORIENTATION, archive_dataset, archive_point
from index_ten_plant_run import PLANTS

COHORT = set(PLANTS)

LOCI = ["Zm00001d019454", "Zm00001d031850", "SEVIR.4G143500", "SEVIR.5G132500", "SEVIR.2G115600", "SEVIR.9G004600"]


def request(port, path, *, query=None, body=None, status=200):
    if query:
        path += "?" + urlencode(query)
    req = Request(f"http://127.0.0.1:{port}{path}")
    if body is not None:
        req.add_header("Content-Type", "application/json")
        req.data = json.dumps(body).encode()
    try:
        with urlopen(req, timeout=60) as response:
            if response.status != status:
                raise ValueError(f"{path} returned {response.status}. Expected {status}.")
            return json.load(response)
    except HTTPError as error:
        if error.code != status:
            raise
        return json.load(error)


def verify(port, baseline, release, output):
    manifest = request(port, "/api/v2/release")
    parent = request(baseline, "/api/v2/release")
    contract = manifest["relationship_contract"]
    run_id = contract["run_id"]
    if not (manifest["release_id"] == release and run_id == "deed24c3046dd8c8"):
        raise ValueError("Validation failed: manifest['release_id'] == release and run_id == 'deed24c3046dd8c8'")
    if not (manifest["parent_release"] == parent["release_id"]):
        raise ValueError("Validation failed: manifest['parent_release'] == parent['release_id']")
    if not (set(contract["inference_species"]) == COHORT and contract["inference_species_count"] == 10):
        raise ValueError("Validation failed: set(contract['inference_species']) == COHORT and contract['inference_species_count'] == 10")
    if not (manifest["effect_orientation"] == ARCHIVE_ORIENTATION):
        raise ValueError("Validation failed: manifest['effect_orientation'] == ARCHIVE_ORIENTATION")
    if not ([archive_dataset(d) for d in manifest["datasets"]] == [archive_dataset(d) for d in parent["datasets"]]):
        raise ValueError("Validation failed: [archive_dataset(d) for d in manifest['datasets']] == [archive_dataset(d) for d in parent['datasets']]")
    if not (manifest["observation_count"] == parent["observation_count"]):
        raise ValueError("Validation failed: manifest['observation_count'] == parent['observation_count']")

    body = {"identifiers": LOCI, "related": False}
    previous = request(baseline, "/api/v1/evidence", body=body)
    current = request(port, "/api/v1/evidence", body=body)
    if not (all(r["status"] == "resolved" for r in current["results"])):
        raise ValueError("Validation failed: all((r['status'] == 'resolved' for r in current['results']))")
    if not ([
        [archive_point(p, current.get("effect_orientation")) for p in r["points"]] for r in current["results"]
    ] == [
        [archive_point(p, previous.get("effect_orientation")) for p in r["points"]] for r in previous["results"]
    ]):
        raise ValueError("Validation failed: [[archive_point(p, current.get('effect_orientation')) for p in r['points']] for r in current['results']] == [[archive_point(p, previous.get('effect_orientation')) for p in r['points']] for r in previous['results']]")
    gene = LOCI[0]
    kwargs = dict(gene=gene, release_id=release)
    core = request(port, "/api/v2/homology", query=kwargs)
    whole = request(port, "/api/v2/homology", query=dict(kwargs, plants=",".join(sorted(COHORT))))
    if not (set(whole["inference_plants"]) == set(whole["selected_plants"]) == COHORT):
        raise ValueError("Validation failed: set(whole['inference_plants']) == set(whole['selected_plants']) == COHORT")
    if not (set(core["selected_plants"]) == {"Zm", "Sb", "Sv"}):
        raise ValueError("Validation failed: set(core['selected_plants']) == {'Zm', 'Sb', 'Sv'}")
    if not (all(row["species"] in COHORT for row in whole["rows"])):
        raise ValueError("Validation failed: all((row['species'] in COHORT for row in whole['rows']))")
    if not (core["run_id"] == whole["run_id"] == run_id):
        raise ValueError("Validation failed: core['run_id'] == whole['run_id'] == run_id")
    if not (core["tree"] == whole["tree"]):
        raise ValueError("Validation failed: core['tree'] == whole['tree']")
    request(port, "/api/v2/homology", query=dict(kwargs, plants="Zm,Unknown"), status=422)
    context = request(port, "/api/v2/relationships", query=dict(gene_id=gene, release_id=release))
    if not (context["contract"] == contract and context["group_ids"] == [f"{run_id}:{core['group_id']}"]):
        raise ValueError('Validation failed: context[\'contract\'] == contract and context[\'group_ids\'] == [f"{run_id}:{core[\'group_id\']}"]')
    direct_genes = {gene} | {relation["related_gene_id"] for relation in context["relationships"]}
    expanded = request(port, "/api/v1/evidence", body=dict(identifiers=[gene]))["results"][0]
    if not ({r["gene_id"] for r in expanded["genes"]} == direct_genes):
        raise ValueError("Validation failed: {r['gene_id'] for r in expanded['genes']} == direct_genes")
    result = dict(
        passed=True,
        release_id=release,
        run_id=run_id,
        cohort=sorted(COHORT),
        unknown_species_request_status=422,
        baseline_release=parent["release_id"],
        datasets=len(manifest["datasets"]),
        direct_observations_compared=sum(len(r["points"]) for r in current["results"]),
        direct_expansion_loci=sorted(direct_genes),
    )
    output.write_text(json.dumps(result, indent=2) + "\n")
    print(json.dumps(result), flush=True)


if __name__ == "__main__":
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--port", type=int, default=8020)
    parser.add_argument("--baseline", type=int, default=8019)
    parser.add_argument("--release", required=True)
    parser.add_argument("--output", type=Path, required=True)
    args = parser.parse_args()
    verify(args.port, args.baseline, args.release, args.output)
