"""Workbook-backed API and regression checks for local or hosted deployments."""

import argparse
from collections import defaultdict
import json
import math
from pathlib import Path
import statistics

import httpx2 as httpx

from wimp.bezrutczyk import WORKBOOK, SOURCE_ROOT, read_workbook
from effect_orientation_checks import archive_dataset, archive_point, archive_sign


def check(url, baseline, output):
    source = {r["Gene_ID_B73v4"]: r for _, r in read_workbook(Path(SOURCE_ROOT) / WORKBOOK)}
    primary = dict(identifiers=["PGR5", "PGRL1alpha", "RBCS2", "CAH1", "ndhH"],
                   related=True, include_context_markers=True, include_plant_options=True)
    cases = [
        ("primary", primary),
        ("nonsignificant", dict(primary, identifiers=["Zm00001d052371"], related=False)),
        ("previously-unmapped", dict(primary, identifiers=["Zm00001d022965"], related=False)),
        ("undefined-cell-p", dict(primary, identifiers=["Zm00001d017112"], related=False)),
        ("detected-not-tested", dict(primary, identifiers=["ENSRNA049455608"], related=False)),
        ("not-detected", dict(primary, identifiers=["ENSRNA049437471"], related=False)),
        ("unknown", dict(primary, identifiers=["not_a_gene"])),
        ("single-source", dict(primary, datasets=["bez"])),
        ("maize-off", dict(primary, species=["Sb", "Sv"])),
        ("single-cell-off", dict(primary, datasets=["borba_6h"])),
        ("no-datasets", dict(primary, datasets=[])),
        ("one-locus", dict(primary, identifiers=["PGR5"], loci=["Zm00001d031850"])),
        ("excluded-maize-loci", dict(primary, identifiers=["PGR5"], excluded_loci=["Zm00001d031850", "Zm00001d049883"])),
        ("no-context-flag", dict(primary, include_context_markers=False)),
        ("marker-context", dict(primary, evidence_class="context")),
    ]
    checks, examples = [], []
    with httpx.Client(timeout=90, trust_env=False) as client:
        def post(base, path, body, headers=None):
            response = client.post(base + path, json=body, headers=headers)
            response.raise_for_status()
            return response.json()

        metadata = client.get(url + "/api/v2/release").json()
        sign = archive_sign(metadata.get("effect_orientation"))
        if not (metadata["release_id"] == "2026-11-23-bezrutczyk-reanalysis-v1"):
            raise ValueError("Validation failed: metadata['release_id'] == '2026-11-23-bezrutczyk-reanalysis-v1'")
        if not (len(metadata["datasets"]) == 19):
            raise ValueError("Validation failed: len(metadata['datasets']) == 19")
        ds = next(d for d in metadata["datasets"] if d["dataset_id"] == "bez")
        if not (ds["dataset_type"] == "single_cell_rna" and ds["evidence_class"] == "direct_M_BS"):
            raise ValueError("Validation failed: ds['dataset_type'] == 'single_cell_rna' and ds['evidence_class'] == 'direct_M_BS'")
        if not (ds["source_file"] == WORKBOOK):
            raise ValueError("Validation failed: ds['source_file'] == WORKBOOK")
        if baseline:
            old = client.get(baseline + "/api/v2/release").json()
            if not ([archive_dataset(d) for d in old["datasets"] if d["dataset_id"] != "bez"] == [
                archive_dataset(d) for d in metadata["datasets"] if d["dataset_id"] != "bez"
            ]):
                raise ValueError("Validation failed: [archive_dataset(d) for d in old['datasets'] if d['dataset_id'] != 'bez'] == [archive_dataset(d) for d in metadata['datasets'] if d['dataset_id'] != 'bez']")
            checks.append("All other dataset metadata preserved")
        for name, body in cases:
            data = post(url, "/api/v2/evidence", body)
            selected = body.get("datasets", metadata.get("default_datasets", [d["dataset_id"] for d in metadata["datasets"]]))
            off = post(url, "/api/v2/evidence", dict(body, datasets=[ds for ds in selected if ds != "bez"]))
            old = post(baseline, "/api/v2/evidence", body) if baseline else None
            for index, result in enumerate(data["results"]):
                points = result["points"]
                bez = [p for p in points if p["dataset_id"] == "bez"]
                finite = [p for p in bez if p["effect"] is not None]
                if not (len(finite) <= 1):
                    raise ValueError((name, result['input']))
                for p in bez:
                    if not (p["p"] is None and p["q"] is None):
                        raise ValueError("Validation failed: p['p'] is None and p['q'] is None")
                    if not (p["source_file"] == WORKBOOK):
                        raise ValueError("Validation failed: p['source_file'] == WORKBOOK")
                    ids = p["feature_id"].split(";")
                    values = [source[g]["log2_BS_over_M"] for g in ids if source[g]["Status"] == "Tested"]
                    expected = statistics.mean(values) if values else None
                    if expected is None:
                        if not (p["effect"] is None and not p["summary_eligible"]):
                            raise ValueError("Validation failed: p['effect'] is None and (not p['summary_eligible'])")
                    else:
                        if not (math.isclose(p["effect"], sign * expected, abs_tol=1e-12)):
                            raise ValueError("Validation failed: math.isclose(p['effect'], sign * expected, abs_tol=1e-12)")
                contributions = defaultdict(list)
                for p in points:
                    if p.get("contributes_to_summary"):
                        contributions[p["dataset_id"]].append(p["effect"])
                means = [statistics.mean(v) for v in contributions.values()]
                summary = result["summary"]
                if not (summary["n"] == len(means)):
                    raise ValueError("Validation failed: summary['n'] == len(means)")
                if means:
                    if not (math.isclose(summary["mean"], statistics.mean(means), abs_tol=1e-12)):
                        raise ValueError("Validation failed: math.isclose(summary['mean'], statistics.mean(means), abs_tol=1e-12)")
                    if len(means) > 1:
                        if not (math.isclose(summary["se"], statistics.stdev(means) / math.sqrt(len(means)), abs_tol=1e-12)):
                            raise ValueError("Validation failed: math.isclose(summary['se'], statistics.stdev(means) / math.sqrt(len(means)), abs_tol=1e-12)")
                else:
                    if summary["mean"] is not None:
                        raise ValueError("Validation failed: summary['mean'] is None")
                excluded = off["results"][index]
                if not (all(p["dataset_id"] != "bez" for p in excluded["points"])):
                    raise ValueError("Validation failed: all((p['dataset_id'] != 'bez' for p in excluded['points']))")
                if not (excluded["summary"]["n"] == summary["n"] - (1 if "bez" in contributions else 0)):
                    raise ValueError("Validation failed: excluded['summary']['n'] == summary['n'] - (1 if 'bez' in contributions else 0)")
                if old:
                    before = old["results"][index]
                    ignored = {"contributes_to_summary"} if name == "no-context-flag" else set()
                    if not ([
                        archive_point({k: v for k, v in p.items() if k not in ignored}, old.get("effect_orientation"))
                        for p in before["points"] if p["dataset_id"] != "bez"
                    ] == [
                        archive_point({k: v for k, v in p.items() if k not in ignored}, data.get("effect_orientation"))
                        for p in points if p["dataset_id"] != "bez"
                    ]):
                        raise ValueError(name)
                if name == "primary":
                    examples.append(dict(query=result["input"], single_cell=finite[0]["effect"] if finite else None,
                                         mean=summary["mean"], datasets=summary["n"]))
            checks.append(name)
            print("Passed API case:", name, flush=True)
        for path in ["/api/v2/availability", "/api/v2/measurements"]:
            new = post(url, path, primary)
            if path.endswith("availability"):
                if not ({p["id"] for p in new["views"][0]["plots"]} >= {"dots", "heatmap", "abundance_dots", "homologs"}):
                    raise ValueError("Validation failed: {p['id'] for p in new['views'][0]['plots']} >= {'dots', 'heatmap', 'abundance_dots', 'homologs'}")
            else:
                if not (any(m["dataset_id"] == "bez" for m in new["measurements"])):
                    raise ValueError("Validation failed: any((m['dataset_id'] == 'bez' for m in new['measurements']))")
                if baseline:
                    old = post(baseline, path, primary)
                    if not ([m for m in new["measurements"] if m["dataset_id"] != "bez"] == [m for m in old["measurements"] if m["dataset_id"] != "bez"]):
                        raise ValueError("Validation failed: [m for m in new['measurements'] if m['dataset_id'] != 'bez'] == [m for m in old['measurements'] if m['dataset_id'] != 'bez']")
        r = client.post(url + "/api/v2/export?kind=observations&columns=full", json=dict(primary, datasets=["bez"]))
        r.raise_for_status()
        if not ("Bezrutczyk_2021_re-analysis.xlsx" in r.text and "workbook_reanalysis_log2_BS_over_M" in r.text):
            raise ValueError("Validation failed: 'Bezrutczyk_2021_re-analysis.xlsx' in r.text and 'workbook_reanalysis_log2_BS_over_M' in r.text")
        if not ("scripts/cache/bezrutczyk.csv" not in r.text):
            raise ValueError("Validation failed: 'scripts/cache/bezrutczyk.csv' not in r.text")
        v1 = post(url, "/api/v1/evidence", dict(identifiers=["Zm00001d052371"], species=["Zm"], datasets=["bez"], related=False))
        if not (math.isclose(v1["results"][0]["summary"]["mean"], sign * 0.9143094517670308, abs_tol=1e-12)):
            raise ValueError("Validation failed: math.isclose(v1['results'][0]['summary']['mean'], sign * 0.9143094517670308, abs_tol=1e-12)")
        r = client.get(url + "/api/v2/search", params=dict(q="Zm00001d022965", limit=5))
        r.raise_for_status()
        if not (any(g["gene_id"] == "Zm00001d022965" for g in r.json()["matches"])):
            raise ValueError("Validation failed: any((g['gene_id'] == 'Zm00001d022965' for g in r.json()['matches']))")
        r = client.get(url + "/api/v2/homology", params=dict(gene="Zm00001d031850"))
        r.raise_for_status()
        homologs = r.json()
        if not (homologs["rows"]):
            raise ValueError("Validation failed: homologs['rows']")
        if baseline:
            previous = client.get(baseline + "/api/v2/homology", params=dict(gene="Zm00001d031850"))
            previous.raise_for_status()
            if not ({k: v for k, v in homologs.items() if k != "release_id"} == {k: v for k, v in previous.json().items() if k != "release_id"}):
                raise ValueError("Validation failed: {k: v for k, v in homologs.items() if k != 'release_id'} == {k: v for k, v in previous.json().items() if k != 'release_id'}")
        checks += ["plot availability", "abundance values and uncertainty", "source CSV", "v1 average", "new gene search", "homolog family and sequences"]
    report = dict(passed=True, url=url, checks=checks, examples=examples)
    output.write_text(json.dumps(report, indent=2) + "\n")
    print(json.dumps(report, indent=2), flush=True)


if __name__ == "__main__":
    p = argparse.ArgumentParser(description=__doc__)
    p.add_argument("--url", default="http://127.0.0.1:8018")
    p.add_argument("--baseline", default="http://127.0.0.1:8010")
    p.add_argument("--output", type=Path, default=Path(".local/bezrutczyk-reanalysis-20261123/api-validation.json"))
    a = p.parse_args()
    check(a.url, a.baseline or None, a.output)
