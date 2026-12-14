"""Read-only smoke/performance checks for a release-bound production views API."""

import argparse
import csv
import io
import json
import statistics
import time
from pathlib import Path

import httpx2 as httpx


def check(base_url, release):
    timings = []
    with httpx.Client(base_url=base_url.rstrip("/"), timeout=60) as client:
        metadata = client.get("/api/v2/release")
        metadata.raise_for_status()
        meta = metadata.json()
        if not (meta["release_id"] == release and meta["dataset_count"] == 18 and len(meta["datasets"]) == 18):
            raise ValueError("Validation failed: meta['release_id'] == release and meta['dataset_count'] == 18 and (len(meta['datasets']) == 18)")
        if not (meta["observation_count"] == 419509 and meta["gene_count"] == 112093):
            raise ValueError("Validation failed: meta['observation_count'] == 419509 and meta['gene_count'] == 112093")
        for query in ["PGR5", "pepc", "Zm00001d", "rubisco", "PGRL1α", "%_"] * 4:
            start = time.perf_counter()
            response = client.get("/api/v2/search", params=dict(q=query, release_id=release))
            response.raise_for_status()
            timings.append((time.perf_counter() - start) * 1000)
            if query == "%_":
                if not (response.json()["matches"] == []):
                    raise ValueError("Validation failed: response.json()['matches'] == []")
            elif query == "pepc":
                if not (response.json()["matches"] and all(
                    "kinase" not in r["description"].lower() for r in response.json()["matches"]
                )):
                    raise ValueError("Validation failed: response.json()['matches'] and all(('kinase' not in r['description'].lower() for r in response.json()['matches']))")
        selection = dict(
            identifiers=["PGR5", "PGRL1alpha", "PGRL1beta"], release_id=release, include_plant_options=True
        )
        response = client.post("/api/v2/availability", json=selection)
        response.raise_for_status()
        data = response.json()
        plots = {v["id"]: [p["id"] for p in v["plots"]] for v in data["views"]}
        if not ({
            "dots",
            "heatmap",
            "abundance_dots",
            "abundance_heatmap",
            "uncertainty",
            "condition_profile",
            "te_dots",
            "te_heatmap",
            "rna_ribo",
        } <= set(plots["direct_M_BS"])):
            raise ValueError("Validation failed: {'dots', 'heatmap', 'abundance_dots', 'abundance_heatmap', 'uncertainty', 'condition_profile', 'te_dots', 'te_heatmap', 'rna_ribo'} <= set(plots['direct_M_BS'])")
        if not ("marker_matrix" in plots["context"] and "targeted" not in plots):
            raise ValueError("Validation failed: 'marker_matrix' in plots['context'] and 'targeted' not in plots")
        exports = {}
        for kind in ["measurements", "translation"]:
            response = client.post("/api/v2/export?kind=" + kind, json=selection)
            response.raise_for_status()
            rows = list(csv.DictReader(io.StringIO(response.text)))
            if not (rows and all(r["reference"] for r in rows)):
                raise ValueError("Validation failed: rows and all((r['reference'] for r in rows))")
            exports[kind] = len(rows)
        for change in [dict(datasets=[]), dict(loci=[]), dict(species=[])]:
            response = client.post("/api/v2/availability", json=dict(selection, **change))
            response.raise_for_status()
            if not (response.json()["views"] == []):
                raise ValueError("Validation failed: response.json()['views'] == []")
        if not (client.get("/api/v2/search", params=dict(q="pepc", release_id="stale")).status_code == 409):
            raise ValueError("Validation failed: client.get('/api/v2/search', params=dict(q='pepc', release_id='stale')).status_code == 409")
        response = client.post(
            "/api/v1/export", json=dict(identifiers=["PGRL1beta"], datasets=["nix2026_cl"], species=["Sv"])
        )
        response.raise_for_status()
        rows = list(csv.DictReader(io.StringIO(response.text)))
        if not (len(rows[0]) == 18 and float(rows[0]["m"]) == 318.9236253364068):
            raise ValueError("Validation failed: len(rows[0]) == 18 and float(rows[0]['m']) == 318.9236253364068")
    return dict(
        release_id=release,
        dataset_count=18,
        observation_count=419509,
        gene_count=112093,
        plots=plots,
        export_rows=exports,
        search_requests=len(timings),
        search_median_ms=statistics.median(timings),
        search_p95_ms=sorted(timings)[int(0.95 * (len(timings) - 1))],
        checks="Passed",
    )


if __name__ == "__main__":
    p = argparse.ArgumentParser(description=__doc__)
    p.add_argument("--base-url", required=True)
    p.add_argument("--release", required=True)
    p.add_argument("--output", type=Path, required=True)
    a = p.parse_args()
    report = check(a.base_url, a.release)
    a.output.write_text(json.dumps(report, indent=2) + "\n")
    print(json.dumps(report, indent=2))
