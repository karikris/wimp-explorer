"""Compare the curated release with its parent, the supplied workbooks and public exports."""

import argparse
from collections import Counter, defaultdict
import csv
import io
import json
import math
from pathlib import Path
import re
from statistics import mean, stdev

import openpyxl
import pyarrow.parquet as pq
import xlrd

from wimp.adapters import CALACE_CORRECTIONS, CALACE_NOTE
from wimp.bezrutczyk import WORKBOOK, verify_workbook
from wimp.build import sha, validate
from wimp.expression_contract import ANNOTATION_SELECTION_REVISION, ARCHIVED_DATASETS, DEFAULT_DATASETS, PUBLIC_DATASETS


def require(condition, message):
    if not condition:
        raise ValueError(message)


def rows(release, dataset, columns=None):
    parts = [p for p in (release / "observations").glob("*/*.parquet")
             if p.parent.name.removeprefix("dataset=") == dataset]
    require(len(parts) == 1, "Expected one observation partition")
    return pq.ParquetFile(parts[0]).read(columns=columns).to_pylist()


def source_checks(parent, release, source):
    validate(release)
    verify_workbook(source / WORKBOOK)
    old = json.loads((parent / "manifest.json").read_text())
    new = json.loads((release / "manifest.json").read_text())
    require(new["parent_manifest_sha256"] == sha(parent / "manifest.json"), "Parent manifest checksum mismatch")
    for name, digest in old["files"].items():
        if name.startswith(("evolution_", "inference/", "observations/")) and Path(name).parent.name not in {"dataset=calace", "dataset=john"}:
            require(new["files"][name] == digest, "Inherited file checksum mismatch")
    with xlrd.open_workbook(str(source / "Denton 2017.xls"), on_demand=True) as wb:
        john = wb.sheet_by_name("John_2014")
        header = john.row_values(0)
        blank = [i for i in range(1, john.nrows) if not str(john.cell_value(i, 0)).strip()]
        require(blank == [john.nrows - 1], "Unexpected blank John row")
        tail = {k: v for k, v in zip(header, john.row_values(blank[0]), strict=True) if v != ""}
        require(tail == {"BS.vs.M_logFC": 6817.177988501268}, "Unexpected John tail")
        require(rows(release, "john") == [r for r in rows(parent, "john") if r["observation_id"] != "john:35216"], "John observations changed")
        tausta = wb.sheet_by_name("Tausta_2014")
        header = tausta.row_values(0)
        fields = [header.index(c) for c in
                  ("M.Section_14_tpm", "BS.Section_14_tpm", "BS.vs.M.Section14_logFC", "BS.vs.M.Section14_FDR")]
        tip = rows(release, "tausta_p9cm")
        require(len(tip) == tausta.nrows - 1, "Tausta row count mismatch")
        both_zero = 0
        for i, row in enumerate(tip, 1):
            m, b, coef, fdr = [tausta.cell_value(i, col) for col in fields]
            require((row["source_row"], row["feature_id"]) == (i + 1, tausta.cell_value(i, 0)), "Tausta feature mismatch")
            require((row["m"], row["bs"], row["q"]) == (None if m == "NA" else m, None if b == "NA" else b, fdr), "Tausta measurement mismatch")
            raw = json.loads(row["source_json"])
            require((raw["M_mean"], raw["BS_mean"]) == (m, b), "Tausta raw means mismatch")
            require(json.loads(row["source_json"])["log2_BS_M"] == coef, "Tausta raw effect mismatch")
            unresolved = (new.get("tausta_section14_unresolved") == "exclude" and m in ("NA", "") and
                          b in ("NA", "") and coef == 0 and fdr == 1)
            require(row["effect"] == (None if m == b == 0 or unresolved else coef), "Tausta effect mismatch")
            if unresolved:
                require(row["status"] == "unavailable" and not row["summary_eligible"], "Tausta eligibility mismatch")
            both_zero += m == b == 0
    wb = openpyxl.load_workbook(source / "Calace et al 2021.xlsx", read_only=True, data_only=True)
    try:
        values = iter(wb["Perseus output"].values)
        header = list(next(values))
        gene, acc, q = [header.index(k) for k in ("gen_phytozome", "Accession_Uniprot", "Student's T-test q-value BS_M")]
        invalid = {(r[gene].upper(), r[acc]): r[q] for r in values if isinstance(r[q], (int, float)) and not 0 <= r[q] <= 1}
    finally:
        wb.close()
    require(invalid == CALACE_CORRECTIONS, "Unexpected Calace corrections")
    changed = []
    for before, after in zip(rows(parent, "calace"), rows(release, "calace"), strict=True):
        raw = json.loads(before["source_json"])
        key = before["feature_id"].upper(), raw["acc"]
        if key in invalid:
            require(before["q"] == float(raw["q"]) == invalid[key], "Original Calace q mismatch")
            before["q"] = invalid[key] / 1000
            changed.append(key)
        require(before == after, "Changed Calace record")
    require(Counter(changed) == Counter(invalid.keys()), "Incomplete Calace correction set")
    return dict(calace_q_corrections=len(changed), john_removed=1, tausta_workbook_rows=len(tip),
                tausta_both_zero=both_zero, common_observations_unchanged_effect_and_call=old["observation_count"] - 1)


def workbook_checks(release, source):
    """Independently join the historical summary rows, including its archived sources."""
    register = pq.read_table(release / "datasets.parquet").to_pylist()
    labels = {r["label"]: r["dataset_id"] for r in register}
    labels.update({"Chotewutmontri 2023 RNA-seq": "chote_rna", "Chotewutmontri 2023 Ribo-seq": "chote_ribo",
                   "Setaria proteomics apLFQ (CL)": "nix2026_cl", "Bezrutczyk 2021 (scRNA-seq)": "bez"})
    workbook = openpyxl.load_workbook(source / "Cross-species_M-vs-BS_expression.xlsx", data_only=True, read_only=True)
    try:
        cases = defaultdict(list)
        for i, row in enumerate(workbook["M vs BS Summary"].values):
            if i < 4 or not row[1] or row[1] == "(all datasets)" or row[3] in (None, "—"):
                continue
            dataset = labels[row[1]]
            if dataset != "bez":  # This sheet contains the superseded cluster-marker contrasts.
                cases[dataset].append(row)
    finally:
        workbook.close()
    numeric = binary = 0
    for dataset, tests in cases.items():
        def key(name, dataset=dataset):
            value = re.sub(r"\s+", "", str(name)).casefold()
            if dataset == "nix2026_cl":
                return re.sub(r"^sevir[._](\d+g\d+)(?:v2)?$", r"sevir.\1", value)
            return value

        index = defaultdict(list)
        for r in rows(release, dataset, ["feature_id", "effect", "significance", "source_json"]):
            names = {r["feature_id"]}
            if dataset == "nix2026_cl":
                raw = json.loads(r["source_json"])
                names = {raw["id"], *raw["locus"].split(";")}
            for name in {key(n) for n in names}:
                index[name].append(r)
        for row in tests:
            locus = row[3]
            match = re.match(r"group (\d+):", locus, re.I) if dataset == "friso" else None
            hits = index[key(str(float(match[1])) if match else locus)]
            if len(hits) > 1 and dataset == "nix2026_cl":
                hits = [r for r in hits if json.loads(r["source_json"])["prot"] in (row[14] or "")]
            require(len(hits) == 1, "Workbook locus mismatch")
            if isinstance(row[11], (float, int)):
                numeric += 1
                require(math.isclose(row[11], hits[0]["effect"], abs_tol=0.0050000001), "Workbook effect mismatch")
            if row[12] in ("Yes", "No"):
                binary += 1
                require(hits[0]["significance"] == ("significant" if row[12] == "Yes" else "not_significant"), "Workbook significance mismatch")
    require((numeric, binary) == (1265, 845), "Workbook totals mismatch")
    return dict(workbook_effects=numeric, workbook_binary_calls=binary)


ARCHIVED_ENDPOINTS = (
    "v1/evidence", "v1/export", "v2/query", "v2/evidence", "v2/availability", "v2/measurements",
    "v2/export?kind=observations", "v2/export?kind=measurements", "v2/export?kind=translation",
)


class ArchivedRequestFailure(ValueError):
    def __init__(self, receipt):
        self.receipt = receipt
        super().__init__("Archived dataset response contract failed")


def archived_dataset_checks(api, identifiers, release_id):
    import httpx2 as httpx

    issued = 0
    outcomes = []
    for dataset in sorted(ARCHIVED_DATASETS):
        for path in ARCHIVED_ENDPOINTS:
            issued += 1
            try:
                response = api.post("/api/" + path, json=dict(identifiers=identifiers, release_id=release_id, datasets=[dataset]))
            except httpx.RequestError:
                status = None
            else:
                status = response.status_code
            outcomes.append(dict(dataset=dataset, path=path, status=status))
    completed = sum(item["status"] is not None for item in outcomes)
    rejected = sum(item["status"] == 422 for item in outcomes)
    receipt = dict(issued=issued, completed=completed, expected_rejections=rejected, outcomes=outcomes)
    if rejected != issued:
        raise ArchivedRequestFailure(receipt)
    return receipt


def serving_checks(port, release, base_url=None):
    import httpx2 as httpx

    ids = ["PGR5", "PGRL1alpha", "PGRL1beta"]
    manifest = json.loads((release / "manifest.json").read_text())
    with httpx.Client(base_url=base_url or f"http://127.0.0.1:{port}", timeout=45, trust_env=False) as api:
        def post(path, **extra):
            return api.post("/api/" + path, json=dict(identifiers=ids, release_id=release.name, **extra))
        for version in ("v1", "v2"):
            meta = api.get(f"/api/{version}/release").raise_for_status().json()
            require(meta["release_id"] == release.name and meta["effect_orientation"] == "log2(BS/M)", "Release identity or orientation mismatch")
            require({r["dataset_id"] for r in meta["datasets"]} == PUBLIC_DATASETS, "Selectable dataset inventory mismatch")
            require(next(r["note"] for r in meta["datasets"] if r["dataset_id"] == "calace") == CALACE_NOTE, "Calace provenance mismatch")
            defaults = set(manifest["default_datasets"])
            if manifest.get("annotation_index"):
                require(meta["selection_revision"] == ANNOTATION_SELECTION_REVISION, "Selection revision mismatch")
                defaults = DEFAULT_DATASETS
            elif meta.get("selection_revision") == "2026-12-03-nix-600":
                defaults = PUBLIC_DATASETS  # The 8020 serving revision of the frozen expression release.
            require(set(meta["default_datasets"]) == defaults, "Default dataset inventory mismatch")
            require({r["dataset_id"] for r in meta["datasets"] if r["default_selected"]} == defaults, "Default selection flags mismatch")
            require("publication mapping requires review" not in json.dumps(meta), "Publication review marker in metadata")
            require(not re.search(r"Cho\w*montri.{0,12}2023", json.dumps(meta), re.I), "Publication year mismatch")
        for dataset in ARCHIVED_DATASETS:
            suggestions = api.get("/api/v1/search", params={"q": dataset + ":"}).raise_for_status().json()
            require(not suggestions["matches"], "Archived dataset appears in search")
        names = api.get("/api/v1/search", params={"q": "tausta_p9cm:"}).raise_for_status().json()["matches"]
        require(names and all(a.startswith("tausta_p9cm:") for a in names), "Missing Tausta namespaced results")
        lookup = api.post("/api/v1/resolve", json={"identifiers": [names[0], names[0].split(":", 1)[1]],
                                                  "release_id": release.name}).raise_for_status().json()["results"]
        loci = [{c["gene_id"] for c in result["candidates"]} for result in lookup]
        require(loci[0] and loci[0] <= loci[1], "Tausta resolution mismatch")
        archived = archived_dataset_checks(api, ids, release.name)
        raw = post("v1/evidence").raise_for_status().json()["results"][0]
        per_dataset = defaultdict(list)
        for row in raw["points"]:
            if row["summary_eligible"]:
                per_dataset[row["dataset_id"]].append(row["effect"])
        means = [mean(values) for values in per_dataset.values()]
        summary = post("v2/evidence").raise_for_status().json()["results"][0]["summary"]
        require(summary["n"] == len(means) and math.isclose(mean(means), summary["mean"], abs_tol=1e-14), "Summary mean or count mismatch")
        require(math.isclose(stdev(means) / math.sqrt(len(means)), summary["se"], abs_tol=1e-14), "Summary standard error mismatch")
        for options, wanted in [({}, defaults), ({"datasets": sorted(PUBLIC_DATASETS)}, PUBLIC_DATASETS),
                                ({"datasets": []}, set())]:
            for path in ["v1/export", "v1/export?columns=full", *ARCHIVED_ENDPOINTS[-3:]]:
                response = post(path, **options).raise_for_status()
                exported = list(csv.DictReader(io.StringIO(response.text)))
                observed = {r["dataset_id"] for r in exported}
                require(observed == (wanted & {"chote_ribo"} if path.endswith("translation") else wanted), "Export dataset selection mismatch")
                for r in exported:
                    if r["dataset_id"].startswith("chote_"):
                        require("2021" in r["reference"] and "kiab272" in r["reference"], "Export citation mismatch")
            result = post("v1/export?format=json", **options).raise_for_status().json()
            require({p["dataset_id"] for r in result["results"] for p in r["points"]} == wanted, "JSON export selection mismatch")
        bundle = post("v2/query").raise_for_status().json()
        require({p["dataset_id"] for r in bundle["evidence"]["results"] for p in r["points"]} == PUBLIC_DATASETS, "Query bundle dataset inventory mismatch")
        # Include all five fixed proteins in a direct observation export, once each.
        response = api.post("/api/v2/export?kind=observations&columns=full",
                            json={"identifiers": [k[0] for k in CALACE_CORRECTIONS], "related": False, "datasets": ["calace"]})
        records = list(csv.DictReader(io.StringIO(response.raise_for_status().text)))
        fixed = {r["feature_id"].upper(): float(r["q"]) for r in records if r["feature_id"].upper() in {k[0] for k in CALACE_CORRECTIONS}}
        require(fixed == {gene: value / 1000 for (gene, _), value in CALACE_CORRECTIONS.items()}, "Corrected Calace export mismatch")
    return dict(public_observations=meta["observation_count"], selectable=len(PUBLIC_DATASETS), defaults=len(defaults),
                archived_requests_checked=archived["completed"], archived_requests=archived, pgr5_default_summary={k: summary[k] for k in ("n", "mean", "se")})


if __name__ == "__main__":
    parser = argparse.ArgumentParser(description=__doc__)
    for name in ("parent", "release", "source"):
        parser.add_argument(name, type=Path)
    target = parser.add_mutually_exclusive_group(required=True)
    target.add_argument("--port", type=int, help="Loopback port of the running expression reference")
    target.add_argument("--base-url", help="Explorer URL serving the expression release under verification")
    args = parser.parse_args()
    try:
        result = dict(release_id=args.release.name, **source_checks(args.parent, args.release, args.source),
                      **workbook_checks(args.release, args.source), **serving_checks(args.port, args.release, args.base_url))
    except ArchivedRequestFailure as exc:
        print(json.dumps(dict(release_id=args.release.name, passed=False, archived_requests=exc.receipt)))
        raise SystemExit(1) from None
    print(json.dumps(result, indent=2))
