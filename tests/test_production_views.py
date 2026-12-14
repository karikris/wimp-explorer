"""Production capabilities: source observations, missingness and PHP/Python parity."""

import csv
import io
import json
import os
import sqlite3
import subprocess
from pathlib import Path

import httpx2 as httpx
import pytest
from wimp.adapters import DATASETS, adapt
from wimp.expression_contract import ARCHIVED_DATASETS, DEFAULT_DATASETS, PUBLIC_DATASETS
from wimp.production_views import SelectionV2, bundle
from wimp.service import Store
from wimp.visualisations import plot_support


def test_untested_single_cell_is_not_zero():
    ds = next(d for d in DATASETS if d["dataset_id"] == "bez")
    raw = dict(Gene_ID_B73v4="test", Status="Detected, not tested", log2_BS_over_M=None,
               M_mean_SCT_UMI=None, BS_mean_SCT_UMI=None)
    assert adapt(ds, raw, 2)["effect"] is None
    raw.update(Status="Tested", log2_BS_over_M=0)
    assert adapt(ds, raw, 2)["effect"] == 0


def test_abundance_capability_accepts_independent_displayable_cells():
    def measurement(id, cell, unit, value, **kw):
        return dict(
            measurement_id=id,
            dataset_id="d",
            species="Zm",
            feature_id="f",
            unit=unit,
            quantity_type="protein_abundance",
            material_id="m",
            condition="",
            cell_type=cell,
            value=value,
            status="observed",
            **kw,
        )

    data = {"results": [], "comparisons": {}}
    rows = [measurement("a", "M", "ppm", 0, uncertainty=0, uncertainty_type="SE"), measurement("b", "BS", "nSAF", 2)]
    support = plot_support("direct_M_BS", data, rows)
    assert support["abundance_dots"]["measurement_ids"] == ["a", "b"]
    assert "uncertainty" not in support
    rows[1]["unit"] = "ppm"
    assert "abundance_dots" in plot_support("direct_M_BS", data, rows)
    rows[1]["status"] = "missing"
    assert plot_support("direct_M_BS", data, rows)["abundance_dots"]["measurement_ids"] == ["a"]
    assert "sample_dots" not in support


URL = os.environ.get("WIMP_SHARED_URL")
RELEASE = Path(os.environ.get("WIMP_TEST_RELEASE", "releases/current"))
live = pytest.mark.skipif(not URL or not RELEASE.exists(), reason="Isolated production adapter unavailable")


@live
@pytest.mark.parametrize(
    "selection",
    [
        dict(identifiers=["PGR5", "PGRL1alpha", "PGRL1beta"]),
        dict(identifiers=["PEPC1", "rbcL"], include_plant_options=True),
        dict(identifiers=["PGR5"], evidence_class="context"),
        dict(identifiers=["PGR5"], datasets=[]),
        dict(identifiers=["PGR5"], loci=[]),
        dict(identifiers=["PGR5"], species=[]),
        dict(identifiers=["unknown"]),
        dict(identifiers=["PGRL1beta"], datasets=["nix2026_cl"], species=["Sv"]),
        dict(identifiers=["PGR5", "PGR5"]),
        dict(identifiers=["PGR5"], include_context_markers=True, excluded_loci=["Zm00001d031850"]),
        dict(identifiers=["PGR5", "PGRL1alpha"], include_context_markers=True, include_plant_options=True),
    ],
)
def test_php_bundle_and_availability_match_release(selection):
    st = Store(RELEASE.resolve())
    s = SelectionV2(**selection)
    if s.datasets is not None and set(s.datasets) - {d["dataset_id"] for d in st.datasets}:
        for endpoint in ("evidence", "measurements", "availability"):
            assert httpx.post(f"{URL}/api/v2/{endpoint}", json=selection).status_code == 422
        return
    datasets = s.datasets if s.datasets is not None else st.default_datasets
    base = st.evidence(s.identifiers, s.species, datasets, s.loci, s.related)
    base["selection_provenance"] = dict(release_id=st.manifest["release_id"],
                                        selection_revision=st.manifest.get("selection_revision"),
                                        selection_mode="default" if s.datasets is None else "explicit",
                                        datasets=sorted(set(datasets)))
    expected = bundle(st, base, s, s.evidence_class)
    actual = httpx.post(URL + "/api/v2/evidence", json=selection, timeout=60)
    assert actual.status_code == 200, actual.text
    actual_data = actual.json()
    for actual_result, expected_result in zip(actual_data["results"], expected["evidence"]["results"], strict=True):
        for field in ("mean", "se"):
            value = expected_result["summary"][field]
            if value is not None:
                assert actual_result["summary"][field] == pytest.approx(value, rel=0, abs=1e-12)
                actual_result["summary"][field] = value
    assert actual_data == expected["evidence"]
    response = httpx.post(URL + "/api/v2/measurements", json=selection, timeout=60)
    assert response.status_code == 200, response.text
    assert response.json()["measurements"] == expected["measurements"]
    available = httpx.post(URL + "/api/v2/availability", json=selection, timeout=60).json()
    view = available["selected_view"]
    support = plot_support(view, available["evidence"], available["measurements"])
    assert available["plot_support"] == support
    assert {p["id"] for v in available["views"] if v["id"] == view for p in v["plots"]} == set(support)
    assert not any(
        p["id"] in {"targeted_dots", "sample_dots", "region_dots", "region_heatmap"}
        for v in available["views"]
        for p in v["plots"]
    )


@live
def test_maize_presentation_matches_php_and_python_without_changing_measurements(monkeypatch):
    from fastapi.testclient import TestClient
    from wimp import api

    st = Store(RELEASE.resolve())
    if not st.plot_labels:
        pytest.skip("Requires a release-bound plot-label catalogue")
    monkeypatch.setenv("WIMP_RELEASE", str(RELEASE.resolve()))
    query = "SEVIR.1G016600"
    payload = {"identifiers": [query], "datasets": ["friso"], "include_plant_options": True}
    ids = ["Zm00001d016134", "Zm00001d053432"]
    with httpx.Client(base_url=URL, timeout=60) as php, TestClient(api.app) as python:
        for client in (php, python):
            response = client.post("/api/v2/availability", json=payload)
            response.raise_for_status()
            result = response.json()
            assert result["plot_label_revision"] == st.plot_labels.revision
            genes = {g["gene_id"]: g for g in result["evidence"]["results"][0]["genes"]}
            assert genes[query]["plot_code"] == "PetC"
            assert [(genes[id]["refgen_v5_symbol"], genes[id]["direct_orthologue_of"]) for id in ids] == [
                ("ris1", [query]), ("ris2", [query])]
            selection = next(option for option in result["plant_options"] if option["id"] == "direct_M_BS")
            assert {g["gene_id"]: g["refgen_v5_symbol"] for g in selection["genes"] if g["gene_id"] in ids} == dict(zip(ids, ("ris1", "ris2"), strict=True))
            raw = client.post("/api/v2/measurements", json=payload)
            raw.raise_for_status()
            original = {m["measurement_id"]: m for m in raw.json()["measurements"]}
            projected = [m for m in result["measurements"] if m["observation_id"] == "friso:441"]
            assert {m["cell_type"] for m in projected} == {"M", "BS"}
            for m in projected:
                assert [g["refgen_v5_symbol"] for g in m["source_loci"]] == ["ris1", "ris2"]
                assert {**m, "source_loci": [
                    {k: v for k, v in g.items() if k not in ("plot_code", "refgen_v5_symbol")}
                    for g in m["source_loci"]]} == original[m["measurement_id"]]


@live
def test_upload_gene_ids_match_between_php_and_python():
    st = Store(RELEASE.resolve())
    accepted = ["Zm00001d031850", "sevir.6g259600", "Sobic.007G161500", "ZemaCp032", "GRMZM2G083841",
                "AC203966.5_FG002", "SORBI_3003G237400", "SEVIR_6G259600v2"]
    if st.manifest.get("annotation_index", 0) >= 2:
        accepted.extend(["zm00001eb378140", "Zm00001eb193660", "Zm00001eb000030"])
    inputs = accepted + ["PGR5", "PHT2-1", "SEVIR.6G2596", "SEVIR_6G259600", "Zm00001eb999999", "Zm00001d999999",
                         "A0A4U6W5Q6", "AT3G01310", "Zm00001d031850_T001", "Zm00001eb193660@Zm00001d052164"]
    body = {"release_id": st.manifest["release_id"], "identifiers": inputs}
    response = httpx.post(URL + "/api/v2/gene-ids", json=body)
    assert response.status_code == 200
    assert st.known_gene_ids(inputs) == accepted
    assert response.json() == {"release_id": body["release_id"], "gene_ids": accepted}
    assert httpx.post(URL + "/api/v2/gene-ids", json={**body, "release_id": "other"}).status_code == 409


@live
def test_search_ranking_and_literal_wildcards():
    # Independent Python oracle, including all catalogue genes (not measured-only).
    st = Store(RELEASE.resolve())
    from wimp.production_views import router

    api = router(lambda: st, lambda _: None, lambda _: None)
    search = next(r.endpoint for r in api.routes if r.path.endswith("/search"))
    for q in ["PGR5", "pepc", "Zm00001d", "rubisco", "PGRL1α", "%_", "\\", "x' OR 1=1 --"]:
        if len(q) < 2:
            continue
        response = httpx.get(URL + "/api/v2/search", params=dict(q=q, limit=12), timeout=60)
        assert response.status_code == 200, response.text
        assert response.json() == search(q, None, 12)
    for params, code in [
        (dict(q="a"), 422),
        (dict(q="pepc", limit=51), 422),
        (dict(q="pepc", release_id="stale"), 409),
    ]:
        assert httpx.get(URL + "/api/v2/search", params=params).status_code == code


@live
def test_exports_retain_quantities_and_references():
    selection = dict(identifiers=["PGR5", "PGR5"])
    data = httpx.post(URL + "/api/v2/evidence", json=selection, timeout=60).json()
    for kind in ["measurements", "translation"]:
        response = httpx.post(URL + "/api/v2/export?kind=" + kind, json=selection, timeout=60)
        assert response.status_code == 200, response.text
        rows = list(csv.DictReader(io.StringIO(response.text)))
        assert rows and all(r["reference"] for r in rows)
        field = "measurement_id" if kind == "measurements" else "observation_id"
        assert len(rows) == len({r[field] for r in rows})
        if kind == "translation":
            expected = {p["observation_id"]: p for p in data["results"][0]["translation_effects"]}
            for row in rows:
                for key in ["effect", "rna_effect", "ribo_effect", "q"]:
                    assert float(row[key]) == expected[row["observation_id"]][key]
        else:
            for row in rows:
                if row["dataset_id"].startswith("nix2026_ribaq_"):
                    assert row["n"] == row["source_reported_n"]
                else:
                    assert row["n"] == ""
    compact = list(csv.reader(io.StringIO(httpx.post(URL + "/api/v1/export", json=selection, timeout=60).text)))
    assert {"reference","effect","log2_BS_over_M"} <= set(compact[0])
    if httpx.get(URL+"/api/v2/release").json().get("annotation_index",0)>=2:
        assert len(compact[0])==26 and {"feature_id","source_identifier","requested_identifiers","resolved_wimp_ids","v5_gene_ids","mapping_status","lookup_provenance"}<=set(compact[0])
    else:
        assert len(compact[0])==19


@live
def test_python_and_php_downloads_expose_the_same_selected_sources(monkeypatch):
    from fastapi.testclient import TestClient
    from wimp import api

    monkeypatch.setattr(api.app.state, "store", Store(RELEASE.resolve()), raising=False)
    selection = {"identifiers": ["SEVIR.1G068400", "PGR5"], "datasets": ["calace", "nix2026_ribaq_hl"]}
    paths = ("/api/v1/export", "/api/v1/export?columns=full", "/api/v2/export?kind=observations",
             "/api/v2/export?kind=observations&columns=full", "/api/v2/export?kind=measurements")
    with httpx.Client(base_url=URL, timeout=60) as php:
        python = TestClient(api.app)
        for path in paths:
            data = []
            for client in (php, python):
                response = client.post(path, json=selection)
                response.raise_for_status()
                reader = csv.DictReader(io.StringIO(response.text))
                records = list(reader)
                assert {r["dataset_id"] for r in records} == set(selection["datasets"])
                assert all(r["reference"] for r in records)
                if "columns=full" in path:
                    corrected = next(r for r in records if r["feature_id"].upper() == "SEVIR.1G068400")
                    assert float(corrected["q"]) == 0.002 and float(json.loads(corrected["source_json"])["q"]) == 2
                key = "measurement_id" if "kind=measurements" in path else "observation_id"
                data.append((reader.fieldnames, {(r[key], r["dataset_id"], r["reference"]) for r in records}))
            assert data[0] == data[1]


@live
def test_php_predicates_match_python_edge_cases():
    php = os.environ["PHP_BIN"]
    source = "require 'hosting/shared/backend.php';require 'hosting/shared/views.php';$b=json_decode(stream_get_contents(STDIN),true);echo json_encode((object)\\Wimp\\Shared\\plotSupportV2('direct_M_BS',$b));"
    for value, status in [(0, "observed"), (None, "missing"), (1, "censored")]:
        p = dict(
            observation_id="d:1",
            dataset_id="d",
            species="Zm",
            feature_id="f",
            effect=value,
            status=status,
            cluster="",
            effect_semantics="direct",
        )
        b = dict(
            evidence=dict(
                results=[dict(input="x", points=[p], translation_effects=[])], comparisons=dict(profiles=[], scatter=[])
            ),
            measurements=[],
        )
        actual = json.loads(subprocess.check_output([php, "-r", source], input=json.dumps(b).encode()))
        assert actual == plot_support("direct_M_BS", b["evidence"], [])


@live
def test_observation_download_matches_selected_view_and_exclusions():
    for selection in [
        dict(identifiers=["PGR5"], evidence_class="context"),
        dict(identifiers=["PGR5"], excluded_loci=["Zm00001d031850"]),
        dict(identifiers=["PGR5"], loci=[]),
    ]:
        evidence = httpx.post(URL + "/api/v2/evidence", json=selection).json()
        response = httpx.post(URL + "/api/v2/export?kind=observations", json=selection)
        assert response.status_code == 200, response.text
        rows = list(csv.DictReader(io.StringIO(response.text)))
        assert {r["observation_id"] for r in rows} == {
            p["observation_id"] for r in evidence["results"] for p in r["points"]
        }
        if rows:
            assert all(r["reference"] for r in rows)
            assert all(r["log2_BS_over_M"] == r["effect"] for r in rows if r["effect_semantics"] == "log2(BS/M) direct")


def test_aggregate_record_limit_preserves_request_bounds():
    from types import SimpleNamespace
    from fastapi import HTTPException

    p = dict(
        effect_semantics="direct",
        summary_eligible=False,
        observation_id="d:1",
        dataset_id="d",
        species="Zm",
        feature_id="f",
        gene_ids=["g"],
        mapping_methods=["direct"],
        m=1,
        bs=2,
        m_se=None,
        bs_se=None,
        n_m=None,
        n_bs=None,
        sample_unit="unknown",
        status="observed",
        source_file="fixture",
        source_row=1,
        detail="",
        sample_design="unknown",
    )
    base = dict(results=[dict(input="g", points=[dict(p, observation_id=f"d:{i}") for i in range(10001)])])
    st = SimpleNamespace(
        datasets=[dict(dataset_id="d", assay="RNA", metric="TPM", label="fixture")], path=Path("/no-source")
    )
    with pytest.raises(HTTPException, match="20000"):
        bundle(st, base, SelectionV2(identifiers=["g"]), "direct_M_BS")


@live
def test_overview_retains_source_loci_and_preserves_the_dataset_average():
    selection = dict(identifiers=["PGR5", "NdhH", "SEVIR.5G251700", "Sobic.003G237400", "Zm00001d011471", "Zm00001d044060"],
                     include_context_markers=True, include_plant_options=True)
    overview = httpx.post(URL + "/api/v2/availability", json=selection, timeout=60).json()
    legacy = httpx.post(URL + "/api/v1/evidence", json=selection, timeout=60).json()
    for result, old in zip(overview["evidence"]["results"], legacy["results"], strict=True):
        if result.get("evidence_policy")=="december-8020":
            from wimp.service import december_summary
            raw=[p for p in old["points"] if p["effect_semantics"]=="direct" and p.get("effect_display_eligible",True)]
            expected=december_summary(raw)
            assert result["summary"]["n"]==expected["n"]
            assert result["summary"]["mean"]==pytest.approx(expected["mean"])
            assert result["summary"]["se"] == pytest.approx(expected["se"])
            assert result["summary"]["observation_ids"] == expected["observation_ids"]
            fields = ("observation_id", "feature_id", "effect", "m", "bs", "source_row", "source_json")
            def single_cell_rows(rows, cols=fields):
                return [tuple(p[k] for k in cols) for p in rows if p["dataset_id"] == "bez"]
            assert single_cell_rows(result["points"]) == single_cell_rows(old["points"])
            ids = [p["observation_id"] for p in result["points"]]
            assert len(ids) == len(set(ids)) and all(":combined:" not in oid for oid in ids)
            continue
        assert result["summary"]["n"] == old["summary"]["n"]
        assert result["summary"]["mean"] == pytest.approx(old["summary"]["mean"], abs=1e-12)
        source_ids = set()
        for p in result["points"]:
            if p["contributes_to_summary"]:
                assert ":combined:" not in p["observation_id"]
                source_ids.add(p["observation_id"])
        assert source_ids == set(old["summary"]["observation_ids"])
    limited = httpx.post(URL + "/api/v2/availability", json=dict(selection, datasets=["bez"]), timeout=60).json()
    pgr5 = limited["evidence"]["results"][0]
    assert pgr5["summary"]["n"]==(1 if pgr5.get("evidence_policy")=="december-8020" else 2)
    assert pgr5["summary"]["mean"]==pytest.approx(sum(p["effect"] for p in pgr5["points"])/len(pgr5["points"]))
    assert limited["measurements"] and {m["dataset_id"] for m in limited["measurements"]} == {"bez"}


def test_shared_agi_ignores_conflicting_hits_and_symbol_only_matches():
    from wimp.annotation_search import query_template
    from wimp.visualisations import EVIDENCE_METADATA
    sql = query_template("similar-genes.sql")
    species = list(EVIDENCE_METADATA["species"])
    with sqlite3.connect(":memory:") as db:
        db.executescript("""
            CREATE TABLE ann_gene (gid INTEGER, gene_id TEXT, species TEXT);
            CREATE TABLE ann_term (tid INTEGER, term TEXT);
            CREATE TABLE ann_link (gid INTEGER, src INTEGER, field INTEGER, tid INTEGER);
            INSERT INTO ann_gene VALUES (1,'query','Sv'),(2,'other','Sb'),(3,'ambiguous','Zm'),(4,'symbol_only','Zm'),(5,'outgroup','Os');
            INSERT INTO ann_term VALUES (1,'AT2G15620'),(2,'AT3G00010'),(3,'NIR1');
            INSERT INTO ann_link VALUES (1,6,10,1),(1,6,11,3),(2,6,10,1),
                (3,6,10,1),(3,6,10,2),(4,6,10,2),(4,6,11,3),(5,6,10,1);
        """)
        lookup = sql.replace("__IDS__", "?").replace("__SPECIES__", ",".join("?" for _ in species))
        assert [r[0] for r in db.execute(lookup, (6, 10, 11, "query", *species))] == ["other", "query"]
        assert list(db.execute(lookup, (6, 10, 11, "ambiguous", *species))) == []


@live
def test_nir1_shared_reference_is_separate_from_native_families():
    from wimp.annotation_search import similar_gene_matches
    st = Store(RELEASE.resolve())
    if st.manifest.get("annotation_index", 0) < 3 or not st.manifest.get("relationship_contract"):
        pytest.skip("Release predates cross-family annotation comparisons")
    primary = {"SEVIR.1G338000", "Sobic.004G309300", "Zm00001d018161", "Zm00001d052164", "Zm00001d052165"}
    other = {"Zm00001d032085", "Zm00001d049977"}
    with httpx.Client(base_url=URL + "/api/v2/", timeout=60) as client:
        for seed in ["SEVIR.1G338000", "Sobic.004G309300", "Zm00001d052164", "Zm00001d032085"]:
            response = client.post("similar-genes", json={"identifiers": [seed], "release_id": st.manifest["release_id"]})
            response.raise_for_status()
            hits = response.json()["matches"]
            assert hits == similar_gene_matches(st.path / "annotations.sqlite", [seed])
            assert {(r["agi"], r["reference_symbol"]) for r in hits} == {("AT2G15620", "NIR1")}
            assert {(r["gene_id"], r["orthogroup_id"]) for r in hits} == (
                {(g, "OG0019513") for g in primary} | {(g, "OG0021153") for g in other})
        scoped = client.post("query", json={"identifiers": sorted(other), "related": False}).json()["evidence"]["results"]
        assert {r["input"] for r in scoped} == other
        for result in scoped:
            assert result["direct_loci"] == result["family_loci"] == [result["input"]]
            assert all(p["gene_ids"] == [result["input"]] for p in result["points"])
        assert client.post("similar-genes", json={"identifiers": ["unknown"]}).json()["matches"] == []
        assert client.post("similar-genes", json={"identifiers": ["SEVIR.1G338000"], "release_id": "stale"}).status_code == 409


@live
def test_nix_600_retains_nir1_mesophyll_abundance_with_no_paired_effect():
    response = httpx.post(URL + "/api/v2/query", json={"identifiers": ["SEVIR.1G338000"]}, timeout=60)
    response.raise_for_status()
    records = response.json()["evidence"]["results"][0]["points"]
    high = next(p for p in records if p["dataset_id"] == "nix2026_ribaq_hl")
    moderate = next(p for p in records if p["dataset_id"] == "nix2026_ribaq_ml")
    assert (high["source_sheet"], high["source_row"], high["protein_group"]) == ("Table S6", 344, "A0A4U6WJV2")
    assert (high["n_m"], high["n_bs"], high["bs"], high["effect"]) == (3, 0, None, None)
    assert high["m"] == pytest.approx(229.71196)
    assert high["m_se"] == pytest.approx(43.82218)
    assert (moderate["n_m"], moderate["n_bs"]) == (3, 3)
    assert moderate["effect"] == pytest.approx(-3.050687)


@live
def test_prepared_query_respects_explicit_dataset_filters():
    body = {"identifiers": ["PGR5"]}
    with httpx.Client(base_url=URL, timeout=60) as client:
        def bundle_for(**selection):
            response = client.post("/api/v2/query", json={**body, **selection})
            response.raise_for_status()
            return response.json()

        full = bundle_for()
        explicit = bundle_for(datasets=sorted(PUBLIC_DATASETS))
        for response, mode in ((full, "default"), (explicit, "explicit")):
            provenance = response.pop("selection_provenance")
            assert response["evidence"].pop("selection_provenance") == provenance
            assert provenance["selection_mode"] == mode and provenance["datasets"] == sorted(PUBLIC_DATASETS)
        assert full == explicit
        points = full["evidence"]["results"][0]["points"]
        for datasets in (["nix2026_ribaq_hl"], []):
            selected = bundle_for(datasets=datasets)
            expected = [p["observation_id"] for p in points if p["dataset_id"] in datasets]
            assert bool(expected) == bool(datasets)
            assert [p["observation_id"] for p in selected["evidence"]["results"][0]["points"]] == expected
            assert selected["measurements"] == [m for m in full["measurements"] if m["dataset_id"] in datasets]


@live
def test_nix_is_counted_once_and_uses_source_model_in_average():
    request = dict(identifiers=["PGR5", "PGRL1alpha", "PGRL1beta"], include_context_markers=True)
    with httpx.Client(base_url=URL, timeout=60) as client:
        response = client.post("/api/v2/availability", json=request)
        response.raise_for_status()
        full = response.json()
        defaults=set(client.get("/api/v2/release").json()["default_datasets"])
        without = client.post(
            "/api/v2/availability",
            json=dict(request, datasets=sorted(defaults - {"nix2026_ribaq_ml"})),
        ).json()
        for result, old in zip(full["evidence"]["results"], without["evidence"]["results"], strict=True):
            nix = [p for p in result["points"] if p["dataset_id"] == "nix2026_ribaq_ml" and p["summary_eligible"]]
            assert nix and all(p["contributes_to_summary"] for p in nix)
            contributions=[p["effect"] for p in nix]
            if result.get("evidence_policy")=="december-8020":
                contributions=[sum(contributions)/len(contributions)]
            expected=(old["summary"]["mean"]*old["summary"]["n"]+sum(contributions))/(old["summary"]["n"]+len(contributions))
            assert result["summary"]["mean"] == pytest.approx(expected, abs=1e-12)
            assert result["summary"]["n"] == old["summary"]["n"] + len(contributions)
        only = client.post(
            "/api/v2/availability",
            json=dict(identifiers=["PGRL1beta"], include_context_markers=True, datasets=["nix2026_ribaq_ml"]),
        ).json()["evidence"]["results"][0]
        values = [p["effect"] for p in only["points"] if p["contributes_to_summary"]]
        assert only["summary"]["n"] == (1 if only.get("evidence_policy")=="december-8020" else len(values))
        assert only["summary"]["mean"] == pytest.approx(sum(values)/len(values))


@live
def test_archived_datasets_are_absent_from_public_counts_evidence_and_exports():
    with httpx.Client(base_url=URL, timeout=60) as client:
        for version in ["v1", "v2"]:
            meta = client.get(f"/api/{version}/release").json()
            defaults = DEFAULT_DATASETS
            assert set(meta["default_datasets"])==defaults
            assert meta["dataset_count"] == 14 and {d["dataset_id"] for d in meta["datasets"]} == PUBLIC_DATASETS
            assert meta["observation_count"] == 344746
            evidence = client.post(
                f"/api/{version}/evidence", json=dict(identifiers=["PGR5"], include_context_markers=True)
            ).json()
            result = evidence["results"][0]
            assert {p["dataset_id"] for p in result["points"]} <= defaults
            assert {oid.split(":")[0] for oid in result["summary"]["observation_ids"]} <= defaults
            export = client.post(
                f"/api/{version}/export" + ("?kind=observations" if version == "v2" else ""),
                json=dict(identifiers=["PGR5"]),
            ).text
            assert {r["dataset_id"] for r in csv.DictReader(io.StringIO(export))} <= defaults
            for retired in ARCHIVED_DATASETS:
                assert (
                    client.post(
                        f"/api/{version}/evidence", json=dict(identifiers=["PGR5"], datasets=[retired])
                    ).status_code
                    == 422
                )


def test_three_plot_support_and_single_cell_php_parity():
    import shutil

    points = [
        dict(observation_id="bulk", species="Zm", effect=1, effect_semantics="direct", status="observed"),
        dict(observation_id="marker", species="Sb", effect=-2, effect_semantics="marker", status="observed"),
        dict(observation_id="missing", species="Sv", effect=None, effect_semantics="marker", status="missing"),
    ]
    for point in points:
        point["cluster"] = "BS" if point["effect_semantics"] == "marker" else None
    data = dict(results=[dict(points=points, translation_effects=[])], comparisons=dict(profiles=[], scatter=[]))
    expected = plot_support("direct_M_BS", data, [])
    assert set(expected) == {"dots", "heatmap"}
    assert expected["heatmap"]["observation_ids"] == ["bulk", "marker"]
    assert plot_support("context", data, []) == {}
    php = os.environ.get("PHP_BIN") or shutil.which("php")
    if not php:
        pytest.skip("PHP unavailable for parity")
    code = "require 'hosting/shared/backend.php'; require 'hosting/shared/views.php'; echo json_encode(\\Wimp\\Shared\\plotSupportV2('direct_M_BS',json_decode(stream_get_contents(STDIN),true)));"
    actual = json.loads(subprocess.check_output([php, "-n", "-r", code], input=json.dumps(dict(evidence=data, measurements=[])).encode()))
    assert actual == expected


@live
def test_comparison_family_coverage_matches_independent_source_observations():
    if Store(RELEASE.resolve()).manifest.get("annotation_index", 0) < 3:
        pytest.skip("Release predates cross-family annotation comparisons")
    with httpx.Client(base_url=URL + "/api/v2/", timeout=60) as client:
        def query(identifiers, **options):
            response = client.post("query", json={"identifiers": identifiers, **options})
            response.raise_for_status()
            return response.json()

        seed = "SEVIR.4G143500"
        anchor = "Zm00001d053453"
        candidate = query([seed], include_comparison_support=True)
        primary = query([seed])
        assert candidate["evidence"] == primary["evidence"]
        assert candidate["measurements"] == primary["measurements"]
        hits = [h for h in candidate["comparison_hits"] if h["orthogroup_id"] == "OG0004500"]
        members = [m for m in candidate["comparison_family_members"] if m["orthogroup_id"] == "OG0004500"]
        assert [h["gene_id"] for h in hits] == [anchor]
        assert all("agi" not in m for m in members)
        family = query([anchor])["evidence"]["results"][0]
        assert {m["gene_id"] for m in hits + members} == set(family["family_loci"])
        assert {m["species"] for m in hits + members} == {"Sv", "Sb", "Zm"}
        for member in hits + members:
            expected = set()
            for p in family["points"]:
                if member["gene_id"] not in p["gene_ids"] or p["status"] in {"missing", "not_detected", "censored"}:
                    continue
                mask = int(p["effect"] is not None and p["effect_display_eligible"])
                mask |= 2 * int(p["m"] is not None) | 4 * int(p["bs"] is not None)
                if mask:
                    expected.add((p["dataset_id"], p["species"], p["observation_id"], mask))
            assert {tuple(c) for c in member["coverage"]} == expected


@live
def test_comparison_label_candidates_match_full_release_membership():
    import pyarrow.parquet as pq

    store = Store(RELEASE.resolve())
    if not store.plot_labels or store.manifest.get("annotation_index", 0) < 3:
        pytest.skip("Requires the release-bound plot catalogue")
    seeds = ["SEVIR.4G143500", "SEVIR.1G338000", "SEVIR.2G357500", "SEVIR.8G177000"]
    with httpx.Client(base_url=URL + "/api/v2/", timeout=60) as client:
        response = client.post("query", json={"identifiers": seeds, "include_comparison_support": True})
        response.raise_for_status()
        bundle = response.json()
    families = {h["orthogroup_id"] for h in bundle["comparison_hits"] if h["orthogroup_id"]}
    run = store.manifest["relationship_contract"]["run_id"]
    rows = pq.read_table(
        RELEASE / "evolution_members.parquet", columns=["group_id", "species", "gene_id"],
        filters=[("group_id", "in", [f"{run}:{family}" for family in families])],
    ).to_pylist()
    first = {}
    for row in rows:
        key = (row["group_id"].split(":")[-1], row["species"])
        first[key] = min(first.get(key, row["gene_id"]), row["gene_id"])
    candidates = bundle["comparison_family_anchors"]
    assert len(candidates) == len(first)
    assert {(r["orthogroup_id"], r["species"]): r["gene_id"] for r in candidates} == first
    assert first["OG0006971", "Sv"] == "SEVIR.2G093540"
    assert all(r["gene_id"] != "SEVIR.2G093540" for r in bundle["comparison_hits"] + bundle["comparison_family_members"])
