"""Offline manuscript replay must retain identity, contributor policy and mismatches."""

from copy import deepcopy
import gzip
import json
import math
from pathlib import Path
import sys

import pyarrow.parquet as pq
import pytest

from wimp.adapters import DATASETS, adapt
from wimp.build import write
from wimp.expression_contract import PUBLIC_DATASETS
from wimp.relationships import ten_plant_contract

sys.path.insert(0, str(Path(__file__).resolve().parents[1] / "scripts"))
import replay_manuscript_gene_set as replay  # noqa: E402


def response_fixture():
    spec, _ = replay.load_spec(replay.DEFAULT_SPEC)
    request = dict(identifiers=[row["locus"] for row in spec["genes"]], release_id="manuscript-fixture",
                   species=spec["selection"]["species"], datasets=spec["selection"]["datasets"], related=True)
    results = []
    for entry in spec["genes"]:
        locus = entry["locus"]
        points = [dict(observation_id=f"{ds}:{locus}", dataset_id=ds, species="Sv", feature_id=locus,
                       gene_ids=[locus], effect=value, log2_BS_over_M=value, effect_semantics="direct",
                       contributes_to_summary=True, summary_eligible=True)
                  for ds, value in [("denton", 1.0), ("john", 3.0)]]
        results.append(dict(input=locus, status="resolved", seed_genes=[locus], evidence_policy="december-8020",
                            points=points, summary=dict(n=2, mean=2.0, se=1.0,
                                                        observation_ids=[p["observation_id"] for p in points])))
    evidence = dict(release_id=request["release_id"], staging=False, effect_orientation="log2(BS/M)", results=results,
                    selection_provenance=dict(release_id=request["release_id"], selection_revision="test-revision",
                                              selection_mode="explicit", datasets=request["datasets"]))
    return spec, request, evidence


def test_successful_independent_dataset_calculation():
    spec, request, evidence = response_fixture()
    rows = replay.calculate_response(evidence, spec, request, "test-revision")
    assert len(rows) == 11
    for row in rows:
        assert row["datasets"]["n"] == 2
        assert row["datasets"]["mean"] == 2
        assert row["datasets"]["se"] == 1
        assert row["study_groups"]["n"] == 2
        # With two observations, t=2 and df=1: the t distribution is Cauchy.
        assert row["datasets"]["p"] == pytest.approx(1 - 2 * math.atan(2) / math.pi)
    assert rows[0]["identity_status"] == "confirmed_from_embedded_figure"
    assert rows[0]["printed_comparison"]["status"] == "mismatch"
    assert replay.compare_printed(rows[0]["datasets"], None)["status"] == "not_asserted"


@pytest.mark.parametrize("fault", ["duplicate", "missing_id", "ineligible", "nonfinite", "non_direct",
                                    "missing_summary_id", "duplicate_summary_id", "denominator", "served_mean", "seed"])
def test_invalid_contributors_and_membership_fail(fault):
    spec, request, evidence = response_fixture()
    row = evidence["results"][0]
    if fault == "duplicate":
        row["points"].append(deepcopy(row["points"][0]))
    elif fault == "missing_id":
        row["points"][0].pop("observation_id")
    elif fault == "ineligible":
        row["points"][0]["summary_eligible"] = False
    elif fault == "nonfinite":
        row["points"][0]["effect"] = float("nan")
    elif fault == "non_direct":
        row["points"][0]["effect_semantics"] = "marker"
    elif fault == "missing_summary_id":
        row["summary"]["observation_ids"].pop()
    elif fault == "duplicate_summary_id":
        row["summary"]["observation_ids"].append(row["summary"]["observation_ids"][0])
    elif fault == "denominator":
        row["summary"]["n"] = 3
    elif fault == "served_mean":
        row["summary"]["mean"] = 99
    else:
        row["seed_genes"].append("unresolved-alternative")
    with pytest.raises(ValueError):
        replay.calculate_response(evidence, spec, request, "test-revision")


@pytest.mark.parametrize("fault", ["release", "selection", "orientation", "missing_locus"])
def test_response_identity_is_mandatory(fault):
    spec, request, evidence = response_fixture()
    if fault == "release":
        evidence["release_id"] = "another-release"
    elif fault == "selection":
        evidence["selection_provenance"]["datasets"] = ["john"]
    elif fault == "orientation":
        evidence["effect_orientation"] = "log2(M/BS)"
    else:
        evidence["results"].pop()
    with pytest.raises(ValueError):
        replay.calculate_response(evidence, spec, request, "test-revision")


@pytest.mark.parametrize("fault", ["identity", "selection", "duplicate_locus", "fig1_identity",
                                    "empty_claims", "missing_claim", "wrong_document", "missing_document",
                                    "missing_probability", "missing_mean", "missing_figure_probability"])
def test_wrong_spec_is_rejected(tmp_path, fault):
    spec, _ = replay.load_spec(replay.DEFAULT_SPEC)
    if fault == "identity":
        spec["spec_id"] = "unrelated-manuscript"
    elif fault == "selection":
        spec["selection"]["related"] = False
    elif fault == "duplicate_locus":
        spec["genes"][1]["locus"] = spec["genes"][0]["locus"]
    elif fault == "fig1_identity":
        spec["genes"][0]["identity_status"] = "inferred_without_evidence"
    elif fault == "empty_claims":
        for row in spec["genes"]:
            row["printed_claim"] = None
    elif fault == "missing_claim":
        spec["genes"][3]["printed_claim"] = None
    elif fault == "wrong_document":
        spec["source_document"]["sha256"] = "not-a-real-digest"
    elif fault == "missing_probability":
        spec["genes"][3]["printed_claim"].pop("p")
    elif fault == "missing_mean":
        spec["genes"][3]["printed_claim"].pop("mean")
    elif fault == "missing_figure_probability":
        spec["genes"][3]["printed_claim"].pop("figure_p")
    else:
        spec.pop("source_document")
    path = tmp_path / "spec.json"
    path.write_text(json.dumps(spec))
    with pytest.raises(ValueError):
        replay.load_spec(path)


def test_printed_precision_and_strict_probability_bound():
    claim = dict(n=10, mean="3.26", p={"operator": "lt", "value": "0.001"})
    values = dict(n=10, mean=3.264, p=0.000999)
    assert replay.compare_printed(values, claim)["status"] == "match_at_printed_precision"
    assert replay.compare_printed({**values, "p": 0.001}, claim)["status"] == "mismatch"
    assert replay.compare_printed({**values, "mean": 3.266}, claim)["status"] == "mismatch"
    assert replay.compare_printed({**values, "n": 9}, claim)["status"] == "mismatch"
    equal = {**claim, "p": {"operator": "eq", "value": "0.040"}}
    assert replay.compare_printed({**values, "p": 0.0404}, equal)["status"] == "match_at_printed_precision"


@pytest.fixture
def scientific_release(tmp_path):
    """Real small Parquet release with all requested seeds and a direct orthologue each."""
    spec, _ = replay.load_spec(replay.DEFAULT_SPEC)
    release = tmp_path / "release"
    genes, aliases, members, families, links, observations = [], [], [], [], [], []
    contract = {**ten_plant_contract(), "default_scope": "direct_orthologs"}
    template = next(d for d in DATASETS if d["dataset_id"] == "denton")
    for i, entry in enumerate(spec["genes"]):
        seed, partner = entry["locus"], f"FixturePartner{i}"
        group = contract["run_id"] + f":OG{i:07d}"
        species = "Zm" if seed.startswith("Zm") else "Sb" if seed.startswith("Sobic") else "Sv"
        pair = [dict(gene_id=seed, species=species), dict(gene_id=partner, species="Zm" if species != "Zm" else "Sv")]
        genes.extend({**gene, "assembly": "synthetic", "description": "Synthetic fixture", "compartment": "nuclear"}
                     for gene in pair)
        aliases.extend(dict(alias=gene["gene_id"], gene_id=gene["gene_id"], method="exact") for gene in pair)
        members.extend(dict(gene_id=gene["gene_id"], group_id=group, assigned=True) for gene in pair)
        family = dict(run_id=contract["run_id"], group_id=group, genes=pair,
                      orthologs=[dict(source_genes=[seed], target_genes=[partner], relation="1:1")], duplications=[])
        families.append(dict(group_id=group, payload=gzip.compress(json.dumps(family).encode())))
        for j, (dataset, effect) in enumerate([("borba_10h", 1.0), ("chote_rna", 3.0), ("denton", 5.0)]):
            gene = pair[1] if j == 2 else pair[0]
            row = adapt(template, dict(id=gene["gene_id"], M_mean="1", BS_mean="4", n_sig="4"), i * 3 + j + 2)
            row.update(dataset_id=dataset, observation_id=f"{dataset}:{i}", species=gene["species"], effect=effect)
            observations.append(row)
            links.append(dict(observation_id=row["observation_id"], gene_id=gene["gene_id"], method="exact"))
    datasets = [dict(d, default_selected=True) for d in DATASETS if d["dataset_id"] in PUBLIC_DATASETS]
    for dataset in sorted(PUBLIC_DATASETS - {d["dataset_id"] for d in datasets}):
        datasets.append(dict(template, dataset_id=dataset, default_selected=True, publication_status="user_supplied",
                             source_authorization="user_requested_workbook_replacement", citation="Synthetic fixture",
                             source_sha256="5466c3eec6a47e47b29581fb4ab3808648190c50e90e31e0d9175221fb6474af",
                             source_version="nix_ribaq_workbook_v1"))
    dataset_fields = sorted({key for row in datasets for key in row})
    datasets = [{key: row.get(key) for key in dataset_fields} for row in datasets]
    for name, rows in [("genes", genes), ("aliases", aliases), ("links", links), ("datasets", datasets),
                       ("evolution_members", members), ("evolution_groups", families)]:
        write(release / f"{name}.parquet", rows)
    for dataset in {row["dataset_id"] for row in observations}:
        write(release / f"observations/dataset={dataset}/part.parquet", [r for r in observations if r["dataset_id"] == dataset])
    (release / "fixture-marker.txt").write_text("original")
    manifest = dict(schema_version=1, release_id="manuscript-fixture", staging=False, dataset_count=len(datasets),
                    evidence_policy="december-8020", selection_revision="test-revision", relationship_contract=contract,
                    default_datasets=sorted(PUBLIC_DATASETS),
                    files={p.relative_to(release).as_posix(): replay.digest(p) for p in release.rglob("*") if p.is_file()})
    (release / "manifest.json").write_text(json.dumps(manifest))
    return release


def test_release_replay_preserves_mismatches_and_direct_orthologue_contributors(scientific_release, tmp_path):
    output = tmp_path / "report.json"
    expected = replay.digest(scientific_release / "manifest.json")
    assert replay.main(["--release", str(scientific_release), "--manifest-sha256", expected,
                        "--output", str(output)]) == 1
    report = json.loads(output.read_text())
    assert report["status"] == "calculation_validated"
    assert report["confirmed_claims_match"] is False
    assert report["asserted_loci"] == 11
    assert report["manuscript_numerical_agreement"] == "not_established_for_all_figures"
    assert report["manifest_sha256"] == expected
    assert report["source_spec_sha256"] == replay.digest(replay.DEFAULT_SPEC)
    assert len(report["results"]) == 11
    for row in report["results"]:
        assert row["datasets"]["n"] == 3
        assert row["datasets"]["mean"] == 3
        assert any(p["gene_ids"][0].startswith("FixturePartner") for p in row["contributors"])
    with pytest.raises(FileExistsError):
        replay.main(["--release", str(scientific_release), "--manifest-sha256", expected, "--output", str(output)])


def test_stale_manifest_and_corrupted_inventory_fail(scientific_release):
    expected = replay.digest(scientific_release / "manifest.json")
    with pytest.raises(ValueError, match="expected SHA-256"):
        replay.replay(scientific_release, "0" * 64)
    (scientific_release / "fixture-marker.txt").write_text("changed")
    with pytest.raises(ValueError, match="Checksum mismatch"):
        replay.replay(scientific_release, expected)


def test_serving_selection_metadata_is_distinct_from_frozen_manifest(scientific_release, monkeypatch):
    from wimp.service import Store

    original = Store.__init__

    def prepared_metadata(self, *args, **kwargs):
        original(self, *args, **kwargs)
        self.manifest["selection_revision"] = "serving-revision-fixture"

    monkeypatch.setattr(Store, "__init__", prepared_metadata)
    manifest_path = scientific_release / "manifest.json"
    expected = replay.digest(manifest_path)
    report = replay.replay(scientific_release, expected)
    assert report["manifest_selection_revision"] == "test-revision"
    assert report["serving_selection_revision"] == "serving-revision-fixture"
    assert report["selection_provenance"]["selection_revision"] == "serving-revision-fixture"
    assert replay.digest(manifest_path) == expected


def test_staging_release_and_release_directory_output_fail(scientific_release):
    path = scientific_release / "manifest.json"
    manifest = json.loads(path.read_text())
    manifest["staging"] = True
    path.write_text(json.dumps(manifest))
    with pytest.raises(ValueError, match="non-staging"):
        replay.replay(scientific_release, replay.digest(path))
    with pytest.raises(ValueError, match="outside"):
        replay.main(["--release", str(scientific_release), "--manifest-sha256", replay.digest(path),
                     "--output", str(scientific_release / "forbidden.json")])


def test_additional_public_dataset_cannot_silently_change_all_data_scope(scientific_release):
    path = scientific_release / "datasets.parquet"
    rows = pq.read_table(path).to_pylist()
    template = next(row for row in rows if row["dataset_id"] == "denton")
    rows.append({**template, "dataset_id": "additional-fixture"})
    write(path, rows)
    manifest_path = scientific_release / "manifest.json"
    manifest = json.loads(manifest_path.read_text())
    manifest["dataset_count"] = len(rows)
    manifest["files"]["datasets.parquet"] = replay.digest(path)
    manifest_path.write_text(json.dumps(manifest))
    with pytest.raises(ValueError, match="public dataset cohort"):
        replay.replay(scientific_release, replay.digest(manifest_path))
