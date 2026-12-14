"""Step 6: Discovery-time browser matrix, native wheel qualification, and source-backed cross-backend tests."""

from __future__ import annotations

import gzip
import hashlib
import json
import shutil
import subprocess
import sys
from pathlib import Path
from zipfile import ZipFile, ZipInfo

from fastapi.testclient import TestClient
import pyarrow as pa
import pyarrow.parquet as pq
import pytest

from test_annotation_readiness import _write_annotation_db, _write_plot_labels
from wimp.api import app
from wimp.build import write
from wimp.release_inventory import finalize
from wimp.relationships import ten_plant_contract

ROOT = Path(__file__).resolve().parents[1]
SCRIPTS = str(ROOT / "scripts")
if SCRIPTS not in sys.path:
    sys.path.insert(0, SCRIPTS)


def _exec(project: str, status: str = "passed") -> dict:
    return {
        "projectName": project,
        "status": "expected" if status == "passed" else "unexpected",
        "expectedStatus": "passed",
        "results": [{"status": status}],
    }


def test_discovery_matrix_records_firefox_and_catches_dropped_tag_and_project():
    import browser_suite as suite

    discovery_doc = {
        "suites": [
            {"title": "single.spec.ts", "file": "single.spec.ts", "specs": [
                {"title": "single", "file": "single.spec.ts", "tags": ["both"], "tests": [_exec("inventory")]},
            ]},
            {"title": "cross.spec.ts", "file": "cross.spec.ts", "specs": [
                {"title": "cross", "file": "cross.spec.ts", "tags": ["prepared", "cross-browser"],
                 "tests": [_exec("inventory")]},
                {"title": "cross-both", "file": "cross.spec.ts", "tags": ["both", "cross-browser"],
                 "tests": [_exec("inventory")]},
            ]},
        ]
    }
    inv = suite.inventory(discovery_doc)
    assert inv["schema_version"] == 2
    assert inv["cases"]["cross.spec.ts › cross"]["projects"] == {"prepared": ["prepared", "prepared-firefox"]}
    assert inv["cases"]["cross.spec.ts › cross-both"]["projects"] == {
        "synthetic": ["synthetic", "synthetic-firefox"],
        "prepared": ["prepared", "prepared-firefox"],
    }
    assert any(row["browser"] == "firefox" and row["backend"] == "prepared" for row in inv["matrix"])
    assert any(row["browser"] == "firefox" and row["backend"] == "synthetic" for row in inv["matrix"])
    assert suite.selected_count(inv, "prepared") == 3
    assert suite.expected_executions(inv, "prepared") == 5
    assert suite.selected_count(inv, "synthetic") == 2
    assert suite.expected_executions(inv, "synthetic") == 3

    # Full valid prepared execution (all 5 matrix cells pass).
    valid_run = {
        "suites": [
            {"title": "single.spec.ts", "file": "single.spec.ts", "specs": [
                {"title": "single", "file": "single.spec.ts", "tags": ["both"], "tests": [_exec("prepared")]},
            ]},
            {"title": "cross.spec.ts", "file": "cross.spec.ts", "specs": [
                {"title": "cross", "file": "cross.spec.ts", "tags": ["prepared", "cross-browser"],
                 "tests": [_exec("prepared"), _exec("prepared-firefox")]},
                {"title": "cross-both", "file": "cross.spec.ts", "tags": ["both", "cross-browser"],
                 "tests": [_exec("prepared"), _exec("prepared-firefox")]},
            ]},
        ],
        "stats": {"expected": 5, "skipped": 0, "unexpected": 0, "flaky": 0},
    }
    assert suite.verify_report(valid_run, inv, "prepared") == 5

    # Loophole test: losing BOTH the Firefox execution AND the @cross-browser tag MUST FAIL!
    stripped_run = {
        "suites": [
            valid_run["suites"][0],
            {"title": "cross.spec.ts", "file": "cross.spec.ts", "specs": [
                {"title": "cross", "file": "cross.spec.ts", "tags": ["prepared"], "tests": [_exec("prepared")]},
                {"title": "cross-both", "file": "cross.spec.ts", "tags": ["both", "cross-browser"],
                 "tests": [_exec("prepared"), _exec("prepared-firefox")]},
            ]},
        ],
        "stats": {"expected": 4, "skipped": 0, "unexpected": 0, "flaky": 0},
    }
    with pytest.raises(ValueError, match="Discovery required @cross-browser"):
        suite.verify_report(stripped_run, inv, "prepared")

    # Dropping Firefox while keeping the tag ALSO fails.
    dropped_firefox = {
        "suites": [
            valid_run["suites"][0],
            {"title": "cross.spec.ts", "file": "cross.spec.ts", "specs": [
                {"title": "cross", "file": "cross.spec.ts", "tags": ["prepared", "cross-browser"], "tests": [_exec("prepared")]},
                {"title": "cross-both", "file": "cross.spec.ts", "tags": ["both", "cross-browser"],
                 "tests": [_exec("prepared"), _exec("prepared-firefox")]},
            ]},
        ],
        "stats": {"expected": 4, "skipped": 0, "unexpected": 0, "flaky": 0},
    }
    with pytest.raises(ValueError, match="Missing or repeated browser project"):
        suite.verify_report(dropped_firefox, inv, "prepared")


class _TestClientAdapter:
    def __init__(self, client: TestClient, mutate=None):
        self.client = client
        self.mutate = mutate

    def get_json(self, path: str) -> dict:
        res = self.client.get(path)
        assert res.status_code == 200, res.text
        return res.json()

    def post_json(self, path: str, body: dict) -> dict:
        res = self.client.post(path, json=body)
        assert res.status_code == 200, res.text
        data = res.json()
        return self.mutate(path, body, data) if self.mutate else data

    def post_csv(self, path: str, body: dict) -> tuple[str, dict[str, str]]:
        res = self.client.post(path, json=body)
        assert res.status_code == 200, res.text
        text = res.text
        if self.mutate:
            text = self.mutate(path, body, text)
        return text, {k.lower(): v for k, v in res.headers.items()}


def _rich_comparison_release(tmp_path: Path) -> Path:
    """Create a release exercising contributor IDs, multi-locus Friso, M_only, Nix T1, and Calace rescalings."""
    rel = tmp_path / "rich-release"
    datasets = [
        {"dataset_id": "denton", "label": "Denton 2017", "species": "Zm", "assay": "RNA", "metric": "TPM",
         "sample_design": "5 gradient slices", "test_rule": "At least 3/5 slices FDR < 0.05",
         "publication_status": "published", "experiment_family": "Denton 2017", "default_selected": True, "reference": "Denton 2017"},
        {"dataset_id": "friso", "label": "Friso 2010", "species": "Zm", "assay": "Protein", "metric": "nSAF × 1000",
         "sample_design": "pooled", "test_rule": "No per-protein test",
         "publication_status": "published", "experiment_family": "Friso 2010", "default_selected": True, "reference": "Friso 2010"},
        {"dataset_id": "calace", "label": "Calace 2021", "species": "Sv", "assay": "Protein", "metric": "normalized abundance",
         "sample_design": "4M/4BS", "test_rule": "Perseus p < 0.05 and |log2FC| ≥ 1",
         "publication_status": "published", "experiment_family": "Calace 2021", "default_selected": True, "reference": "Calace 2021"},
        {"dataset_id": "nix2026_ribaq_ml", "label": "Nix et al. 2026 · 300 µmol m⁻² s⁻¹", "species": "Sv", "assay": "Protein",
         "metric": "riBAQ", "sample_design": "4M/4BS", "test_rule": "limma FDR < 0.05",
         "publication_status": "published", "experiment_family": "Nix 2026", "default_selected": True, "reference": "Nix 2026"},
    ]
    write(rel / "datasets.parquet", datasets)
    write(rel / "species.parquet", [
        {"species": "Zm", "name": "Zea mays"},
        {"species": "Sv", "name": "Setaria viridis"},
        {"species": "Sb", "name": "Sorghum bicolor"},
    ])
    write(rel / "genes.parquet", [
        {"gene_id": "Zm00001d046170", "species": "Zm", "assembly": "B73_v4", "description": "PEPC1", "compartment": "nuclear"},
        {"gene_id": "ZemaCp032", "species": "Zm", "assembly": "B73_v4", "description": "rbcL", "compartment": "organellar"},
        {"gene_id": "Zm00001d031850", "species": "Zm", "assembly": "B73_v4", "description": "One-sided locus", "compartment": "nuclear"},
        {"gene_id": "SEVIR.1G068400", "species": "Sv", "assembly": "Sviridis_v2.1", "description": "Calace rescaled", "compartment": "nuclear"},
        {"gene_id": "SEVIR.6G259600", "species": "Sv", "assembly": "Sviridis_v2.1", "description": "Nix T1 locus", "compartment": "nuclear"},
    ])
    write(rel / "aliases.parquet", [
        {"alias": "PEPC1", "gene_id": "Zm00001d046170", "method": "curated_symbol"},
        {"alias": "friso:8", "gene_id": "ZemaCp032", "method": "namespaced_source_feature"},
        {"alias": "friso:8", "gene_id": "Zm00001d046170", "method": "namespaced_source_feature"},
        {"alias": "Zm00001d046170", "gene_id": "Zm00001d046170", "method": "exact"},
        {"alias": "ZemaCp032", "gene_id": "ZemaCp032", "method": "exact"},
        {"alias": "Zm00001d031850", "gene_id": "Zm00001d031850", "method": "exact"},
        {"alias": "SEVIR.1G068400", "gene_id": "SEVIR.1G068400", "method": "exact"},
        {"alias": "SEVIR.6G259600", "gene_id": "SEVIR.6G259600", "method": "exact"},
    ])
    write(rel / "links.parquet", [
        {"observation_id": "denton:1", "gene_id": "Zm00001d046170", "method": "direct_or_crosswalk"},
        {"observation_id": "denton:2", "gene_id": "Zm00001d031850", "method": "direct_or_crosswalk"},
        {"observation_id": "friso:1", "gene_id": "ZemaCp032", "method": "curated_plastid_reference"},
        {"observation_id": "friso:1", "gene_id": "Zm00001d046170", "method": "direct_or_crosswalk"},
        {"observation_id": "calace:1", "gene_id": "SEVIR.1G068400", "method": "direct_or_crosswalk"},
        {"observation_id": "nix2026_ribaq_ml:1", "gene_id": "SEVIR.6G259600", "method": "direct_or_crosswalk"},
    ])
    write(rel / "curation.parquet", [{"symbol": "PEPC1", "dataset_id": "denton", "original_locus": "Zm00001d046170", "source_row": 1, "provenance": "fixture", "status": "supplied_curated_mapping"}])

    obs_schema = pa.schema([
        ("observation_id", pa.string()), ("dataset_id", pa.string()), ("species", pa.string()),
        ("feature_id", pa.string()), ("cluster", pa.string()),
        ("m", pa.float64()), ("bs", pa.float64()), ("m_se", pa.float64()), ("bs_se", pa.float64()),
        ("effect", pa.float64()), ("metric", pa.string()), ("sample_design", pa.string()),
        ("n_m", pa.int64()), ("n_bs", pa.int64()), ("sample_unit", pa.string()),
        ("significance", pa.string()), ("p", pa.float64()), ("q", pa.float64()),
        ("effect_origin", pa.string()), ("effect_semantics", pa.string()),
        ("clipped", pa.bool_()), ("sign_flipped", pa.bool_()), ("status", pa.string()),
        ("detail", pa.string()), ("source_file", pa.string()), ("source_row", pa.int64()),
        ("source_json", pa.string()), ("summary_eligible", pa.bool_()),
        ("effect_display_eligible", pa.bool_()), ("qc_tier", pa.string()),
    ])

    def _obs(**kw):
        base = {
            "cluster": "", "m": 10.0, "bs": 20.0, "m_se": None, "bs_se": None,
            "effect": 1.0, "metric": "TPM", "sample_design": "3M/3BS", "n_m": 3, "n_bs": 3,
            "sample_unit": "replicate", "significance": "significant", "p": 0.001, "q": 0.01,
            "effect_origin": "study_model", "effect_semantics": "direct", "clipped": False,
            "sign_flipped": False, "status": "observed", "detail": "", "source_file": "fixture.csv",
            "source_row": 2, "source_json": "{}", "summary_eligible": True,
            "effect_display_eligible": True, "qc_tier": None,
        }
        base.update(kw)
        return base

    partitions = {
        "denton": [
            _obs(observation_id="denton:1", dataset_id="denton", species="Zm", feature_id="Zm00001d046170",
                 m=100.0, bs=25.0, effect=-2.0, q=0.001),
            _obs(observation_id="denton:2", dataset_id="denton", species="Zm", feature_id="Zm00001d031850",
                 m=40.0, bs=0.0, effect=None, status="M_only", summary_eligible=False, significance="not_tested", p=None, q=None),
        ],
        "friso": [
            _obs(observation_id="friso:1", dataset_id="friso", species="Zm", feature_id="8",
                 m=13.1, bs=30.6, effect=1.22, metric="nSAF × 1000", significance="not_tested", p=None, q=None),
        ],
        "calace": [
            _obs(observation_id="calace:1", dataset_id="calace", species="Sv", feature_id="Sevir.1G068400",
                 m=13.7, bs=7.9, effect=-0.8, p=0.00446, q=0.002, significance="not_significant",
                 source_json=json.dumps({"id": "Sevir.1G068400", "acc": "A0A4U6W5Q6", "q": "2.0"})),
        ],
        "nix2026_ribaq_ml": [
            _obs(observation_id="nix2026_ribaq_ml:1", dataset_id="nix2026_ribaq_ml", species="Sv",
                 feature_id="nix_ribaq_workbook_v1:t1-group", m=5.0, bs=2.0, effect=-1.3,
                 qc_tier="T1", effect_display_eligible=False, summary_eligible=False,
                 source_json=json.dumps({"protein_group": "A0A4U6SS41", "qc_tier": "T1"})),
        ],
    }
    for ds, rows in partitions.items():
        part = rel / "observations" / f"dataset={ds}" / "part.parquet"
        part.parent.mkdir(parents=True, exist_ok=True)
        pq.write_table(pa.Table.from_pylist(rows, schema=obs_schema), part, compression="zstd")

    manifest = {
        "schema_version": 1,
        "adapter_version": 1,
        "release_id": "rich-comparison-fixture",
        "staging": False,
        "dataset_count": len(datasets),
        "archive_dataset_count": len(datasets),
        "observation_count": sum(len(v) for v in partitions.values()),
        "archive_observation_count": sum(len(v) for v in partitions.values()),
        "gene_count": 5,
        "public_datasets": [d["dataset_id"] for d in datasets],
        "default_datasets": [d["dataset_id"] for d in datasets],
        "retired_datasets": [],
        "evidence_policy": "december-8020",
        "files": finalize(rel),
    }
    (rel / "manifest.json").write_text(json.dumps(manifest, indent=2), encoding="utf-8")
    return rel


def test_source_backed_cross_backend_comparison_verifies_all_six_domains_and_catches_drift(tmp_path: Path, monkeypatch):
    import compare_backends as cb

    rel = _rich_comparison_release(tmp_path)
    monkeypatch.setenv("WIMP_RELEASE", str(rel))
    monkeypatch.delenv("WIMP_PREPARED_PREVIEW", raising=False)

    with TestClient(app) as client:
        left = _TestClientAdapter(client)
        right = _TestClientAdapter(client)
        report = cb.compare_backends(
            rel,
            left,
            right,
            contributor_id="PEPC1",
            friso_feature="8",
            one_sided_gene="Zm00001d031850",
            one_sided_dataset="denton",
            nix_gene="SEVIR.6G259600",
            nix_dataset="nix2026_ribaq_ml",
        )
        assert report["passed"] is True
        assert sorted(report["contributor_ids"]["contributors"]) == ["denton:1", "friso:1"]
        assert report["reversed_friso_locus_order"]["gene_ids"] == ["ZemaCp032", "Zm00001d046170"]
        assert report["one_sided_abundance"]["status"] == "M_only"
        assert report["nix_exclusions"]["observations_checked"] == 1
        assert report["five_documented_wimp_q_value_rescalings"]["checked_count"] == 1
        assert report["five_documented_wimp_q_value_rescalings"]["rows"][0]["rescaled_q"] == 0.002
        assert report["csv_selection_replay"]["data_rows"] >= 2
        assert report["csv_selection_replay"]["replayed"] is True
        assert report["csv_selection_replay"]["selection"]["selection_mode"] == "default"
        explicit = report["csv_explicit_selection_replay"]
        assert explicit["selection"]["selection_mode"] == "explicit"
        assert explicit["source_datasets"] == ["denton"] and explicit["data_rows"] == 1

        # Negative checks: injected drift in each domain MUST fail.
        truth = cb._load_release_truth(rel)

        def remove_shared_contributor(_path, _body, data):
            data["results"][0]["summary"].update(observation_ids=["denton:1"], mean=-2.0)
            return data

        missing = _TestClientAdapter(client, remove_shared_contributor)
        with pytest.raises(ValueError, match="Contributor IDs differ from Parquet truth"):
            cb.check_contributor_ids(missing, missing, truth, "PEPC1")

        # 1. Reversed Friso locus order drift (both query and merged CSV)
        def reverse_friso_csv(path, _body, payload):
            if "export" in path and isinstance(payload, str):
                return payload.replace('""ZemaCp032"", ""Zm00001d046170""', '""Zm00001d046170"", ""ZemaCp032""')
            return payload

        with pytest.raises(ValueError, match="Friso merged locus order drifted"):
            cb.check_reversed_friso_locus_order(left, _TestClientAdapter(client, reverse_friso_csv), truth, "8")

        # 2. Wrong Calace rescaled q-value
        def corrupt_calace_q(_path, _body, data):
            for pt in data["results"][0]["points"]:
                if pt["observation_id"] == "calace:1":
                    pt["q"] = 2.0
            return data

        with pytest.raises(ValueError, match="backend q mismatch"):
            cb.check_five_documented_wimp_q_value_rescalings(left, _TestClientAdapter(client, corrupt_calace_q), truth)

        # 3. Nix T1 leaked into summary
        def leak_nix_t1(_path, _body, data):
            for pt in data["results"][0]["points"]:
                if pt["observation_id"] == "nix2026_ribaq_ml:1":
                    pt["contributes_to_summary"] = True
            return data

        with pytest.raises(ValueError, match="Nix T1 observation.*not withheld"):
            cb.check_nix_exclusions(_TestClientAdapter(client, leak_nix_t1), _TestClientAdapter(client, leak_nix_t1), truth, "SEVIR.6G259600")

        # 4. CSV export drift
        with pytest.raises(ValueError, match="CSV export rows differ"):
            cb.check_csv_selection_replay(
                left,
                _TestClientAdapter(client, lambda _p, _b, text: text + "\nextra,row\n"),
                {"identifiers": ["PEPC1"], "related": False}, truth,
            )


def test_csv_source_distinguishes_frozen_defaults_and_served_annotation_revision(tmp_path):
    import compare_backends as cb

    release = _rich_comparison_release(tmp_path)
    manifest_path = release / "manifest.json"
    manifest = json.loads(manifest_path.read_text())
    manifest.update(default_datasets=["denton"], selection_revision="2026-12-03-nix-600-opt-in")
    manifest_path.write_text(json.dumps(manifest))
    probe = {"identifiers": ["PEPC1"], "related": False}
    selection, rows = cb._csv_source(cb._load_release_truth(release), probe)
    assert selection["datasets"] == ["denton"] and set(rows) == {"denton:1"}
    manifest["annotation_index"] = 1
    manifest_path.write_text(json.dumps(manifest))
    selection, rows = cb._csv_source(cb._load_release_truth(release), probe)
    assert selection == dict(release_id=manifest["release_id"], selection_revision="2026-12-05-all-public",
                             selection_mode="default", datasets=sorted(manifest["public_datasets"]))
    assert set(rows) == {"denton:1", "friso:1"}


@pytest.mark.parametrize("fault", ["two_columns", "omit_row", "change_value", "change_locus", "wrong_mode",
                                    "wrong_revision", "wrong_datasets", "missing_header", "replay_bytes"])
def test_csv_replay_rejects_shared_errors_against_release(tmp_path, monkeypatch, fault):
    import csv
    import io
    import compare_backends as cb

    release = _rich_comparison_release(tmp_path)
    truth = cb._load_release_truth(release)
    monkeypatch.setenv("WIMP_RELEASE", str(release))
    monkeypatch.delenv("WIMP_PREPARED_PREVIEW", raising=False)

    class FaultyExport(_TestClientAdapter):
        def post_csv(self, path, body):
            original, headers = super().post_csv(path, body)
            if fault == "missing_header":
                headers.pop("x-wimp-selection")
            if fault.startswith("wrong_"):
                selection = json.loads(headers["x-wimp-selection"])
                field, value = {"wrong_mode": ("selection_mode", "explicit"),
                                "wrong_revision": ("selection_revision", "unknown"),
                                "wrong_datasets": ("datasets", ["friso"])}[fault]
                selection[field] = value
                headers["x-wimp-selection"] = json.dumps(selection)
            if fault == "replay_bytes" and "replay" in body:
                return original + "\r\n", headers
            reader = csv.DictReader(io.StringIO(original))
            rows = list(reader)
            fields = reader.fieldnames
            if fault == "two_columns":
                fields = ["release_id", "observation_id"]
            if fault == "omit_row":
                rows.pop()
            if fault == "change_value":
                rows[0]["effect"] = "42"
            if fault == "change_locus":
                rows[0]["gene_ids"] = '["unrelated"]'
            output = io.StringIO()
            writer = csv.DictWriter(output, fieldnames=fields, extrasaction="ignore")
            writer.writeheader()
            writer.writerows(rows)
            return output.getvalue(), headers

    with TestClient(app) as client:
        adapter = FaultyExport(client)
        with pytest.raises(ValueError, match="CSV|X-WIMP-Selection"):
            cb.check_csv_selection_replay(adapter, adapter, {"identifiers": ["PEPC1"], "related": False}, truth)


def test_native_wheel_qualification_binds_digests_and_runs_negative_controls(tmp_path: Path, synthetic_release: Path):
    uv = shutil.which("uv")
    if not uv:
        pytest.skip("uv is required to build and qualify the native wheel")

    import qualify_native_release as native

    # Build a prepared release fixture.
    release = tmp_path / "candidate-release"
    shutil.copytree(synthetic_release, release)
    write(
        release / "aliases.parquet",
        [
            {"alias": "PEPC1", "gene_id": "ZmTest", "method": "curated_symbol"},
            {"alias": "PGR5", "gene_id": "SvTest", "method": "curated_symbol"},
        ],
    )
    _write_annotation_db(release / "annotations.sqlite")
    _write_plot_labels(release / "plot-labels.pack", "candidate-fixture", {"ZmTest": "PEPC1", "SvTest": "PGR5"})
    contract = ten_plant_contract()
    homology = release / "homology"
    homology.mkdir()
    (homology / "cohort.json").write_text(json.dumps({
        "run_id": contract["run_id"], "index_sha256": contract["source_index_sha256"],
        "plants": [{"species": s, "name": s} for s in contract["inference_species"]],
    }))
    manifest = json.loads((release / "manifest.json").read_text(encoding="utf-8"))
    manifest.update(
        release_id="candidate-fixture",
        staging=False,
        dataset_count=pq.read_table(release / "datasets.parquet").num_rows,
        annotation_index=3,
        relationship_contract=contract,
    )
    manifest["files"] = finalize(release)
    (release / "manifest.json").write_text(json.dumps(manifest, indent=2), encoding="utf-8")

    # Build with the minimum-supported dependency policy.
    wheel_dir = tmp_path / "dist"
    built = subprocess.run(
        [uv, "build", "--wheel", "--out-dir", str(wheel_dir)],
        cwd=ROOT,
        capture_output=True,
        text=True,
        check=False,
    )
    assert built.returncode == 0, built.stderr
    wheel = next(wheel_dir.glob("wimp-*.whl"))

    out = tmp_path / "native-receipt"
    receipt = native.qualify_native(release, wheel, out, run_browser_suite=False, probe_query="PEPC1", allow_dirty=True)
    assert receipt["passed"] is False
    assert receipt["release_criteria"]["serving_inventory_100_percent"] is False
    assert receipt["database_engine"] == "duckdb+sqlite"
    assert receipt["dependencies"] == json.loads((out / "dependencies.json").read_text())
    assert "MariaDB" in receipt["database_validation_note"]
    assert "MySQL 8.4" in receipt["database_validation_note"]
    assert receipt["wheel_sha256"] == hashlib.sha256(wheel.read_bytes()).hexdigest()
    assert receipt["science_manifest_sha256"] == hashlib.sha256((release / "manifest.json").read_bytes()).hexdigest()
    assert receipt["negative_controls"]["unrelated_annotation_db_blocked_startup"]["detected"] is True
    assert receipt["negative_controls"]["runtime_swap_and_recovery"]["detected"] is True
    assert receipt["negative_controls"]["discovery_matrix_firefox_drop"]["detected"] is True
    assert receipt["release_criteria"]["negative_controls_all_detected"] is True

    # A diagnostic run can never verify as publication evidence, even if its success bit is edited.
    with pytest.raises(ValueError, match="did not pass"):
        native.verify_native_receipt(release, wheel, out, allow_dirty=True)
    receipt.update(passed=True, clean_checkout=True)
    (out / "receipt.json").write_text(json.dumps(receipt))
    with pytest.raises(ValueError, match="browser evidence"):
        native.verify_native_receipt(release, wheel, out, allow_dirty=True)

    altered_wheel = tmp_path / "other.whl"
    altered_wheel.write_bytes(b"different wheel bytes")
    with pytest.raises(ValueError, match="wheel_sha256"):
        native.verify_native_receipt(release, altered_wheel, out, allow_dirty=True)

    # Confirm prepared PHP qualification script labels MariaDB accurately and separately from CI MySQL 8.4.
    prep_src = (ROOT / "scripts/qualify_browser_release.py").read_text(encoding="utf-8")
    assert '"database_engine": "mariadb"' in prep_src or 'database_engine="mariadb"' in prep_src
    assert "MySQL 8.4" in prep_src


def _fixture_landing(site, metadata, embedded_release):
    query = {"release_id": embedded_release, "selection_revision": metadata["selection_revision"],
             "selection_mode": "explicit", "datasets": ["john"]}
    response = {"selection_provenance": query, "evidence": {"release_id": embedded_release, "results": [{"input": "L"}]}}
    raw = gzip.compress(json.dumps(response).encode(), mtime=0)
    name = f"landing-{hashlib.sha256(raw).hexdigest()[:16]}.json.gz"
    for previous in site.glob("landing-*.json.gz"):
        previous.unlink()
    (site / name).write_bytes(raw)
    config = {"metadata": metadata, "identifiers": ["L"], "bundle": "/" + name}
    (site / "index.html").write_text(f'<html><script id="prep-release">{json.dumps(config)}</script></html>')
    return name


def test_complete_native_browser_evidence_binds_identity_frontend_and_discovery(tmp_path: Path, monkeypatch):
    import browser_suite as suite
    import qualify_native_release as native
    from wimp.policies import load_policy

    root = tmp_path / "checkout"
    frontend = root / "web/dist"
    frontend.mkdir(parents=True)
    (frontend / "index.html").write_text("fixture")
    (root / "config").mkdir()
    (root / "config/landing-genes.json").write_text('[{"gene_id":"L"}]')
    subprocess.run(["git", "init", "-q", str(root)], check=True)
    subprocess.run(["git", "add", "web", "config"], cwd=root, check=True)
    subprocess.run(["git", "-c", "user.name=Test", "-c", "user.email=test@example.invalid", "commit", "-qm", "fixture"],
                   cwd=root, check=True)
    commit = subprocess.check_output(["git", "rev-parse", "HEAD"], cwd=root, text=True).strip()
    monkeypatch.setattr(native, "ROOT", root)

    release = tmp_path / "release"
    release.mkdir()
    policy = load_policy()
    policy_info = {k: policy[k] for k in ("policy_id", "policy_sha256")}
    for filename in ("annotations.sqlite", "plot-labels.pack"):
        (release / filename).write_bytes(b"fixture")
    science_table = release / "genes.parquet"
    science_table.write_bytes(b"data digest fixture")
    (release / "manifest.json").write_text(json.dumps({
        "release_id": "fixture", "science_policy_id": policy["policy_id"], "files": {"genes.parquet": native.digest(science_table)},
        "annotation_catalogue": {"display_priority": ["Weissmann 2021"]},
    }))
    wheel = tmp_path / "fixture.whl"
    with ZipFile(wheel, "w") as archive:
        archive.writestr("wimp/example.py", "VALUE = 1")
    assets = native.serving_asset_digests(release)

    folder = tmp_path / "out/browser"
    folder.mkdir(parents=True)
    manifest = json.loads((release / "manifest.json").read_bytes())
    metadata = {**manifest, "selection_revision": "test", "prepared_reference": True, "datasets": [{"dataset_id": "john"}]}
    metadata_file = folder.parent / "metadata.json"
    metadata_file.write_text(json.dumps(metadata, sort_keys=True))
    downloads = release / "annotation-data"
    downloads.mkdir()
    for filename in native.ANNOTATIONS:
        (downloads / filename).write_bytes(b"download")
    (downloads / "catalogue.json").write_text(json.dumps(manifest["annotation_catalogue"]))
    site = folder.parent / "served-site"
    native._stage_prepared_site(frontend, site, release, manifest, native.annotation_downloads(frontend, release, None))
    bundle_name = _fixture_landing(site, metadata, "fixture")
    served = native.frontend_digests(site)

    def report(projects):
        return {"suites": [{"title": "file", "specs": [{"title": "cross", "file": "test.spec.ts",
                "tags": ["both", "cross-browser"], "tests": [_exec(p) for p in projects]}]}]}

    inventory = suite.inventory(report(["inventory"]))
    identity = {"target": "prepared", "release_id": "fixture"}
    files = {"inventory.json": inventory, "playwright.json": report(["prepared", "prepared-firefox"]), "identity.json": identity}
    for name, value in files.items():
        (folder / name).write_text(json.dumps(value))
    receipt = dict(
        schema_version=3, clean_checkout=True, passed=True, target="native_prepared", commit=commit,
        metadata_sha256=native.digest(metadata_file), served_frontend_sha256=served,
        baked_landing_sha256={k: served[k] for k in ("index.html", bundle_name)},
        scientific_file_count=1, wheel_source_build={"commit": commit, "member_sha256": native.wheel_members(wheel)},
        wheel_sha256=native.digest(wheel), release_id="fixture", science_manifest_sha256=assets["manifest.json"],
        science_policy=policy_info, serving_assets_sha256=assets, frontend_sha256=native.frontend_digests(frontend),
        browser=dict(**identity, passed=2, expected_matrix_executions=2, selected=1, commit=commit),
        evidence_sha256={name: native.digest(folder / name) for name in files},
        release_criteria={"serving_inventory_100_percent": True},
        negative_controls={name: {"detected": True} for name in (
            "unrelated_annotation_db_blocked_startup", "runtime_swap_and_recovery", "discovery_matrix_firefox_drop")},
    )
    dependency_file = folder.parent / "dependencies.json"
    dependency_file.write_text(json.dumps([{"name": "wimp", "version": "fixture"}]))
    receipt.update(dependencies=json.loads(dependency_file.read_text()), dependencies_sha256=native.digest(dependency_file))
    path = folder.parent / "receipt.json"
    path.write_text(json.dumps(receipt))
    assert native.verify_native_receipt(release, wheel, folder.parent)["release_id"] == "fixture"

    (site / "annotation-data/unmatched.tsv").write_text("changed")
    with pytest.raises(ValueError, match="Staged native frontend differs"):
        native.verify_native_receipt(release, wheel, folder.parent)
    shutil.copyfile(downloads / "unmatched.tsv", site / "annotation-data/unmatched.tsv")
    _fixture_landing(site, metadata, "stale")
    with pytest.raises(ValueError, match="Staged landing release"):
        native.verify_native_receipt(release, wheel, folder.parent)
    _fixture_landing(site, metadata, "fixture")

    original = science_table.read_bytes()
    science_table.write_bytes(b"changed after qualification")
    with pytest.raises(ValueError, match="Scientific file checksum mismatch: genes.parquet"):
        native.verify_native_receipt(release, wheel, folder.parent)
    science_table.write_bytes(original)
    extra = release / "undeclared.parquet"
    extra.write_bytes(b"visible to DuckDB")
    with pytest.raises(ValueError, match="Unlisted scientific tables"):
        native.verify_native_receipt(release, wheel, folder.parent)
    extra.unlink()
    (folder / "identity.json").write_text(json.dumps(dict(identity, release_id="other")))
    receipt["evidence_sha256"]["identity.json"] = native.digest(folder / "identity.json")
    path.write_text(json.dumps(receipt))
    with pytest.raises(ValueError, match="wrong native release"):
        native.verify_native_receipt(release, wheel, folder.parent)
    (frontend / "index.html").write_text("other frontend")
    with pytest.raises(ValueError, match="frontend differs"):
        native.verify_native_receipt(release, wheel, folder.parent, allow_dirty=True)

def test_rebuild_compares_wheel_members_to_archived_commit(tmp_path, monkeypatch):
    import qualify_native_release as native

    uv = shutil.which("uv")
    if not uv:
        pytest.skip("uv is required to rebuild the candidate wheel")
    root = tmp_path / "repo"
    module = root / "src/probe/__init__.py"
    module.parent.mkdir(parents=True)
    module.write_text("VALUE = 1\n")
    (root / "pyproject.toml").write_text(
        '[build-system]\nrequires = ["hatchling>=1.27.0"]\nbuild-backend = "hatchling.build"\n'
        '[project]\nname = "probe"\nversion = "1.0"\n'
    )
    subprocess.run(["git", "init", "-q", str(root)], check=True)
    subprocess.run(["git", "add", "pyproject.toml", "src"], cwd=root, check=True)
    subprocess.run(["git", "-c", "user.name=Test", "-c", "user.email=test@example.invalid", "commit", "-qm", "fixture"],
                   cwd=root, check=True)
    commit = subprocess.check_output(["git", "rev-parse", "HEAD"], cwd=root, text=True).strip()
    dist = tmp_path / "original"
    subprocess.run([uv, "build", "--python", sys.executable, "--wheel", "--out-dir", str(dist)], cwd=root, check=True)
    wheel, = dist.glob("*.whl")
    monkeypatch.setattr(native, "ROOT", root)
    # A working-tree change must not enter the independent Git build.
    module.write_text("VALUE = 2\n")
    for changed in (False, True):
        repacked = tmp_path / f"repacked-{changed}.whl"
        with ZipFile(wheel) as source, ZipFile(repacked, "w") as output:
            for name in reversed(source.namelist()):
                info = ZipInfo(name, (2001, 1, 1, 0, 0, 0))
                content = b"VALUE = 2\n" if changed and name == "probe/__init__.py" else source.read(name)
                output.writestr(info, content)
        work = tmp_path / f"attempt-{changed}"
        work.mkdir()
        if changed:
            with pytest.raises(ValueError, match="Wheel differs from clean source build.*probe/__init__"):
                native.rebuild_wheel(repacked, commit, work)
        else:
            assert native.digest(repacked) != native.digest(wheel)
            assert native.rebuild_wheel(repacked, commit, work)["member_sha256"] == native.wheel_members(wheel)
def test_stage_prepared_site_keeps_unbaked_dist_and_exports_annotation_downloads(tmp_path: Path):
    import sqlite3
    import qualify_native_release as native

    frontend = tmp_path / "dist"
    frontend.mkdir()
    (frontend / "index.html").write_text("<!doctype html><html><body>fresh</body></html>", encoding="utf-8")
    release = tmp_path / "release"
    release.mkdir()
    db = sqlite3.connect(release / "annotations.sqlite")
    try:
        db.execute("CREATE TABLE wimp_maize_v5_models (v5_gene_id TEXT, accepted_symbol TEXT)")
        db.execute("INSERT INTO wimp_maize_v5_models VALUES ('Zm00001eb000030', 'TEST1')")
        db.execute("CREATE TABLE wimp_maize_v4_v5 (v4_gene_id TEXT, v5_gene_id TEXT)")
        db.execute("INSERT INTO wimp_maize_v4_v5 VALUES ('Zm00001d000001', 'Zm00001eb000030')")
        db.commit()
    finally:
        db.close()

    manifest = {"annotation_catalogue": {"display_priority": ["Weissmann 2021"]}}
    site = tmp_path / "site"
    native._stage_prepared_site(frontend, site, release, manifest)

    assert not (frontend / "annotation-data").exists()
    assert (site / "index.html").read_text(encoding="utf-8") == (frontend / "index.html").read_text(encoding="utf-8")
    assert json.loads((site / "annotation-data/catalogue.json").read_text(encoding="utf-8")) == manifest["annotation_catalogue"]
    with gzip.open(site / "annotation-data/wimp_maize_v5_models.tsv.gz", "rt", encoding="utf-8") as handle:
        lines = handle.read().splitlines()
    assert lines == ["v5_gene_id\taccepted_symbol", "Zm00001eb000030\tTEST1"]


def test_native_handoff_requires_complete_public_downloads_and_replaces_stale_build(tmp_path):
    import qualify_native_release as native

    frontend, handoff, release = (tmp_path / name for name in ("frontend", "handoff", "release"))
    stale = frontend / "annotation-data"
    stale.mkdir(parents=True)
    (frontend / "index.html").write_text("fresh Astro shell")
    (stale / "unmatched.tsv").write_text("old download")
    handoff.mkdir()
    for name in native.ANNOTATIONS:
        (handoff / name).write_bytes(b"from candidate")
    with pytest.raises(ValueError, match="Supply --annotation-data"):
        native.annotation_downloads(frontend, release, None)
    (handoff / "catalogue.json").write_text('{"release":"old"}')
    manifest = {"annotation_catalogue": {"release": "candidate"}}
    chosen = native.annotation_downloads(frontend, release, handoff)
    with pytest.raises(ValueError, match="catalogue differs"):
        native._stage_prepared_site(frontend, tmp_path / "bad", release, manifest, chosen)
    (handoff / "catalogue.json").write_text(json.dumps(manifest["annotation_catalogue"]))
    site = tmp_path / "site"
    native._stage_prepared_site(frontend, site, release, manifest, chosen)
    assert (site / "annotation-data/unmatched.tsv").read_bytes() == b"from candidate"
    assert (stale / "unmatched.tsv").read_text() == "old download"
    (handoff / "annotation-evidence.tsv.gz").unlink()
    with pytest.raises(ValueError, match="all eight"):
        native.annotation_downloads(frontend, release, handoff)


def test_frontend_parity_uses_final_php_delivery_and_clean_build(synthetic_release, tmp_path):
    from build_catalogue import build_catalogue
    from compare_qualified_candidate import verify_shared_frontend
    from package_serving import ANNOTATIONS
    from wimp.php_bundle import PUBLIC

    def sha(value):
        return hashlib.sha256(value.encode()).hexdigest()

    raw = {name: sha(name) for name in (*PUBLIC, "_astro/app.js")}
    landing = sha("candidate release payload")
    bundle = f"landing-{landing[:16]}.json.gz"
    shared = {**raw, "index.html": sha("baked"), bundle: landing,
              **{f"annotation-data/{name}": sha(name) for name in ANNOTATIONS}}
    public = {**shared, "api/index.php": sha("php entry")}
    verify_shared_frontend(raw, raw, shared, public, synthetic_release)

    catalogue = build_catalogue(synthetic_release, tmp_path)
    gene_file = "gene-catalogue/" + catalogue.name
    native = {**shared, gene_file: hashlib.sha256(catalogue.read_bytes()).hexdigest()}
    verify_shared_frontend(raw, raw, native, public, synthetic_release)
    with pytest.raises(ValueError, match="Gene catalogue differs from candidate science"):
        verify_shared_frontend({**raw, gene_file: sha("wrong")}, {**raw, gene_file: sha("wrong")}, native, public, synthetic_release)

    for name in ("annotation-data/gene-annotations.tsv.gz", gene_file):
        with pytest.raises(ValueError, match="Native frontend differs"):
            verify_shared_frontend(raw, raw, {**native, name: sha("another release")}, public, synthetic_release)
    with pytest.raises(ValueError, match="lacks frontend files"):
        verify_shared_frontend(raw, raw, native, {k: v for k, v in public.items() if k != "annotation-data/catalogue.json"},
                               synthetic_release)
    with pytest.raises(ValueError, match="raw Astro builds differ"):
        verify_shared_frontend({**raw, "_astro/app.js": sha("wrong build")}, raw, native, public, synthetic_release)
    with pytest.raises(ValueError, match="Native frontend differs"):
        verify_shared_frontend(raw, raw, {**shared, "unused.js": sha("stale")}, public, synthetic_release)


def test_baked_query_parity_validates_decoded_values_and_release(tmp_path):
    import gzip
    import io
    import tarfile
    from compare_qualified_candidate import compare_baked_sites

    release = "candidate"
    payload = {"selection_provenance": {"release_id": release}, "values": [1, None, -0.5]}

    def bake(value, indent, timestamp, index_release=release):
        data = gzip.compress(json.dumps(value, indent=indent).encode(), mtime=timestamp)
        name = f"landing-{hashlib.sha256(data).hexdigest()[:16]}.json.gz"
        config = {"bundle": "/" + name, "identifiers": ["A"], "metadata": {"release_id": index_release}}
        index = '<html><script type="application/json" id="prep-release">' + json.dumps(config) + "</script></html>"
        return name, data, index.encode()

    native, compressed, html = bake(payload, None, 0)
    (tmp_path / native).write_bytes(compressed)
    (tmp_path / "index.html").write_bytes(html)
    delivery = tmp_path / "serving.tar"
    for value, index_release, message in (
        (payload, release, None),
        ({**payload, "values": [1, 0, -0.5]}, release, "different values"),
        (payload, "earlier", "different bundle or release"),
        ({**payload, "selection_provenance": {"release_id": "earlier"}}, release, "another release"),
    ):
        php, compressed, html = bake(value, 2, 1234, index_release)
        assert php != native
        with tarfile.open(delivery, "w") as archive:
            for name, content in [("index.html", html), (php, compressed)]:
                entry = tarfile.TarInfo("public/" + name)
                entry.size = len(content)
                archive.addfile(entry, io.BytesIO(content))
        if message:
            with pytest.raises(ValueError, match=message):
                compare_baked_sites(tmp_path, delivery, native, php, release)
        else:
            assert compare_baked_sites(tmp_path, delivery, native, php, release)["same_metadata_and_query"]
