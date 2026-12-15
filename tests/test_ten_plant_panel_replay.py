"""Reviewer replay regression coverage using the separately deposited Weissmann-07 API responses."""

from argparse import Namespace
import hashlib
import json
from pathlib import Path
from types import SimpleNamespace

import pytest


ROOT = Path(__file__).resolve().parents[1]
EVIDENCE = ROOT / "docs/evidence"


@pytest.fixture
def replay_modules(monkeypatch):
    monkeypatch.syspath_prepend(str(ROOT / "scripts"))
    import replay_ten_plant_panels
    import replay_ten_plant_science

    return replay_ten_plant_panels, replay_ten_plant_science


@pytest.fixture
def weissmann_record(tmp_path, monkeypatch, replay_modules):
    panels, _ = replay_modules
    data = {
        "abundance-evidence.json": (EVIDENCE / "manuscript-examples/abundance-evidence.json").read_bytes(),
        "orthology-gene.json": (EVIDENCE / "manuscript-examples/orthology-gene.json").read_bytes(),
        "petc-evidence.json": (EVIDENCE / "manuscript-petc/api-v1-evidence.json").read_bytes(),
    }
    selection = json.loads(data["petc-evidence.json"])["selection_provenance"]
    release_id = selection["release_id"]
    assert release_id == "2026-12-04-annotation-weissmann-07"
    metadata = {"release_id": release_id, "selection_revision": selection["selection_revision"], "files": {}}
    data["release.json"] = json.dumps(metadata).encode()
    manifest = tmp_path / "manifest.json"
    manifest.write_bytes(data["release.json"])
    reference = json.loads((EVIDENCE / "ten-plant-manuscript/panel-values.json").read_bytes())
    reference.update(release_id=release_id, manifest_sha256=hashlib.sha256(manifest.read_bytes()).hexdigest())
    for name, query in reference["queries"].items():
        if query["request"]:
            query["request"]["release_id"] = release_id
        query.update(response_bytes=len(data[name]), response_sha256=hashlib.sha256(data[name]).hexdigest())
        (tmp_path / name).write_bytes(data[name])
    (tmp_path / "panel-values.json").write_text(json.dumps(reference))
    monkeypatch.setattr(panels, "EVIDENCE", tmp_path)
    return reference, data


def test_verify_original_captures_and_detect_corruption(replay_modules, weissmann_record, tmp_path):
    panels, _ = replay_modules
    _reference, data = weissmann_record
    args = Namespace(release=None, origin=None, captures=tmp_path, output=tmp_path / "verified")
    panels.replay(args)
    report = json.loads((args.output / "capture.json").read_bytes())
    assert len(report["petc"]["contributors"]) == 19
    assert (report["petc"]["datasets"]["n"], report["petc"]["study_groups"]["n"]) == (13, 11)
    assert report["petc"]["matches_printed_methods"] is True
    assert report["ortholog"]["group_id"] == "deed24c3046dd8c8:OG0017354"
    assert len(report["queries"]) == 4 and all(r["matches_original_bytes"] for r in report["queries"].values())
    (tmp_path / "abundance-evidence.json").write_bytes(data["abundance-evidence.json"] + b"\n")
    args.output = tmp_path / "corrupt"
    with pytest.raises(ValueError, match="Archived response.*abundance-evidence"):
        panels.replay(args)
    assert not (args.output / "capture.json").exists()


def test_live_capture_replays_recorded_queries_and_detects_drift(replay_modules, weissmann_record, tmp_path, monkeypatch):
    panels, _ = replay_modules
    reference, data = weissmann_record
    calls = []

    def capture(origin, query):
        assert origin == "http://localhost:8022"
        name, = [name for name, expected in reference["queries"].items() if expected == query]
        calls.append(name)
        return data[name] + b"\n"

    monkeypatch.setattr(panels, "read_response", capture)
    args = Namespace(release=tmp_path, origin="http://localhost:8022/", captures=None, output=tmp_path / "live")
    panels.replay(args)
    assert sorted(calls) == sorted(reference["queries"])
    report = json.loads((args.output / "capture.json").read_bytes())
    assert report["passed"] and report["mode"] == "fresh-api"
    assert all(not record["matches_original_bytes"] for record in report["queries"].values())
    changed = json.loads(data["abundance-evidence.json"])
    changed["results"][0]["points"][0]["m"] += 10
    data["abundance-evidence.json"] = json.dumps(changed).encode()
    args.output = tmp_path / "changed"
    with pytest.raises(ValueError, match=r"abundance\[0\].points\[0\].m"):
        panels.replay(args)
    assert not (args.output / "capture.json").exists()


def test_recorded_one_sided_observation_selected_among_multiple(replay_modules):
    from compare_backends import check_one_sided_abundance

    points = [
        {"observation_id": oid, "gene_ids": ["test-gene"], "status": "M_only", "m": 1, "bs": None,
         "effect": None, "contributes_to_summary": False}
        for oid in ("first", "recorded")
    ]
    client = SimpleNamespace(post_json=lambda *_: {"results": [{"points": points}]})
    truth = {"obs_by_ds": {"ds": points}}
    observed = check_one_sided_abundance(client, client, truth, "test-gene", "ds", observation_id="recorded")
    assert observed["observation_id"] == "recorded"
    with pytest.raises(ValueError, match="No one-sided"):
        check_one_sided_abundance(client, client, truth, "test-gene", "ds", observation_id="absent")


def test_scientific_comparison_pins_original_probes_and_detects_drift(replay_modules, tmp_path, monkeypatch):
    _, science = replay_modules
    reference = json.loads((EVIDENCE / "ten-plant-manuscript/paired-science.json").read_bytes())
    manifest = b'{"files": {}}'
    (tmp_path / "manifest.json").write_bytes(manifest)
    digest = hashlib.sha256(manifest).hexdigest()
    reference.update(manifest_sha256=digest, science_manifest_sha256=digest)
    (tmp_path / "paired-science.json").write_text(json.dumps(reference))
    monkeypatch.setattr(science, "EVIDENCE", tmp_path)
    validated = []
    monkeypatch.setattr(science, "validate", validated.append)
    observed = {k: reference[k] for k in ("release_id", "science_manifest_sha256", "passed", *science.DOMAINS)}

    def compare(release, native, php, **probes):
        assert release == tmp_path and native.base_url != php.base_url
        assert probes == {"contributor_id": "PEPC1", "friso_feature": "97.0", "one_sided_observation": "borba_10h:10001",
                          "nix_gene": "SEVIR.2G003900", "nix_dataset": "nix2026_ribaq_ml"}
        return observed

    monkeypatch.setattr(science, "compare_backends", compare)
    native, php = [SimpleNamespace(base_url=f"http://localhost:{port}") for port in (8022, 8023)]
    report = science.replay(tmp_path, native, php)
    assert validated == [tmp_path]
    assert report["landing_comparison"] == "not_executed" and report["scope"] == "scientific-api-replay"
    with pytest.raises(ValueError, match="distinct origins"):
        science.replay(tmp_path, native, native)
    observed["csv_explicit_selection_replay"] = {**observed["csv_explicit_selection_replay"], "replayed": False}
    with pytest.raises(ValueError, match="csv_explicit_selection_replay.replayed"):
        science.replay(tmp_path, native, php)


def test_distinct_candidate_keeps_historical_numerical_targets(replay_modules, weissmann_record, tmp_path, monkeypatch):
    panels, _ = replay_modules
    reference, data = weissmann_record
    original_id = reference["release_id"]
    candidate_id = "2026-12-09-all-maize-pub-v1-reconstructed"
    converted = {name: raw.replace(original_id.encode(), candidate_id.encode()) for name, raw in data.items()}
    from wimp.policies import load_policy
    policy = load_policy("publication-2026-12-07")
    metadata = json.loads(converted["release.json"])
    metadata.update(science_policy_id=policy["policy_id"], science_policy_sha256=policy["policy_sha256"])
    converted["release.json"] = json.dumps(metadata).encode()
    petc = json.loads(converted["petc-evidence.json"])
    for point in petc["results"][0]["points"]:
        if point["dataset_id"] == "friso":
            point["feature_id"] = point["feature_id"].removesuffix(".0")
    converted["petc-evidence.json"] = json.dumps(petc).encode()
    (tmp_path / "manifest.json").write_bytes(converted["release.json"])
    expected_sha = hashlib.sha256(converted["release.json"]).hexdigest()

    def capture(origin, query):
        name, = [name for name, item in reference["queries"].items()
                 if item["path"] == query["path"] and (not query["request"] or
                    item["request"]["identifiers"] == query["request"]["identifiers"])]
        if query["request"] and "release_id" in query["request"]:
            assert query["request"]["release_id"] == candidate_id
        return converted[name]

    monkeypatch.setattr(panels, "read_response", capture)
    args = Namespace(release=tmp_path, origin="http://localhost:8022", captures=None,
                     manifest_sha256=expected_sha, output=tmp_path / "candidate")
    panels.replay(args)
    report = json.loads((args.output / "capture.json").read_text())
    assert report["release_id"] == candidate_id and report["manifest_sha256"] == expected_sha
    assert report["historical_reference"]["release_id"] == original_id
    assert len(report["metadata_transformations"]) == 1
    assert report["metadata_transformations"][0]["dataset_id"] == "friso"
    altered = json.loads(converted["abundance-evidence.json"])
    altered["results"][0]["points"][0]["m"] += 10
    converted["abundance-evidence.json"] = json.dumps(altered).encode()
    args.output = tmp_path / "changed-candidate"
    with pytest.raises(ValueError, match=r"abundance\[0\].points\[0\].m"):
        panels.replay(args)
    args.manifest_sha256 = "0" * 64
    args.output = tmp_path / "unbound-candidate"
    with pytest.raises(ValueError, match="Scientific manifest SHA-256"):
        panels.replay(args)


def test_panel_report_only_allows_the_two_updated_links(tmp_path, monkeypatch):
    monkeypatch.syspath_prepend(str(ROOT / "scripts"))
    from verify_ten_plant_panel_files import check_panel_report

    folder = EVIDENCE / "ten-plant-manuscript"
    name = "PANEL-REPRODUCTION.md"
    expected = json.loads((folder / "run.json").read_bytes())["evidence_files"][name]
    report = tmp_path / folder.relative_to(ROOT) / name
    report.parent.mkdir(parents=True)
    content = (folder / name).read_bytes()
    report.write_bytes(content)
    with pytest.raises(ValueError, match="Missing report link or target"):
        check_panel_report(report, expected)

    register = tmp_path / "orthofinder/proteome-checksums.tsv"
    register.parent.mkdir()
    register.write_bytes((ROOT / "orthofinder/proteome-checksums.tsv").read_bytes())
    with pytest.raises(ValueError, match="MATERIALSMETHODS"):
        check_panel_report(report, expected)
    (tmp_path / "MATERIALSMETHODS.md").touch()
    check_panel_report(report, expected)
    report.write_bytes(content.replace(b"orthofinder/", b"elsewhere/"))
    with pytest.raises(ValueError, match="Missing report link or target"):
        check_panel_report(report, expected)
    report.write_bytes(b"!" + content[1:])
    with pytest.raises(ValueError, match="Unexpected panel report"):
        check_panel_report(report, expected)
