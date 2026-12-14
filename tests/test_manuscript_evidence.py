import hashlib
import json
import math
import shutil
import sys
from pathlib import Path

import pytest

sys.path.insert(0, str(Path(__file__).resolve().parents[1] / "scripts"))
import record_manuscript_run as archive  # noqa: E402
import reproduce_methods_example as methods  # noqa: E402
import verify_manuscript_examples as examples  # noqa: E402


def point(dataset, oid, value):
    return dict(dataset_id=dataset, observation_id=oid, gene_ids=[methods.LOCUS], feature_id=oid,
                effect=value, effect_semantics="direct", summary_eligible=True, contributes_to_summary=True)


def test_equal_dataset_and_study_weights():
    pytest.importorskip("scipy", reason="Install the paper extra for the Methods reproduction")
    rows = [point("chote_rna", "r1", 1), point("chote_rna", "r2", 3), point("chote_ribo", "p", 4),
            point("john", "j", 0), dict(point("john", "excluded", 19), contributes_to_summary=False)]
    result = dict(status="resolved", evidence_policy="december-8020", seed_genes=[methods.LOCUS], points=rows,
                  summary={"observation_ids": ["r1", "r2", "p", "j"], "n": 3, "mean": 2, "se": 2 / math.sqrt(3)})
    calculated = methods.calculate(result)
    assert calculated["datasets"]["n"] == 3
    assert calculated["datasets"]["mean"] == 2
    # Two study means, 3 and 0, give t=1 with df=1.
    assert calculated["study_groups"]["n"] == 2
    assert calculated["study_groups"]["mean"] == 1.5
    assert calculated["study_groups"]["p"] == pytest.approx(0.5)
    assert not methods.matches_methods(calculated)
    with pytest.raises(ValueError, match="Methods dataset-weighted"):
        methods.calculate(dict(result, evidence_policy="legacy"))
    with pytest.raises(ValueError, match="denominator"):
        methods.calculate(dict(result, summary=dict(result["summary"], n=4)))
    rows.append(rows[0])
    with pytest.raises(ValueError, match="Duplicate"):
        methods.calculate(result)


def test_petc_replay_from_public_response(tmp_path, monkeypatch):
    pytest.importorskip("scipy", reason="Install the paper extra for the Methods reproduction")
    folder = Path(__file__).resolve().parents[1] / "docs/evidence/manuscript-petc"
    output = tmp_path / "statistics.json"
    monkeypatch.setattr(sys, "argv", ["reproduce_methods_example.py", "--snapshot", str(folder), "--output", str(output)])
    methods.main()
    report = json.loads(output.read_bytes())
    assert report["matches_printed_methods"] is True
    assert report["release_id"] == "2026-12-04-annotation-weissmann-07"
    assert len(report["contributors"]) == 19
    assert len(report["query"]["datasets"]) == 14

    response = (folder / "api-v1-evidence.json").read_bytes()
    capture = json.loads((folder / "capture.json").read_bytes())
    (tmp_path / "api-v1-evidence.json").write_bytes(response)
    capture["request"]["datasets"].pop()
    (tmp_path / "capture.json").write_text(json.dumps(capture))
    with pytest.raises(ValueError, match="selection"):
        methods.from_snapshot(tmp_path)
    (tmp_path / "api-v1-evidence.json").write_bytes(response + b"\n")
    with pytest.raises(ValueError, match="differs from the saved capture"):
        methods.from_snapshot(tmp_path)


def test_other_displayed_manuscript_examples(tmp_path):
    folder = Path(__file__).resolve().parents[1] / "docs/evidence/manuscript-examples"
    report = examples.verify(folder)
    assert report["matches_manuscript"] is True
    assert {row["observation_id"] for row in report["john"].values()} == {"john:292", "john:34493"}
    assert [k for k, v in report["majeran08"].items() if v["contributes_to_summary"]] == ["NP_043093"]
    assert report["ortholog"]["group_id"] == "deed24c3046dd8c8:OG0017354"

    shutil.copytree(folder, tmp_path, dirs_exist_ok=True)
    path = tmp_path / "orthology-gene.json"
    gene = json.loads(path.read_bytes())
    for edge in gene["relationships"]:
        if edge["related_gene_id"] == "Sobic.003G328100":
            edge["relation"] = "1:many"
    altered = json.dumps(gene).encode()
    path.write_bytes(altered)
    with pytest.raises(ValueError, match="differs from capture"):
        examples.verify(tmp_path)
    capture = tmp_path / "capture.json"
    info = json.loads(capture.read_bytes())
    entry = info["responses"][path.name]
    entry.update(response_sha256=hashlib.sha256(altered).hexdigest(), response_bytes=len(altered))
    capture.write_text(json.dumps(info))
    with pytest.raises(ValueError, match="Manuscript direct ortholog"):
        examples.verify(tmp_path)


def test_source_and_evidence_roundtrip(tmp_path):
    repo = tmp_path / "repo"
    repo.mkdir()
    archive.git("init", "-q", root=repo)
    (repo / "source.py").write_text("print(1)\n")
    archive.git("add", "source.py", root=repo)
    archive.git("-c", "user.name=Test", "-c", "user.email=test@example.invalid",
                "-c", "commit.gpgsign=false", "commit", "-qm", "fixture", root=repo)
    evidence, output = tmp_path / "evidence", tmp_path / "provenance"
    evidence.mkdir()
    data = evidence / "values.csv"
    data.write_text("1\n")
    commit = archive.record(evidence, output, repo)
    assert archive.verify(evidence, output) == commit
    data.write_text("2\n")
    with pytest.raises(ValueError, match=r"values\.csv"):
        archive.verify(evidence, output)
    data.write_text("1\n")
    receipt = output / "run.json"
    info = json.loads(receipt.read_text())
    info["candidate_commit"] = "0" * 40
    receipt.write_text(json.dumps(info))
    with pytest.raises(ValueError, match="archive commit differs"):
        archive.verify(evidence, output)
