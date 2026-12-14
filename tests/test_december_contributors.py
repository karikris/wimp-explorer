"""Exercise the same physical observations in PHP and Python, including mixed-locus selections."""

import json
import os
from pathlib import Path
import shutil
import statistics
import subprocess

from conftest import weissmann_reference

import pytest

from wimp.service import december_summary

ROOT = Path(__file__).resolve().parents[1]
FIXTURE = json.loads((ROOT / "tests/fixtures/december-contributors.json").read_text())


@pytest.mark.parametrize("engine", ["python", "php"])
def test_curated_feature_is_scoped_to_selected_locus(engine):
    cases = FIXTURE["cases"]
    definitions = FIXTURE["rows"]
    samples = [[dict(dict(dataset_id="majeran08", observation_id=oid, m=None, bs=None, summary_eligible=True,
                          status="observed", effect_semantics="direct"), **definitions[oid]) for oid in order]
               for case in cases for order in (case["rows"], reversed(case["rows"]))]
    if engine == "python":
        summaries = list(map(december_summary, samples))
    else:
        php = os.environ.get("PHP_BIN") or shutil.which("php")
        if not php:
            pytest.skip("PHP unavailable")
        code = r"""require 'hosting/shared/backend.php'; require 'hosting/shared/december-evidence.php';
        $samples=json_decode(stream_get_contents(STDIN),true,512,JSON_THROW_ON_ERROR);
        echo json_encode(array_map('Wimp\\Shared\\decemberSummary',$samples),JSON_THROW_ON_ERROR);"""
        result = subprocess.run([php, "-r", code], input=json.dumps(samples), cwd=ROOT,
                                text=True, capture_output=True, check=True)
        summaries = json.loads(result.stdout)
    for case, forward, reverse in zip(cases, summaries[::2], summaries[1::2], strict=True):
        ids = sorted(case["expected"])
        expected_mean = statistics.mean(definitions[oid]["effect"] for oid in ids) if ids else None
        for summary in (forward, reverse):
            assert sorted(summary["observation_ids"]) == ids
            assert summary["n"] == int(bool(ids)) and summary["se"] is None
            if expected_mean is None:
                assert summary["mean"] is None
            else:
                assert summary["mean"] == pytest.approx(expected_mean, rel=0, abs=1e-12)


def test_python_api_matches_original_ndhh_observations(monkeypatch):
    from fastapi.testclient import TestClient
    from wimp.api import app
    import csv
    import io

    path = Path(os.environ.get("WIMP_TEST_RELEASE", "releases/current")).resolve()
    if not (path / "manifest.json").is_file() or not weissmann_reference(path):
        pytest.skip("Requires the Weissmann 07 scientific release")
    monkeypatch.syspath_prepend(str(ROOT / "scripts"))
    from qualify_observation_restore import ndhh_control
    monkeypatch.setenv("WIMP_RELEASE", str(path))
    with TestClient(app) as client:
        def post(route, body, headers=None):
            response = client.post(route, json=body, headers=headers)
            assert response.status_code == 200, response.text[:500]
            if response.headers["content-type"].startswith("text/csv"):
                return list(csv.DictReader(io.StringIO(response.text)))
            return response.json()

        ndhh_control(post, path, path.name)


def test_php_rejects_incomplete_packaged_policy(tmp_path):
    php = os.environ.get("PHP_BIN") or shutil.which("php")
    if not php:
        pytest.skip("PHP unavailable")
    for name in ("backend.php", "december-evidence.php"):
        shutil.copy(ROOT / "hosting/shared" / name, tmp_path)
    (tmp_path / "december-contributors.json").write_text('{"revision":"test"}')
    code = r"""require 'backend.php'; require 'december-evidence.php'; 
    try {Wimp\Shared\decemberSummary([]);} catch (RuntimeException $e) {fwrite(STDERR,$e->getMessage());exit(2);}"""
    run = subprocess.run([php, "-r", code], cwd=tmp_path, text=True, capture_output=True)
    assert run.returncode == 2 and run.stderr == "Incomplete scientific contributor policy"
