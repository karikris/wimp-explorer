import csv
import io
import json
import os
import shutil
import subprocess

import pytest


def test_php_compact_csv_preserves_numeric_context_and_references():
    php = os.environ.get("PHP_BIN") or shutil.which("php")
    if not php:
        pytest.skip("PHP unavailable")
    points = [
        dict(
            observation_id="one",
            dataset_id="nix2026_cl",
            species="Sv",
            gene_ids=["g"],
            m=0,
            bs=4,
            m_se=0,
            bs_se=0.5,
            effect=-1.5,
            log2_BS_over_M=-1.5,
            effect_semantics="direct",
            q=0.02,
            significance="significant",
            effect_origin="supplied_model",
            status="observed",
            contributes_to_summary=False,
        )
    ]
    data = dict(release_id="test", results=[dict(input="g", points=points), dict(input="g", points=points)])
    meta = [
        dict(
            dataset_id="nix2026_cl",
            reference="Nix et al. 2026; DOI test",
            light_regime="constant_light",
            abundance_unit="apLFQ ppm",
        )
    ]
    code = "require 'hosting/shared/backend.php'; $v=json_decode(stream_get_contents(STDIN),true); \\Wimp\\Shared\\csvExport($v[0],$v[1]);"
    result = subprocess.check_output([php, "-r", code], input=json.dumps([data, meta]).encode()).decode()
    rows = list(csv.DictReader(io.StringIO(result)))
    assert len(rows) == 1 and len(rows[0]) == 19
    assert rows[0]["reference"] == meta[0]["reference"]
    assert rows[0]["m"] == "0" and rows[0]["effect"] == "-1.5"
    assert rows[0]["log2_BS_over_M"] == rows[0]["effect"]
    assert rows[0]["effect_semantics"] == "log2(BS/M) direct" and "source_json" not in rows[0]
