"""Scientific regressions for full-workbook coverage and one-source averages."""

from collections import Counter
import json
import os
from pathlib import Path
import shutil
import subprocess

import pytest

from wimp.bezrutczyk import WORKBOOK, SOURCE_ROOT, observation, read_workbook
from wimp.service import summary


WORKBOOK_PATH = Path(os.environ.get("WIMP_SOURCE", SOURCE_ROOT)) / WORKBOOK
RELEASE = Path(os.environ.get("WIMP_TEST_RELEASE", "releases/2026-11-23-bezrutczyk-reanalysis-v1"))


def source_row(gene="Zm00001d000001", effect=2.0, status="Tested"):
    return dict(Gene_ID_B73v4=gene, Status=status, log2_BS_over_M=effect,
                M_mean_SCT_UMI=1.0, BS_mean_SCT_UMI=3.0,
                FDR_BH_cell_level=0.99, TRACE_ln_BS_over_M_natural_log=12345.0)


def test_single_cell_average_counts_each_source_observation():
    points = [observation(source_row(effect=-2.0), 2),
              observation(source_row("Zm00001d000002", effect=4.0), 3),
              dict(dataset_id="other", observation_id="other:1", feature_id="other", effect=5.0,
                   m=1, bs=2, summary_eligible=True)]
    result = summary(points)
    assert result["n"] == 3
    assert result["mean"] == 7/3
    assert result["se"] == pytest.approx((43/9)**0.5)
    assert all(p["significance"] == "not_tested" and p["p"] is None and p["q"] is None for p in points[:2])


@pytest.mark.parametrize("status", ["Detected, not tested", "Not detected"])
def test_detection_only_genes_never_supply_zero_or_an_average(status):
    point = observation(source_row(effect=None, status=status), 2)
    assert point["effect"] is None and point["m"] is None and point["bs"] is None
    assert not point["summary_eligible"]
    assert summary([point])["n"] == 0


def test_real_php_combination_and_mean_toggle():
    php = os.environ.get("PHP_BIN") or shutil.which("php") or (str(Path(".local/php-shared").resolve()) if Path(".local/php-shared").exists() else None)
    if not php:
        pytest.skip("PHP unavailable")
    points = [observation(source_row(effect=-2.0), 2), observation(source_row("Zm00001d000002", 4.0), 3)]
    for p in points:
        p.update(gene_ids=[p["feature_id"]], contributes_to_summary=True)
    points.append(dict(dataset_id="other", observation_id="other:1", feature_id="other", effect=5.0,
                       effect_semantics="direct", m=1, bs=2, summary_eligible=True, status="observed"))
    script = '''require 'hosting/shared/backend.php'; require 'hosting/shared/views.php';
    $result=json_decode(stream_get_contents(STDIN),true,512,JSON_THROW_ON_ERROR);
    \\Wimp\\Shared\\workbookBezMean($result,[],'direct_M_BS');$included=$result;
    $_SERVER['HTTP_X_WIMP_LOCAL_DIAGNOSTIC']='exclude';
    \\Wimp\\Shared\\workbookBezMean($result,[],'direct_M_BS');
    echo json_encode([$included,$result],JSON_THROW_ON_ERROR);'''
    run = subprocess.run([php, "-r", script], input=json.dumps(dict(input="query", points=points)),
                         text=True, capture_output=True, check=True)
    included, excluded = json.loads(run.stdout)
    assert included["summary"] == excluded["summary"]
    assert included["summary"]["n"] == 3 and included["summary"]["mean"] == pytest.approx(7/3)
    assert [p["observation_id"] for p in included["points"]] == [p["observation_id"] for p in points]
    assert all(p["contributes_to_summary"] for p in included["points"])



@pytest.mark.skipif(not WORKBOOK_PATH.is_file(), reason="Local workbook unavailable")
def test_complete_workbook_includes_nonsignificant_and_detection_only_genes():
    rows = read_workbook(WORKBOOK_PATH)
    assert Counter(r["Status"] for _, r in rows) == {"Tested": 20848, "Detected, not tested": 3732, "Not detected": 21850}
    points = [observation(r, line) for line, r in rows]
    assert len({p["feature_id"] for p in points}) == 46430
    assert sum(p["effect"] is not None for p in points) == 20848
    assert sum(p["summary_eligible"] for p in points) == 20848
    assert any(r["Status"] == "Tested" and (r.get("FDR_BH_cell_level") or 0) > 0.05
               and not r["Published_marker_list"] for _, r in rows)
    assert all(p["effect"] == r["log2_BS_over_M"] for p, (_, r) in zip(points, rows, strict=True))


@pytest.mark.skipif(not (RELEASE / "manifest.json").is_file(), reason="Local reanalysis release unavailable")
def test_all_workbook_features_are_linked_and_the_missing_tested_ids_resolve():
    from wimp.build import connect
    from wimp.service import Store

    if "bezrutczyk_reanalysis" not in json.loads((RELEASE / "manifest.json").read_text()):
        pytest.skip("Release predates the full single-cell reanalysis")
    with connect(RELEASE) as db:
        assert db.execute("SELECT count(*) FROM observations WHERE dataset_id='bez'").fetchone()[0] == 46430
        assert db.execute("SELECT count(*) FROM observations WHERE dataset_id='bez' AND effect IS NOT NULL").fetchone()[0] == 20848
        assert db.execute("SELECT count(*) FROM observations o ANTI JOIN links l USING(observation_id) WHERE dataset_id='bez'").fetchone()[0] == 0
    store = Store(RELEASE)
    assert store.resolve("Zm00001d022965")["status"] == "resolved"
