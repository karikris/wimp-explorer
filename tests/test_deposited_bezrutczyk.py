"""The manuscript workbook goes through the same importer used by the release."""
import json
from collections import Counter
from pathlib import Path

from wimp.bezrutczyk import observation, read_workbook, verify_workbook

ROOT = Path(__file__).resolve().parents[1]


def test_deposited_reanalysis_reproduces_mapped_petc_effects():
    workbook = ROOT / "docs/bezrutczyk-reanalysis/Bezrutczyk_2021_re-analysis.xlsx"
    verify_workbook(workbook)
    rows = read_workbook(workbook)
    assert Counter(row["Status"] for _, row in rows) == {
        "Tested": 20848, "Detected, not tested": 3732, "Not detected": 21850,
    }
    panel = json.loads((ROOT / "docs/evidence/ten-plant-manuscript/panel-values.json").read_text())
    expected = {p["observation_id"]: p["effect"] for p in panel["petc"]["contributors"]
                if p["dataset_id"] == "bez"}
    assert len(expected) == 2
    points = [observation(row, line) for line, row in rows if "bez:" + row["Gene_ID_B73v4"] in expected]
    assert {p["observation_id"]: p["effect"] for p in points} == expected
    assert all(p["p"] is None and p["q"] is None for p in points)
