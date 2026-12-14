"""Verify internal marker agreement in the authenticated Bezrutczyk workbook, offline."""

import argparse
import hashlib
import io
import json
import math
from pathlib import Path
import platform
import statistics

import openpyxl

SHA256 = "3e104f9ad60c9f2c2591785097b13e8cb44cf17396c50a0a2704e7abb5788a1d"
BYTE_SIZE = 4666049
SOURCE = {
    "repository": "karikris/wimp-explorer",
    "commit": "d692a32c5368564a579fa8accf0907028f7bf871",
    "path": "docs/bezrutczyk-reanalysis/Bezrutczyk_2021_re-analysis.xlsx",
    "git_blob_sha": "fd19b62437c7bd2888ac0b61eb7e9e6e66d04d85",
}
KEY = "Gene_ID_B73v4"
REFERENCE = "Published_log2_BS_over_M"
EFFECT = "Reanalysis_log2_BS_over_M"
GROUP = "Published_marker_list"
PRIMARY = "log2_BS_over_M"
EXPECTED_COUNTS = {"BS marker": 1402, "M marker": 216}


def read_sheet(workbook, sheet, columns):
    rows = workbook[sheet].iter_rows(values_only=True)
    header = next(rows)
    if any(header.count(column) != 1 for column in columns):
        raise ValueError(f"Missing or duplicated required columns in {sheet}")
    indexes = [header.index(column) for column in columns]
    return [{column: row[i] for column, i in zip(columns, indexes, strict=True)}
            for row in rows if row[header.index(KEY)] is not None]


def calculate(validation, primary):
    indexed = {row[KEY]: row[PRIMARY] for row in primary}
    if len(indexed) != len(primary) or len({row[KEY] for row in validation}) != len(validation):
        raise ValueError("Duplicate gene identifiers")
    counts = dict.fromkeys(EXPECTED_COUNTS, 0)
    for row in validation:
        if row[GROUP] not in counts:
            raise ValueError("Unknown published marker list")
        for column in (REFERENCE, EFFECT):
            if (isinstance(row[column], bool) or not isinstance(row[column], (int, float))
                    or not math.isfinite(row[column])):
                raise ValueError("Marker coefficient is not a finite numeric value")
        sign = 1 if row[GROUP] == "BS marker" else -1
        if row[REFERENCE] * sign <= 0 or row[EFFECT] * sign <= 0:
            raise ValueError("Marker direction disagrees with its published list")
        if row[KEY] not in indexed or indexed[row[KEY]] != row[EFFECT]:
            raise ValueError("Validation coefficient differs from Data_BS_vs_M")
        counts[row[GROUP]] += 1
    return {
        "marker_rows": len(validation), "marker_counts": counts,
        "matching_direction_counts": counts.copy(), "exact_primary_sheet_matches": len(validation),
        "pearson_r": statistics.correlation([row[REFERENCE] for row in validation],
                                            [row[EFFECT] for row in validation]),
    }


def verify(path):
    raw = path.read_bytes()
    if len(raw) != BYTE_SIZE or hashlib.sha256(raw).hexdigest() != SHA256:
        raise ValueError("Workbook SHA-256 or byte size differs from the authenticated source")
    workbook = openpyxl.load_workbook(io.BytesIO(raw), read_only=True, data_only=True)
    try:
        result = calculate(read_sheet(workbook, "Validation_published", [KEY, GROUP, REFERENCE, EFFECT]),
                           read_sheet(workbook, "Data_BS_vs_M", [KEY, PRIMARY]))
    finally:
        workbook.close()
    if result["marker_counts"] != EXPECTED_COUNTS:
        raise ValueError("Published marker counts differ from 1402 BS and 216 M")
    return {
        "schema_version": 1, "passed": True, "scope": "authenticated-workbook internal comparison",
        "source": dict(SOURCE, sha256=SHA256, bytes=BYTE_SIZE),
        "columns": {"key": KEY, "Validation_published": [GROUP, REFERENCE, EFFECT], "Data_BS_vs_M": [PRIMARY]},
        "method": "Python statistics.correlation over all marker rows; signed direction and exact primary-sheet effect checks by gene identifier; cached workbook values, no formula execution",
        "environment": {"python": platform.python_version(), "openpyxl": openpyxl.__version__},
        "results": result,
        "limits": [
            "Published-reference columns were not independently authenticated against the authors' supplemental file.",
            "This check does not rerun or authenticate raw-count processing, its software environment, or the workbook-generating workflow.",
            "Original cell selection, original p-values and the abBS/adBS comparison are not claimed reproduced.",
        ],
    }


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--workbook", required=True, type=Path)
    parser.add_argument("--output", required=True, type=Path, help="New JSON report; existing files are preserved")
    args = parser.parse_args()
    report = verify(args.workbook)
    args.output.parent.mkdir(parents=True, exist_ok=True)
    with args.output.open("x", encoding="utf-8") as output:
        output.write(json.dumps(report, indent=2, allow_nan=False) + "\n")


if __name__ == "__main__":
    main()
