"""Validate native XTAIL values against the cache and create an immutable local successor."""

import argparse
import csv
import json
import math
import shutil
from pathlib import Path

import openpyxl
import pyarrow as pa
import pyarrow.parquet as pq
from wimp.build import sha, validate
from wimp.expression_contract import CHOTE_SOURCE


def prepare(source, output, workbook, cache):
    if output.exists():
        raise ValueError("Choose a new immutable output")
    book = openpyxl.load_workbook(workbook, read_only=True, data_only=True)
    sheet = book["S1"]
    header = list(next(sheet.iter_rows(min_row=7, max_row=7, values_only=True)))
    if not (header[15:17] == ["log2 (BS/M TE)", "FDR of log2 (BS/M TE)"]):
        raise ValueError("Validation failed: header[15:17] == ['log2 (BS/M TE)', 'FDR of log2 (BS/M TE)']")
    with cache.open() as handle:
        cached = {r["id"]: r for r in csv.DictReader(handle)}
    rows = []
    for i, row in enumerate(sheet.iter_rows(min_row=8, values_only=True), 8):
        if not str(row[0]).startswith("Zm"):
            continue
        if str(row[17]).strip().lower() not in {"yes", "no"}:
            raise ValueError("Validation failed: str(row[17]).strip().lower() in {'yes', 'no'}")
        gene, effect, q = row[0], float(row[15]), float(row[16])
        if not (math.isfinite(effect) and 0 <= q <= 1):
            raise ValueError('Validation failed: math.isfinite(effect) and 0 <= q <= 1')
        if not (float(cached[gene]["te_l2"]) == effect and float(cached[gene]["te_fdr"]) == q):
            raise ValueError("Validation failed: float(cached[gene]['te_l2']) == effect and float(cached[gene]['te_fdr']) == q")
        rows.append(
            dict(
                feature_id=gene,
                dataset_id="chote_ribo",
                effect=effect,
                q=q,
                rna_effect=float(row[14]),
                ribo_effect=float(row[13]),
                quantity_type="translation_efficiency",
                significance="significant" if str(row[17]).strip().lower() == "yes" else "not_significant",
                test_rule="Published |log2(BS/M TE)| > 1.585 and FDR < 0.001 flag",
                effect_semantics="XTAIL log2(BS/M TE)",
                source_file=CHOTE_SOURCE,
                source_sheet="S1",
                source_row=i,
                source_file_sha256=sha(workbook),
            )
        )
    book.close()
    if not (len(rows) == 9476 and len({r["feature_id"] for r in rows}) == 9476):
        raise ValueError("Validation failed: len(rows) == 9476 and len({r['feature_id'] for r in rows}) == 9476")
    shutil.copytree(source, output)
    pq.write_table(pa.Table.from_pylist(rows), output / "translation_effects.parquet", compression="zstd")
    manifest = json.loads((source / "manifest.json").read_text())
    manifest.update(
        release_id=output.name,
        parent_release=manifest["release_id"],
        parent_manifest_sha256=sha(source / "manifest.json"),
    )
    manifest["files"]["translation_effects.parquet"] = sha(output / "translation_effects.parquet")
    manifest["translation_validation"] = dict(
        records=len(rows),
        source_sha256=sha(workbook),
        cache_sha256=sha(cache),
        orientation="native XTAIL log2(BS/M TE); not computed by subtracting displayed effects",
    )
    pq.write_table(
        pa.Table.from_pylist(
            [dict(path=p, sha256=h) for p, h in manifest["files"].items() if p != "release_inventory.parquet"]
        ),
        output / "release_inventory.parquet",
        compression="zstd",
    )
    manifest["files"]["release_inventory.parquet"] = sha(output / "release_inventory.parquet")
    (output / "manifest.json").write_text(json.dumps(manifest, indent=2) + "\n")
    validate(output)
    return manifest["translation_validation"]


if __name__ == "__main__":
    p = argparse.ArgumentParser(description=__doc__)
    p.add_argument("--source", type=Path, required=True)
    p.add_argument("--output", type=Path, required=True)
    p.add_argument(
        "--workbook", type=Path, default=Path("HANDOFF_M-vs-BS_expression_2026-10-29/Chowtewutmontri 2023.xlsx")
    )
    p.add_argument("--cache", type=Path, default=Path("HANDOFF_M-vs-BS_expression_2026-10-29/scripts/cache/chote.csv"))
    a = p.parse_args()
    print(json.dumps(prepare(a.source, a.output, a.workbook, a.cache), indent=2))
