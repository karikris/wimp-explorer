"""Negative controls for the evidence generator; no study files/hosting needed."""

import base64
import gzip
import importlib.util
import json
import shutil
from pathlib import Path

import duckdb
import openpyxl

from wimp.validation_hosted import compare_table, same
from wimp.validation_sources import SourceReader, FILES

spec = importlib.util.spec_from_file_location("audit", Path("scripts/validate_evidence.py"))
audit = importlib.util.module_from_spec(spec)
spec.loader.exec_module(audit)


def test_source_reader_uses_original_cells_and_explicit_rounding(tmp_path):
    file, _ = FILES["doring"]
    book = openpyxl.Workbook()
    sheet = book.active
    sheet.title = "Tabelle1"
    sheet.append(["locusName", "M_rpkm", "B_rpkm", "log2(Fold_change)"])
    sheet.append(["Sobic.TEST", 8, 2, 2.1234])
    sheet.append(["Sobic.ZERO", 0, 2, None])
    book.save(tmp_path / file)
    rows = SourceReader(tmp_path).rows("doring")
    assert rows[0]["values"] == dict(m=8.0, bs=2.0, effect=-2.12)
    assert rows[0]["source_row"] == 2
    assert rows[1]["values"]["effect"] is None


def test_incomplete_evidence_never_passes():
    assert audit.aggregate_status([]) == "Not run"
    assert audit.aggregate_status(["Pass", "Not run"]) == "Partial"
    assert audit.aggregate_status(["Pass", "Partial"]) == "Partial"
    assert audit.aggregate_status(["Pass", "Fail"]) == "Fail"
    assert not audit.compatible(None, 0)
    assert not audit.compatible(False, 0)


def test_empty_original_file_is_reported_as_gap(tmp_path, synthetic_release):
    result = audit.source_audit(synthetic_release, tmp_path, tmp_path)
    assert result["status"] == "Not run"
    assert {r["dataset_id"] for r in result["datasets"]} == set(audit.FILES)
    assert all(r["status"] == "Not run" for r in result["datasets"])


def test_source_comparison_detects_sign_corruption(tmp_path, synthetic_release):
    # Use an independent workbook and a deliberately incorrect archived effect.
    file, _ = FILES["doring"]
    book = openpyxl.Workbook()
    sheet = book.active
    sheet.title = "Tabelle1"
    sheet.append(["locusName", "M_rpkm", "B_rpkm", "log2(Fold_change)"])
    sheet.append(["Sobic.TEST", 8, 2, 2])
    book.save(tmp_path / file)
    from wimp.build import write

    release = tmp_path / "release"
    shutil.copytree(synthetic_release, release)
    write(
        release / "observations/dataset=doring/part.parquet",
        [
            dict(
                observation_id="doring:2",
                feature_id="Sobic.TEST",
                cluster="",
                dataset_id="doring",
                source_row=2,
                m=8.0,
                bs=2.0,
                m_se=None,
                bs_se=None,
                effect=2.0,
                status="observed",
                summary_eligible=True,
            )
        ],
    )
    result = audit.source_audit(release, tmp_path, tmp_path)
    record = next(r for r in result["datasets"] if r["dataset_id"] == "doring")
    assert record["status"] == "Fail" and record["mismatches"] == 1


def test_hosted_block_comparison_detects_changed_and_truncated_records():
    con = duckdb.connect()
    con.execute("CREATE TABLE observations AS SELECT 'd:2' observation_id, 1.5 effect UNION ALL SELECT 'd:3',NULL")
    expected = [
        json.loads(r[0])
        for r in con.execute("SELECT to_json(o) FROM observations o ORDER BY observation_id").fetchall()
    ]

    def page(rows):
        return [
            [
                dict(
                    block_id=1,
                    record_count=len(rows),
                    payload=base64.b64encode(gzip.compress(json.dumps(rows).encode())).decode(),
                )
            ]
        ]

    assert compare_table(con, "wimp_observation_blocks", page(expected))["status"] == "Pass"
    assert compare_table(con, "wimp_observation_blocks", page(expected[:1]))["status"] == "Fail"
    changed = [dict(expected[0], effect=-1.5), expected[1]]
    assert compare_table(con, "wimp_observation_blocks", page(changed))["status"] == "Fail"
    assert compare_table(con, "wimp_observation_blocks", [])["status"] == "Fail"
    assert not same({"a": False}, {"a": 0})
    con.close()


def test_calculations_entry_point_detects_wrong_published_effect(tmp_path, record_testsuite_property):
    import csv
    import subprocess
    import sys

    from wimp.adapters import DATASETS, adapt
    from wimp.build import sha, write

    release, source = tmp_path / "fixture-release", tmp_path / "study"
    dataset = next(ds for ds in DATASETS if ds["dataset_id"] == "friso")
    group = "fixture group 8"
    gene, plastid = "Zm00001d046170", "ZemaCp032"
    write(release / "datasets.parquet", [dataset])
    write(release / "genes.parquet", [dict(gene_id=g, species="Zm", description=g) for g in (gene, plastid)])
    names = [(gene, gene), ("RBCL", plastid), ("GRMZM1", gene), ("GRMZM2", gene), ("GRMZM2", plastid),
             ("PGRL1alpha", gene), ("PGRL1beta", plastid), ("tAPX", gene), ("sAPX", plastid)]
    write(release / "aliases.parquet", [dict(alias=a, gene_id=g, method="direct") for a, g in names])
    row = adapt(dataset, dict(id="8.0", M_nsaf=0.2, BS_nsaf=0.8, log2=2.0, group=group), 3)
    write(release / "links.parquet", [dict(observation_id=row["observation_id"], gene_id=gene, method="direct")])

    name, sheet = FILES["friso"]
    (source / name).parent.mkdir(parents=True)
    workbook = openpyxl.Workbook()
    workbook.active.title = sheet
    workbook.active.append(["Supplement"])
    workbook.active.append(["best gene model or group id", "group composition", "log2(BS/M) NSAF"])
    workbook.active.append([8, group, 2.0])
    workbook.save(source / name)
    cache = source / "scripts/cache"
    cache.mkdir(parents=True)
    (cache / "B73v3_to_B73v4.tsv").write_text(f"GRMZM1\t{gene}\nGRMZM2\t{gene},{plastid}\n")
    (cache / "B73v4_to_B73v3.tsv").write_text(f"{gene}\tGRMZM1\n")

    for label, measured, code in [("good", 2.0, 0), ("wrong", -2.0, 1)]:
        write(release / "observations/dataset=friso/part.parquet", [dict(row, effect=measured)])
        files = {str(p.relative_to(release)): sha(p) for p in release.rglob("*.parquet")}
        (release / "manifest.json").write_text(json.dumps(dict(release_id="fixture", files=files, dataset_count=1)))
        out = tmp_path / label
        result = subprocess.run([sys.executable, "scripts/validate_evidence.py", "calculations",
                                 "--release", release, "--source", source, "--output", out],
                                capture_output=True, text=True, timeout=120)
        assert result.returncode == code, result.stderr
        report = json.loads((out / "calculations.json").read_text())
        with (out / "calculation-cases.csv").open() as f:
            cases = list(csv.DictReader(f))
        target = next(c for c in cases if c["case"] == "friso.group8_published_effect")
        verdict = "Fail" if code else "Pass"
        assert target["outcome"] == report["status"] == report["calculations"]["numeric_status"] == verdict
        assert (float(target["expected"]), float(target["actual"])) == (2.0, measured)
        assert [c["case"] for c in cases if c["outcome"] == "Fail"] == ([target["case"]] if code else [])
        record_testsuite_property("calculation_fixture", json.dumps(dict(
            control=label, release=report["release_id"], manifest_sha256=report["manifest_sha256"],
            workbook_sha256=sha(source / name), exit=result.returncode, status=verdict,
            case_count=len(cases), published_effect=target, mapping_cases=report["calculations"]["mapping"]["audited_cases"],
        )))
