import json
from pathlib import Path
from shutil import copytree

import pytest

from wimp.adapters import CALACE_CORRECTIONS, CALACE_NOTE, DATASETS, adapt, john_rows
from wimp.bezrutczyk import WORKBOOK, verify_workbook
from wimp.build import build, connect, write
from wimp.service import Store, display_dataset


def test_q_correction_requires_both_identifiers_and_original_value():
    calace = next(d for d in DATASETS if d["dataset_id"] == "calace")
    for (gene, accession), q in CALACE_CORRECTIONS.items():
        source = {"id": gene, "acc": accession, "q": q, "p": 0.01, "diff": -0.8}
        corrected = adapt(calace, source, 2)
        assert (corrected["q"], corrected["p"], corrected["effect"], corrected["significance"]) == (
            q / 1000, 0.01, -0.8, "not_significant")
        assert adapt(calace, dict(source, q=0.3), 2)["q"] == 0.3
        for mismatch in (dict(id="OTHER"), dict(acc="OTHER"), dict(q=1001)):
            with pytest.raises(ValueError, match="Undocumented Calace"):
                adapt(calace, dict(source, **mismatch), 2)


def test_calace_editorial_update_only_replaces_the_superseded_note():
    frozen = {"dataset_id": "calace", "note": "A data output error in the Perseus results provided by Calace et al. (2021) ..."}
    assert display_dataset(frozen)["note"] == CALACE_NOTE
    assert frozen["note"] != CALACE_NOTE
    for note in (None, "Later source correction", CALACE_NOTE):
        original = dict(frozen, note=note)
        assert display_dataset(original) == original
    other_study = dict(frozen, dataset_id="john")
    assert display_dataset(other_study) == other_study


def test_extraction_requires_exactly_one_blank_john_row():
    assert john_rows([(2,"a"),(3," "),(4,"b")], lambda r:r[1]) == [(2,"a"),(4,"b")]
    for ids in (["gene"],["gene",""," "]):
        with pytest.raises(ValueError, match="exactly one"):
            john_rows(ids, str)


def test_missing_or_substituted_bez_workbook_fails_before_build(tmp_path: Path):
    path = tmp_path / WORKBOOK
    with pytest.raises(ValueError, match="Missing Bezrutczyk"):
        build(tmp_path, tmp_path/"candidate", staging=True)
    path.parent.mkdir(parents=True)
    path.write_bytes(b"different workbook")
    with pytest.raises(ValueError, match="SHA-256 mismatch"):
        build(tmp_path, tmp_path/"candidate", staging=True)
    with pytest.raises(ValueError, match="SHA-256 mismatch"):
        verify_workbook(path)
    assert not (tmp_path/"candidate").exists()


def test_only_public_dataset_prefixes_reach_the_serving_search(synthetic_release, tmp_path):
    release = copytree(synthetic_release, tmp_path / "release")
    manifest_file = release / "manifest.json"
    manifest_file.write_text(json.dumps(dict(json.loads(manifest_file.read_text()), public_datasets=["denton"], source_inputs={})))
    aliases = [
        ("ZmTest", "exact"),
        ("denton:ZmTest", "namespaced_source_feature"),
        ("li:ZmTest", "namespaced_source_feature"),
        ("genbank:old-accession", "versioned_chloroplast_reference"),
    ]
    write(release / "aliases.parquet", [dict(alias=name, method=method, gene_id="ZmTest") for name, method in aliases])
    with connect(release) as archive:
        assert archive.execute("SELECT COUNT(*) FROM aliases").fetchone() == (4,)
    matches = Store(release).resolve_many([name for name, _ in aliases])
    assert [m["status"] for m in matches] == ["resolved", "resolved", "unknown", "resolved"]
