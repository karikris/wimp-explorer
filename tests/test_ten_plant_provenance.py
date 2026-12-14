"""Tests for authoritative 10-plant OrthoFinder provenance and manuscript-loci verification."""

from __future__ import annotations

import json
from pathlib import Path
import sys

import pytest

REPO = Path(__file__).resolve().parents[1]
SCRIPTS = REPO / "scripts"
if str(SCRIPTS) not in sys.path:
    sys.path.insert(0, str(SCRIPTS))

import verify_ten_plant_provenance as verifier  # noqa: E402


def test_tracked_ten_plant_provenance_passes_and_excludes_retired_hybrid():
    report = verifier.verify_tracked_provenance(REPO)
    assert report["passed"] is True, report["checks"]
    assert report["run_id"] == "deed24c3046dd8c8"
    assert report["orthofinder_version"] == "3.2"
    assert report["total_proteins"] == 479044
    assert len(report["proteomes"]) == 10
    assert [p["species"] for p in report["proteomes"]] == [
        "Ag", "Ca", "Cp", "Pn", "Sb", "Si", "Ssp", "Sv", "Tt", "Zm"
    ]
    assert all(p["matches_checksum_tsv_and_sequence_ids"] for p in report["proteomes"])
    assert report["checks"]["retired_hybrid_excluded_from_cohort"] is True
    assert report["checks"]["manuscript_plastid_loci_absent_from_nuclear_orthofinder"] is True


@pytest.mark.parametrize("change", ["current_only", "extra_species", "live_hybrid", "duplicate", "missing", "wrong_sha"])
def test_exact_live_proteome_cohort(tmp_path: Path, change: str):
    (tmp_path / "config").symlink_to(REPO / "config", target_is_directory=True)
    records = tmp_path / "orthofinder"
    records.mkdir()
    (records / "current-10-plants").symlink_to(REPO / "orthofinder/current-10-plants", target_is_directory=True)
    (records / "orthofinder-files.sha256").symlink_to(REPO / "orthofinder/orthofinder-files.sha256")

    reference = json.loads((REPO / "config/ten_plant_reference.json").read_text())
    rows = [f"{entry['species']}.fa\t{entry['genes']}\t{entry['sha256']}" for entry in reference["inputs"]]
    if change == "extra_species":
        rows.append(rows[0].replace("Ag.fa", "Other.fa"))
    elif change == "live_hybrid":
        rows.append(rows[0].replace("Ag.fa", "SacHybrid.fa"))
    elif change == "duplicate":
        rows.append(rows[0])
    elif change == "missing":
        rows.pop()
    elif change == "wrong_sha":
        rows[0] = rows[0].replace(reference["inputs"][0]["sha256"], "0" * 64)
    (records / "proteome-checksums.tsv").write_text(
        "input_fasta\tloci\tlive_ten_sha256\n" + "\n".join(rows) + "\n", encoding="utf-8"
    )

    report = verifier.verify_tracked_provenance(tmp_path)
    assert report["passed"] == (change == "current_only")
    assert report["checks"]["exact_ten_live_proteome_rows"] == (change in {"current_only", "wrong_sha"})
    if change == "wrong_sha":
        assert not report["checks"]["all_ten_proteomes_match_counts_and_checksums"]


def test_unknown_species_in_ten_entry_reference_reports_failure(tmp_path: Path):
    (tmp_path / "orthofinder").symlink_to(REPO / "orthofinder", target_is_directory=True)
    config = tmp_path / "config"
    config.mkdir()
    reference = json.loads((REPO / "config/ten_plant_reference.json").read_text())
    reference["inputs"][0]["species"] = "Other"
    (config / "ten_plant_reference.json").write_text(json.dumps(reference), encoding="utf-8")

    report = verifier.verify_tracked_provenance(tmp_path)
    assert not report["passed"]
    assert not report["checks"]["exact_ten_reference_inputs"]


def test_committed_ten_plant_receipt_is_valid_and_redacted():
    receipt_path = REPO / "docs/evidence/ten-plant-provenance-verification.json"
    assert receipt_path.is_file()
    raw = receipt_path.read_text(encoding="utf-8")
    assert "/home/" not in raw
    data = json.loads(raw)
    assert data["passed"] is True
    assert data["tracked_provenance"]["run_id"] == "deed24c3046dd8c8"
    assert data["tracked_provenance"]["total_proteins"] == 479044
    reference = json.loads((REPO / "config/ten_plant_reference.json").read_text())
    rel = data["release_manuscript_verification"]
    assert rel["passed"] is True
    assert rel["relationship_contract"] == {
        "run_id": reference["run_id"],
        "source_index_sha256": reference["index_sha256"],
        "inference_species_count": 10,
        "inference_species": sorted(row["species"] for row in reference["inputs"]),
    }
    assert rel["served_family_count"] == 39353
    edge = rel["materials_methods_edge"]
    assert (edge["gene_id"], edge["related_gene_id"], edge["group_id"]) == (
        "SEVIR.1G000100", "Sobic.003G328100", "deed24c3046dd8c8:OG0017354",
    )


def test_cli_writes_redacted_receipt_to_tmp(tmp_path: Path):
    out = tmp_path / "ten-plant.json"
    rc = verifier.main(["--repo", str(REPO), "--output", str(out)])
    assert rc == 0
    raw = out.read_text(encoding="utf-8")
    assert "/home/" not in raw
    assert json.loads(raw)["passed"] is True
