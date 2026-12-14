"""Subset replay must preserve assay distinctions and exact detection denominators."""

from pathlib import Path
import sys

import pytest

sys.path.insert(0, str(Path(__file__).resolve().parents[1] / "scripts"))
from replay_manuscript_subsets import assay_datasets, detection_check  # noqa: E402


def test_bulk_rna_excludes_single_cell_without_excluding_bulk_studies():
    datasets = [{"dataset_id": "bez", "assay": "RNA", "dataset_type": "single_cell_rna"},
                {"dataset_id": "bulk", "assay": "RNA"}, {"dataset_id": "ribo", "assay": "Ribo"},
                {"dataset_id": "protein", "assay": "Protein"}]
    assert assay_datasets(datasets, "bulk-RNA") == ["bulk"]
    assert assay_datasets(datasets, "Protein") == ["protein"]
    assert assay_datasets(datasets, None) == ["bez", "bulk", "protein", "ribo"]


def test_exact_detection_count_and_printed_precision():
    row = {"M_cells_detected": 8, "M_pct_cells_detected": 8 / 3988,
           "BS_cells_detected": 32, "BS_pct_cells_detected": 32 / 54}
    result = detection_check([row], {"M": "0.2", "BS": "59"})
    assert result["binding"] == "single_direct_locus"
    assert all(check["matches"] for check in result["rows"][0]["checks"].values())
    row["BS_pct_cells_detected"] = 0.59
    mismatch = detection_check([row], {"BS": "59"})
    assert mismatch["rows"][0]["checks"]["BS"]["count_fraction_rounding_agrees"] is False
    row["BS_pct_cells_detected"] = float("nan")
    with pytest.raises(ValueError, match="Invalid"):
        detection_check([row], {"BS": "59"})


def test_multiple_or_missing_direct_loci_remain_unresolved():
    row = {"M_cells_detected": 8, "M_pct_cells_detected": 8 / 3988}
    assert detection_check([], {"M": "0.2"})["binding"] == "unresolved_direct_locus_count"
    assert detection_check([row, row], {"M": "0.2"})["binding"] == "unresolved_direct_locus_count"
