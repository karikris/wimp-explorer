import csv

import pyarrow.parquet as pq
import pytest

from wimp.nix import FIELDS, extract


def source_file(path, rows):
    base = dict(
        zip(
            FIELDS,
            [
                "SvTest",
                "TEST_ACCESSION",
                "Synthetic protein",
                "2",
                ".25",
                "8",
                ".5",
                "3",
                "3",
                "-1.5",
                ".02",
                "3",
                "SvTest",
            ],
            strict=True,
        )
    )
    with path.open("w", newline="") as handle:
        writer = csv.DictWriter(handle, FIELDS)
        writer.writeheader()
        writer.writerows(dict(base, **row) for row in rows)


def stage(tmp_path, synthetic_release, rows):
    modern = synthetic_release
    schema = pq.ParquetFile(next((modern / "observations").rglob("*.parquet"))).schema_arrow
    source = tmp_path / "synthetic.csv"
    source_file(source, rows)
    output = tmp_path / "stage"
    result = extract(source, output, schema, {"SvTest", "OtherTest"})
    return result, modern, output


def test_model_orientation_and_source_uncertainty_are_preserved(tmp_path, synthetic_release):
    result, _, output = stage(tmp_path, synthetic_release, [{}])
    row = pq.read_table(output / "observations", partitioning=None).to_pylist()[0]
    assert result["protein_groups"] == 1 and result["mapped_groups"] == 1
    # Model-normalized +1.5 differs from raw-mean ratio +2: do not replace it.
    assert row["effect"] == 1.5 and row["sign_flipped"] and row["q"] == 0.02
    assert (row["m"], row["bs"], row["m_se"], row["bs_se"]) == (2, 8, 0.25, 0.5)
    assert row["significance"] == "significant" and row["summary_eligible"] is True
    measures = pq.read_table(output / "measurements", partitioning=None).to_pylist()
    assert len(measures) == 2 and all(m["n"] is None for m in measures)
    assert {m["source_detection_n"] for m in measures} == {3}


def test_expanded_locus_cache_rows_remain_one_measured_group(tmp_path, synthetic_release):
    result, _, output = stage(tmp_path, synthetic_release, [{}, dict(id="OtherTest", locus="OtherTest")])
    assert result["source_rows"] == 2 and result["protein_groups"] == 1
    assert pq.ParquetFile(output / "links.parquet").metadata.num_rows == 2
    assert result["measurements"] == 2


def test_conflicting_values_in_one_group_are_not_silently_averaged(tmp_path, synthetic_release):
    with pytest.raises(ValueError, match="Conflicting"):
        stage(tmp_path, synthetic_release, [{}, dict(id="OtherTest", locus="OtherTest", M_mean="3")])
    assert not (tmp_path / "stage").exists()


def test_missing_and_zero_are_distinct_and_not_fabricated_ratios(tmp_path, synthetic_release):
    result, _, output = stage(
        tmp_path,
        synthetic_release,
        [
            dict(
                M_mean="",
                M_se="",
                BS_mean="",
                BS_se="",
                M_n="0",
                BS_n="0",
                log2FC_M_vs_BS="",
                q_storey_M_vs_BS="",
                n_pairs="",
            ),
            dict(
                prot="ZERO",
                id="OtherTest",
                locus="OtherTest",
                M_mean="0",
                M_se="0",
                M_n="0",
                log2FC_M_vs_BS="",
                q_storey_M_vs_BS="",
                n_pairs="",
            ),
        ],
    )
    rows = pq.read_table(output / "observations", partitioning=None).to_pylist()
    assert rows[0]["m"] is None and rows[0]["bs"] is None and rows[0]["status"] == "missing"
    assert rows[1]["m"] == 0 and rows[1]["m_se"] == 0 and rows[1]["effect"] is None
    assert result["missing_both"] == 1


@pytest.mark.parametrize(
    "change", [dict(M_se="-1"), dict(q_storey_M_vs_BS="1.1"), dict(n_pairs="4"), dict(M_mean="inf")]
)
def test_invalid_source_statistics_never_admit_a_stage(tmp_path, synthetic_release, change):
    with pytest.raises(ValueError):
        stage(tmp_path, synthetic_release, [change])
    assert not (tmp_path / "stage").exists()
