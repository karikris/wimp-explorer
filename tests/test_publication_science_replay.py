"""Exercise Phase 5 all_maize 2-way audit, logical replay with linked dirs, and contributor evidence."""

import json
import shutil
from pathlib import Path

import pyarrow as pa
import pyarrow.parquet as pq
import pytest

from _source_fixture import create_source_fixture, write_biff5_xls
from wimp.build import build
from wimp.policies import load_policy
from wimp.release_inventory import digest


@pytest.fixture(autouse=True)
def script_imports(monkeypatch):
    monkeypatch.syspath_prepend(str(Path(__file__).resolve().parents[1] / "scripts"))


def release_table(root, name, rows, schema=None):
    path = root / name
    path.parent.mkdir(parents=True, exist_ok=True)
    pq.write_table(pa.Table.from_pylist(rows, schema=schema), path)
    return digest(path)


def make_phase5(tmp_path):
    """Build a 9-dataset all_maize fixture matching host-archive counts (107 links: 39 public + 68 archived)."""
    from audit_phase5_replay import ALL_MAIZE_DATASETS, ARCHIVED_MAIZE_DATASETS, PUBLIC_MAIZE_DATASETS

    source = tmp_path / "source"
    cache = source / "scripts/cache"
    cache.mkdir(parents=True)
    # One exact 1:1 accession (AF00001.1_FG001 -> Zm123) and one ambiguous accession (EF00001.1_FG001 -> Zm123/Zm456).
    (cache / "B73v3_to_B73v4.tsv").write_text("AF00001.1_FG001\tZm123\nEF00001.1_FG001\tZm123\n")
    (cache / "B73v4_to_B73v3.tsv").write_text("Zm123\tAF00001.1_FG001\nZm456\tEF00001.1_FG001\n")
    header = ["Gene", "M.Section_14_tpm", "BS.Section_14_tpm", "BS.vs.M.Section14_logFC", "BS.vs.M.Section14_FDR"]
    write_biff5_xls(source / "Denton 2017.xls", "Tausta_2014", [header, *[[f"G{i}", "", "", 0, 1] for i in range(23)]])
    inputs = {p.relative_to(source).as_posix(): digest(p) for p in source.rglob("*") if p.is_file()}

    # Per-dataset exact unlinked AF/AY/EF counts mirroring the audited WIMP archive:
    # Public (39): borba_10h=13, denton=13, tausta_p9cm=13
    # Six-dataset archived (39): borba_6h=13, tausta_m1cm=13, tausta_p4cm=13
    # Extra all_maize archived (29): li=13, chang_d=13, chang_j=3  -> total 107 (39 public + 68 archived)
    exact_counts = {
        "borba_10h": 13,
        "denton": 13,
        "tausta_p9cm": 13,
        "borba_6h": 13,
        "tausta_m1cm": 13,
        "tausta_p4cm": 13,
        "li": 13,
        "chang_d": 13,
        "chang_j": 3,
    }
    retained_link = {"observation_id": "denton:retained", "gene_id": "Zm123", "method": "exact_source_locus"}
    additions = []

    parent = tmp_path / "parent"
    rebuilt = tmp_path / "rebuilt"
    parent.mkdir()
    rebuilt.mkdir()
    parent_files = {}
    rebuilt_files = {}

    obs_schema = pa.schema(
        [
            ("observation_id", pa.string()),
            ("source_row", pa.int64()),
            ("feature_id", pa.string()),
            ("species", pa.string()),
            ("m", pa.float64()),
            ("bs", pa.float64()),
            ("effect", pa.float64()),
            ("effect_origin", pa.string()),
            ("sign_flipped", pa.bool_()),
            ("q", pa.float64()),
            ("status", pa.string()),
            ("summary_eligible", pa.bool_()),
        ]
    )

    for ds in ALL_MAIZE_DATASETS:
        p_rows = []
        r_rows = []
        row_idx = 2
        if ds == "tausta_p9cm":
            for i in range(23):
                base = dict(
                    observation_id=f"tausta_p9cm:s14:{i}",
                    source_row=row_idx,
                    feature_id=f"G{i}",
                    species="Zm",
                    m=None,
                    bs=None,
                    effect=0.0,
                    effect_origin="study_model",
                    sign_flipped=False,
                    q=1.0,
                    status="observed",
                    summary_eligible=True,
                )
                p_rows.append(base)
                r_rows.append(dict(base, effect=None, status="unavailable", summary_eligible=False))
                row_idx += 1

        if ds in {"borba_10h", "borba_6h"}:
            # One DESeq2 study_model row (must flip to sign_flipped=True) and one non-model means row (stays False).
            model_row = dict(
                observation_id=f"{ds}:model",
                source_row=row_idx,
                feature_id="Zm123",
                species="Zm",
                m=10.0,
                bs=40.0,
                effect=2.0,
                effect_origin="study_model",
                sign_flipped=False,
                q=0.001,
                status="observed",
                summary_eligible=True,
            )
            p_rows.append(model_row)
            r_rows.append(dict(model_row, sign_flipped=True))
            row_idx += 1

            means_row = dict(
                observation_id=f"{ds}:means",
                source_row=row_idx,
                feature_id="Zm123",
                species="Zm",
                m=2.0,
                bs=8.0,
                effect=2.0,
                effect_origin="means",
                sign_flipped=False,
                q=None,
                status="observed",
                summary_eligible=True,
            )
            p_rows.append(means_row)
            r_rows.append(dict(means_row))
            row_idx += 1

        for j in range(exact_counts[ds]):
            oid = f"{ds}:af:{j}"
            row = dict(
                observation_id=oid,
                source_row=row_idx,
                feature_id="AF00001.1_FG001",
                species="Zm",
                m=5.0,
                bs=10.0,
                effect=1.0,
                effect_origin="means",
                sign_flipped=False,
                q=0.01,
                status="observed",
                summary_eligible=True,
            )
            p_rows.append(row)
            r_rows.append(dict(row))
            additions.append({"observation_id": oid, "gene_id": "Zm123", "method": "assembly_crosswalk"})
            row_idx += 1

        # Add one ambiguous accession per dataset to verify it is never linked.
        ambig = dict(
            observation_id=f"{ds}:ef_ambig",
            source_row=row_idx,
            feature_id="EF00001.1_FG001",
            species="Zm",
            m=5.0,
            bs=10.0,
            effect=1.0,
            effect_origin="means",
            sign_flipped=False,
            q=0.01,
            status="observed",
            summary_eligible=True,
        )
        p_rows.append(ambig)
        r_rows.append(dict(ambig))

        name = f"observations/dataset={ds}/part.parquet"
        parent_files[name] = release_table(parent, name, p_rows, schema=obs_schema)
        rebuilt_files[name] = release_table(rebuilt, name, r_rows, schema=obs_schema)

    genes_rows = [{"gene_id": "Zm123", "species": "Zm"}, {"gene_id": "Zm456", "species": "Zm"}]
    parent_files["links.parquet"] = release_table(parent, "links.parquet", [retained_link])
    parent_files["genes.parquet"] = release_table(parent, "genes.parquet", genes_rows)
    parent_manifest = {
        "release_id": "parent",
        "source_inputs": inputs,
        "public_datasets": list(PUBLIC_MAIZE_DATASETS),
        "retired_datasets": list(ARCHIVED_MAIZE_DATASETS),
        "files": parent_files,
    }
    (parent / "manifest.json").write_text(json.dumps(parent_manifest, indent=2), encoding="utf-8")

    policy = load_policy("publication-2026-12-07")
    rebuilt_files["links.parquet"] = release_table(rebuilt, "links.parquet", [retained_link, *additions])
    rebuilt_files["genes.parquet"] = release_table(rebuilt, "genes.parquet", genes_rows)
    rebuilt_manifest = {
        "release_id": "publication-candidate",
        "parent_release": "parent",
        "parent_manifest_sha256": digest(parent / "manifest.json"),
        "science_policy_id": policy["policy_id"],
        "science_policy_sha256": policy["policy_sha256"],
        "source_inputs": inputs,
        "public_datasets": list(PUBLIC_MAIZE_DATASETS),
        "retired_datasets": list(ARCHIVED_MAIZE_DATASETS),
        "files": rebuilt_files,
    }
    (rebuilt / "manifest.json").write_text(json.dumps(rebuilt_manifest, indent=2), encoding="utf-8")
    return parent, rebuilt, source


def test_versioned_all_maize_policy_contract_and_historical_immutability():
    from audit_phase5_replay import ALL_MAIZE_DATASETS

    for pid in ("phase5-reconciliation", "publication-2026-12-07"):
        pol = load_policy(pid)
        assert pol["maize_af_ay_ef_crosswalk"] is True
        assert pol["maize_af_ay_ef_crosswalk_scope"] == "all_maize"
        assert tuple(pol["maize_af_ay_ef_crosswalk_datasets"]) == ALL_MAIZE_DATASETS
        assert pol["af_ay_ef_link_method"] == "assembly_crosswalk"
        assert pol["tausta_section14_unresolved"] == "exclude"
        assert pol["borba_sign_flipped_flag"] == "explicit_true"

    # Historical policies must remain untouched (no all_maize retrofitting).
    for legacy_pid in ("december-2026-12-02", "weissmann-2026-12-04", "sprint1-2026-12-07"):
        legacy = load_policy(legacy_pid)
        assert legacy["maize_af_ay_ef_crosswalk"] is False
        assert "maize_af_ay_ef_crosswalk_scope" not in legacy


def test_two_way_all_maize_audit_and_false_pass_controls(tmp_path):
    from audit_phase5_replay import SIX_DATASET_SCOPE, audit, main

    parent, rebuilt, source = make_phase5(tmp_path)
    report = audit(parent, rebuilt, source, expect_archive_counts=True)
    assert report["passed"]
    assert report["addition_counts"]["total"] == 107
    assert report["addition_counts"]["public"] == 39
    assert report["addition_counts"]["archived"] == 68
    assert report["addition_counts"]["six_dataset_expected_total"] == 78
    assert report["addition_counts"]["six_dataset_expected_public"] == 39
    assert report["addition_counts"]["archived_recovered_over_six_dataset_scope"] == 29
    assert report["checks"]["public_additions_equal_six_dataset_scope"] is True
    assert report["checks"]["rebuilt_tausta_matches_policy"] is True
    assert report["checks"]["rebuilt_borba_orientation_matches_policy"] is True
    assert len(report["rebuilt_additions"]) == 107
    assert len(report["tausta"]) == 23

    # CLI runs 2-way cleanly without requiring --retained
    cli_out = tmp_path / "audit-report.json"
    rc = main(
        [
            "--parent", str(parent),
            "--rebuilt", str(rebuilt),
            "--source", str(source),
            "--output", str(cli_out),
            "--expect-archive-counts",
        ]
    )
    assert rc == 0
    assert json.loads(cli_out.read_text(encoding="utf-8"))["passed"] is True

    # Control A: wrong link method (direct_or_crosswalk instead of assembly_crosswalk) must fail
    bad_method = tmp_path / "bad_method"
    shutil.copytree(rebuilt, bad_method)
    m = json.loads((bad_method / "manifest.json").read_text(encoding="utf-8"))
    links = pq.ParquetFile(bad_method / "links.parquet").read().to_pylist()
    links[1]["method"] = "direct_or_crosswalk"
    m["files"]["links.parquet"] = release_table(bad_method, "links.parquet", links)
    (bad_method / "manifest.json").write_text(json.dumps(m), encoding="utf-8")
    res = audit(parent, bad_method, source, expect_archive_counts=True)
    assert not res["passed"]
    assert not res["checks"]["rebuilt_additions_match_crosswalk"]
    assert not res["checks"]["all_additions_use_policy_method"]

    # Control B: 6-dataset-only rebuild (78 links instead of 107) must fail archived/total gates while public stays 39
    six_only = tmp_path / "six_only"
    shutil.copytree(rebuilt, six_only)
    m = json.loads((six_only / "manifest.json").read_text(encoding="utf-8"))
    six_set = set(SIX_DATASET_SCOPE)
    filtered_links = [
        row for row in pq.ParquetFile(six_only / "links.parquet").read().to_pylist()
        if row["observation_id"] == "denton:retained" or row["observation_id"].split(":", 1)[0] in six_set
    ]
    m["files"]["links.parquet"] = release_table(six_only, "links.parquet", filtered_links)
    (six_only / "manifest.json").write_text(json.dumps(m), encoding="utf-8")
    res = audit(parent, six_only, source, expect_archive_counts=True)
    assert not res["passed"]
    assert res["addition_counts"]["total"] == 78
    assert res["addition_counts"]["public"] == 39
    assert res["addition_counts"]["archived"] == 39
    assert res["checks"]["rebuilt_public_additions_match_crosswalk"] is True
    assert res["checks"]["public_additions_equal_six_dataset_scope"] is True
    assert not res["checks"]["rebuilt_archived_additions_match_crosswalk"]
    assert not res["checks"]["expected_archived_additions_count"]
    assert not res["checks"]["expected_total_additions_count"]

    # Control C: buggy historical Tausta state (0.0 / observed / True) must fail policy check
    bad_tausta = tmp_path / "bad_tausta"
    shutil.copytree(rebuilt, bad_tausta)
    m = json.loads((bad_tausta / "manifest.json").read_text(encoding="utf-8"))
    part = "observations/dataset=tausta_p9cm/part.parquet"
    tbl = pq.ParquetFile(bad_tausta / part).read()
    rows = tbl.to_pylist()
    rows[0].update(effect=0.0, status="observed", summary_eligible=True)
    m["files"][part] = release_table(bad_tausta, part, rows, schema=tbl.schema)
    (bad_tausta / "manifest.json").write_text(json.dumps(m), encoding="utf-8")
    res = audit(parent, bad_tausta, source, expect_archive_counts=True)
    assert not res["passed"]
    assert not res["checks"]["rebuilt_tausta_matches_policy"]
    assert [r["source_row"] for r in res["tausta"] if not r["matched"]] == [2]

    # Control D: unflipped Borba 10h study_model row must fail orientation check
    bad_borba = tmp_path / "bad_borba"
    shutil.copytree(rebuilt, bad_borba)
    m = json.loads((bad_borba / "manifest.json").read_text(encoding="utf-8"))
    bpart = "observations/dataset=borba_10h/part.parquet"
    btbl = pq.ParquetFile(bad_borba / bpart).read()
    brows = btbl.to_pylist()
    brows[0]["sign_flipped"] = False
    m["files"][bpart] = release_table(bad_borba, bpart, brows, schema=btbl.schema)
    (bad_borba / "manifest.json").write_text(json.dumps(m), encoding="utf-8")
    res = audit(parent, bad_borba, source, expect_archive_counts=True)
    assert not res["passed"]
    assert not res["checks"]["rebuilt_borba_orientation_matches_policy"]
    assert res["borba_orientation"]["borba_10h"]["mismatched_rows"] == 1

    # Control E: tampered manifest policy sha256 fails policy_metadata_matches
    bad_pol = tmp_path / "bad_pol"
    shutil.copytree(rebuilt, bad_pol)
    m = json.loads((bad_pol / "manifest.json").read_text(encoding="utf-8"))
    m["science_policy_sha256"] = "0" * 64
    (bad_pol / "manifest.json").write_text(json.dumps(m), encoding="utf-8")
    res = audit(parent, bad_pol, source, expect_archive_counts=True)
    assert not res["passed"]
    assert not res["checks"]["policy_metadata_matches"]

    # Control F: identical parent/rebuilt directory and tampered source crosswalk must raise ValueError
    with pytest.raises(ValueError, match="distinct parent"):
        audit(parent, parent, source)
    (source / "scripts/cache/B73v3_to_B73v4.tsv").write_text("changed")
    with pytest.raises(ValueError, match="Source checksum"):
        audit(parent, rebuilt, source)


def test_logical_comparison_follows_symlinks_and_checks_manifest_policy(tmp_path):
    from replay_retained_science import compare_release_logical

    parent, _, _ = make_phase5(tmp_path)
    pair = tmp_path / "pair"
    shutil.copytree(parent, pair)
    for path in (parent, pair):
        orig = path / "observations"
        outside = tmp_path / f"{path.name}-observations"
        orig.rename(outside)
        orig.symlink_to(outside, target_is_directory=True)
    assert compare_release_logical(parent, pair)["parquet_tables_checked"] == 11
    manifest = json.loads((pair / "manifest.json").read_text())
    manifest.update(default_datasets=["denton"], evidence_policy="other", selection_revision=None)
    (pair / "manifest.json").write_text(json.dumps(manifest))
    with pytest.raises(ValueError, match="default_datasets.*evidence_policy.*selection_revision"):
        compare_release_logical(parent, pair)
    manifest = json.loads((parent / "manifest.json").read_text())
    manifest["extension_contributor_rule"] = None
    (pair / "manifest.json").write_text(json.dumps(manifest))
    with pytest.raises(ValueError, match="extension_contributor_rule"):
        compare_release_logical(parent, pair)
    del manifest["extension_contributor_rule"]
    manifest["software_versions"] = {"pyarrow": "other-writer"}
    (pair / "manifest.json").write_text(json.dumps(manifest))
    assert compare_release_logical(parent, pair)["links_checked"] == 1
    part = "observations/dataset=tausta_p9cm/part.parquet"
    (pair / part).unlink()
    with pytest.raises(ValueError, match="inventory differs from its manifest"):
        compare_release_logical(parent, pair)


def test_alias_delta_and_served_contributors(tmp_path):
    from capture_scientific_baseline import capture_baseline
    from compare_release_evidence import compare

    fixture = create_source_fixture(tmp_path / "source")
    before, after = tmp_path / "before", tmp_path / "after"
    build(fixture["source"], before, staging=True, expected_bez_sha256=fixture["bez_sha256"])
    baseline = capture_baseline(before)
    resolved = [s for s in baseline["sentinels"].values() if s["status"] == "resolved" and s["point_count"]]
    assert resolved
    for sentinel in resolved:
        assert sentinel["resolved_gene_ids"]
        points = [p for rows in sentinel["contributors_by_species"].values() for p in rows]
        assert sorted(p["observation_id"] for p in points) == sentinel["december_summary"]["observation_ids"]
        assert sorted({p["dataset_id"] for p in points}) == sentinel["december_summary"]["datasets"]
    shutil.copytree(before, after)
    old = pq.ParquetFile(after / "aliases.parquet").read().to_pylist()
    new_alias = dict(old[0], alias="duplicate-only-in-rebuild")
    manifest = json.loads((after / "manifest.json").read_text())
    manifest["files"]["aliases.parquet"] = release_table(after, "aliases.parquet", [*old, new_alias, new_alias])
    (after / "manifest.json").write_text(json.dumps(manifest))
    report = compare(before, after, tmp_path / "out", ["Zm00001d046170"])
    assert report["aliases_by_change_and_method"]["added"] == {new_alias["method"]: 2}
    assert not report["aliases_by_change_and_method"]["removed"]
    for row in report["queries"]:
        assert row["changed"] is False
        assert row["before"]["seed_genes"] == ["Zm00001d046170"]
        assert row["before"]["contributors"]
