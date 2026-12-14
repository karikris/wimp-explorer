import json
from pathlib import Path

import pyarrow as pa
import pyarrow.parquet as pq
import pytest

from wimp.relationships import ten_plant_contract
from wimp.adapters import DATASETS, adapt
from wimp.release_inventory import digest, finalize
from wimp.source_crosswalk import accession_target, maize_accessions


def observation(ds, **data):
    return adapt(next(r for r in DATASETS if r["dataset_id"] == ds), data, 2)


@pytest.mark.parametrize(
    ("count", "expected"),
    [
        (None, "unavailable"),
        ("", "unavailable"),
        ("unknown", "unavailable"),
        (1.5, "unavailable"),
        (-1, "unavailable"),
        (6, "unavailable"),
        (0, "not_significant"),
        (2, "not_significant"),
        ("3", "significant"),
        (5, "significant"),
    ],
)
def test_denton_slice_count(count, expected):
    assert observation("denton", n_sig=count)["significance"] == expected


@pytest.mark.parametrize(
    ("q", "expected"), [(0.009, "significant"), (0.01, "not_significant"), (0.011, "not_significant")]
)
def test_borba_sign_and_threshold(q, expected):
    row = observation("borba_10h", padj=q, log2_BS_M_deseq2=-1.5)
    assert (row["effect"], row["significance"], row["sign_flipped"]) == (-1.5, expected, True)


def test_absent_borba_model_uses_tpm_ratio():
    row = observation("borba_10h", M_mean=2, BS_mean=8)
    assert (row["effect"], row["significance"], row["sign_flipped"]) == (2, "not_significant", False)


def test_crosswalk_is_exact_species_specific_and_preserves_ambiguity(tmp_path):
    (tmp_path / "B73v3_to_B73v4.tsv").write_text("AF1.2_FG001\tA\nEF1.2_FG002\tB\n")
    (tmp_path / "B73v4_to_B73v3.tsv").write_text("C\tEF1.2_FG002\n")
    mappings = maize_accessions(tmp_path)
    assert accession_target("AF1.2_FG001", "Zm", mappings, {"A"}) == "A"
    assert accession_target("AF1.2_FG001", "Sv", mappings, {"A"}) is None
    assert accession_target("AF1.2_FG0012", "Zm", mappings, {"A"}) is None
    assert accession_target("EF1.2_FG002", "Zm", mappings, {"B"}) is None


def test_child_inventory_rejects_inherited_digest(tmp_path, monkeypatch):
    monkeypatch.syspath_prepend(str(Path(__file__).resolve().parents[1] / "scripts"))
    from verify_child_inventory import verify

    parent, child = tmp_path / "parent", tmp_path / "child"
    parent.mkdir()
    child.mkdir()
    (parent / "data").mkdir()
    (parent / "data" / "observation").write_bytes(b"linked")
    (child / "data").symlink_to(parent / "data", target_is_directory=True)
    (child / "genes.parquet").write_bytes(b"candidate")
    files = finalize(child)
    (child / "manifest.json").write_text(json.dumps({"files": files}))
    assert verify(child) == 2
    assert pq.read_table(child / "release_inventory.parquet").num_rows == 2
    inventory = child / "release_inventory.parquet"
    rows = pq.read_table(inventory).to_pylist()
    rows[0]["sha256"] = "0" * 64
    pq.write_table(pa.Table.from_pylist(rows), inventory)
    files[inventory.name] = digest(inventory)
    (child / "manifest.json").write_text(json.dumps({"files": files}))
    with pytest.raises(ValueError, match="inventory digest"):
        verify(child)
    (child / "genes.parquet").write_bytes(b"stale")
    with pytest.raises(ValueError, match="manifest digest"):
        verify(child)


@pytest.mark.parametrize(("m", "bs", "coef", "q", "expected", "status"), [
    ("NA", "NA", 0, 1, None, "unavailable"),
    (2, 2, 0, 1, 0, "observed"),
    (None, 2, 0, 1, 0, "observed"),
    (0, 0, 0, 1, None, "zero_both"),
    (None, None, 1.5, 0.03, 1.5, "observed"),
])
def test_section14_unresolved_fit(m, bs, coef, q, expected, status):
    row = observation("tausta_p9cm", M_mean=m, BS_mean=bs, log2_BS_M=coef, FDR=q)
    assert (row["effect"], row["q"], row["status"], row["summary_eligible"]) == (expected, q, status, expected is not None)
    assert json.loads(row["source_json"])["log2_BS_M"] == coef


def _create_all_maize_source_fixture(tmp_path: Path) -> dict:
    """Extend the source fixture with exact & ambiguous AF/AY/EF accessions across all nine maize RNA datasets."""
    from _source_fixture import create_source_fixture, write_biff5_xls

    fixture = create_source_fixture(
        tmp_path / "source",
        extra_genes={"Zm": [["8.0", "1", "Non-Friso study locus literally named 8.0"]]},
        extra_denton_rows=[
            {"id": "8.0", "M_mean": 40, "BS_mean": 10, "M_se": 1, "BS_se": 1, "n_sig": 4, "min_fdr": 0.001},
            {"id": "AF000001.1_FG001", "M_mean": 30, "BS_mean": 120, "M_se": 1, "BS_se": 2, "n_sig": 4, "min_fdr": 0.001},
            {"id": "EF000002.1_FG001", "M_mean": 10, "BS_mean": 20, "M_se": 1, "BS_se": 1, "n_sig": 1, "min_fdr": 0.5},
        ],
        extra_li_rows=[
            {"id": "AF000001.1_FG001", "M_mean": 25, "BS_mean": 100, "acc": "SHARED_ONE;ARCH_ONLY_LI"},
            {"id": "EF000002.1_FG001", "M_mean": 12, "BS_mean": 24, "acc": ""},
        ],
    )
    source = fixture["source"]
    cache = source / "scripts/cache"

    # Add ambiguous EF accession mapping to two maize loci (must never link).
    (cache / "B73v3_to_B73v4.tsv").write_text(
        (cache / "B73v3_to_B73v4.tsv").read_text(encoding="utf-8") + "EF000002.1_FG001\tZm00001d031850\n",
        encoding="utf-8",
    )
    (cache / "B73v4_to_B73v3.tsv").write_text(
        (cache / "B73v4_to_B73v3.tsv").read_text(encoding="utf-8") + "Zm00001d046170\tEF000002.1_FG001\n",
        encoding="utf-8",
    )

    # Add AF accession rows across the remaining 7 maize RNA datasets + non-model Borba means row + shared Calace acc.
    (cache / "borba_10h.csv").write_text(
        (cache / "borba_10h.csv").read_text(encoding="utf-8")
        + "AF000001.1_FG001,20,80,,\n",
        encoding="utf-8",
    )
    (cache / "borba_6h.csv").write_text(
        (cache / "borba_6h.csv").read_text(encoding="utf-8")
        + "AF000001.1_FG001,18,72,,\n",
        encoding="utf-8",
    )
    (cache / "tausta_m1cm.csv").write_text(
        (cache / "tausta_m1cm.csv").read_text(encoding="utf-8")
        + "AF000001.1_FG001,15,60,2.0,0.01\n",
        encoding="utf-8",
    )
    (cache / "tausta_p4cm.csv").write_text(
        (cache / "tausta_p4cm.csv").read_text(encoding="utf-8")
        + "AF000001.1_FG001,16,64,2.0,0.01\n",
        encoding="utf-8",
    )
    (cache / "chang_denton.csv").write_text(
        (cache / "chang_denton.csv").read_text(encoding="utf-8")
        + "AF000001.1_FG001,14,56,2.0,0.01\n",
        encoding="utf-8",
    )
    (cache / "chang_john.csv").write_text(
        (cache / "chang_john.csv").read_text(encoding="utf-8")
        + "AF000001.1_FG001,12,48,2.0,0.01\n",
        encoding="utf-8",
    )
    (cache / "calace.csv").write_text(
        (cache / "calace.csv").read_text(encoding="utf-8")
        + "Sevir.1G068400,SHARED_ONE,0.02,0.03,-1.2,10.0,4.0\n",
        encoding="utf-8",
    )
    write_biff5_xls(
        source / "Denton 2017.xls",
        "Tausta_2014",
        [
            ["Gene", "M.Section_14_tpm", "BS.Section_14_tpm", "BS.vs.M.Section14_logFC", "BS.vs.M.Section14_FDR"],
            ["Zm00001d046170", 100.0, 25.0, -2.0, 0.001],
            ["Zm00001d000001", "", "", 0.0, 1.0],
            ["AF000001.1_FG001", 20.0, 80.0, 2.0, 0.005],
        ],
    )
    return fixture


def _materialize_child(parent: Path, dest: Path, source: Path, *, policy) -> dict:
    from wimp.reconcile_observations import materialize

    dest.mkdir(parents=True)
    rebuilt_names = {"observations", "links.parquet", "aliases.parquet", "manifest.json", "release_inventory.parquet"}
    for entry in parent.iterdir():
        if entry.name not in rebuilt_names:
            (dest / entry.name).symlink_to(entry.resolve(), target_is_directory=entry.is_dir())
    manifest = json.loads((parent / "manifest.json").read_text(encoding="utf-8"))
    manifest.update(
        release_id=dest.name,
        parent_release=manifest["release_id"],
        parent_manifest_sha256=digest(parent / "manifest.json"),
    )
    materialize(parent, dest, source, manifest, policy=policy)
    manifest["files"] = finalize(dest)
    (dest / "manifest.json").write_text(json.dumps(manifest, indent=2) + "\n", encoding="utf-8")
    return manifest


def test_fresh_build_and_materialize_converge_identically_on_all_maize(tmp_path: Path, monkeypatch):
    """Both fresh build() and child materialize() converge on AF/AY/EF links, Tausta, Borba, Friso, aliases, and preserve 10-plant homology."""
    monkeypatch.syspath_prepend(str(Path(__file__).resolve().parents[1] / "scripts"))
    from audit_phase5_replay import audit
    from replay_retained_science import compare_parquet_logical
    from wimp.build import build, validate
    from wimp.source_crosswalk import ALL_MAIZE_CROSSWALK_DATASETS

    fixture = _create_all_maize_source_fixture(tmp_path)
    source, bez_sha = fixture["source"], fixture["bez_sha256"]

    # 1. Build a historical parent (december-2026-12-02) and attach pinned 10-plant homology artifacts.
    parent = tmp_path / "parent-dec2"
    build(source, parent, staging=True, expected_bez_sha256=bez_sha, policy="december-2026-12-02")
    pq.write_table(
        pa.Table.from_pylist([{"group_id": "deed24c3046dd8c8:OG0000001", "payload": b"ten-plant-group"}]),
        parent / "evolution_groups.parquet",
    )
    pq.write_table(
        pa.Table.from_pylist([{"gene_id": "Zm00001d046170", "group_id": "deed24c3046dd8c8:OG0000001"}]),
        parent / "evolution_members.parquet",
    )
    parent_manifest = json.loads((parent / "manifest.json").read_text(encoding="utf-8"))
    parent_manifest["orthology_run"] = "deed24c3046dd8c8"
    parent_manifest["relationship_contract"] = ten_plant_contract()
    parent_manifest["files"] = finalize(parent)
    (parent / "manifest.json").write_text(json.dumps(parent_manifest, indent=2) + "\n", encoding="utf-8")
    parent_groups_sha = digest(parent / "evolution_groups.parquet")
    parent_members_sha = digest(parent / "evolution_members.parquet")

    # 2. Build both paths under publication-2026-12-07 (all_maize).
    fresh = tmp_path / "fresh-pub"
    build(source, fresh, staging=True, expected_bez_sha256=bez_sha, policy="publication-2026-12-07")
    validate(fresh)

    child = tmp_path / "child-pub"
    child_manifest = _materialize_child(parent, child, source, policy="publication-2026-12-07")
    validate(child)

    # 3. Exact convergence on links.parquet, aliases.parquet, all 9 maize RNA partitions, and friso.
    compare_parquet_logical(fresh / "links.parquet", child / "links.parquet")
    compare_parquet_logical(fresh / "aliases.parquet", child / "aliases.parquet")
    for ds in (*ALL_MAIZE_CROSSWALK_DATASETS, "friso"):
        compare_parquet_logical(
            fresh / f"observations/dataset={ds}/part.parquet",
            child / f"observations/dataset={ds}/part.parquet",
        )

    # Verify all 9 all_maize AF/AY/EF observations got method="assembly_crosswalk" and 0 ambiguous EF linked.
    links = pq.ParquetFile(fresh / "links.parquet").read().to_pylist()
    crosswalk_links = [r for r in links if r["method"] == "assembly_crosswalk"]
    assert len(crosswalk_links) == 9
    assert sorted(r["observation_id"].split(":", 1)[0] for r in crosswalk_links) == sorted(ALL_MAIZE_CROSSWALK_DATASETS)
    assert all(r["gene_id"] == "Zm00001d031850" for r in crosswalk_links)

    # Verify 10-plant homology artifacts and contract were preserved untouched in child.
    assert digest(child / "evolution_groups.parquet") == parent_groups_sha
    assert digest(child / "evolution_members.parquet") == parent_members_sha
    assert child_manifest["orthology_run"] == "deed24c3046dd8c8"
    assert child_manifest["relationship_contract"] == ten_plant_contract()

    # Verify Phase 2B 2-way audit passes on parent -> child (9 total: 3 public + 6 archived, 3 recovered over 6-dataset).
    report = audit(parent, child, source, expected_public_additions=3, expected_archived_additions=6, expected_tausta_rows=1)
    assert report["passed"] is True
    assert report["addition_counts"]["archived_recovered_over_six_dataset_scope"] == 3


def test_public_results_identical_under_six_and_nine_dataset_policies(tmp_path: Path):
    """Explicit acceptance test: public links, observations, aliases, and served API results are identical under 6- vs 9-dataset policies."""
    from wimp.build import build, validate
    from wimp.expression_contract import PUBLIC_DATASETS
    from wimp.policies import load_policy, policy_sha256
    from wimp.service import Store
    from wimp.source_crosswalk import SIX_DATASET_CROSSWALK_DATASETS

    fixture = _create_all_maize_source_fixture(tmp_path)
    source, bez_sha = fixture["source"], fixture["bez_sha256"]

    policy_9 = load_policy("publication-2026-12-07")
    policy_6 = dict(
        policy_9,
        policy_id="test-six-dataset-comparison",
        maize_af_ay_ef_crosswalk_scope="six_dataset",
        maize_af_ay_ef_crosswalk_datasets=list(SIX_DATASET_CROSSWALK_DATASETS),
        stamp_manifest=False,
    )
    policy_6["policy_sha256"] = policy_sha256(policy_6)

    # Build both fresh releases and both materialized child releases.
    parent = tmp_path / "parent-dec2"
    build(source, parent, staging=True, expected_bez_sha256=bez_sha, policy="december-2026-12-02")

    pairs = [
        ("fresh", tmp_path / "fresh-6", tmp_path / "fresh-9"),
        ("child", tmp_path / "child-6", tmp_path / "child-9"),
    ]
    build(source, pairs[0][1], staging=True, expected_bez_sha256=bez_sha, policy=policy_6)
    build(source, pairs[0][2], staging=True, expected_bez_sha256=bez_sha, policy=policy_9)
    _materialize_child(parent, pairs[1][1], source, policy=policy_6)
    _materialize_child(parent, pairs[1][2], source, policy=policy_9)

    for label, rel_6, rel_9 in pairs:
        # Validate nine-dataset publication release cleanly (policy_6 is a custom dict so skip registry hash validation on rel_6).
        validate(rel_9)

        links_6 = {(r["observation_id"], r["gene_id"], r["method"]) for r in pq.ParquetFile(rel_6 / "links.parquet").read().to_pylist()}
        links_9 = {(r["observation_id"], r["gene_id"], r["method"]) for r in pq.ParquetFile(rel_9 / "links.parquet").read().to_pylist()}

        pub_links_6 = {row for row in links_6 if row[0].split(":", 1)[0] in PUBLIC_DATASETS}
        pub_links_9 = {row for row in links_9 if row[0].split(":", 1)[0] in PUBLIC_DATASETS}
        assert pub_links_6 == pub_links_9, f"{label}: public links diverged between 6- and 9-dataset policies"

        # The ONLY difference between 9- and 6-dataset links must be archived assembly_crosswalk links in chang_d, chang_j, li.
        assert not (links_6 - links_9), f"{label}: 9-dataset policy unexpectedly dropped links"
        delta = links_9 - links_6
        assert len(delta) == 3, f"{label}: expected 3 extra archived links (chang_d, chang_j, li), got {delta}"
        assert sorted(oid.split(":", 1)[0] for oid, _, _ in delta) == ["chang_d", "chang_j", "li"]
        assert all(method == "assembly_crosswalk" for _, _, method in delta)

        # Public observation partitions must be identical.
        for ds in sorted(PUBLIC_DATASETS):
            p6 = rel_6 / f"observations/dataset={ds}/part.parquet"
            p9 = rel_9 / f"observations/dataset={ds}/part.parquet"
            if p6.is_file() or p9.is_file():
                assert pq.ParquetFile(p6).read().to_pylist() == pq.ParquetFile(p9).read().to_pylist(), f"{label}:{ds} changed"

        # Served Store public views (aliases, resolve, evidence, summaries) must be 100% identical!
        s6 = Store(rel_6, pooled=True)
        s9 = Store(rel_9, pooled=True)
        try:
            assert s6.query("SELECT alias, gene_id, method FROM aliases ORDER BY alias, gene_id, method") == s9.query(
                "SELECT alias, gene_id, method FROM aliases ORDER BY alias, gene_id, method"
            )
            probes = ["Zm00001d031850", "Zm00001d046170", "AF000001.1_FG001", "friso:8", "8.0", "SHARED_ONE", "ARCH_ONLY_LI"]
            assert s6.resolve_many(probes) == s9.resolve_many(probes)
            pub_ds_ids = [d["dataset_id"] for d in s6.datasets]
            ev6 = s6.evidence(["Zm00001d031850", "AF000001.1_FG001", "PEPC1"], ["Zm", "Sb", "Sv"], pub_ds_ids, None)
            ev9 = s9.evidence(["Zm00001d031850", "AF000001.1_FG001", "PEPC1"], ["Zm", "Sb", "Sv"], pub_ds_ids, None)
            assert {k: v for k, v in ev6.items() if k != "release_id"} == {
                k: v for k, v in ev9.items() if k != "release_id"
            }, f"{label}: served public evidence differed between 6- and 9-dataset policies"
        finally:
            s6.close()
            s9.close()

