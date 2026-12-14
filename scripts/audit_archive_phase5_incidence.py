"""Read-only incidence audit of Phase 5 Tausta, Borba, Friso, AF/AY/EF link methods, and manifest fields across retained releases."""

from __future__ import annotations

import argparse
from collections import Counter, defaultdict
import hashlib
import json
import re
from pathlib import Path

import pyarrow.parquet as pq

from wimp.source_crosswalk import accession_target, maize_accessions

ROOT = Path(__file__).resolve().parents[1]
AF_AY_EF_RE = re.compile(r"^(?:AF|AY|EF)\d+\.\d+_FG\d+$")
MATERIALIZE_DATASETS = frozenset({"borba_10h", "borba_6h", "denton", "tausta_p9cm", "tausta_m1cm", "tausta_p4cm"})


def sha256_file(path: Path) -> str:
    with path.open("rb") as handle:
        return hashlib.file_digest(handle, "sha256").hexdigest()


def _is_tausta_section14_candidate(row: dict) -> bool:
    """Identify Tausta Section 14 unresolved rows from source_json (or columns) regardless of inclusion/exclusion state."""
    raw_json = row.get("source_json")
    if raw_json:
        try:
            src = json.loads(raw_json)
        except (TypeError, ValueError):
            src = {}
        m_raw = src.get("M_mean")
        b_raw = src.get("BS_mean")
        eff_raw = src.get("log2_BS_M")
        fdr_raw = src.get("FDR")
        m_missing = m_raw in (None, "", "NA")
        b_missing = b_raw in (None, "", "NA")
        try:
            eff_zero = eff_raw not in (None, "", "NA") and float(eff_raw) == 0.0
            fdr_one = fdr_raw not in (None, "", "NA") and float(fdr_raw) == 1.0
        except (TypeError, ValueError):
            eff_zero = False
            fdr_one = False
        if m_missing and b_missing and eff_zero and fdr_one:
            return True
    return row.get("m") is None and row.get("bs") is None and row.get("q") == 1 and row.get("effect") in (0, 0.0, None)


def _discover_releases(search_roots: list[tuple[str, Path]], extra_releases: list[Path] | None = None) -> list[tuple[str, Path]]:
    seen_real: set[Path] = set()
    found: list[tuple[str, Path]] = []
    skip_names = {"synthetic", "synthetic-fixture", "synthetic-release", "ci-fixture", "first-rebuild"}
    for label, base in search_roots:
        if not base.is_dir():
            continue
        candidates: list[Path] = []
        if (base / "manifest.json").is_file():
            candidates.append(base)
        for child in sorted(base.iterdir()):
            if not child.is_dir() or child.name in skip_names or child.name.startswith("tamper-"):
                continue
            if (child / "manifest.json").is_file():
                candidates.append(child)
        for cand in candidates:
            try:
                real = cand.resolve(strict=True)
            except OSError:
                continue
            if real in seen_real:
                continue
            seen_real.add(real)
            found.append((label, real))
    for path in extra_releases or []:
        if (path / "manifest.json").is_file():
            real = path.resolve(strict=True)
            if real not in seen_real:
                seen_real.add(real)
                found.append(("explicit", real))
    # Prefer complete release directories (containing observations/ and links.parquet) over manifest-only registry stubs.
    def _sort_key(item: tuple[str, Path]) -> tuple[str, int, str]:
        label, real = item
        is_complete = int((real / "observations").is_dir() and (real / "links.parquet").is_file())
        return (real.name, -is_complete, label)

    deduped: list[tuple[str, Path]] = []
    seen_identity: set[tuple[str, str]] = set()
    for label, real in sorted(found, key=_sort_key):
        m_path = real / "manifest.json"
        rid = json.loads(m_path.read_text(encoding="utf-8")).get("release_id", real.name)
        m_sha = sha256_file(m_path)
        key = (rid, m_sha)
        if key in seen_identity:
            continue
        seen_identity.add(key)
        deduped.append((label, real))
    return deduped


def _load_crosswalks(handoff: Path | None) -> tuple[dict | None, dict[str, set[str]] | None]:
    if handoff is None:
        return None, None
    cache = handoff / "scripts/cache"
    fwd = cache / "B73v3_to_B73v4.tsv"
    rev = cache / "B73v4_to_B73v3.tsv"
    if not (fwd.is_file() and rev.is_file()):
        return None, None
    mappings = maize_accessions(cache)
    single = sum(1 for targets in mappings.values() if len(targets) == 1)
    multi = sum(1 for targets in mappings.values() if len(targets) > 1)
    meta = {
        "B73v3_to_B73v4.tsv_sha256": sha256_file(fwd),
        "B73v4_to_B73v3.tsv_sha256": sha256_file(rev),
        "total_af_ay_ef_keys": len(mappings),
        "unique_1to1_keys": single,
        "ambiguous_multi_keys": multi,
    }
    return meta, mappings


def audit_release(release: Path, location_group: str, mappings: dict[str, set[str]] | None) -> dict:
    manifest_path = release / "manifest.json"
    manifest = json.loads(manifest_path.read_text(encoding="utf-8"))
    manifest_sha = sha256_file(manifest_path)

    # Datasets table check (default_selected parity with manifest["default_datasets"]).
    ds_defaults: list[str] | None = None
    all_ds_ids: list[str] = []
    datasets_path = release / "datasets.parquet"
    if datasets_path.is_file():
        ds_table = pq.ParquetFile(datasets_path).read()
        ds_rows = ds_table.to_pylist()
        all_ds_ids = sorted(str(r["dataset_id"]) for r in ds_rows)
        if "default_selected" in ds_table.column_names:
            ds_defaults = sorted(str(r["dataset_id"]) for r in ds_rows if r.get("default_selected"))

    public_datasets = set(manifest.get("public_datasets", []))
    retired_datasets = set(manifest.get("retired_datasets", []))

    # Genes table (maize gene set for accession_target validation).
    maize_genes: set[str] = set()
    genes_path = release / "genes.parquet"
    if genes_path.is_file():
        for row in pq.ParquetFile(genes_path).read(columns=["gene_id", "species"]).to_pylist():
            if row["species"] == "Zm":
                maize_genes.add(row["gene_id"])

    # Links table: global method counts + per-observation link lists.
    link_method_counts: Counter[str] = Counter()
    obs_links: dict[str, list[tuple[str, str]]] = defaultdict(list)
    links_path = release / "links.parquet"
    if links_path.is_file():
        for row in pq.ParquetFile(links_path).read().to_pylist():
            method = str(row["method"])
            link_method_counts[method] += 1
            obs_links[row["observation_id"]].append((row["gene_id"], method))

    # Aliases table: Friso numeric alias audit + lookup sets for AF/AY/EF parity.
    alias_sf_pairs: set[tuple[str, str]] = set()
    alias_nsf_pairs: set[tuple[str, str]] = set()
    friso_alias_counts: Counter[str] = Counter()
    aliases_path = release / "aliases.parquet"
    if aliases_path.is_file():
        for row in pq.ParquetFile(aliases_path).read().to_pylist():
            method = row["method"]
            alias = str(row["alias"])
            gid = row["gene_id"]
            if method == "source_feature":
                alias_sf_pairs.add((alias, gid))
                if re.fullmatch(r"[0-9]+\.0", alias):
                    friso_alias_counts["bare_dot_zero_source_feature"] += 1
            elif method == "namespaced_source_feature":
                alias_nsf_pairs.add((alias, gid))
                if re.fullmatch(r"friso:[0-9]+\.0", alias):
                    friso_alias_counts["friso_dot_zero_namespaced"] += 1
                elif re.fullmatch(r"friso:[0-9]+", alias):
                    friso_alias_counts["friso_int_namespaced"] += 1

    # Scan observations partitions.
    obs_root = release / "observations"
    tausta_s14_states: Counter[str] = Counter()
    tausta_s14_linked = 0
    tausta_s14_total = 0
    tausta_partition_present = False
    borba_states: dict[str, Counter[str]] = defaultdict(Counter)
    denton_sig: Counter[str] = Counter()
    friso_obs_counts: Counter[str] = Counter()

    af_by_dataset: dict[str, dict] = {}
    af_totals = {
        "all_datasets": Counter(),
        "public_datasets": Counter(),
        "materialize_six_datasets": Counter(),
        "other_datasets": Counter(),
    }
    af_unique_features = {
        "all_datasets": set(),
        "public_datasets": set(),
        "materialize_six_datasets": set(),
        "other_datasets": set(),
        "crosswalk_exact_unique_accessions_in_public": set(),
        "crosswalk_exact_unique_accessions_in_six": set(),
        "crosswalk_exact_unique_accessions_in_other": set(),
    }

    if obs_root.is_dir():
        for part_dir in sorted(obs_root.iterdir()):
            if not part_dir.is_dir():
                continue
            ds = part_dir.name.removeprefix("dataset=")
            rows: list[dict] = []
            for pq_file in sorted(part_dir.glob("*.parquet")):
                rows.extend(pq.ParquetFile(pq_file).read().to_pylist())

            if ds == "tausta_p9cm":
                tausta_partition_present = True
                for row in rows:
                    if _is_tausta_section14_candidate(row):
                        tausta_s14_total += 1
                        key = f"effect={row.get('effect')}|status={row.get('status')}|summary_eligible={row.get('summary_eligible')}"
                        tausta_s14_states[key] += 1
                        if row["observation_id"] in obs_links:
                            tausta_s14_linked += 1
            elif ds in ("borba_10h", "borba_6h"):
                for row in rows:
                    key = f"origin={row.get('effect_origin')}|flipped={row.get('sign_flipped')}|sig={row.get('significance')}"
                    borba_states[ds][key] += 1
            elif ds == "denton":
                for row in rows:
                    denton_sig[str(row.get("significance"))] += 1
            elif ds == "friso":
                for row in rows:
                    fid = str(row["feature_id"])
                    if re.fullmatch(r"[0-9]+\.0", fid):
                        friso_obs_counts["dot_zero"] += 1
                    elif re.fullmatch(r"[0-9]+", fid):
                        friso_obs_counts["integer"] += 1
                    else:
                        friso_obs_counts["other"] += 1

            # AF/AY/EF audit for this partition.
            ds_af_counter: Counter[str] = Counter()
            ds_af_link_methods: Counter[str] = Counter()
            ds_af_exact_link_methods: Counter[str] = Counter()
            in_six = ds in MATERIALIZE_DATASETS
            is_public_ds = ds in public_datasets if public_datasets else False
            bucket = "materialize_six_datasets" if in_six else "other_datasets"

            for row in rows:
                fid = str(row["feature_id"])
                if row.get("species") != "Zm" or not AF_AY_EF_RE.fullmatch(fid):
                    continue
                oid = row["observation_id"]
                links_here = obs_links.get(oid, [])
                ds_af_counter["total"] += 1
                af_totals["all_datasets"]["total"] += 1
                af_totals[bucket]["total"] += 1
                af_unique_features["all_datasets"].add(fid)
                af_unique_features[bucket].add(fid)
                if is_public_ds:
                    af_totals["public_datasets"]["total"] += 1
                    af_unique_features["public_datasets"].add(fid)

                if links_here:
                    ds_af_counter["linked"] += 1
                    af_totals["all_datasets"]["linked"] += 1
                    af_totals[bucket]["linked"] += 1
                    if is_public_ds:
                        af_totals["public_datasets"]["linked"] += 1
                    for gid, method in links_here:
                        ds_af_link_methods[method] += 1
                        af_totals["all_datasets"][f"link_method:{method}"] += 1
                        af_totals[bucket][f"link_method:{method}"] += 1
                        if is_public_ds:
                            af_totals["public_datasets"][f"link_method:{method}"] += 1
                        if (fid, gid) in alias_sf_pairs:
                            ds_af_counter["linked_with_source_feature_alias"] += 1
                        if (f"{ds}:{fid}", gid) in alias_nsf_pairs:
                            ds_af_counter["linked_with_namespaced_alias"] += 1
                else:
                    ds_af_counter["unlinked"] += 1
                    af_totals["all_datasets"]["unlinked"] += 1
                    af_totals[bucket]["unlinked"] += 1
                    if is_public_ds:
                        af_totals["public_datasets"]["unlinked"] += 1

                if mappings is not None:
                    exact = accession_target(fid, "Zm", mappings, maize_genes)
                    raw_targets = mappings.get(fid, set())
                    if exact is not None:
                        ds_af_counter["crosswalk_exact_1to1"] += 1
                        af_totals["all_datasets"]["crosswalk_exact_1to1"] += 1
                        af_totals[bucket]["crosswalk_exact_1to1"] += 1
                        if is_public_ds:
                            af_totals["public_datasets"]["crosswalk_exact_1to1"] += 1
                            af_unique_features["crosswalk_exact_unique_accessions_in_public"].add(fid)
                        if in_six:
                            af_unique_features["crosswalk_exact_unique_accessions_in_six"].add(fid)
                        else:
                            af_unique_features["crosswalk_exact_unique_accessions_in_other"].add(fid)
                        if links_here:
                            ds_af_counter["crosswalk_exact_linked"] += 1
                            af_totals["all_datasets"]["crosswalk_exact_linked"] += 1
                            af_totals[bucket]["crosswalk_exact_linked"] += 1
                            if is_public_ds:
                                af_totals["public_datasets"]["crosswalk_exact_linked"] += 1
                            for _, method in links_here:
                                ds_af_exact_link_methods[method] += 1
                        else:
                            ds_af_counter["crosswalk_exact_unlinked"] += 1
                            af_totals["all_datasets"]["crosswalk_exact_unlinked"] += 1
                            af_totals[bucket]["crosswalk_exact_unlinked"] += 1
                            if is_public_ds:
                                af_totals["public_datasets"]["crosswalk_exact_unlinked"] += 1
                    elif len(raw_targets) > 1:
                        ds_af_counter["crosswalk_ambiguous_multi"] += 1
                        af_totals["all_datasets"]["crosswalk_ambiguous_multi"] += 1
                        af_totals[bucket]["crosswalk_ambiguous_multi"] += 1
                        if is_public_ds:
                            af_totals["public_datasets"]["crosswalk_ambiguous_multi"] += 1
                    elif len(raw_targets) == 1:
                        ds_af_counter["crosswalk_target_not_in_genes"] += 1
                        af_totals["all_datasets"]["crosswalk_target_not_in_genes"] += 1
                        af_totals[bucket]["crosswalk_target_not_in_genes"] += 1
                        if is_public_ds:
                            af_totals["public_datasets"]["crosswalk_target_not_in_genes"] += 1
                    else:
                        ds_af_counter["crosswalk_unmapped"] += 1
                        af_totals["all_datasets"]["crosswalk_unmapped"] += 1
                        af_totals[bucket]["crosswalk_unmapped"] += 1
                        if is_public_ds:
                            af_totals["public_datasets"]["crosswalk_unmapped"] += 1

            if ds_af_counter["total"] > 0:
                af_by_dataset[ds] = {
                    "in_materialize_six": in_six,
                    "public_in_manifest": ds in public_datasets if public_datasets else None,
                    "retired_in_manifest": ds in retired_datasets if retired_datasets else None,
                    "counts": dict(sorted(ds_af_counter.items())),
                    "link_methods": dict(sorted(ds_af_link_methods.items())),
                    "crosswalk_exact_link_methods": dict(sorted(ds_af_exact_link_methods.items())),
                }

    manifest_defaults = sorted(manifest["default_datasets"]) if isinstance(manifest.get("default_datasets"), list) else None
    return {
        "release_id": manifest.get("release_id", release.name),
        "directory_name": release.name,
        "location_group": location_group,
        "manifest_sha256": manifest_sha,
        "has_annotations_sqlite": (release / "annotations.sqlite").is_file(),
        "has_plot_labels_pack": (release / "plot-labels.pack").is_file(),
        "manifest_contract": {
            "parent_release": manifest.get("parent_release"),
            "parent_manifest_sha256": manifest.get("parent_manifest_sha256"),
            "staging": manifest.get("staging"),
            "annotation_index": manifest.get("annotation_index"),
            "evidence_policy": manifest.get("evidence_policy"),
            "selection_revision": manifest.get("selection_revision"),
            "tausta_section14_unresolved": manifest.get("tausta_section14_unresolved"),
            "science_policy_id": manifest.get("science_policy_id"),
            "science_policy_sha256": manifest.get("science_policy_sha256"),
            "effect_orientation": manifest.get("effect_orientation"),
            "dataset_count": manifest.get("dataset_count"),
            "observation_count": manifest.get("observation_count"),
            "public_datasets_count": len(public_datasets) if "public_datasets" in manifest else None,
            "default_datasets": manifest_defaults,
            "datasets_parquet_default_selected": ds_defaults,
            "default_datasets_matches_parquet": (
                manifest_defaults == ds_defaults if (manifest_defaults is not None and ds_defaults is not None) else None
            ),
            "retired_datasets": sorted(retired_datasets) if "retired_datasets" in manifest else None,
            "all_datasets_parquet_count": len(all_ds_ids),
            "software_versions": manifest.get("software_versions"),
        },
        "links_method_counts": dict(sorted(link_method_counts.items())),
        "tausta_section14": {
            "partition_present": tausta_partition_present,
            "candidate_rows": tausta_s14_total,
            "linked_candidate_rows": tausta_s14_linked,
            "states": dict(sorted(tausta_s14_states.items())),
        },
        "borba_states": {ds: dict(sorted(c.items())) for ds, c in sorted(borba_states.items())},
        "denton_significance": dict(sorted(denton_sig.items())),
        "friso_numeric": {
            "observations": dict(sorted(friso_obs_counts.items())),
            "aliases": dict(sorted(friso_alias_counts.items())),
        },
        "af_ay_ef_incidence": {
            "totals": {k: dict(sorted(v.items())) for k, v in af_totals.items()},
            "unique_accessions": {k: len(v) for k, v in af_unique_features.items()},
            "by_dataset": af_by_dataset,
        },
    }


def main(argv: list[str] | None = None) -> int:
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument(
        "--archive-root",
        type=Path,
        default=Path.home() / "wimp-data",
        help="Host scientific archive root (containing science/releases, previews, science/handoff)",
    )
    parser.add_argument(
        "--handoff",
        type=Path,
        default=None,
        help="Explicit source handoff directory containing scripts/cache/B73v3_to_B73v4.tsv",
    )
    parser.add_argument(
        "--release",
        action="append",
        type=Path,
        default=[],
        help="Additional explicit release directory to audit (may be repeated)",
    )
    parser.add_argument(
        "--output",
        type=Path,
        default=ROOT / "docs/evidence/archive-phase5-incidence.json",
        help="Output JSON report path",
    )
    args = parser.parse_args(argv)

    archive_root = args.archive_root
    handoff = args.handoff
    if handoff is None:
        for cand in (
            archive_root / "science/handoff",
            archive_root / "handoff",
            ROOT / "handoff",
        ):
            if (cand / "scripts/cache/B73v3_to_B73v4.tsv").is_file():
                handoff = cand
                break

    crosswalk_meta, mappings = _load_crosswalks(handoff)
    search_roots = [
        ("archive_releases", archive_root / "science/releases"),
        ("archive_homology_candidate", archive_root / "science/homology/deed24c3046dd8c8/candidate"),
        ("archive_registry_releases", archive_root / "science/registry/data/releases"),
        ("archive_maintenance_sprint1", archive_root / "maintenance/sprint1-d73af13"),
        ("archive_maintenance_post_sprint1", archive_root / "maintenance/post-sprint1-ffKkLK"),
        ("workspace_releases", ROOT / "releases"),
    ]
    discovered = _discover_releases(search_roots, args.release)
    releases_report = [audit_release(path, group, mappings) for group, path in discovered]

    payload = {
        "schema_version": 1,
        "purpose": "Step 1 read-only incidence audit of Tausta Section 14, Borba/Denton/Friso, AF/AY/EF link methods, and manifest policy fields across retained releases.",
        "crosswalk_inputs_verified": crosswalk_meta is not None,
        "crosswalk_inputs": crosswalk_meta,
        "release_count": len(releases_report),
        "releases": releases_report,
    }
    args.output.parent.mkdir(parents=True, exist_ok=True)
    args.output.write_text(json.dumps(payload, indent=2) + "\n", encoding="utf-8")
    print(f"Audited {len(releases_report)} unique release(s) (crosswalks_verified={crosswalk_meta is not None}) -> {args.output}")
    for item in releases_report:
        t14 = item["tausta_section14"]
        af_six = item["af_ay_ef_incidence"]["totals"]["materialize_six_datasets"]
        af_other = item["af_ay_ef_incidence"]["totals"]["other_datasets"]
        print(
            f"  - {item['release_id']} [{item['location_group']}] sha={item['manifest_sha256'][:12]} "
            f"tausta_s14={t14['states']} "
            f"links_methods={item['links_method_counts']} "
            f"af_six_linked={af_six.get('linked', 0)}/{af_six.get('total', 0)} "
            f"af_other_linked={af_other.get('linked', 0)}/{af_other.get('total', 0)} "
            f"ev_policy={item['manifest_contract']['evidence_policy']!r}"
        )
    return 0


if __name__ == "__main__":
    raise SystemExit(main())
