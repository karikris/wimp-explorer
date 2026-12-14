"""Audit Phase 5 / publication expression changes (parent -> rebuilt) against verified sources and policy."""

from __future__ import annotations

import argparse
from collections import Counter
import json
from pathlib import Path
from typing import Any

import pyarrow.parquet as pq

from reconcile_phase5 import tausta
from wimp.policies import load_policy
from wimp.release_inventory import digest
from wimp.source_crosswalk import (
    ALL_MAIZE_CROSSWALK_DATASETS,
    SIX_DATASET_CROSSWALK_DATASETS,
    accession_target,
    maize_accessions,
)

ALL_MAIZE_DATASETS: tuple[str, ...] = ALL_MAIZE_CROSSWALK_DATASETS
PUBLIC_MAIZE_DATASETS: tuple[str, ...] = ("borba_10h", "denton", "tausta_p9cm")
ARCHIVED_MAIZE_DATASETS: tuple[str, ...] = ("borba_6h", "chang_d", "chang_j", "li", "tausta_m1cm", "tausta_p4cm")
SIX_DATASET_SCOPE: tuple[str, ...] = SIX_DATASET_CROSSWALK_DATASETS
DATASETS: tuple[str, ...] = ALL_MAIZE_DATASETS

ARCHIVE_EXPECTED_COUNTS: dict[str, int] = {
    "public_additions": 39,
    "archived_additions": 68,
    "total_additions": 107,
    "archived_recovered_over_six_dataset_scope": 29,
    "tausta_rows": 23,
}

LINK = ("observation_id", "gene_id", "method")
TAUSTA = ("observation_id", "source_row", "feature_id", "m", "bs", "effect", "q", "status", "summary_eligible")
BORBA = ("observation_id", "effect", "effect_origin", "sign_flipped")


class Archive:
    def __init__(self, root: Path):
        self.root = root
        self.manifest = json.loads((root / "manifest.json").read_text(encoding="utf-8"))
        self.sha = digest(root / "manifest.json")

    def rows(self, names: list[str], columns: tuple[str, ...] | list[str]):
        for name in names:
            path = self.root / name
            if digest(path) != self.manifest["files"][name]:
                raise ValueError(f"Manifest checksum differs for {self.root.name}/{name}")
            table = pq.ParquetFile(path)
            for batch in table.iter_batches(columns=list(columns)):
                yield from batch.to_pylist()

    def partition_names(self, dataset: str) -> list[str]:
        return sorted(
            name
            for name in self.manifest["files"]
            if Path(name).parent.as_posix() in {f"observations/dataset={dataset}", f"observations/{dataset}"}
            and name.endswith(".parquet")
        )

    def has_dataset(self, dataset: str) -> bool:
        return bool(self.partition_names(dataset))

    def observations(self, dataset: str, columns: tuple[str, ...] | list[str]):
        names = self.partition_names(dataset)
        if not names:
            raise ValueError(f"Missing {dataset} partition in {self.root.name}")
        return self.rows(names, columns)

    def links(self) -> Counter[tuple[str, str, str]]:
        return Counter(tuple(row[key] for key in LINK) for row in self.rows(["links.parquet"], LINK))


def ledger(counter: Counter[tuple[str, str, str]]) -> list[dict[str, Any]]:
    return [dict(zip(LINK, key, strict=True), multiplicity=n) for key, n in sorted(counter.items())]


def _expected_source_sha(source_inputs: dict[str, str], rel_name: str) -> str | None:
    if rel_name in source_inputs:
        return source_inputs[rel_name]
    base = Path(rel_name).name
    return source_inputs.get(base)


def _public_datasets_for(rebuilt: Archive, scope_datasets: tuple[str, ...]) -> set[str]:
    if "public_datasets" in rebuilt.manifest and isinstance(rebuilt.manifest["public_datasets"], list):
        return set(rebuilt.manifest["public_datasets"])
    if "retired_datasets" in rebuilt.manifest and isinstance(rebuilt.manifest["retired_datasets"], list):
        return set(scope_datasets) - set(rebuilt.manifest["retired_datasets"])
    return set(PUBLIC_MAIZE_DATASETS)


def source_additions(
    parent: Archive,
    before: Counter[tuple[str, str, str]],
    mappings: dict[str, set[str]],
    *,
    datasets: tuple[str, ...] = ALL_MAIZE_DATASETS,
    method: str = "assembly_crosswalk",
) -> tuple[Counter[tuple[str, str, str]], dict[str, str]]:
    """Compute exact source-backed AF/AY/EF additions and observation->dataset map across datasets."""
    genes = {
        row["gene_id"]
        for row in parent.rows(["genes.parquet"], ["gene_id", "species"])
        if row["species"] == "Zm"
    }
    linked = {oid for oid, _, _ in before}
    expected: Counter[tuple[str, str, str]] = Counter()
    obs_to_dataset: dict[str, str] = {}
    for dataset in datasets:
        for row in parent.observations(dataset, ["observation_id", "feature_id", "species"]):
            oid = row["observation_id"]
            obs_to_dataset[oid] = dataset
            if oid not in linked:
                gene = accession_target(row["feature_id"], row["species"], mappings, genes)
                if gene:
                    expected[oid, gene, method] += 1
    return expected, obs_to_dataset


def _partition_links(
    links: Counter[tuple[str, str, str]],
    obs_to_dataset: dict[str, str],
    public_datasets: set[str],
) -> tuple[Counter[tuple[str, str, str]], Counter[tuple[str, str, str]], Counter[tuple[str, str, str]], dict[str, int]]:
    public_links: Counter[tuple[str, str, str]] = Counter()
    archived_links: Counter[tuple[str, str, str]] = Counter()
    other_links: Counter[tuple[str, str, str]] = Counter()
    by_dataset: Counter[str] = Counter()
    for key, count in links.items():
        oid = key[0]
        ds = obs_to_dataset.get(oid)
        if ds is None:
            other_links[key] += count
        elif ds in public_datasets:
            public_links[key] += count
            by_dataset[ds] += count
        else:
            archived_links[key] += count
            by_dataset[ds] += count
    return public_links, archived_links, other_links, dict(sorted(by_dataset.items()))


def tausta_by_line(archive: Archive, source_rows: dict[int, tuple[Any, Any, Any]]) -> dict[int, dict[str, Any]]:
    chosen: dict[int, dict[str, Any]] = {}
    for row in archive.observations("tausta_p9cm", TAUSTA):
        line = row["source_row"]
        if line in source_rows:
            if line in chosen:
                raise ValueError(f"Duplicate Tausta source row {line} in {archive.root.name}")
            chosen[line] = row
    return chosen


def audit_borba_orientation(rebuilt: Archive, policy: dict[str, Any]) -> dict[str, dict[str, Any]]:
    """Verify Borba DESeq2 sign_flipped orientation matches the governing policy."""
    expect_flipped = policy.get("borba_sign_flipped_flag", "explicit_true") == "explicit_true"
    summary: dict[str, dict[str, Any]] = {}
    for dataset in ("borba_10h", "borba_6h"):
        if not rebuilt.has_dataset(dataset):
            continue
        counts = Counter()
        mismatched: list[str] = []
        for row in rebuilt.observations(dataset, BORBA):
            is_model = row["effect_origin"] == "study_model" and row["effect"] is not None
            expected_flag = expect_flipped if is_model else False
            actual_flag = bool(row["sign_flipped"])
            bucket = f"{'study_model' if is_model else 'non_model'}_flipped_{actual_flag}"
            counts[bucket] += 1
            if actual_flag is not expected_flag:
                mismatched.append(row["observation_id"])
        summary[dataset] = {
            "expected_study_model_sign_flipped": expect_flipped,
            "counts": dict(sorted(counts.items())),
            "mismatched_rows": len(mismatched),
            "sample_mismatched_observation_ids": sorted(mismatched)[:10],
        }
    return summary


def audit(
    parent: Path,
    rebuilt: Path,
    source: Path,
    *,
    policy_id: str | None = None,
    expect_archive_counts: bool = False,
    expected_public_additions: int | None = None,
    expected_archived_additions: int | None = None,
    expected_tausta_rows: int | None = None,
) -> dict[str, Any]:
    """Two-way source-backed Phase 5 / publication audit (parent -> rebuilt) with no retained-child requirement."""
    parent_archive, rebuilt_archive = Archive(parent), Archive(rebuilt)
    if parent_archive.root.resolve() == rebuilt_archive.root.resolve():
        raise ValueError("Supply distinct parent and rebuilt release directories")

    source_inputs = parent_archive.manifest.get("source_inputs", {})
    inputs: dict[str, str] = {}
    for name in ("Denton 2017.xls", "scripts/cache/B73v3_to_B73v4.tsv", "scripts/cache/B73v4_to_B73v3.tsv"):
        file_path = source / name
        actual_sha = digest(file_path)
        inputs[name] = actual_sha
        expected_sha = _expected_source_sha(source_inputs, name)
        if expected_sha is None:
            raise ValueError(f"Parent manifest missing source_inputs checksum for {name}")
        if actual_sha != expected_sha:
            raise ValueError(f"Source checksum differs for {name}")

    resolved_policy_id = policy_id or rebuilt_archive.manifest.get("science_policy_id") or "publication-2026-12-07"
    policy = load_policy(resolved_policy_id)

    stamped_id = rebuilt_archive.manifest.get("science_policy_id")
    stamped_sha = rebuilt_archive.manifest.get("science_policy_sha256")
    policy_metadata_matches = (
        (stamped_id is None or stamped_id == policy["policy_id"])
        and (stamped_sha is None or stamped_sha == policy["policy_sha256"])
    )

    scope_datasets = tuple(policy.get("maize_af_ay_ef_crosswalk_datasets", ALL_MAIZE_DATASETS))
    link_method = policy.get("af_ay_ef_link_method", "assembly_crosswalk")
    policy_declares_all_maize = (
        policy.get("maize_af_ay_ef_crosswalk") is True
        and policy.get("maize_af_ay_ef_crosswalk_scope") == "all_maize"
        and tuple(sorted(scope_datasets)) == ALL_MAIZE_DATASETS
        and link_method == "assembly_crosswalk"
    )

    public_datasets = _public_datasets_for(rebuilt_archive, scope_datasets)
    mappings = maize_accessions(source / "scripts/cache")

    before = parent_archive.links()
    after = rebuilt_archive.links()
    expected, obs_to_dataset = source_additions(
        parent_archive,
        before,
        mappings,
        datasets=scope_datasets,
        method=link_method,
    )
    expected_six, _ = source_additions(
        parent_archive,
        before,
        mappings,
        datasets=SIX_DATASET_SCOPE,
        method=link_method,
    )

    added = after - before
    removed = before - after

    expected_public, expected_archived, _, expected_by_dataset = _partition_links(
        expected, obs_to_dataset, public_datasets
    )
    expected_six_public, expected_six_archived, _, _ = _partition_links(
        expected_six, obs_to_dataset, public_datasets
    )
    added_public, added_archived, added_other_scope, added_by_dataset = _partition_links(
        added, obs_to_dataset, public_datasets
    )

    source_rows = {line: row for line, row in tausta(source / "Denton 2017.xls").items() if row[2] == 1}
    parent_tausta = tausta_by_line(parent_archive, source_rows)
    rebuilt_tausta = tausta_by_line(rebuilt_archive, source_rows)
    exclude_tausta = policy.get("tausta_section14_unresolved", "exclude") == "exclude"

    tausta_ledger: list[dict[str, Any]] = []
    tausta_all_match = bool(source_rows)
    for line, (feature, coef, fdr) in sorted(source_rows.items()):
        old = parent_tausta.get(line)
        new = rebuilt_tausta.get(line)
        source_identity = bool(
            old
            and new
            and old["feature_id"] == feature
            and new["feature_id"] == feature
            and new["observation_id"] == old["observation_id"]
            and old["m"] is None
            and old["bs"] is None
            and old["q"] == fdr
            and new["m"] is None
            and new["bs"] is None
            and new["q"] == fdr
        )
        if exclude_tausta:
            policy_state = bool(
                new
                and new["effect"] is None
                and new["status"] == "unavailable"
                and new["summary_eligible"] is False
            )
        else:
            policy_state = bool(
                new
                and new["effect"] == 0.0
                and new["status"] == "observed"
                and new["summary_eligible"] is True
            )
        matched = source_identity and policy_state
        tausta_all_match = tausta_all_match and matched
        tausta_ledger.append(
            dict(
                source_row=line,
                feature=feature,
                source_coefficient=coef,
                source_fdr=fdr,
                parent=old,
                rebuilt=new,
                matched=matched,
            )
        )

    borba_report = audit_borba_orientation(rebuilt_archive, policy)
    borba_ok = "borba_10h" in borba_report and all(info["mismatched_rows"] == 0 for info in borba_report.values())

    checks: dict[str, bool] = {
        "policy_metadata_matches": policy_metadata_matches,
        "policy_declares_all_maize": policy_declares_all_maize,
        "all_parent_link_records_preserved": not removed,
        "rebuilt_additions_match_crosswalk": added == expected,
        "rebuilt_public_additions_match_crosswalk": added_public == expected_public and not added_other_scope,
        "rebuilt_archived_additions_match_crosswalk": added_archived == expected_archived,
        "public_additions_equal_six_dataset_scope": (
            added_public == expected_six_public and expected_public == expected_six_public
        ),
        "all_additions_use_policy_method": all(method == link_method for _, _, method in added),
        "rebuilt_tausta_matches_policy": tausta_all_match,
        "rebuilt_borba_orientation_matches_policy": borba_ok,
    }

    if expect_archive_counts:
        if expected_public_additions is None:
            expected_public_additions = ARCHIVE_EXPECTED_COUNTS["public_additions"]
        if expected_archived_additions is None:
            expected_archived_additions = ARCHIVE_EXPECTED_COUNTS["archived_additions"]
        if expected_tausta_rows is None:
            expected_tausta_rows = ARCHIVE_EXPECTED_COUNTS["tausta_rows"]

    if expected_public_additions is not None:
        checks["expected_public_additions_count"] = added_public.total() == expected_public_additions
    if expected_archived_additions is not None:
        checks["expected_archived_additions_count"] = added_archived.total() == expected_archived_additions
    if expected_public_additions is not None and expected_archived_additions is not None:
        checks["expected_total_additions_count"] = (
            added.total() == expected_public_additions + expected_archived_additions
        )
    if expected_tausta_rows is not None:
        checks["expected_tausta_row_count"] = len(tausta_ledger) == expected_tausta_rows

    return dict(
        passed=all(checks.values()),
        checks=checks,
        policy={
            "policy_id": policy["policy_id"],
            "policy_sha256": policy["policy_sha256"],
            "scope": policy.get("maize_af_ay_ef_crosswalk_scope"),
            "datasets": list(scope_datasets),
            "link_method": link_method,
            "tausta_section14_unresolved": policy.get("tausta_section14_unresolved"),
            "borba_sign_flipped_flag": policy.get("borba_sign_flipped_flag"),
        },
        source_sha256=inputs,
        releases={
            "parent": {"id": parent_archive.manifest["release_id"], "manifest_sha256": parent_archive.sha},
            "rebuilt": {"id": rebuilt_archive.manifest["release_id"], "manifest_sha256": rebuilt_archive.sha},
        },
        addition_counts={
            "total": added.total(),
            "public": added_public.total(),
            "archived": added_archived.total(),
            "outside_scope": added_other_scope.total(),
            "expected_total": expected.total(),
            "expected_public": expected_public.total(),
            "expected_archived": expected_archived.total(),
            "six_dataset_expected_total": expected_six.total(),
            "six_dataset_expected_public": expected_six_public.total(),
            "six_dataset_expected_archived": expected_six_archived.total(),
            "archived_recovered_over_six_dataset_scope": added_archived.total() - expected_six_archived.total(),
            "added_by_dataset": added_by_dataset,
            "expected_by_dataset": expected_by_dataset,
        },
        rebuilt_additions=ledger(added),
        removed_parent_links=ledger(removed),
        unsupported_additions=ledger(added - expected),
        missing_expected_additions=ledger(expected - added),
        tausta=tausta_ledger,
        borba_orientation=borba_report,
    )


def main(argv: list[str] | None = None) -> int:
    parser = argparse.ArgumentParser(description=__doc__)
    for argument in ("parent", "rebuilt", "source", "output"):
        parser.add_argument("--" + argument, type=Path, required=True)
    parser.add_argument("--policy", default=None, help="Policy ID from config/science-policies.json")
    parser.add_argument(
        "--expect-archive-counts",
        action="store_true",
        help="Enforce full-archive counts (107 links: 39 public + 68 archived; 23 Tausta rows)",
    )
    parser.add_argument("--expected-public-additions", type=int, default=None)
    parser.add_argument("--expected-archived-additions", type=int, default=None)
    parser.add_argument("--expected-tausta-rows", type=int, default=None)
    args = parser.parse_args(argv)
    report = audit(
        args.parent,
        args.rebuilt,
        args.source,
        policy_id=args.policy,
        expect_archive_counts=args.expect_archive_counts,
        expected_public_additions=args.expected_public_additions,
        expected_archived_additions=args.expected_archived_additions,
        expected_tausta_rows=args.expected_tausta_rows,
    )
    args.output.parent.mkdir(parents=True, exist_ok=True)
    with args.output.open("x", encoding="utf-8") as handle:
        json.dump(report, handle, indent=2, allow_nan=False)
        handle.write("\n")
    print(json.dumps(report["checks"], indent=2))
    return 0 if report["passed"] else 1


if __name__ == "__main__":
    raise SystemExit(main())
