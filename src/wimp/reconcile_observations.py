"""Materialize reviewed source-rule changes in an immutable release child using the shared build policy."""

from __future__ import annotations

import json
from pathlib import Path
from typing import Any

import pyarrow as pa
import pyarrow.parquet as pq

from .adapters import DATASETS, adapt
from .expression_contract import ARCHIVED_DATASETS
from .policies import DEFAULT_POLICY_ID, load_policy
from .source_crosswalk import (
    OBSERVATION_ALIAS_METHODS,
    crosswalk_accession_link,
    crosswalk_policy_config,
    maize_accessions,
    observation_aliases_for_links,
    verify_crosswalk_inputs,
)


def _index_partition_observations(partition: Path, observation_index: dict[str, dict[str, Any]]) -> None:
    cols = ["observation_id", "dataset_id", "feature_id", "source_json"]
    for path in sorted(partition.glob("*.parquet")):
        pf = pq.ParquetFile(path)
        available = [c for c in cols if c in pf.schema_arrow.names]
        for batch in pf.iter_batches(columns=available):
            for row in batch.to_pylist():
                observation_index[row["observation_id"]] = row


def materialize(
    parent: Path,
    dest: Path,
    source: Path,
    manifest: dict[str, Any],
    *,
    policy: str | dict[str, Any] | None = DEFAULT_POLICY_ID,
) -> dict[str, Any]:
    """Reconcile observations, AF/AY/EF crosswalk links, and scoped aliases without touching 10-plant homology."""
    resolved_policy = policy if isinstance(policy, dict) else load_policy(policy)
    cache = source / "scripts/cache"
    verify_crosswalk_inputs(cache, manifest.get("source_inputs", {}))

    crosswalk_enabled, crosswalk_datasets, crosswalk_method = crosswalk_policy_config(resolved_policy)
    mappings = maize_accessions(cache) if crosswalk_enabled else {}
    maize = {
        r["gene_id"]
        for r in pq.read_table(parent / "genes.parquet", columns=["species", "gene_id"]).to_pylist()
        if r["species"] == "Zm"
    }
    links_table = pq.read_table(parent / "links.parquet")
    existing_links = links_table.to_pylist()
    existing_oids = {row["observation_id"] for row in existing_links}
    additions: list[dict[str, str]] = []

    datasets = {r["dataset_id"]: r for r in DATASETS}
    normalize_friso = resolved_policy.get("friso_numeric_ids", "normalized_integer") == "normalized_integer"
    reconcile_datasets = set(crosswalk_datasets) | {"denton", "borba_10h", "borba_6h", "tausta_p9cm"}
    if normalize_friso:
        reconcile_datasets.add("friso")

    rebuild_aliases = (parent / "aliases.parquet").is_file()
    observation_index: dict[str, dict[str, Any]] = {}

    (dest / "observations").mkdir(parents=True, exist_ok=True)
    for partition in sorted((parent / "observations").iterdir()):
        out = dest / "observations" / partition.name
        dataset = partition.name.removeprefix("dataset=")
        if dataset not in reconcile_datasets:
            out.symlink_to(partition.resolve(), target_is_directory=True)
            if rebuild_aliases:
                _index_partition_observations(partition, observation_index)
            continue

        out.mkdir(parents=True, exist_ok=True)
        for path in sorted(partition.glob("*.parquet")):
            table = pq.ParquetFile(path).read()
            rows = table.to_pylist()
            for row in rows:
                if dataset == "denton" or dataset.startswith("borba"):
                    updated = adapt(
                        datasets[dataset],
                        json.loads(row["source_json"]),
                        row["source_row"],
                        policy=resolved_policy,
                    )
                    for field in ("significance", "sign_flipped"):
                        row[field] = updated[field]
                elif dataset == "tausta_p9cm":
                    updated = adapt(
                        datasets["tausta_p9cm"],
                        json.loads(row["source_json"]),
                        row["source_row"],
                        policy=resolved_policy,
                    )
                    for field in ("effect", "status", "summary_eligible", "significance", "q"):
                        row[field] = updated[field]
                elif dataset == "friso" and normalize_friso:
                    feat = str(row["feature_id"])
                    if feat.endswith(".0") and feat[:-2].isdigit():
                        row["feature_id"] = feat[:-2]

                if crosswalk_enabled and row["observation_id"] not in existing_oids:
                    hit = crosswalk_accession_link(
                        row,
                        mappings,
                        maize,
                        datasets=crosswalk_datasets,
                        method=crosswalk_method,
                    )
                    if hit is not None:
                        oid, gene, method = hit
                        additions.append(dict(observation_id=oid, gene_id=gene, method=method))
                        existing_oids.add(oid)

            rows.sort(key=lambda r: (r["feature_id"], r["observation_id"]))
            pq.write_table(pa.Table.from_pylist(rows, schema=table.schema), out / path.name, compression="zstd")
            if rebuild_aliases:
                for row in rows:
                    observation_index[row["observation_id"]] = {
                        "observation_id": row["observation_id"],
                        "dataset_id": row["dataset_id"],
                        "feature_id": row["feature_id"],
                        "source_json": row.get("source_json", ""),
                    }

    all_link_tuples = sorted(
        {(r["observation_id"], r["gene_id"], r["method"]) for r in existing_links}
        | {(r["observation_id"], r["gene_id"], r["method"]) for r in additions}
    )
    pq.write_table(
        pa.Table.from_pylist(
            [dict(observation_id=o, gene_id=g, method=m) for o, g, m in all_link_tuples],
            schema=links_table.schema,
        ),
        dest / "links.parquet",
        compression="zstd",
    )

    if rebuild_aliases:
        alias_table = pq.ParquetFile(parent / "aliases.parquet").read()
        preserved = {
            (r["alias"], r["gene_id"], r["method"])
            for r in alias_table.to_pylist()
            if r["method"] not in OBSERVATION_ALIAS_METHODS
        }
        archived_set = frozenset(manifest.get("retired_datasets") or ARCHIVED_DATASETS)
        rebuilt_obs_aliases = observation_aliases_for_links(
            all_link_tuples,
            observation_index,
            policy=resolved_policy,
            archived_datasets=archived_set,
        )
        merged_aliases = sorted(preserved | rebuilt_obs_aliases)
        pq.write_table(
            pa.Table.from_pylist(
                [dict(alias=a, gene_id=g, method=m) for a, g, m in merged_aliases],
                schema=alias_table.schema,
            ),
            dest / "aliases.parquet",
            compression="zstd",
        )

    if isinstance(manifest.get("relationship_contract"), dict) and manifest["relationship_contract"].get("run_id"):
        manifest["orthology_run"] = manifest["relationship_contract"]["run_id"]
        manifest.pop("legacy_projection_run", None)

    if resolved_policy.get("stamp_manifest", False):
        manifest["tausta_section14_unresolved"] = resolved_policy["tausta_section14_unresolved"]
        manifest["science_policy_id"] = resolved_policy["policy_id"]
        manifest["science_policy_sha256"] = resolved_policy["policy_sha256"]

    return resolved_policy
