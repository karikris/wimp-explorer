"""Shared B73 v3 AF/AY/EF crosswalk rules and scoped observation-alias hygiene."""

from __future__ import annotations

from collections import defaultdict
import csv
import json
from pathlib import Path
import re
from typing import Any

from .expression_contract import ARCHIVED_DATASETS
from .release_inventory import digest

ALL_MAIZE_CROSSWALK_DATASETS: tuple[str, ...] = (
    "borba_10h",
    "borba_6h",
    "chang_d",
    "chang_j",
    "denton",
    "li",
    "tausta_m1cm",
    "tausta_p4cm",
    "tausta_p9cm",
)
SIX_DATASET_CROSSWALK_DATASETS: tuple[str, ...] = (
    "borba_10h",
    "borba_6h",
    "denton",
    "tausta_m1cm",
    "tausta_p4cm",
    "tausta_p9cm",
)
DEFAULT_CROSSWALK_LINK_METHOD = "assembly_crosswalk"
OBSERVATION_ALIAS_METHODS: frozenset[str] = frozenset(
    {"source_feature", "namespaced_source_feature", "protein_accession"}
)
_BARE_FRISO_NUMERIC_RE = re.compile(r"[0-9]+(?:\.0)?")


def maize_accessions(cache: Path) -> dict[str, set[str]]:
    mappings: dict[str, set[str]] = defaultdict(set)
    for reverse, name in enumerate(("B73v3_to_B73v4.tsv", "B73v4_to_B73v3.tsv")):
        with (cache / name).open(encoding="utf-8") as handle:
            for key, values in csv.reader(handle, delimiter="\t"):
                for value in values.split(","):
                    source, target = (value, key) if reverse else (key, value)
                    if re.fullmatch(r"(?:AF|AY|EF)\d+\.\d+_FG\d+", source) and target:
                        mappings[source].add(target)
    return mappings


def accession_target(
    feature: str,
    species: str,
    mappings: dict[str, set[str]],
    maize_genes: set[str],
) -> str | None:
    if species == "Zm":
        targets = mappings.get(feature, set())
        if len(targets) == 1:
            target = next(iter(targets))
            if target in maize_genes:
                return target
    return None


def crosswalk_policy_config(policy: dict[str, Any]) -> tuple[bool, frozenset[str], str]:
    """Resolve AF/AY/EF crosswalk enablement, allowed dataset IDs, and link method from a policy."""
    if not policy.get("maize_af_ay_ef_crosswalk", False):
        return False, frozenset(), DEFAULT_CROSSWALK_LINK_METHOD
    datasets = frozenset(policy.get("maize_af_ay_ef_crosswalk_datasets", ALL_MAIZE_CROSSWALK_DATASETS))
    method = str(policy.get("af_ay_ef_link_method", DEFAULT_CROSSWALK_LINK_METHOD))
    return True, datasets, method


def crosswalk_accession_link(
    observation: dict[str, Any],
    mappings: dict[str, set[str]],
    maize_genes: set[str],
    *,
    datasets: frozenset[str],
    method: str = DEFAULT_CROSSWALK_LINK_METHOD,
) -> tuple[str, str, str] | None:
    """Return a single canonical (observation_id, gene_id, method) link if the observation is in scope."""
    if observation.get("dataset_id") not in datasets:
        return None
    gene = accession_target(str(observation["feature_id"]), str(observation["species"]), mappings, maize_genes)
    if gene is None:
        return None
    return (str(observation["observation_id"]), gene, method)


def verify_crosswalk_inputs(cache: Path, source_inputs: dict[str, str]) -> dict[str, str]:
    """Verify both published B73 v3 <-> v4 crosswalk tables against parent manifest digests."""
    verified: dict[str, str] = {}
    for name in ("B73v3_to_B73v4.tsv", "B73v4_to_B73v3.tsv"):
        expected = source_inputs.get("scripts/cache/" + name) or source_inputs.get(name)
        actual = digest(cache / name)
        if expected is None or actual != expected:
            raise ValueError(f"Source crosswalk identity mismatch: {name}")
        verified[name] = actual
    return verified


def observation_aliases_for_links(
    links: Any,
    observation_index: dict[str, dict[str, Any]],
    *,
    policy: dict[str, Any],
    archived_datasets: frozenset[str] = ARCHIVED_DATASETS,
) -> set[tuple[str, str, str]]:
    """Build scoped observation-derived aliases shared identically by fresh builds and child materialization."""
    emit_bare_friso = bool(policy.get("emit_bare_friso_numeric_aliases", False))
    exclude_archived_only = bool(policy.get("exclude_archived_only_aliases", True))
    aliases: set[tuple[str, str, str]] = set()
    for oid, gene_id, _method in links:
        obs = observation_index.get(oid)
        if obs is None:
            continue
        ds_id = str(obs["dataset_id"])
        fid = str(obs["feature_id"])
        aliases.add((f"{ds_id}:{fid}", gene_id, "namespaced_source_feature"))
        if exclude_archived_only and ds_id in archived_datasets:
            continue
        is_bare_friso_num = ds_id == "friso" and bool(_BARE_FRISO_NUMERIC_RE.fullmatch(fid))
        if not is_bare_friso_num or emit_bare_friso:
            aliases.add((fid, gene_id, "source_feature"))
        raw_payload = obs.get("source_json")
        if raw_payload:
            raw = json.loads(raw_payload) if isinstance(raw_payload, str) else raw_payload
            if isinstance(raw, dict):
                for accession in re.split(r"[;, ]+", str(raw.get("acc") or "")):
                    if accession:
                        aliases.add((accession, gene_id, "protein_accession"))
    return aliases
