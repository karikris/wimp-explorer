"""Build the Weissmann-07 Tausta/Borba correction from the parent and original worksheets."""

import argparse
import json
import math
import re
import shutil
import tempfile
from pathlib import Path

import pyarrow as pa
import pyarrow.parquet as pq

if __package__:
    from .reconcile_phase5 import borba, tausta
    from .verify_child_inventory import verify
else:
    from reconcile_phase5 import borba, tausta
    from verify_child_inventory import verify
from wimp.adapters import DATASETS, adapt
from wimp.build import validate
from wimp.policies import load_policy
from wimp.release_inventory import digest, finalize

PARENT = "2026-12-04-annotation-weissmann-07"
RELEASE = "2026-12-07-weissmann-07-sprint1-r2"
PARENT_HASH = "d9a40f412f6ce4152d426a3d9850bf9bf5b8cc18d7161dad1e1d7d0608712df4"
INPUTS = {
    "Denton 2017.xls": "350d47b47dec6f0517387cc6e11a8dee4ca618fc09cdba3a36590b2cc18232f0",
    "Datasets/Borba et al 2023/Borba et al 2023.xlsx": "2b9f53eb649ce48cde78c35a07ddb4d9f69091b77f1c5667d66a6937c525c650",
}


def correct(root, dataset, source, *, policy="sprint1-2026-12-07"):
    resolved_policy = policy if isinstance(policy, dict) else load_policy(policy)
    path = root / "observations" / f"dataset={dataset}" / "part.parquet"
    table = pq.ParquetFile(path).read()
    rows = table.to_pylist()
    config = next(d for d in DATASETS if d["dataset_id"] == dataset)
    seen = set()
    for row in rows:
        line = row["source_row"]
        feature = row["feature_id"]
        if dataset == "tausta_p9cm":
            if line not in source:
                continue
            key = line
            if source[key] != (feature, 0, 1) or (row["m"], row["bs"], row["effect"], row["q"]) != (None, None, 0, 1):
                raise ValueError(f"Unexpected Tausta parent row {line}")
            fields = ("effect", "status", "summary_eligible")
        else:
            if row["effect_origin"] != "study_model":
                continue
            key = feature
            _, _, coefficient, q = source[key]
            if not math.isclose(q, row["q"], rel_tol=1e-12):
                raise ValueError(f"Borba FDR differs for {feature}")
            raw = float(json.loads(row["source_json"])["log2_BS_M_deseq2"])
            if not math.isclose(raw, -coefficient, rel_tol=1e-12):
                raise ValueError(f"Borba contrast differs for {feature}")
            fields = ("sign_flipped", "significance")
        adapted = adapt(config, json.loads(row["source_json"]), line, policy=resolved_policy)
        if dataset == "borba_10h" and (row["effect"] != adapted["effect"] or not adapted["sign_flipped"]):
            raise ValueError(f"Unexpected change to Borba coefficient {key}")
        if dataset == "tausta_p9cm" and (adapted["effect"], adapted["status"], adapted["summary_eligible"]) != (
            None, "unavailable", False
        ):
            raise ValueError(f"Tausta unresolved fit remains eligible: {key}")
        if key in seen:
            raise ValueError(f"Duplicate source key {key}")
        seen.add(key)
        row.update({field: adapted[field] for field in fields})
    if seen != source.keys():
        raise ValueError(f"Incomplete {dataset} worksheet reconciliation")
    pq.write_table(pa.Table.from_pylist(rows, schema=table.schema), path, compression="zstd")
    return len(seen)


def _dataset_id_from_partition(path: Path) -> str:
    parent = path.parent.name
    return parent.removeprefix("dataset=")


def normalize_friso_features(root, *, expected_changes=131, policy="sprint1-2026-12-07"):
    from wimp.expression_contract import ARCHIVED_DATASETS

    resolved_policy = policy if isinstance(policy, dict) else load_policy(policy)
    emit_bare_friso = bool(resolved_policy.get("emit_bare_friso_numeric_aliases", False))
    exclude_archived_only = bool(resolved_policy.get("exclude_archived_only_aliases", True))

    friso = root / "observations/dataset=friso/part.parquet"
    table = pq.ParquetFile(friso).read()
    friso_obs_ids_list = table["observation_id"].to_pylist()
    features = table["feature_id"].to_pylist()
    normalized = [re.sub(r"^([0-9]+)\.0$", r"\1", name) for name in features]
    renamed = {old: new for old, new in zip(features, normalized, strict=True) if old != new}
    changed = sum(a != b for a, b in zip(features, normalized, strict=True))
    if expected_changes is not None and changed != expected_changes:
        raise ValueError("Unexpected Friso group identifiers in the pinned parent")
    field = table.schema.field("feature_id")
    pq.write_table(table.set_column(table.schema.get_field_index("feature_id"), field,
                                   pa.array(normalized, type=field.type)), friso, compression="zstd")

    # Build provenance-scoped support sets from links.parquet and observation partitions so rewrites
    # touch ONLY Friso-linked rows and never contaminate or mutate aliases belonging to other studies.
    links_path = root / "links.parquet"
    obs_to_genes: dict[str, set[str]] = {}
    if links_path.is_file():
        for link in pq.ParquetFile(links_path).read().to_pylist():
            obs_to_genes.setdefault(link["observation_id"], set()).add(link["gene_id"])

    friso_old_pairs: set[tuple[str, str]] = set()
    friso_new_pairs: set[tuple[str, str]] = set()
    for oid, old_fid, new_fid in zip(friso_obs_ids_list, features, normalized, strict=True):
        for gid in obs_to_genes.get(oid, ()):
            if old_fid in renamed:
                friso_old_pairs.add((old_fid, gid))
                friso_new_pairs.add((new_fid, gid))
            elif re.fullmatch(r"[0-9]+", new_fid):
                friso_old_pairs.add((new_fid, gid))

    manifest_path = root / "manifest.json"
    retired = set(ARCHIVED_DATASETS)
    public_set: set[str] | None = None
    if manifest_path.is_file():
        manifest_data = json.loads(manifest_path.read_text(encoding="utf-8"))
        if "retired_datasets" in manifest_data:
            retired = set(manifest_data["retired_datasets"])
        elif "public_datasets" in manifest_data:
            retired = set()
            public_set = set(manifest_data["public_datasets"])

    def _is_archived(ds_id: str) -> bool:
        if public_set is not None:
            return ds_id not in public_set
        return ds_id in retired

    other_public_sf_pairs: set[tuple[str, str]] = set()
    archived_sf_pairs: set[tuple[str, str]] = set()
    public_acc_pairs: set[tuple[str, str]] = set()
    archived_acc_pairs: set[tuple[str, str]] = set()
    for part in sorted((root / "observations").glob("*/part.parquet")):
        ds_id = _dataset_id_from_partition(part)
        part_table = pq.ParquetFile(part).read()
        has_source_json = "source_json" in part_table.column_names
        part_archived = _is_archived(ds_id)
        for row in part_table.to_pylist():
            gids = obs_to_genes.get(row["observation_id"])
            if not gids:
                continue
            fid = str(row["feature_id"])
            for gid in gids:
                if ds_id != "friso":
                    if part_archived:
                        archived_sf_pairs.add((fid, gid))
                    else:
                        other_public_sf_pairs.add((fid, gid))
                if has_source_json and row.get("source_json"):
                    raw = json.loads(row["source_json"])
                    for acc in re.split(r"[;, ]+", str(raw.get("acc", ""))):
                        if acc:
                            if part_archived:
                                archived_acc_pairs.add((acc, gid))
                            else:
                                public_acc_pairs.add((acc, gid))

    archived_only_sf = archived_sf_pairs - other_public_sf_pairs - friso_new_pairs
    archived_only_acc = archived_acc_pairs - public_acc_pairs

    aliases_path = root / "aliases.parquet"
    alias_table = pq.ParquetFile(aliases_path).read()
    seen = set()
    updated_aliases = []
    for row in alias_table.to_pylist():
        alias = row["alias"]
        gid = row["gene_id"]
        method = row["method"]
        if method == "namespaced_source_feature" and alias.startswith("friso:"):
            suffix = alias.removeprefix("friso:")
            if suffix in renamed:
                alias = "friso:" + renamed[suffix]
        elif method == "source_feature":
            if exclude_archived_only and (alias, gid) in archived_only_sf:
                continue
            if (alias, gid) in friso_old_pairs and (alias, gid) not in other_public_sf_pairs:
                if not emit_bare_friso:
                    continue
                if alias in renamed:
                    alias = renamed[alias]
            elif alias in renamed and (alias, gid) in friso_old_pairs and (alias, gid) in other_public_sf_pairs:
                # Preserve the non-Friso study's exact source_feature alias untouched;
                # optionally also keep Friso's bare numeric alias only if policy permits.
                if emit_bare_friso:
                    extra_key = (renamed[alias], gid, method)
                    if extra_key not in seen:
                        seen.add(extra_key)
                        updated_aliases.append({**row, "alias": renamed[alias]})
        elif method == "protein_accession":
            if exclude_archived_only and (alias, gid) in archived_only_acc:
                continue

        key = (alias, gid, method)
        if key in seen:
            continue
        seen.add(key)
        updated_aliases.append({**row, "alias": alias})
    pq.write_table(pa.Table.from_pylist(updated_aliases, schema=alias_table.schema), aliases_path, compression="zstd")

    # Verify Friso observation feature_id <-> aliases.parquet parity (zero stale friso:*.0 or Friso-only *.0 aliases).
    stale = [
        (row["alias"], row["gene_id"]) for row in updated_aliases
        if (row["method"] == "namespaced_source_feature" and re.fullmatch(r"friso:[0-9]+\.0", row["alias"]))
        or (
            row["method"] == "source_feature"
            and (row["alias"], row["gene_id"]) in friso_old_pairs
            and (row["alias"], row["gene_id"]) not in other_public_sf_pairs
            and (row["alias"] in renamed or not emit_bare_friso)
        )
    ]
    if stale:
        raise ValueError(f"Stale Friso aliases remain after rewrite: {stale[:5]}")
    if links_path.is_file():
        namespaced = {(r["alias"].removeprefix("friso:"), r["gene_id"]) for r in updated_aliases
                      if r["method"] == "namespaced_source_feature" and r["alias"].startswith("friso:")}
        missing = friso_new_pairs - namespaced
        if missing:
            raise ValueError(f"Friso aliases out of sync with linked observations: {sorted(missing)[:5]}")
    return changed


def build(parent, source, destination, *, policy="sprint1-2026-12-07"):
    resolved_policy = policy if isinstance(policy, dict) else load_policy(policy)
    if destination.exists() or digest(parent / "manifest.json") != PARENT_HASH:
        raise ValueError("Require the pinned Weissmann-07 parent and a new destination")
    for filename, expected in INPUTS.items():
        if digest(source / filename) != expected:
            raise ValueError(f"Source hash differs: {filename}")
    manifest = json.loads((parent / "manifest.json").read_text())
    if manifest["release_id"] != PARENT:
        raise ValueError("Unexpected parent release")
    with tempfile.TemporaryDirectory(dir=destination.parent) as tmp:
        root = Path(tmp) / RELEASE
        root.mkdir()
        # Copy and validate the manifest inventory before changing any scientific bytes.
        # A release directory may also contain optional serving packs outside that inventory.
        for name in ("manifest.json", *manifest["files"]):
            target = root / name
            target.parent.mkdir(parents=True, exist_ok=True)
            shutil.copyfile(parent / name, target)
        validate(root)
        tausta_rows = tausta(source / "Denton 2017.xls")
        borba_rows, _ = borba(source / "Datasets/Borba et al 2023/Borba et al 2023.xlsx")
        counts = [
            correct(root, ds, rows, policy=resolved_policy)
            for ds, rows in (("tausta_p9cm", tausta_rows), ("borba_10h", borba_rows))
        ]
        if counts != [23, 12175]:
            raise ValueError(f"Unexpected worksheet counts: {counts}")
        normalize_friso_features(root, expected_changes=131, policy=resolved_policy)
        manifest["orthology_run"] = manifest["relationship_contract"]["run_id"]
        manifest.update(
            release_id=RELEASE,
            parent_release=PARENT,
            parent_manifest_sha256=PARENT_HASH,
            tausta_section14_unresolved=resolved_policy["tausta_section14_unresolved"],
            science_policy_id=resolved_policy["policy_id"],
            science_policy_sha256=resolved_policy["policy_sha256"],
            files=finalize(root),
        )
        (root / "manifest.json").write_text(json.dumps(manifest, indent=2) + "\n")
        verify(root)
        validate(root)
        root.rename(destination)


if __name__ == "__main__":
    from wimp.runtime import check_release_runtime
    check_release_runtime()
    parser = argparse.ArgumentParser(description=__doc__)
    for name in ("parent", "source", "destination"):
        parser.add_argument(name, type=Path)
    parser.add_argument("--policy", default="sprint1-2026-12-07", help="Explicit scientific policy ID")
    args = parser.parse_args()
    build(args.parent, args.source, args.destination, policy=args.policy)
