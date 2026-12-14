"""Materialise a candidate gene catalogue against the frozen expression release."""

import argparse
import hashlib
import json
import sqlite3
import tempfile
from pathlib import Path

import pyarrow as pa
import pyarrow.parquet as pq

from wimp.expression_contract import ANNOTATION_SELECTION_REVISION, DEFAULT_DATASETS
from wimp.policies import DEFAULT_POLICY_ID
from wimp.release_inventory import finalize
from wimp.reconcile_observations import materialize


def prepare(parent, index_dir, dest, source=None, *, policy=DEFAULT_POLICY_ID):
    if dest.exists() or dest.is_symlink():
        raise FileExistsError(dest)
    dest.parent.mkdir(parents=True, exist_ok=True)
    with tempfile.TemporaryDirectory(dir=dest.parent) as temp:
        stage = Path(temp) / dest.name
        _build(parent, index_dir, stage, source, policy=policy)
        stage.rename(dest)


def _build(parent, index_dir, dest, source, *, policy=DEFAULT_POLICY_ID):
    dest.mkdir()
    v2 = (index_dir / "catalogue.json").is_file()
    rebuilt = {"genes.parquet", "manifest.json", "annotations.sqlite", "release_inventory.parquet"}
    if source:
        rebuilt.update({"observations", "links.parquet", "aliases.parquet"})
    if v2:
        rebuilt.add("datasets.parquet")
    for p in parent.iterdir():
        if p.name not in rebuilt:
            (dest / p.name).symlink_to(p.resolve(), target_is_directory=p.is_dir())
    index = index_dir / "annotations.sqlite"
    (dest / "annotations.sqlite").symlink_to(index.resolve())
    with sqlite3.connect(f"file:{index}?mode=ro", uri=True) as db:
        db.row_factory = sqlite3.Row
        if v2:
            catalogue = {r["gene_id"]: dict(r) for r in db.execute("SELECT * FROM ann_values")}
        annotations = {
            row[0]: row[1:]
            for row in db.execute("SELECT gene_id,component,description,swiss,annotation_source FROM ann_gene")
        }
    genes = pq.read_table(parent / "genes.parquet").to_pylist()
    for gene in genes:
        component, description, swiss, annotation_source = annotations.pop(gene["gene_id"])
        if v2:
            row = catalogue.pop(gene["gene_id"])
            for k in ("annotation_review_flags", "comparisons_evaluated"):
                if row[k] is not None:
                    row[k] = json.loads(row[k])
            gene.update(row)
            description = row["display_label"] or gene["gene_id"]
        gene.update(component=component, description=description, swiss=swiss, annotation_source=annotation_source)
    if annotations:
        raise ValueError("Index contains unknown genes")
    pq.write_table(pa.Table.from_pylist(genes), dest / "genes.parquet", compression="zstd")
    manifest = json.loads((parent / "manifest.json").read_text())
    manifest.update(annotation_index=1, parent_release=manifest["release_id"], release_id=dest.name)
    manifest["parent_manifest_sha256"] = hashlib.sha256((parent / "manifest.json").read_bytes()).hexdigest()
    if "relationship_contract" in manifest:
        manifest["orthology_run"] = manifest["relationship_contract"]["run_id"]
    if v2:
        # This SQLite catalogue carries the provenance of the annotation producer.
        catalogue_meta = json.loads((index_dir / "catalogue.json").read_text())
        manifest.update(
            annotation_index=3 if "search_fields" in catalogue_meta else 2,
            annotation_catalogue=catalogue_meta,
            evidence_policy="december-8020",
            selection_revision=ANNOTATION_SELECTION_REVISION,
            default_datasets=sorted(DEFAULT_DATASETS),
        )
        datasets = pq.read_table(parent / "datasets.parquet")
        defaults = set(manifest["default_datasets"])
        datasets = datasets.set_column(
            datasets.schema.get_field_index("default_selected"),
            "default_selected",
            pa.array([g in defaults for g in datasets["dataset_id"].to_pylist()]),
        )
        pq.write_table(datasets, dest / "datasets.parquet", compression="zstd")
    else:
        # An unversioned replacement index supplies no provenance for its annotations.
        manifest.pop("annotation_catalogue", None)
    if source:
        (dest / "observations").mkdir()
        materialize(parent, dest, source, manifest, policy=policy)
    manifest["files"] = finalize(dest)

    (dest / "manifest.json").write_text(json.dumps(manifest, indent=2) + "\n")


if __name__ == "__main__":
    parser = argparse.ArgumentParser()
    for arg in ["parent", "index_dir", "dest"]:
        parser.add_argument(arg, type=Path)
    parser.add_argument("--source", type=Path, help="Apply reviewed expression rules and B73 accession crosswalks")
    parser.add_argument("--policy", default=DEFAULT_POLICY_ID, help="Explicit scientific policy ID from config/science-policies.json")
    args = parser.parse_args()
    prepare(args.parent, args.index_dir, args.dest, args.source, policy=args.policy)
