"""Append only source-verified Nix CL evidence to the current public release."""

import argparse
import json
from pathlib import Path
import re
import shutil

import duckdb
import pyarrow.parquet as pq

from wimp.build import sha, validate, write
from wimp.nix import extract, DATASET


def build(base, source, reference_release, output):
    validate(base)
    if output.exists():
        raise ValueError("Choose a new immutable output")
    temp = output.with_name(output.name + ".building")
    if temp.exists():
        raise ValueError("Incomplete build already exists")
    stage = output.with_name(output.name + ".nix-stage")
    genes = pq.read_table(base / "genes.parquet").to_pylist()
    schema = pq.read_schema(next((base / "observations").rglob("*.parquet")))
    receipt = extract(source, stage, schema, {g["gene_id"] for g in genes})
    if not (receipt["protein_groups"] == 3327):
        raise ValueError("Validation failed: receipt['protein_groups'] == 3327")
    shutil.copytree(base, temp)
    shutil.copytree(stage / "observations" / DATASET, temp / "observations" / DATASET)
    links = pq.read_table(base / "links.parquet").to_pylist() + pq.read_table(stage / "links.parquet").to_pylist()
    # Reuse only exact source-accession links to the independently qualified plastome.
    with duckdb.connect(config={"threads": 2, "memory_limit": "1GB"}) as db:
        for name in ["genes", "links"]:
            db.read_parquet(str(reference_release / (name + ".parquet"))).create_view(name)
        recovered = db.execute("""select distinct l.* from links l join genes g using(gene_id)
            where l.observation_id like 'nix2026_cl:%' and l.method='versioned_chloroplast_reference'
            and g.assembly='KT289405.1'""").fetchall()
    observations = pq.read_table(stage / "observations" / DATASET / "part.parquet").to_pylist()
    proteins = {r["observation_id"]: json.loads(r["source_json"])["prot"] for r in observations}
    existing = {r["observation_id"] for r in links if r["observation_id"].startswith(DATASET + ":")}
    new_ids = set()
    for oid, gene, method in recovered:
        if oid in existing:
            continue
        accession = gene.rsplit(":", 1)[-1]
        if not re.search(r"(?<![A-Za-z0-9])" + re.escape(accession) + r"(?![A-Za-z0-9])", proteins[oid]):
            raise ValueError("Source protein accession differs from qualified reference")
        links.append(dict(observation_id=oid, gene_id=gene, method=method))
        new_ids.add(gene)
    ref_genes = pq.read_table(reference_release / "genes.parquet").to_pylist()
    genes += [g for g in ref_genes if g["gene_id"] in new_ids]
    aliases = pq.read_table(base / "aliases.parquet").to_pylist()
    for g in genes:
        if g["gene_id"] in new_ids:
            aliases += [
                dict(alias=a, gene_id=g["gene_id"], method="versioned_chloroplast_reference")
                for a in [g["gene_id"], g["gene_id"].rsplit(":", 1)[-1]]
            ]
    write(temp / "genes.parquet", genes)
    write(temp / "links.parquet", links)
    write(temp / "aliases.parquet", aliases)
    datasets = (
        pq.read_table(base / "datasets.parquet").to_pylist() + pq.read_table(stage / "datasets.parquet").to_pylist()
    )
    references = json.loads(Path("curation/publication_references.json").read_text())
    for d in datasets:
        d["reference"] = (d.get("citation") or references[d["dataset_id"]]) + (
            "; https://www.biorxiv.org/content/10.1101/2024.11.28.625945v2" if d["dataset_id"] == DATASET else ""
        )
        d.setdefault("light_regime", None)
        d.setdefault("abundance_unit", d["metric"])
    fields = sorted(set().union(*(d.keys() for d in datasets)))
    write(temp / "datasets.parquet", [{f: d.get(f) for f in fields} for d in datasets])
    manifest = json.loads((base / "manifest.json").read_text())
    manifest.update(
        release_id=output.name,
        dataset_count=20,
        observation_count=473322,
        gene_count=len(genes),
        parent_release=base.name,
        parent_manifest_sha256=sha(base / "manifest.json"),
        nix=dict(
            **receipt,
            reference_manifest_sha256=sha(reference_release / "manifest.json"),
            source_group_count=3327,
            added_reference_genes=len(new_ids),
            admission="User-authorized versioned Nix preprint; CL only; FL source unverified",
        ),
    )
    manifest["files"] = {
        str(p.relative_to(temp)): sha(p) for p in sorted(temp.rglob("*")) if p.is_file() and p.name != "manifest.json"
    }
    (temp / "manifest.json").write_text(json.dumps(manifest, indent=2) + "\n")
    validate(temp)
    for p in (base / "observations").rglob("*.parquet"):
        if not (sha(p) == sha(temp / p.relative_to(base))):
            raise ValueError('Validation failed: sha(p) == sha(temp / p.relative_to(base))')
    if not (len({link["observation_id"] for link in links if link["observation_id"].startswith(DATASET + ":")}) == 3327):
        raise ValueError("Validation failed: len({link['observation_id'] for link in links if link['observation_id'].startswith(DATASET + ':')}) == 3327")
    temp.rename(output)
    return manifest["nix"]


if __name__ == "__main__":
    p = argparse.ArgumentParser(description=__doc__)
    for name in ["base", "source", "reference-release", "output"]:
        p.add_argument("--" + name, type=Path, required=True)
    a = p.parse_args()
    print(
        json.dumps(
            build(a.base.resolve(), a.source.resolve(), a.reference_release.resolve(), a.output.resolve()), indent=2
        )
    )
