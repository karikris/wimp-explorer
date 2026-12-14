"""Build an offline three-species relationship delta and complete mismatch ledgers."""

import argparse
import csv
import gzip
import json
from pathlib import Path
import shutil
import sqlite3
from collections import Counter

import pyarrow as pa
import pyarrow.parquet as pq
from wimp.build import sha, validate
from wimp.relationships import curated_name_review
from package_shared import literal, Chunks

CORE = {"Zm", "Sb", "Sv"}
RETIRED_ROOT_TABLES = frozenset({"memberships.parquet", "relations.parquet"})


def is_relationship_artifact(name):
    return name in RETIRED_ROOT_TABLES | {"evolution_members.parquet", "evolution_groups.parquet"} or name.startswith(
        ("relationship-audit/", "relationship-package/", "inference/")
    )


def verify_inference_inputs(source, cohort, index, frozen):
    """Authenticate the ten input proteomes and the index before creating an output directory."""
    columns = ("species", "genes", "reference_id", "sha256")
    expected = Counter(tuple(row[key] for key in columns) for row in frozen["inputs"])
    received = Counter(tuple(row.get(key) for key in columns) for row in cohort)
    if source.get("run_id") != frozen["run_id"] or received != expected:
        raise ValueError("Inference run or proteomes differ from the frozen ten-plant reference")
    if source.get("index_sha256") != frozen["index_sha256"] or sha(index) != frozen["index_sha256"]:
        raise ValueError("Inference index differs from the frozen ten-plant reference")


def prepare(base, evolution, output, denton, packed_homology=None):
    validate(base)
    manifest = json.loads((base / "manifest.json").read_text())
    source = json.loads((evolution / "release.json").read_text())
    cohort = json.loads((evolution / "cohort.json").read_text())
    index = evolution / "evolution.sqlite"
    frozen = json.loads((Path(__file__).resolve().parents[1] / "config/ten_plant_reference.json").read_text())
    verify_inference_inputs(source, cohort, index, frozen)
    inference_species = sorted(row["species"] for row in cohort)
    if manifest.get("homology_assets_release") and not packed_homology:
        raise ValueError("Supply homology packs for the successor relationship run")
    if packed_homology:
        pack = json.loads((packed_homology / "BUILD.json").read_text())
        if not pack["passed"] or (pack["run_id"], pack["index_sha256"]) != (source["run_id"], source["index_sha256"]):
            raise ValueError("Homology packs and evolution index are from different runs")
        manifest["homology_assets_release"] = output.name
        manifest["homology_build_sha256"] = sha(packed_homology / "BUILD.json")
    manifest["files"] = {name: digest for name, digest in manifest["files"].items() if not is_relationship_artifact(name)}
    output.mkdir(parents=True, exist_ok=False)
    for file in base.rglob("*"):
        relative = file.relative_to(base)
        if file.is_file() and relative.name != "manifest.json" and not is_relationship_artifact(relative.as_posix()):
            dest = output / relative
            dest.parent.mkdir(parents=True, exist_ok=True)
            shutil.copy2(file, dest)
    db = sqlite3.connect(index.resolve().as_uri() + "?mode=ro", uri=True)
    genes = {r["gene_id"]: r for r in pq.read_table(base / "genes.parquet").to_pylist()}
    members = [
        dict(gene_id=g, species=s, group_id=source["run_id"] + ":" + group, assigned=bool(assigned))
        for s, g, group, assigned in db.execute(
            "select species,gene,group_id,assigned from genes where species in ('Zm','Sb','Sv')"
        )
    ]
    previous_members = base / "evolution_members.parquet"
    member_ids = {r["gene_id"] for r in members}
    expected_ids = (
        set(pq.read_table(previous_members, columns=["gene_id"])["gene_id"].to_pylist())
        if previous_members.is_file()
        else {g for g, r in genes.items() if r["compartment"] == "nuclear"}
    )
    if member_ids != expected_ids or any(
        genes[r["gene_id"]]["species"] != r["species"] or genes[r["gene_id"]]["compartment"] != "nuclear" for r in members
    ):
        raise ValueError("Native core membership differs from the frozen release inputs")
    pq.write_table(pa.Table.from_pylist(members), output / "evolution_members.parquet", compression="zstd")
    native = {r["gene_id"]: r["group_id"] for r in members}
    writer = pq.ParquetWriter(
        output / "evolution_groups.parquet",
        pa.schema([("group_id", pa.string()), ("payload", pa.binary())]),
        compression="zstd",
        write_statistics=["group_id"],
    )
    by_group = {}
    for r in members:
        by_group.setdefault(r["group_id"].split(":", 1)[1], []).append(r["gene_id"])
    new_pairs = set()
    para_pairs = set()
    group_count = 0
    for group, gids in sorted(by_group.items()):
        assertions = []
        for _, _, left_json, right_json, witness in db.execute(
            "select source,target,left_genes,right_genes,witness from pairs where group_id=? and source in ('Zm','Sb','Sv') and target in ('Zm','Sb','Sv')",
            (group,),
        ):
            left, right = json.loads(left_json), json.loads(right_json)
            assertions.append(
                dict(source_genes=left, target_genes=right, relation=f"{len(left)}:{len(right)}", witness=witness)
            )
            new_pairs.update(tuple(sorted((a, b))) for a in left for b in right)
        events = []
        for node, support, kind, left_json, right_json in db.execute(
            "select node,support,kind,left_genes,right_genes from duplications where group_id=?", (group,)
        ):

            def project(values):
                return [v.split("_", 1)[1] for v in json.loads(values) if v.split("_", 1)[0] in CORE]

            left, right = project(left_json), project(right_json)
            if not left or not right:
                continue
            events.append(dict(node=node, support=support, kind=kind, left=left, right=right))
            para_pairs.update(tuple(sorted((a, b))) for a in left for b in right if a != b)
        tree = db.execute("select tree_json from trees where group_id=?", (group,)).fetchone()
        native_tree = json.loads(tree[0]) if tree else None

        def project_tree(node):
            if not node["children"]:
                return node if node["label"].split("_", 1)[0] in CORE else None
            children = [child for child in (project_tree(c) for c in node["children"]) if child]
            return dict(node, children=children) if children else None

        payload = dict(
            run_id=source["run_id"],
            group_id=source["run_id"] + ":" + group,
            genes=[genes[g] for g in gids],
            orthologs=assertions,
            duplications=events,
            tree=project_tree(native_tree) if native_tree else None,
            native_tree_sha256=__import__("hashlib").sha256(tree[0].encode()).hexdigest() if tree else None,
            rooted=bool(tree),
            tree_scope=f"Three-species projection retaining native root and node identities. Inference used {len(cohort)} species.",
            support_semantics="Native duplication support; not bootstrap probability",
        )
        writer.write_table(
            pa.Table.from_pylist(
                [
                    dict(
                        group_id=payload["group_id"],
                        payload=gzip.compress(json.dumps(payload, separators=(",", ":")).encode(), mtime=0),
                    )
                ],
                schema=writer.schema,
            )
        )
        group_count += 1
    writer.close()
    db.close()
    if previous_members.is_file():
        old_members = {
            r["gene_id"]: (r["group_id"], r["assigned"]) for r in pq.read_table(previous_members).to_pylist()
        }
        old_pairs = set()
        for batch in pq.ParquetFile(base / "evolution_groups.parquet").iter_batches(batch_size=100):
            for row in batch.to_pylist():
                family = json.loads(gzip.decompress(row["payload"]))
                for pair in family["orthologs"]:
                    old_pairs.update(
                        tuple(sorted((a, b))) for a in pair["source_genes"] for b in pair["target_genes"]
                    )
    else:
        old_members = {}
        old_pairs = set()
    old_degrees = Counter(
        g for pair in old_pairs for g in [(pair[0], genes[pair[1]]["species"]), (pair[1], genes[pair[0]]["species"])]
    )
    new_degrees = Counter(
        g for pair in new_pairs for g in [(pair[0], genes[pair[1]]["species"]), (pair[1], genes[pair[0]]["species"])]
    )

    def kind(a, b):
        p = tuple(sorted((a, b)))
        return (
            "ortholog"
            if p in new_pairs
            else "paralog"
            if p in para_pairs
            else "family_member_unresolved"
            if native.get(a) == native.get(b)
            else "different_orthogroup"
        )

    def cardinality(pair, degrees):
        a, b = pair
        return (
            ("many" if degrees[(a, genes[b]["species"])] > 1 else "1")
            + ":"
            + ("many" if degrees[(b, genes[a]["species"])] > 1 else "1")
        )

    audit = output / "relationship-audit"
    audit.mkdir()
    pair_counts = Counter()
    shared_pairs = old_pairs & new_pairs
    with (audit / "ortholog-pairs.csv").open("w") as stream:
        w = csv.writer(stream)
        w.writerow(
            [
                "gene_a",
                "gene_b",
                "species_a",
                "species_b",
                "old_ortholog",
                "current_type",
                "old_multiplicity",
                "new_multiplicity",
            ]
        )
        for a, b in sorted(old_pairs | new_pairs):
            state = "shared" if (a, b) in shared_pairs else "live_only" if (a, b) in old_pairs else "current_only"
            pair_counts[state] += 1
            w.writerow(
                [
                    a,
                    b,
                    genes[a]["species"],
                    genes[b]["species"],
                    (a, b) in old_pairs,
                    kind(a, b),
                    cardinality((a, b), old_degrees) if (a, b) in old_pairs else "",
                    cardinality((a, b), new_degrees) if (a, b) in new_pairs else "",
                ]
            )
    with (audit / "memberships.csv").open("w") as stream:
        w = csv.writer(stream)
        w.writerow(["gene_id", "species", "old_group", "current_group", "old_assigned", "current_assigned"])
        for r in members:
            w.writerow(
                [
                    r["gene_id"],
                    r["species"],
                    old_members.get(r["gene_id"], ("", False))[0],
                    r["group_id"],
                    old_members.get(r["gene_id"], ("", False))[1],
                    r["assigned"],
                ]
            )
    denton_counts = Counter()
    manifest.pop("denton_association_audit_sha256", None)
    if denton:
        source_rows = pq.read_table(denton).to_pylist()
        with (audit / "denton-associations.csv").open("w") as stream:
            w = csv.writer(stream)
            w.writerow(
                ["source_row", "old_maize", "source_sv", "maize_v4", "old_status", "current_status", "current_types"]
            )
            for r in source_rows:
                types = [kind(g, r["source_sv"]) for g in r["maize_v4"] if g in native and r["source_sv"] in native]
                status = (
                    "unavailable_current_identifiers"
                    if not types
                    else "ambiguous_maize_crosswalk"
                    if len(r["maize_v4"]) > 1
                    else "supported_exact_pair"
                    if "ortholog" in types
                    else "not_predicted_ortholog"
                )
                denton_counts[status] += 1
                w.writerow(
                    [
                        r["source_row"],
                        r["old_maize"],
                        r["source_sv"],
                        json.dumps(r["maize_v4"]),
                        r["category"],
                        status,
                        json.dumps(types),
                    ]
                )
        manifest["denton_association_audit_sha256"] = sha(denton)
    report = dict(
        ortholog_pairs=dict(pair_counts),
        denton_associations=dict(denton_counts),
        genes=len(members),
        groups=group_count,
        same_species_paralog_pairs=sum(genes[a]["species"] == genes[b]["species"] for a, b in para_pairs),
        expression_used_for_classification=False,
    )
    (audit / "summary.json").write_text(json.dumps(report, indent=2))
    manifest.update(
        parent_release=manifest["release_id"],
        parent_manifest_sha256=sha(base / "manifest.json"),
        release_id=output.name,
        orthology_run=source["run_id"],
        relationship_contract=dict(
            schema_version=1,
            run_id=source["run_id"],
            species=sorted(CORE),
            inference_species_count=len(cohort),
            inference_species=inference_species,
            default_scope="direct_orthologs",
            source_index_sha256=source["index_sha256"],
        ),
        relationship_audit=report,
        curated_name_review=curated_name_review(pq.read_table(base / 'aliases.parquet').to_pylist(), members),
    )
    for file in [output / "evolution_members.parquet", output / "evolution_groups.parquet", *audit.iterdir()]:
        manifest["files"][str(file.relative_to(output))] = sha(file)
    provenance = evolution / "release.json"
    inference = output / "inference"
    inference.mkdir()
    for file in (provenance, evolution / "cohort.json"):
        if file.is_file():
            target = inference / file.name
            shutil.copy2(file, target)
            manifest["files"][target.relative_to(output).as_posix()] = sha(target)
    (output / "manifest.json").write_text(json.dumps(manifest, indent=2))
    validate(output)
    # An additive, offline SQL package; the old evidence and relationships are retained.
    delta = output / "relationship-package"
    delta.mkdir()
    (delta / "schema.sql").write_text(
        "CREATE TABLE wimp_evolution_members (gene_id VARCHAR(200) PRIMARY KEY,group_id VARCHAR(150) NOT NULL,KEY(group_id)) ENGINE=InnoDB ROW_FORMAT=COMPRESSED KEY_BLOCK_SIZE=8;\nCREATE TABLE wimp_evolution_groups (group_id VARCHAR(150) PRIMARY KEY,payload LONGBLOB NOT NULL) ENGINE=InnoDB ROW_FORMAT=COMPRESSED KEY_BLOCK_SIZE=8;\n"
    )
    chunks = Chunks(delta, 16 * 1024 * 1024)
    for name, table, fields in [
        ("evolution_members", "wimp_evolution_members", ["gene_id", "group_id"]),
        ("evolution_groups", "wimp_evolution_groups", ["group_id", "payload"]),
    ]:
        for batch in pq.ParquetFile(output / (name + ".parquet")).iter_batches(batch_size=100):
            vals = batch.to_pylist()
            chunks.write(
                "INSERT INTO "  # noqa: S608 -- offline release dump encodes data with literal()
                + table
                + " VALUES "
                + ",".join("(" + ",".join(literal(row[k]) for k in fields) + ")" for row in vals)
                + ";\n"
            )
    chunks.write(
        "INSERT INTO wimp_release VALUES ("  # noqa: S608 -- offline release dump encodes data with literal()
        + literal(manifest["release_id"])
        + ","
        + literal(json.dumps(manifest))
        + ");\n"
    )
    chunks.close()
    (delta / "BUILD.json").write_text(
        json.dumps(
            dict(
                release_id=manifest["release_id"],
                parent_release=manifest["parent_release"],
                files={p.name: sha(p) for p in delta.iterdir() if p.is_file()},
                activation="Not deployed; capacity and parity gates required",
            ),
            indent=2,
        )
    )
    return report


if __name__ == "__main__":
    p = argparse.ArgumentParser(description=__doc__)
    for name in ["base", "evolution", "output"]:
        p.add_argument("--" + name, type=Path, required=True)
    p.add_argument("--denton", type=Path)
    p.add_argument("--packed-homology", type=Path)
    a = p.parse_args()
    print(json.dumps(prepare(a.base, a.evolution, a.output, a.denton, a.packed_homology), indent=2))
