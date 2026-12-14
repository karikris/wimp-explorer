"""Versioned family retrieval; evolutionary evidence is computed offline."""

import gzip
import json
from pathlib import Path

import pyarrow.parquet as pq

from .identifiers import normalized
from .resources import packaged_text

LABELS = {
    "ortholog": "predicted ortholog",
    "paralog": "predicted paralog",
    "family_member_unresolved": "relationship unresolved",
}


_REFERENCE = json.loads(packaged_text("ten_plant_reference.json", "config/ten_plant_reference.json"))
REFERENCE_RUN = _REFERENCE["run_id"]
_REFERENCE_SPECIES = tuple(sorted(row["species"] for row in _REFERENCE["inputs"]))


class RelationshipIntegrityError(ValueError):
    """Release metadata or evolutionary family disagrees with the reference."""


def ten_plant_contract():
    """Return the frozen inference identity, independent of the expression species being displayed."""
    return dict(run_id=REFERENCE_RUN, source_index_sha256=_REFERENCE["index_sha256"],
                inference_species_count=len(_REFERENCE_SPECIES), inference_species=list(_REFERENCE_SPECIES))


def validate_relationship_contract(manifest):
    if "relationship_contract" not in manifest:
        return
    contract = manifest["relationship_contract"]
    species = contract.get("inference_species") if isinstance(contract, dict) else None
    if (not isinstance(species, list) or not all(isinstance(s, str) for s in species)
            or tuple(sorted(species)) != _REFERENCE_SPECIES
            or type(contract.get("inference_species_count")) is not int
            or contract["inference_species_count"] != len(_REFERENCE_SPECIES)
            or contract.get("run_id") != REFERENCE_RUN
            or contract.get("source_index_sha256") != _REFERENCE["index_sha256"]):
        raise RelationshipIntegrityError("Relationship contract differs from the authoritative ten-plant reference")


def curated_name_review(aliases, members):
    """Quarantine names spanning inferred families; keep exact identities accessible."""
    groups = {r["gene_id"]: r["group_id"] for r in members}
    names = {}
    for row in aliases:
        if row["method"] != "curated_symbol" or row["gene_id"] not in groups:
            continue
        key = normalized(row["alias"])
        names.setdefault(key, {}).setdefault(groups[row["gene_id"]], set()).add(row["gene_id"])
    return {
        key: {group: sorted(genes) for group, genes in sorted(families.items())}
        for key, families in sorted(names.items())
        if len(families) > 1
    }


def classify(payload, seed):
    orthologs = {}
    for row in payload["orthologs"]:
        if seed in row["source_genes"]:
            for gene in row["target_genes"]:
                orthologs[gene] = row["relation"]
    paralogs = {}
    for event in payload["duplications"]:
        others = event["right"] if seed in event["left"] else event["left"] if seed in event["right"] else []
        for gene in others:
            paralogs.setdefault(gene, []).append(dict(node=event["node"], support=event["support"], kind=event["kind"]))
    out = []
    for gene in payload["genes"]:
        gid = gene["gene_id"]
        kind = (
            "query"
            if gid == seed
            else "ortholog"
            if gid in orthologs
            else "paralog"
            if gid in paralogs
            else "family_member_unresolved"
        )
        out.append(
            dict(
                gene,
                source_gene=seed,
                relationship_type=kind,
                relationship="query / curated locus" if kind == "query" else LABELS[kind],
                ortholog_types=[orthologs[gid]] if gid in orthologs else [],
                duplication_evidence=paralogs.get(gid, []),
                run_id=payload["run_id"],
                group_id=payload["group_id"],
            )
        )
    return out


class Relationships:
    def __init__(self, release):
        self.path = Path(release)

    def expand(self, seeds):
        members = pq.read_table(
            self.path / "evolution_members.parquet", filters=[("gene_id", "in", list(seeds))]
        ).to_pylist()
        members.sort(key=lambda r: r["gene_id"])
        groups = {r["group_id"] for r in members}
        payloads = (
            {
                r["group_id"]: json.loads(gzip.decompress(r["payload"]))
                for r in pq.read_table(
                    self.path / "evolution_groups.parquet", filters=[("group_id", "in", sorted(groups))]
                ).to_pylist()
            }
            if groups
            else {}
        )
        for group in groups:
            family = payloads.get(group)
            if (not isinstance(group, str) or not group.startswith(REFERENCE_RUN + ":") or not isinstance(family, dict)
                    or family.get("group_id") != group or family.get("run_id") != REFERENCE_RUN):
                raise RelationshipIntegrityError("Relationship family differs from the authoritative ten-plant reference")
        typed = []
        for member in members:
            typed.extend(classify(payloads[member["group_id"]], member["gene_id"]))
        legacy = [
            dict(
                gene_id=r["source_gene"],
                related_gene_id=r["gene_id"],
                relation=r["ortholog_types"][0],
                group_id=r["group_id"],
            )
            for r in typed
            if r["relationship_type"] == "ortholog"
        ]
        return dict(
            typed_relationships=typed,
            relationships=legacy,
            group_ids=sorted(groups),
            gene_ids=sorted({r["gene_id"] for r in typed if r["relationship_type"] == "ortholog"} | set(seeds)),
            families=list(payloads.values()),
        )


def annotate(genes, context, seeds):
    for gene in genes:
        matches = [r for r in context["typed_relationships"] if r["gene_id"] == gene["gene_id"]]
        gene["relationship_by_seed"] = matches
        kinds = sorted({r["relationship"] for r in matches if r["source_gene"] != r["gene_id"]})
        gene["relationship"] = (
            "query / curated locus" if gene["gene_id"] in seeds else " / ".join(kinds) or "relationship unresolved"
        )
        gene["ortholog_types"] = sorted({v for r in matches for v in r["ortholog_types"]})
