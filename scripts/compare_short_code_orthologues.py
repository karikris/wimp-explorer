"""Compare every WIMP locus with an assigned short code to all its direct core-plant orthologues."""

import argparse
import csv
import hashlib
import json
import re
import sqlite3
import tempfile
from collections import Counter, defaultdict
from contextlib import closing
from dataclasses import dataclass
from pathlib import Path

from wimp.annotation_catalogue import DISPLAY_PRIORITY, SOURCES
from wimp.relationships import validate_relationship_contract


SHORT_CODE = re.compile(r"(?=[A-Za-z0-9]*[A-Za-z])[A-Za-z0-9]{2,5}")
SCOPES = ("all_codes", "numbered_codes")
PLANTS = {"Zm": "Maize", "Sb": "Sorghum", "Sv": "Setaria viridis"}
STATUSES = ("identical", "partial_overlap", "different", "missing")
SOURCE_ORDER = [SOURCES[col] for col in DISPLAY_PRIORITY] + ["WIMP curated"]


@dataclass(frozen=True, slots=True)
class Codes:
    all_codes: frozenset
    numbered_codes: frozenset
    names: str
    sources: str


EMPTY = Codes(frozenset(), frozenset(), "", "{}")


def assignments(row):
    """Use complete assigned values, preserving source spelling for review."""
    candidates = [(row[column], SOURCES[column]) for column in DISPLAY_PRIORITY]
    candidates.extend((row[name], row[name + "_source"]) for name in ("symbol", "gene_name"))
    result = defaultdict(set)
    for raw_value, source in candidates:
        value = (raw_value or "").strip()
        if SHORT_CODE.fullmatch(value):
            if source not in SOURCE_ORDER:
                raise ValueError(f"Unknown short-code source at {row['gene_id']}: {source!r}")
            result[value].add(source)
    return result


def numbered(code):
    return any(char.isdigit() for char in code)


def read_catalogue(db):
    genes, codes, coverage = {}, {}, Counter()
    for row in db.execute("SELECT g.species, v.* FROM ann_gene g JOIN ann_values v USING(gene_id) ORDER BY v.gene_id"):
        gene, species = row["gene_id"], row["species"]
        if species not in PLANTS:
            raise ValueError(f"Unexpected core species at {gene}: {species}")
        genes[gene] = (species, row["display_label"] or "")
        by_name = assignments(row)
        if not by_name:
            continue
        normal = frozenset(name.upper() for name in by_name)
        digit_codes = frozenset(name for name in normal if numbered(name))
        codes[gene] = Codes(
            normal,
            digit_codes,
            " | ".join(sorted(by_name)),
            json.dumps({key: sorted(val) for key, val in by_name.items()}, sort_keys=True),
        )
        for scope in SCOPES:
            sources = {
                source for name, group in by_name.items() for source in group if scope == "all_codes" or numbered(name)
            }
            for source in sources:
                coverage[species, source, scope] += 1
    return genes, codes, coverage


def status(left, right):
    if not left and not right:
        return "neither_coded"
    if not left or not right:
        return "missing"
    if left == right:
        return "identical"
    if left.isdisjoint(right):
        return "different"
    return "partial_overlap"


def compare_pairs(db, genes, codes, folder):
    # ann_edge stores both directions. Validate symmetry before using each biological pair once.
    asymmetric = db.execute("""
        SELECT a, b FROM ann_edge e WHERE a=b OR NOT EXISTS
          (SELECT 1 FROM ann_edge r WHERE r.a=e.b AND r.b=e.a) LIMIT 1
    """).fetchone()
    if asymmetric:
        raise ValueError(f"Self edge or missing reverse edge at {tuple(asymmetric)}")
    counts = {scope: {gene: Counter() for gene, values in codes.items() if getattr(values, scope)} for scope in SCOPES}
    pair_counts = {scope: Counter() for scope in SCOPES}
    with (folder / "direct-orthologue-pairs.csv").open("w", newline="") as stream:
        writer = csv.writer(stream)
        writer.writerow(
            (
                "gene_a",
                "species_a",
                "codes_a",
                "display_label_a",
                "gene_b",
                "species_b",
                "codes_b",
                "display_label_b",
                "all_codes_status",
                "shared_codes_uppercase",
                "numbered_codes_status",
            )
        )
        for a, b in db.execute("SELECT a, b FROM ann_edge WHERE a < b ORDER BY a, b"):
            species_a, label_a = genes[a]
            species_b, label_b = genes[b]
            if species_a == species_b:
                raise ValueError(f"Expected a cross-species pair: {a}, {b}")
            left, right = codes.get(a, EMPTY), codes.get(b, EMPTY)
            results = []
            for scope in SCOPES:
                a_values, b_values = getattr(left, scope), getattr(right, scope)
                result = status(a_values, b_values)
                results.append(result)
                pair_counts[scope][result] += 1
                if a_values:
                    counts[scope][a][result] += 1
                if b_values:
                    counts[scope][b][result] += 1
            if results[0] != "neither_coded":
                shared = " | ".join(sorted(left.all_codes & right.all_codes))
                writer.writerow(
                    (
                        a,
                        species_a,
                        left.names,
                        label_a,
                        b,
                        species_b,
                        right.names,
                        label_b,
                        results[0],
                        shared,
                        results[1],
                    )
                )
    return counts, pair_counts


def tally(genes, counts):
    metrics = (
        "coded_genes",
        "no_direct_orthologue",
        "all_partners_share_a_code",
        "any_different",
        "any_missing",
        "both_different_and_missing",
        "different_or_missing",
        "any_partial_overlap",
        "any_unequal_sets_or_missing",
    )
    totals = {place: dict.fromkeys(metrics, 0) for place in (*PLANTS, "All")}
    for gene, partners in counts.items():
        different, missing, partial = (bool(partners[k]) for k in ("different", "missing", "partial_overlap"))
        flags = (
            True,
            not partners,
            bool(partners) and not (different or missing),
            different,
            missing,
            different and missing,
            different or missing,
            partial,
            different or missing or partial,
        )
        for place in (genes[gene][0], "All"):
            for metric, flag in zip(metrics, flags, strict=True):
                totals[place][metric] += flag
    for data in totals.values():
        if (
            data["any_different"] + data["any_missing"] - data["both_different_and_missing"]
            != data["different_or_missing"]
            or data["coded_genes"]
            != data["no_direct_orthologue"] + data["all_partners_share_a_code"] + data["different_or_missing"]
        ):
            raise ValueError("Unique-gene totals do not reconcile")
    return totals


def write_gene_files(folder, genes, codes, counts, coverage):
    with (folder / "coded-genes.csv").open("w", newline="") as stream:
        writer = csv.writer(stream)
        fields = ("direct_orthologues", *STATUSES, "different_or_missing")
        writer.writerow(
            (
                "gene_id",
                "species",
                "display_label",
                "short_codes",
                "code_sources_json",
                *(f"{scope}_{field}" for scope in SCOPES for field in fields),
            )
        )
        for gene, value in codes.items():
            species, label = genes[gene]
            row = [gene, species, label, value.names, value.sources]
            for scope in SCOPES:
                partners = counts[scope].get(gene)
                if partners is None:
                    row.extend([""] * len(fields))
                else:
                    row.extend(
                        (
                            partners.total(),
                            *(partners[k] for k in STATUSES),
                            int(bool(partners["different"] or partners["missing"])),
                        )
                    )
            writer.writerow(row)
    gene_totals = Counter(species for species, _ in genes.values())
    with (folder / "source-coverage.csv").open("w", newline="") as stream:
        writer = csv.writer(stream)
        writer.writerow(("source", "species", "catalogue_genes", *SCOPES))
        for source in (*SOURCE_ORDER, "Any source"):
            for place in (*PLANTS, "All"):
                plants = PLANTS if place == "All" else (place,)
                if source == "Any source":
                    amounts = [sum(genes[g][0] in plants for g in counts[scope]) for scope in SCOPES]
                else:
                    amounts = [sum(coverage[p, source, scope] for p in plants) for scope in SCOPES]
                writer.writerow((source, place, sum(gene_totals[p] for p in plants), *amounts))


def run(release, output, expect_coded_genes=None):
    manifest = json.loads((release / "manifest.json").read_text())
    validate_relationship_contract(manifest)
    contract = manifest["relationship_contract"]
    if (
        set(contract["species"]) != set(PLANTS)
        or contract["default_scope"] != "direct_orthologs"
    ):
        raise ValueError("Expected the ten-plant reference with direct orthologues for the three WIMP species")
    db_path = (release / "annotations.sqlite").resolve(strict=True)
    with db_path.open("rb") as stream:
        checksum = hashlib.file_digest(stream, "sha256").hexdigest()
    if checksum != manifest["files"]["annotations.sqlite"]:
        raise ValueError("Annotation catalogue checksum differs from its release manifest")
    if output.exists():
        raise FileExistsError(f"Output directory already exists: {output}")
    output.parent.mkdir(parents=True, exist_ok=True)
    print(f"Verified {manifest['release_id']}. Reading the locus catalogue.", flush=True)
    with tempfile.TemporaryDirectory(dir=output.parent, prefix=f".{output.name}-") as temp:
        folder = Path(temp) / "results"
        folder.mkdir()
        with closing(sqlite3.connect(db_path.as_uri() + "?mode=ro", uri=True)) as db:
            db.row_factory = sqlite3.Row
            genes, codes, coverage = read_catalogue(db)
            catalogue_counts = [
                db.execute(f"SELECT COUNT(*) FROM {table}").fetchone()[0] for table in ("ann_gene", "ann_values")  # noqa: S608 -- fixed annotation table enumeration
            ]
            if any(n != len(genes) for n in (*catalogue_counts, manifest["gene_count"])):
                raise ValueError("Catalogue genes and annotation rows do not reconcile")
            if expect_coded_genes is not None and len(codes) != expect_coded_genes:
                raise ValueError(f"Expected {expect_coded_genes:,} coded genes, found {len(codes):,}")
            print(f"Resolved {len(codes):,} coded genes. Comparing direct orthologues.", flush=True)
            counts, pairs = compare_pairs(db, genes, codes, folder)
        write_gene_files(folder, genes, codes, counts, coverage)
        total_pairs = pairs["all_codes"].total()
        for scope in SCOPES:
            incidents = sum(2 * pairs[scope][s] for s in ("identical", "partial_overlap", "different"))
            if sum(c.total() for c in counts[scope].values()) != incidents + pairs[scope]["missing"]:
                raise ValueError(f"Gene and pair incidences do not reconcile for {scope}")
        summary = {
            "release_id": manifest["release_id"],
            "orthofinder_run_id": contract["run_id"],
            "annotation_sqlite_sha256": checksum,
            "catalogue_genes": len(genes),
            "direct_pairs": total_pairs,
            "short_code_definition": "An entire assigned value of 2–5 ASCII letters or digits with at least one letter.",
            "numbered_codes_definition": "Short codes that also contain at least one digit.",
            "different": "Both genes have eligible codes and share none after case normalisation.",
            "missing": "A confirmed direct orthologue has no eligible code in the corresponding scope.",
            "partial_overlap": "The genes share at least one code and also carry additional unshared codes.",
            "pairs": {scope: {key: pairs[scope][key] for key in (*STATUSES, "neither_coded")} for scope in SCOPES},
            "genes": {scope: tally(genes, counts[scope]) for scope in SCOPES},
        }
        (folder / "summary.json").write_text(json.dumps(summary, indent=2) + "\n")
        folder.rename(output)
    print(json.dumps(summary["genes"]["all_codes"]["All"], indent=2))
    print(f"Completed. Results in {output}", flush=True)
    return summary


if __name__ == "__main__":
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("release", type=Path, help="Release directory with manifest.json and annotations.sqlite")
    parser.add_argument("output", type=Path, help="New directory for the CSV files and summary.json")
    parser.add_argument("--expect-coded-genes", type=int, help="Stop if the resolved cohort size differs")
    run(**vars(parser.parse_args()))
