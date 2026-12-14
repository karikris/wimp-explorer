"""Verify authoritative 10-plant OrthoFinder (deed24c3046dd8c8) provenance and manuscript loci."""

from __future__ import annotations

import argparse
from collections import Counter
import csv
import hashlib
import json
from pathlib import Path
import re
from typing import Any

import pyarrow.parquet as pq

from wimp.service import Store

EXPECTED_RUN_ID = "deed24c3046dd8c8"
EXPECTED_ORTHOFINDER_VERSION = "3.2"
EXPECTED_SPECIES_ORDER: tuple[str, ...] = ("Ag", "Ca", "Cp", "Pn", "Sb", "Si", "Ssp", "Sv", "Tt", "Zm")

REFERENCE_ASSEMBLY_METADATA: dict[str, dict[str, str]] = {
    "Ag": {
        "scientific_name": "Andropogon gerardii",
        "assembly": "AgerardiiHAP2 v1.0 (GCA_060683995.1)",
        "annotation_source": "NCBI GenBank JGI cultivar Kellogg1272 HAP2",
    },
    "Ca": {
        "scientific_name": "Cenchrus americanus",
        "assembly": "Tift23D2B1-P1-P5 (Figshare 21261129 v1)",
        "annotation_source": "Ramu et al. Tift_fil_prot.fa / Tift_fil.gff3 v1",
    },
    "Cp": {
        "scientific_name": "Cenchrus purpureus",
        "assembly": "CNCB GWH GWHAORA00000000",
        "annotation_source": "CNCB Genome Warehouse cv. Purple (2020-09-15)",
    },
    "Pn": {
        "scientific_name": "Paspalum notatum",
        "assembly": "IICAR_Pnotatum_1.0 (GCA_036689595.1)",
        "annotation_source": "NCBI GenBank Cayasta ecotype isolate R1",
    },
    "Sb": {
        "scientific_name": "Sorghum bicolor",
        "assembly": "Sorghum_bicolor_NCBIv3 (GCA_000003195.3)",
        "annotation_source": "Ensembl Plants release 63 (BTx623 gene set v3.1.1)",
    },
    "Si": {
        "scientific_name": "Setaria italica",
        "assembly": "Setaria_italica_v2.0 (GCA_000263155.2)",
        "annotation_source": "JGI Phytozome organism 312 annotation v2.2",
    },
    "Ssp": {
        "scientific_name": "Saccharum spontaneum",
        "assembly": "Sspon.HiC_chr_asm (GCA_003544955.1)",
        "annotation_source": "Ensembl Plants release 63 (AP85-441)",
    },
    "Sv": {
        "scientific_name": "Setaria viridis",
        "assembly": "Setaria_viridis_v2.0 (GCA_005286985.1)",
        "annotation_source": "Ensembl Plants release 63 (A10.1, JGI annotation)",
    },
    "Tt": {
        "scientific_name": "Themeda triandra",
        "assembly": "ThtriWBW_v1.0 (GCA_057662145.1)",
        "annotation_source": "NCBI GenBank University of Tasmania isolate JB-2026",
    },
    "Zm": {
        "scientific_name": "Zea mays",
        "assembly": "B73 RefGen_v4 (GCA_000005005.6)",
        "annotation_source": "Ensembl Plants release 47 (B73_RefGen_v4)",
    },
}

MANUSCRIPT_NUCLEAR_LOCI: tuple[tuple[str, str, str], ...] = (
    ("SEVIR.1G000100", "Sv", "paper Methods direct ortholog anchor (OG0017354)"),
    ("Sobic.003G328100", "Sb", "paper Methods direct ortholog target (OG0017354)"),
    ("SEVIR.4G143500", "Sv", "paper Methods & landing-genes.json PEPC (OG0018424)"),
    ("SEVIR.3G276100", "Sv", "paper Methods & landing-genes.json RBCS (OG0001040)"),
    ("SEVIR.1G016600", "Sv", "paper Methods & landing-genes.json PetC (OG0015488)"),
    ("SEVIR.6G259600", "Sv", "plot-code-spellings.json PGR5 (OG0012283)"),
    ("Zm00001d046170", "Zm", "curation/gene_names.json PEPC1 (OG0018424)"),
    ("Zm00001d031850", "Zm", "curated PGR5 maize locus (OG0012283)"),
)

MANUSCRIPT_PLASTID_LOCI: tuple[tuple[str, str], ...] = (
    ("ZemaCp032", "curation/gene_names.json rbcL plastid locus"),
    ("ZemaCp092", "paper Methods ndhH plastid locus"),
)

MANUSCRIPT_EXPECTED_FAMILIES: dict[str, str] = {
    "SEVIR.1G000100": f"{EXPECTED_RUN_ID}:OG0017354",
    "Sobic.003G328100": f"{EXPECTED_RUN_ID}:OG0017354",
    "SEVIR.4G143500": f"{EXPECTED_RUN_ID}:OG0018424",
    "Zm00001d046170": f"{EXPECTED_RUN_ID}:OG0018424",
    "SEVIR.3G276100": f"{EXPECTED_RUN_ID}:OG0001040",
    "SEVIR.1G016600": f"{EXPECTED_RUN_ID}:OG0015488",
    "SEVIR.6G259600": f"{EXPECTED_RUN_ID}:OG0012283",
    "Zm00001d031850": f"{EXPECTED_RUN_ID}:OG0012283",
}


def sha256_file(path: Path) -> str:
    with path.open("rb") as handle:
        return hashlib.file_digest(handle, "sha256").hexdigest()


def _parse_sha256_manifest(path: Path) -> dict[str, str]:
    entries: dict[str, str] = {}
    for line in path.read_text(encoding="utf-8").splitlines():
        parts = line.strip().split(maxsplit=1)
        if len(parts) == 2:
            entries[parts[1].strip()] = parts[0].strip()
    return entries


def _live_proteome_rows(path: Path) -> list[dict[str, str]]:
    """Read the live cohort, accepting the historical TSV's explicit absence marker."""
    with path.open(encoding="utf-8", newline="") as handle:
        return [row for row in csv.DictReader(handle, delimiter="\t") if row["live_ten_sha256"] != "-"]


def _parse_species_ids(path: Path) -> dict[int, str]:
    out: dict[int, str] = {}
    for line in path.read_text(encoding="utf-8").splitlines():
        if not line.strip():
            continue
        idx_str, fname = line.split(":", 1)
        out[int(idx_str.strip())] = fname.strip()
    return out


def verify_tracked_provenance(repo: Path) -> dict[str, Any]:
    """Verify the tracked 10-plant reference manifest, checksums, OrthoFinder log, and SequenceIDs."""
    ref = json.loads((repo / "config/ten_plant_reference.json").read_text(encoding="utf-8"))
    live_rows = _live_proteome_rows(repo / "orthofinder/proteome-checksums.tsv")
    live_fasta_counts = Counter(row["input_fasta"] for row in live_rows)
    checksum_tsv = {row["input_fasta"]: row for row in live_rows}
    file_hashes = _parse_sha256_manifest(repo / "orthofinder/orthofinder-files.sha256")

    base_dir = repo / "orthofinder/current-10-plants/Results_cohort"
    log_path = base_dir / "Log.txt"
    citation_path = base_dir / "Citation.txt"
    species_ids_path = base_dir / "WorkingDirectory/SpeciesIDs.txt"
    seq_ids_path = base_dir / "WorkingDirectory/SequenceIDs.txt"

    actual_output_hashes = {
        "current-10-plants/Results_cohort/Citation.txt": sha256_file(citation_path),
        "current-10-plants/Results_cohort/Log.txt": sha256_file(log_path),
        "current-10-plants/Results_cohort/WorkingDirectory/SequenceIDs.txt": sha256_file(seq_ids_path),
        "current-10-plants/Results_cohort/WorkingDirectory/SpeciesIDs.txt": sha256_file(species_ids_path),
    }

    output_hashes_match_sha256_file = all(
        file_hashes.get(rel) == actual for rel, actual in actual_output_hashes.items()
    )
    native_log_matches_ref = actual_output_hashes["current-10-plants/Results_cohort/Log.txt"] == ref["native_log_sha256"]

    # Parse Log.txt without copying host directory paths into the receipt.
    log_text = log_path.read_text(encoding="utf-8")
    version_match = re.search(r"Started OrthoFinder version ([0-9.]+)", log_text)
    search_match = re.search(r"Search program:\s*(\S+)", log_text)
    msa_match = re.search(r"MSA program:\s*(\S+)", log_text)
    tree_match = re.search(r"Tree program:\s*(\S+)", log_text)
    matrix_match = re.search(r"Scoring matrix:\s*(\S+)", log_text)
    gap_open_match = re.search(r"Gap open:\s*(\d+)", log_text)
    gap_ext_match = re.search(r"Gap extend:\s*(\d+)", log_text)

    log_species: dict[int, str] = {}
    for m in re.finditer(r"^(\d+):\s+(\S+\.fa)\s*$", log_text, re.MULTILINE):
        log_species[int(m.group(1))] = m.group(2)

    species_ids = _parse_species_ids(species_ids_path)
    expected_species_map = {idx: f"{sp}.fa" for idx, sp in enumerate(EXPECTED_SPECIES_ORDER)}

    # Stream all 479,044 SequenceIDs entries and check per-species counts + manuscript locus presence.
    seq_counts: Counter[int] = Counter()
    malformed_lines = 0
    wanted_headers = {
        (EXPECTED_SPECIES_ORDER.index(sp), locus): locus
        for locus, sp, _ in MANUSCRIPT_NUCLEAR_LOCI
    }
    plastid_ids = {locus for locus, _ in MANUSCRIPT_PLASTID_LOCI}
    found_nuclear: dict[str, str] = {}
    found_plastid: list[str] = []

    with seq_ids_path.open(encoding="utf-8") as handle:
        for raw_line in handle:
            line = raw_line.strip()
            if not line:
                continue
            if ":" not in line or "_" not in line.split(":", 1)[0]:
                malformed_lines += 1
                continue
            seq_key, header = line.split(":", 1)
            sp_idx = int(seq_key.split("_", 1)[0])
            seq_counts[sp_idx] += 1
            header = header.strip()
            bare = header.split("__", 1)[1] if "__" in header else header
            if (sp_idx, bare) in wanted_headers:
                found_nuclear[wanted_headers[(sp_idx, bare)]] = seq_key.strip()
            if bare in plastid_ids:
                found_plastid.append(header)

    proteomes: list[dict[str, Any]] = []
    all_proteomes_match = True
    for idx, entry in enumerate(ref["inputs"]):
        sp = entry["species"]
        fasta_name = f"{sp}.fa"
        tsv_row = checksum_tsv.get(fasta_name, {})
        tsv_sha = tsv_row.get("live_ten_sha256")
        tsv_loci = int(tsv_row["loci"]) if tsv_row.get("loci", "").isdigit() else None
        seq_count = seq_counts.get(idx, 0)
        matched = (
            tsv_sha == entry["sha256"]
            and tsv_loci == entry["genes"]
            and seq_count == entry["genes"]
            and species_ids.get(idx) == fasta_name
        )
        all_proteomes_match = all_proteomes_match and matched
        meta = REFERENCE_ASSEMBLY_METADATA.get(sp, {})
        proteomes.append(
            {
                "species_index": idx,
                "species": sp,
                "fasta": fasta_name,
                "scientific_name": meta.get("scientific_name"),
                "assembly": meta.get("assembly"),
                "annotation_source": meta.get("annotation_source"),
                "reference_id": entry["reference_id"],
                "genes": entry["genes"],
                "sequence_ids_count": seq_count,
                "fasta_sha256": entry["sha256"],
                "matches_checksum_tsv_and_sequence_ids": matched,
            }
        )

    retired_hybrid_excluded = (
        "SacHybrid.fa" not in live_fasta_counts
        and "SacHybrid.fa" not in species_ids.values()
        and "SacHybrid.fa" not in log_species.values()
    )

    checks = {
        "run_id_is_authoritative_ten_plant": ref["run_id"] == EXPECTED_RUN_ID,
        "orthofinder_version_matches_log": (
            ref["orthofinder_version"] == EXPECTED_ORTHOFINDER_VERSION
            and version_match is not None
            and version_match.group(1) == EXPECTED_ORTHOFINDER_VERSION
        ),
        "log_run_completed": "OrthoFinder run completed" in log_text,
        "log_run_id_matches": EXPECTED_RUN_ID in log_text,
        "exact_ten_species_in_species_ids_and_log": (
            species_ids == expected_species_map and log_species == expected_species_map
        ),
        "exact_ten_reference_inputs": tuple(entry["species"] for entry in ref["inputs"]) == EXPECTED_SPECIES_ORDER,
        "exact_ten_live_proteome_rows": live_fasta_counts == Counter(expected_species_map.values()),
        "retired_hybrid_excluded_from_cohort": retired_hybrid_excluded,
        "all_ten_proteomes_match_counts_and_checksums": all_proteomes_match,
        "total_proteins_479044": sum(p["genes"] for p in proteomes) == 479044 and sum(seq_counts.values()) == 479044,
        "sequence_ids_zero_malformed_lines": malformed_lines == 0,
        "output_hashes_match_sha256_manifest": output_hashes_match_sha256_file,
        "native_log_sha256_matches_reference": native_log_matches_ref,
        "manuscript_nuclear_loci_present_in_sequence_ids": len(found_nuclear) == len(MANUSCRIPT_NUCLEAR_LOCI),
        "manuscript_plastid_loci_absent_from_nuclear_orthofinder": not found_plastid,
    }

    return {
        "passed": all(checks.values()),
        "checks": checks,
        "run_id": ref["run_id"],
        "indexer_commit": ref["indexer_commit"],
        "orthofinder_version": ref["orthofinder_version"],
        "programs": {
            "search": search_match.group(1) if search_match else None,
            "msa": msa_match.group(1) if msa_match else None,
            "tree": tree_match.group(1) if tree_match else None,
            "scoring_matrix": matrix_match.group(1) if matrix_match else None,
            "gap_open": int(gap_open_match.group(1)) if gap_open_match else None,
            "gap_extend": int(gap_ext_match.group(1)) if gap_ext_match else None,
        },
        "pinned_digests": {
            "index_sha256": ref["index_sha256"],
            "native_log_sha256": ref["native_log_sha256"],
            "orthofinder_species_tree_sha256": ref["orthofinder_species_tree_sha256"],
            "homology_build_sha256": ref["homology_build_sha256"],
            "science_manifest_sha256": ref["science_manifest_sha256"],
            "projection_sha256": ref["projection_sha256"],
        },
        "tracked_output_hashes": actual_output_hashes,
        "total_proteins": sum(p["genes"] for p in proteomes),
        "proteomes": proteomes,
        "manuscript_sequence_id_checks": {
            "nuclear_loci_found": dict(sorted(found_nuclear.items())),
            "plastid_loci_in_nuclear_input": found_plastid,
        },
    }


def verify_release_manuscript_claims(repo: Path, release: Path) -> dict[str, Any]:
    """Verify authoritative 10-plant release contract and manuscript homology claims via Store."""
    ref = json.loads((repo / "config/ten_plant_reference.json").read_text(encoding="utf-8"))
    manifest = json.loads((release / "manifest.json").read_text(encoding="utf-8"))
    contract = manifest.get("relationship_contract") or {}

    groups_count = pq.read_metadata(release / "evolution_groups.parquet").num_rows
    members_count = pq.read_metadata(release / "evolution_members.parquet").num_rows

    store = Store(release, pooled=True)
    try:
        # 1. Verify the paper Methods direct ortholog edge: SEVIR.1G000100 -> Sobic.003G328100 in OG0017354
        edge_ctx = store.relationship_context(["SEVIR.1G000100"])
        edge_matches = [
            r
            for r in edge_ctx["relationships"]
            if r["gene_id"] == "SEVIR.1G000100"
            and r["related_gene_id"] == "Sobic.003G328100"
            and r["group_id"] == f"{EXPECTED_RUN_ID}:OG0017354"
        ]

        # 2. Verify every manuscript nuclear locus maps to its exact 10-plant orthogroup
        locus_families: dict[str, list[str]] = {}
        for locus in sorted(MANUSCRIPT_EXPECTED_FAMILIES):
            ctx = store.relationship_context([locus])
            locus_families[locus] = list(ctx["group_ids"])

        # 3. Verify curated PGRL1alpha (OG0008040) vs PGRL1beta (OG0010318) & tAPX vs sAPX paralog separation
        paralog_checks: dict[str, dict[str, Any]] = {}
        for left, right in (("PGRL1alpha", "PGRL1beta"), ("tAPX", "sAPX")):
            left_genes = sorted({r["gene_id"] for r in store.resolve(left)["candidates"]})
            right_genes = sorted({r["gene_id"] for r in store.resolve(right)["candidates"]})
            left_ctx = store.relationship_context(left_genes) if left_genes else {"relationships": [], "group_ids": []}
            right_ctx = store.relationship_context(right_genes) if right_genes else {"relationships": [], "group_ids": []}
            cross_orthologs = sorted({r["related_gene_id"] for r in left_ctx["relationships"]}.intersection(right_genes))
            paralog_checks[f"{left}_vs_{right}"] = {
                "left_genes": left_genes,
                "right_genes": right_genes,
                "left_groups": left_ctx["group_ids"],
                "right_groups": right_ctx["group_ids"],
                "cross_ortholog_edges": cross_orthologs,
                "separated": bool(left_genes and right_genes and not cross_orthologs),
            }

        # 4. Verify plastid loci (rbcL ZemaCp032, ndhH ZemaCp092) are organellar and excluded from nuclear orthogroups
        plastid_checks: dict[str, dict[str, Any]] = {}
        for locus, note in MANUSCRIPT_PLASTID_LOCI:
            rows = store.query("SELECT gene_id, species, compartment FROM genes WHERE gene_id = ?", [locus])
            ctx = store.relationship_context([locus])
            plastid_checks[locus] = {
                "note": note,
                "present_in_genes": len(rows) == 1,
                "compartment": rows[0]["compartment"] if rows else None,
                "evolutionary_groups": ctx["group_ids"],
                "relationships_count": len(ctx["relationships"]),
                "organellar_and_isolated": (
                    len(rows) == 1
                    and rows[0]["compartment"] == "organellar"
                    and not ctx["group_ids"]
                    and not ctx["relationships"]
                ),
            }
    finally:
        store.close()

    checks = {
        "contract_run_id_matches": contract.get("run_id") == EXPECTED_RUN_ID,
        "contract_index_sha256_matches_reference": contract.get("source_index_sha256") == ref["index_sha256"],
        "contract_inference_species_is_exact_ten": (
            contract.get("inference_species_count") == 10
            and tuple(sorted(contract.get("inference_species", ()))) == EXPECTED_SPECIES_ORDER
        ),
        "served_families_39353": groups_count == 39353,
        "materials_methods_sevir_sobic_og0017354_edge_verified": len(edge_matches) == 1,
        "all_manuscript_loci_match_expected_ten_plant_families": all(
            locus_families.get(locus) == [expected_group]
            for locus, expected_group in MANUSCRIPT_EXPECTED_FAMILIES.items()
        ),
        "pgrl1_alpha_og0008040_and_beta_og0010318_verified": (
            f"{EXPECTED_RUN_ID}:OG0008040" in paralog_checks["PGRL1alpha_vs_PGRL1beta"]["left_groups"]
            and f"{EXPECTED_RUN_ID}:OG0010318" in paralog_checks["PGRL1alpha_vs_PGRL1beta"]["right_groups"]
        ),
        "paralog_pairs_separated": all(info["separated"] for info in paralog_checks.values()),
        "plastid_loci_isolated_from_nuclear_orthology": all(
            info["organellar_and_isolated"] for info in plastid_checks.values()
        ),
    }

    return {
        "passed": all(checks.values()),
        "checks": checks,
        "release_id": manifest["release_id"],
        "manifest_sha256": sha256_file(release / "manifest.json"),
        "relationship_contract": {
            "run_id": contract.get("run_id"),
            "source_index_sha256": contract.get("source_index_sha256"),
            "inference_species_count": contract.get("inference_species_count"),
            "inference_species": contract.get("inference_species"),
        },
        "served_family_count": groups_count,
        "served_member_count": members_count,
        "materials_methods_edge": edge_matches[0] if edge_matches else None,
        "manuscript_locus_families": locus_families,
        "paralog_separation": paralog_checks,
        "plastid_isolation": plastid_checks,
    }


def main(argv: list[str] | None = None) -> int:
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--repo", type=Path, default=Path(__file__).resolve().parents[1])
    parser.add_argument(
        "--release",
        type=Path,
        default=None,
        help="Optional release directory containing authoritative 10-plant evolution_*.parquet tables",
    )
    parser.add_argument(
        "--output",
        type=Path,
        default=None,
        help="Optional JSON receipt output path",
    )
    args = parser.parse_args(argv)
    repo = args.repo.resolve()

    provenance = verify_tracked_provenance(repo)
    report: dict[str, Any] = {
        "schema_version": 1,
        "scope": "authoritative_ten_plant_orthofinder_provenance_and_manuscript_loci",
        "passed": provenance["passed"],
        "tracked_provenance": provenance,
    }
    if args.release is not None:
        release_report = verify_release_manuscript_claims(repo, args.release.resolve())
        report["release_manuscript_verification"] = release_report
        report["passed"] = provenance["passed"] and release_report["passed"]

    rendered = json.dumps(report, indent=2, sort_keys=False) + "\n"
    if args.output is not None:
        args.output.parent.mkdir(parents=True, exist_ok=True)
        args.output.write_text(rendered, encoding="utf-8")
    print(
        json.dumps(
            {
                "passed": report["passed"],
                "tracked_checks": provenance["checks"],
                **(
                    {"release_checks": report["release_manuscript_verification"]["checks"]}
                    if "release_manuscript_verification" in report
                    else {}
                ),
            },
            indent=2,
        )
    )
    return 0 if report["passed"] else 1


if __name__ == "__main__":
    raise SystemExit(main())
