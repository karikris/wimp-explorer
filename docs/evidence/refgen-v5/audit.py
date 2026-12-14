"""Reproduce the December 2 WIMP/RefGen_v5 crosswalk audit from the pinned input files."""

import argparse
import csv
import gzip
import hashlib
import io
import json
import re
from collections import Counter, defaultdict
from pathlib import Path
from urllib.parse import urlencode
from urllib.request import urlopen

import pyarrow.parquet as pq


ROOT = Path(__file__).resolve().parents[3]
HERE = Path(__file__).resolve().parent
BASE = "https://download.maizegdb.org/"
V4 = "Zm-B73-REFERENCE-GRAMENE-4.0"
V5 = "Zm-B73-REFERENCE-NAM-5.0"
V4FILE = f"{BASE}{V4}/{V4}"
V5FILE = f"{BASE}{V5}/{V5}"
XREF = f"{BASE}Pan-genes/B73_gene_xref/"
MINE_QUERY = ('<query model="genomic" view="Gene.primaryIdentifier Gene.aliases.identifier Gene.aliases.source" '
              'sortOrder="Gene.primaryIdentifier asc Gene.aliases.identifier asc"><constraint path="Gene.aliases.source" '
              'op="=" value="AGPv4_Zm00001d.2" code="A" /></query>')
SOURCES = {
    "B73v4_to_B73v5.tsv": XREF + "B73v4_to_B73v5.tsv",
    "B73v5_to_B73v4.tsv": XREF + "B73v5_to_B73v4.tsv",
    "B73v3_to_B73v5.tsv": XREF + "B73v3_to_B73v5.tsv",
    "v4GO.gz": f"{BASE}{V4}/Zm-B73-REFERNECE-GRAMENE-4.0-GMs-GOTerms.csv.gz",
    "v5GO.gz": V5FILE + "-GMs-GOTerms.csv.gz",
    "v5loci.gz": V5FILE + "_Zm00001eb.1.genemodel_locus.txt.gz",
    "v4genes.fai": V4FILE + ".fa.gz.fai",
    "v5genes.fai": V5FILE + ".fa.gz.fai",
    "v4gff.gz": V4FILE + "_Zm00001d.2.gff3.gz",
    "v5gff.gz": V5FILE + "_Zm00001eb.1.gff3.gz",
    "v5ncgff.gz": V5FILE + "_Zm00001eb.1.nc.gff3.gz",
    "v5canonical.gz": V5FILE + "_Zm00001eb.1.canonical_transcripts.gz",
    "v5protein.gz": V5FILE + "_Zm00001eb.1.protein.fa.gz",
    "maizemine-aliases.tsv": "https://maizemine.rnet.missouri.edu/maizemine/service/query/results?"
                            + urlencode({"query": MINE_QUERY, "format": "tab"}),
}
STRICT = "reciprocal_1_to_1"
MISSING = {"", "NULL", "-"}


def digest(path):
    with path.open("rb") as stream:
        return hashlib.file_digest(stream, "sha256").hexdigest()


def xref(path):
    records = {}
    with path.open() as stream:
        for gene, targets in csv.reader(stream, delimiter="\t"):
            assert gene and gene not in records
            records[gene] = {target for target in targets.split(",") if target}
    return records


def mapping_class(gene, forward, reverse):
    if gene not in forward:
        return "absent_from_forward_file"
    targets = forward[gene]
    if not targets:
        return "blank_target"
    shared = any(len(reverse[target]) > 1 for target in targets)
    if len(targets) == 1:
        return "many_v4_to_one_v5" if shared else STRICT
    return "multiple_v5_with_shared_target" if shared else "one_v4_to_multiple_v5"


def annotations(path):
    symbols = defaultdict(set)
    fields = defaultdict(set)
    with gzip.open(path, "rt") as stream:
        for row in csv.DictReader(stream):
            gene = row["gene_model"]
            if not re.fullmatch(r"Zm00001(?:d|eb)\d{6}", gene):
                continue
            fields["models"].add(gene)
            for key in ("locus_symbol", "locus_name", "gene_products"):
                value = row[key].strip()
                if value not in MISSING:
                    fields[key].add(gene)
                    if key == "locus_symbol":
                        symbols[gene].add(value)
            if re.search(r"GO:\d{7}", row["obo_terms"]):
                fields["GO"].add(gene)
    return symbols, fields


def structures(path):
    types = Counter()
    gene_types = Counter()
    models = {}
    mrnas = Counter()
    with gzip.open(path, "rt") as stream:
        for line in stream:
            if line.startswith("##FASTA"):
                break
            # The downloaded noncoding GFF prefixes its four header lines with "chr".
            if line.startswith(("#", "chr#")) or not line.strip():
                continue
            chrom, _, kind, start, end, _, strand, _, attributes = line.rstrip("\n").split("\t")
            types[kind] += 1
            if kind == "mRNA":
                parent = re.search(r"(?:^|;)Parent=(?:gene:)?([^;]+)", attributes).group(1)
                mrnas[parent] += 1
            if kind != "gene" and not kind.endswith("_gene"):
                continue
            attrs = dict(token.split("=", 1) for token in attributes.split(";") if "=" in token)
            gene = attrs["ID"].removeprefix("gene:")
            assert gene not in models
            models[gene] = (chrom, int(start), int(end), strand)
            group = "Zm_model" if gene.startswith(("Zm00001d", "Zm00001eb")) else "other_ID"
            gene_types[f"{group}/{attrs.get('biotype', kind)}"] += 1
    return models, mrnas, {"feature_rows": dict(types), "gene_classes": dict(gene_types),
                           "Zm_model_mRNAs": sum(n for gene, n in mrnas.items() if gene.startswith("Zm00001"))}


def fasta(path):
    opener = gzip.open if path.suffix == ".gz" else open
    with opener(path, "rt") as stream:
        gene = None
        seq = []
        for line in stream:
            if line.startswith(">"):
                if gene is not None:
                    yield gene, "".join(seq).upper().rstrip("*")
                gene = line[1:].split()[0]
                seq = []
            else:
                seq.append(line.strip())
        if gene is not None:
            yield gene, "".join(seq).upper().rstrip("*")


def inputs(cache):
    cache.mkdir(exist_ok=True, parents=True)
    result = {}
    pins = json.loads((HERE / "audit.json").read_text()).get("external_inputs", {}) if (HERE / "audit.json").exists() else {}
    for name, url in SOURCES.items():
        path = cache / name
        if not path.exists():
            with urlopen(url, timeout=120) as response:
                payload = response.read()
            path.write_bytes(payload)
        sha = digest(path)
        if name in pins and sha != pins[name]["sha256"]:
            raise ValueError(f"Input differs from the recorded snapshot: {url}")
        result[name] = {"url": url, "sha256": sha}
    return result


def comparison(release, maize_fasta, cache, output):
    receipt = json.loads((ROOT / "docs/evidence/release-2026-12-02.json").read_text())
    assert digest(release / "manifest.json") == receipt["scientific_manifest_sha256"]
    manifest = json.loads((release / "manifest.json").read_text())
    for name, expected in manifest["files"].items():
        assert digest(release / name) == expected, name
    reference = json.loads((ROOT / "config/ten_plant_reference.json").read_text())
    maize_input = next(item for item in reference["inputs"] if item["species"] == "Zm")
    assert digest(maize_fasta) == maize_input["sha256"]
    public = set(manifest["public_datasets"])
    audit = {
        "release": manifest["release_id"], "manifest_sha256": receipt["scientific_manifest_sha256"],
        "scientific_files": len(manifest["files"]), "run_id": reference["run_id"],
        "maize_input_sha256": maize_input["sha256"], "external_inputs": inputs(cache),
    }
    forward = xref(cache / "B73v4_to_B73v5.tsv")
    reverse = xref(cache / "B73v5_to_B73v4.tsv")
    v3 = xref(cache / "B73v3_to_B73v5.tsv")
    edges = {(g, t) for g, targets in forward.items() for t in targets}
    assert edges == {(g, t) for t, sources in reverse.items() for g in sources}
    old_sym, old_fields = annotations(cache / "v4GO.gz")
    new_sym, new_fields = annotations(cache / "v5GO.gz")
    all5 = new_fields["models"]
    assert set(reverse) <= all5 and set(forward) <= old_fields["models"]
    audit["crosswalk"] = {
        "distinct_edges": len(edges), "forward_rows": len(forward), "reverse_rows": len(reverse),
        "v5_with_any_v4": sum(bool(gs) for gs in reverse.values()),
        "v5_without_listed_v4": len(all5) - sum(bool(gs) for gs in reverse.values()),
    }
    all_structures, mrnas = {}, {}
    for label, name in (("v4", "v4gff.gz"), ("v5", "v5gff.gz"), ("v5_noncoding", "v5ncgff.gz")):
        all_structures[label], mrnas[label], audit[label + "_GFF"] = structures(cache / name)
    assert all5 == all_structures["v5"].keys() | all_structures["v5_noncoding"].keys()
    for label, fields in (("v4", old_fields), ("v5", new_fields)):
        with (cache / f"{label}genes.fai").open() as stream:
            lengths = {row[0]: int(row[1]) for row in csv.reader(stream, delimiter="\t")}
        audit[label + "_fasta"] = {
            "all_records": len(lengths), "all_bp": sum(lengths.values()),
            "chromosomes_1_to_10_bp": sum(v for k, v in lengths.items() if re.fullmatch(r"chr(?:10|[1-9])", k, re.I)),
        }
        audit[label + "_annotation_fields"] = {key: len(ids) for key, ids in fields.items()}
    with gzip.open(cache / "v5loci.gz", "rt") as stream:
        pairs = {(r[0].strip(), r[1].strip()) for r in csv.reader(stream, delimiter="\t")
                 if len(r) == 2 and r[0].startswith("Zm00001eb") and r[1].strip() not in MISSING}
    label_counts = Counter(label for _, label in pairs)
    audit["v5_locus_association_file"] = {
        "distinct_pairs": len(pairs), "distinct_models": len({g for g, _ in pairs}),
        "distinct_labels": len(label_counts), "labels_shared_by_multiple_models": sum(n > 1 for n in label_counts.values()),
    }
    g = pq.read_table(release / "genes.parquet").to_pylist()
    genes = {row["gene_id"]: row for row in g if row["species"] == "Zm"}
    classes = {gene: mapping_class(gene, forward, reverse) for gene in genes}
    mine, mine_reverse = defaultdict(set), defaultdict(set)
    with (cache / "maizemine-aliases.tsv").open() as stream:
        for new, old, source in csv.reader(stream, delimiter="\t"):
            assert source == "AGPv4_Zm00001d.2"
            mine[old].add(new)
            mine_reverse[new].add(old)
    mine_edges = {(g, t) for g, targets in mine.items() for t in targets}
    mine_strict = {g for g in genes if mapping_class(g, mine, mine_reverse) == STRICT}
    shared_strict = {g for g in mine_strict if classes[g] == STRICT}
    corroborated = {g for g in shared_strict if forward[g] == mine[g]}
    audit["maizemine_comparison"] = {
        "distinct_alias_edges": len(mine_edges), "edges_in_both_sources": len(edges & mine_edges),
        "pan_genes_edges_only": len(edges - mine_edges), "maizemine_edges_only": len(mine_edges - edges),
        "maizemine_reciprocal_1_to_1_wimp_genes": len(mine_strict),
        "both_reciprocal_same_target": len(corroborated),
        "both_reciprocal_different_target": len(shared_strict - corroborated),
        "wimp_loci_with_only_maizemine_candidates": sum(g in mine and not forward.get(g) for g in genes),
    }
    representatives = dict(fasta(maize_fasta))
    assert len(representatives) == maize_input["genes"] and representatives.keys() <= genes.keys()
    audit["catalogue"] = {
        "all_species": len(g), "maize": len(genes), "v4_Zm00001d": sum(g.startswith("Zm00001d") for g in genes),
        "v5_gene_ids_in_current_catalogue": len(genes.keys() & all5),
        "missing_maize_descriptions": sum(not (r["description"] or "").strip() for r in genes.values()),
        "reviewed_name_holds_all_species": len(manifest["curated_name_review"]),
        "mapping_classes": dict(Counter(classes.values())),
        "representative_mapping_classes": dict(Counter(classes[g] for g in representatives)),
        "no_forward_row_by_id_prefix": dict(Counter(re.sub(r"\d.*", "", g) if not g.startswith("Zm00001d") else "Zm00001d"
                                                  for g in genes if g not in forward)),
    }
    old_named = Counter()
    structural_changes = Counter()
    for gene, status in classes.items():
        if status == STRICT:
            target = next(iter(forward[gene]))
            old_chr, old_start, old_end, _ = all_structures["v4"][gene]
            new_chr, new_start, new_end, _ = all_structures["v5"][target]
            old_chr = old_chr.lower().removeprefix("chr")
            new_chr = new_chr.lower().removeprefix("chr")
            if old_chr.isdigit() and new_chr.isdigit():
                structural_changes["different_numbered_chromosome" if old_chr != new_chr else "same_numbered_chromosome"] += 1
            else:
                structural_changes["one_or_both_on_scaffold"] += 1
            if old_end - old_start != new_end - new_start:
                structural_changes["different_genomic_span_length"] += 1
            if mrnas["v4"][gene] != mrnas["v5"][target]:
                structural_changes["different_number_of_mRNAs"] += 1
            a, b = old_sym.get(gene, set()), new_sym.get(target, set())
            if a and b:
                old_named["at_least_one_exact_shared_label" if a & b else "both_named_no_exact_shared_label"] += 1
            else:
                old_named["only_v4_named" if a else ("only_v5_named" if b else "neither_named")] += 1
    audit["symbol_fields_on_reciprocal_pairs"] = dict(old_named)
    audit["structural_changes_on_reciprocal_pairs"] = dict(structural_changes)
    with gzip.open(cache / "v5canonical.gz", "rt") as stream:
        canonical = {line.strip().replace("_T", "_P") for line in stream if line.strip()}
    new_proteins = defaultdict(dict)
    encoding_loci = defaultdict(set)
    for protein, seq in fasta(cache / "v5protein.gz"):
        gene, suffix = protein.rsplit("_P", 1)
        assert suffix.isdigit() and protein not in new_proteins[gene]
        new_proteins[gene][protein] = seq
        encoding_loci[seq].add(gene)
    any_match, canonical_match, longest_match = {}, {}, {}
    for gene, seq in representatives.items():
        if classes[gene] != STRICT:
            continue
        target = next(iter(forward[gene]))
        proteins = new_proteins.get(target, {})
        if not proteins:
            continue
        canon = [s for p, s in proteins.items() if p in canonical]
        assert len(canon) == 1
        any_match[gene] = seq in proteins.values()
        canonical_match[gene] = seq == canon[0]
        longest_match[gene] = seq == max(proteins.values(), key=len)
    audit["protein_comparison"] = {
        "v5_isoforms": sum(map(len, new_proteins.values())), "v5_protein_loci": len(new_proteins),
        "comparable_reciprocal_representatives": len(any_match), "exact_to_any": sum(any_match.values()),
        "exact_to_canonical": sum(canonical_match.values()), "exact_to_first_longest": sum(longest_match.values()),
        "both_sources_agree_and_exact_to_any": sum(any_match.get(g, False) for g in corroborated),
        "reciprocal_without_v5_protein": sum(classes[g] == STRICT for g in representatives) - len(any_match),
    }
    unmatched = [g for g in representatives if not forward.get(g)]
    audit["protein_comparison"]["representatives_without_a_crosswalk_target"] = len(unmatched)
    audit["protein_comparison"]["no_target_with_exact_protein_at_one_v5_locus"] = sum(
        len(encoding_loci.get(representatives[g], ())) == 1 for g in unmatched)
    audit["protein_comparison"]["no_target_with_exact_protein_at_multiple_v5_loci"] = sum(
        len(encoding_loci.get(representatives[g], ())) > 1 for g in unmatched)
    curated = defaultdict(set)
    for batch in pq.ParquetFile(release / "aliases.parquet").iter_batches(columns=["method", "alias", "gene_id"]):
        for row in batch.to_pylist():
            if row["method"] == "curated_symbol" and row["gene_id"] in genes:
                curated[row["gene_id"]].add(row["alias"])
    audit["curated_aliases_maize"] = dict(Counter(classes[g] for g in curated))
    obs_links = defaultdict(set)
    for row in pq.read_table(release / "links.parquet", columns=["observation_id", "gene_id"]).to_pylist():
        obs_links[row["observation_id"]].add(row["gene_id"])
    counts_by_gene = Counter()
    per_dataset = {}
    public_rows = public_links = 0
    for partition in sorted((release / "observations").iterdir()):
        dataset = partition.name.removeprefix("dataset=")
        if dataset not in public:
            continue
        tally = Counter()
        for path in sorted(partition.glob("*.parquet")):
            records = pq.read_table(path, columns=["observation_id", "species", "feature_id"]).to_pylist()
            for row in records:
                all_links = obs_links.get(row["observation_id"], set())
                public_rows += 1
                public_links += len(all_links)
                if row["species"] != "Zm":
                    continue
                linked = {g for g in all_links if g in genes}
                counts_by_gene.update(linked)
                tally["total"] += 1
                if not linked:
                    tally["no_current_maize_link"] += 1
                    if v3.get(row["feature_id"]):
                        tally["unlinked_with_direct_v3_candidate"] += 1
                elif all(classes[g] == STRICT for g in linked):
                    tally["all_current_maize_links_reciprocal"] += 1
                elif any(forward.get(g) for g in linked):
                    tally["some_v5_candidate_needs_review"] += 1
                else:
                    tally["linked_but_no_v5_candidate"] += 1
                if len(linked) > 1:
                    tally["multiple_current_maize_loci"] += 1
                if linked and linked <= corroborated:
                    tally["all_current_maize_links_reciprocal_in_both_sources"] += 1
        if tally:
            per_dataset[dataset] = dict(tally)
    assert public_rows == manifest["observation_count"]
    assert public_links == receipt["serving_tables"]["wimp_evidence_links"]["rows"]
    audit["public_rows_all_species"] = public_rows
    audit["public_distinct_observation_gene_links"] = public_links
    audit["public_maize_observations_by_dataset"] = per_dataset
    audit["translation_feature_classes"] = dict(Counter(
        classes.get(r["feature_id"], "outside_maize_catalogue")
        for r in pq.read_table(release / "translation_effects.parquet", columns=["feature_id"]).to_pylist()
    ))
    output.mkdir(exist_ok=True, parents=True)
    columns = ["wimp_v4_id", "wimp_compartment", "wimp_symbol_aliases", "v4_maizegdb_locus_symbols",
               "public_maize_observations", "xref_class", "v5_candidate_ids", "v5_symbols_by_candidate",
               "in_wimp_nuclear_proteome", "identical_to_any_v5_isoform", "identical_to_v5_canonical",
               "identical_to_first_longest_v5", "v5_loci_encoding_exact_wimp_protein", "maizemine_v5_ids",
               "both_sources_reciprocal_same_target"]
    with (output / "maize-loci.tsv.gz").open("wb") as dest, gzip.GzipFile(fileobj=dest, mode="wb", mtime=0, filename="") as zipped:
        with io.TextIOWrapper(zipped, encoding="utf-8", newline="") as stream:
            writer = csv.writer(stream, delimiter="\t", lineterminator="\n")
            writer.writerow(columns)
            for gene in sorted(genes):
                targets = sorted(forward.get(gene, ()))
                writer.writerow([gene, genes[gene]["compartment"], "|".join(sorted(curated.get(gene, ()))),
                                 "|".join(sorted(old_sym.get(gene, ()))), counts_by_gene[gene], classes[gene],
                                 ",".join(targets), json.dumps({t: sorted(new_sym.get(t, ())) for t in targets}, separators=(",", ":")),
                                 int(gene in representatives), *(int(matches[gene]) if gene in matches else ""
                                                                for matches in (any_match, canonical_match, longest_match)),
                                 ",".join(sorted(encoding_loci.get(representatives.get(gene), ()))),
                                 ",".join(sorted(mine.get(gene, ()))), int(gene in corroborated)])
    audit["locus_table_sha256"] = digest(output / "maize-loci.tsv.gz")
    (output / "audit.json").write_text(json.dumps(audit, indent=2, sort_keys=True) + "\n")


if __name__ == "__main__":
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--release", type=Path, default=ROOT / "releases/current")
    parser.add_argument("--maize-fasta", required=True, type=Path, help="The frozen ten-plant run's Zm.fa")
    parser.add_argument("--cache", required=True, type=Path, help="Directory for MaizeGDB downloads")
    parser.add_argument("--output", required=True, type=Path, help="Directory for the summary and locus table")
    args = parser.parse_args()
    comparison(args.release, args.maize_fasta, args.cache, args.output)
