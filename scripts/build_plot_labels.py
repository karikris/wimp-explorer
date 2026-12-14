"""Build the optional plot-code pack and review downloads from an immutable expression release."""

import argparse
import csv
import gzip
import hashlib
import io
import json
import re
import sqlite3
import tempfile
import zipfile
from collections import Counter, defaultdict
from contextlib import closing, contextmanager
from pathlib import Path

import pyarrow.parquet as pq

from wimp.annotation_catalogue import weissmann_symbol
from wimp.annotation_search import MATCH_FIELDS, SOURCES
from wimp.build import canonical
from wimp.plot_labels import Candidate, PRIORITY, code_key, inherit, local_label, short_token, spelling_rules, standardise

ROOT = Path(__file__).resolve().parents[1]


def compact(value):
    return json.dumps(value, ensure_ascii=False, sort_keys=True, separators=(",", ":")).encode()


def digest(path):
    with path.open("rb") as src:
        return hashlib.file_digest(src, "sha256").hexdigest()


@contextmanager
def tsv(path, columns):
    with path.open("wb") as raw, gzip.GzipFile(filename="", mode="wb", fileobj=raw, mtime=0) as gz:
        with io.TextIOWrapper(gz, encoding="utf-8", newline="") as stream:
            writer = csv.writer(stream, delimiter="\t", lineterminator="\n")
            writer.writerow(columns)
            yield writer


def load_candidates(catalogue, genes, evidence, mercator):
    by_gene = defaultdict(lambda: defaultdict(dict))
    counts = Counter()

    def put(gene, source, value, record, raw=None):
        token = short_token(value, assembly=source == "Assembly")
        if token:
            item = Candidate(token, source, raw if raw is not None else value, record)
            choices = by_gene[gene][source]
            prev = choices.get(token)
            if prev is None or (item.record, item.raw) < (prev.record, prev.raw):
                choices[token] = item

    for gene, g in genes.items():
        for name in json.loads(g["names_json"]):
            put(gene, "WIMP curated", name, gene)

    assembly = catalogue.execute(
        "SELECT g.gene_id,t.term FROM ann_link l JOIN ann_gene g USING(gid) JOIN ann_term t USING(tid) "
        "WHERE l.src=? AND l.field=?",
        (SOURCES.index("Assembly"), MATCH_FIELDS.index("assembly_description")),
    )
    for gene, raw in assembly:
        put(gene, "Assembly", raw, gene)

    with gzip.open(evidence, "rt") as src:
        for row in csv.DictReader(src, delimiter="\t"):
            gene, source = row["gene_id"], row["source"]
            if gene not in genes:
                raise ValueError(f"Unknown evidence locus {gene}")
            if source not in (*PRIORITY[:4], "A. thaliana best hit"):
                continue
            for raw in json.loads(row["symbols_or_hits"]):
                code = weissmann_symbol(raw, genes[gene]["species"]) if source == "Weissmann 2021" else raw
                put(gene, source, code, row["source_record"], raw)

    pinned = json.loads((ROOT / "curation/mercator-v9-checksums.json").read_text())
    for species in ("Zm", "Sb", "Sv"):
        archive = mercator / f"{species}_table.zip"
        member, expected = pinned[archive.name]
        if digest(archive) != expected:
            raise ValueError(f"Unexpected Mercator input {archive.name}")
        with zipfile.ZipFile(archive) as z, z.open(member) as src, io.TextIOWrapper(src) as text:
            for row in csv.DictReader(text, delimiter="\t", quoting=csv.QUOTE_NONE):
                gene = canonical(re.search(r"\bgene:(\S+)", row["Original description"])[1])
                if gene not in genes:
                    counts["unmatched_protein_rows"] += 1
                    continue
                if genes[gene]["species"] != species:
                    raise ValueError(f"Protein mapped to a different species at {gene}")
                record = row["Sequence"]
                swiss = row["Swiss-Prot annotation"]
                if swiss:
                    counts["swiss_prot_description_rows"] += 1
                for match in re.finditer(r"(?:^|\s)GN=(\S+)", swiss):
                    counts["swiss_prot_explicit_symbol_rows"] += 1
                    put(gene, "Swiss-Prot", match[1], record)
                if row["Category code"].split(".")[0] != "99":
                    for component in re.findall(r"\*\(([^()]+)\)", row["Category name"]):
                        put(gene, "Mercator4", component, record + " · BIN " + row["Category code"])
    return by_gene, counts


def audit_pairs(folder, edges):
    """Reconcile the historical review at its original (2–5 alphanumeric) grain."""
    counts, flagged, seen = Counter(), set(), set()
    with (folder / "direct-orthologue-pairs.csv").open() as src:
        for row in csv.DictReader(src):
            pair = row["gene_a"], row["gene_b"]
            if pair not in edges or pair in seen:
                raise ValueError(f"Duplicate or unknown audit edge {pair}")
            seen.add(pair)
            left, right = [{c.upper() for c in row["codes_" + side].split(" | ") if c} for side in "ab"]
            status = (
                "missing"
                if not left or not right
                else "identical"
                if left == right
                else "partial_overlap"
                if left & right
                else "different"
            )
            if row["all_codes_status"] != status:
                raise ValueError(f"Audit code sets disagree at {pair}")
            counts[status] += 1
            if status in ("different", "missing"):
                flagged.update(g for g, codes in zip(pair, (left, right), strict=True) if codes)
    with (folder / "flagged-genes.csv").open() as src:
        if flagged != {row["gene_id"] for row in csv.DictReader(src)}:
            raise ValueError("Flagged endpoint inventory differs")
    return {"pairs": dict(counts), "coded_flagged_loci": len(flagged)}


def write_pack(path, release_id, labels, revision, refgen_symbols):
    # One indexed file, 256 bounded reads. The PHP reader fetches only requested buckets.
    buckets = [{} for _ in range(256)]
    for gene, label in labels.items():
        value = label.code or None
        if gene in refgen_symbols:
            value = [value, refgen_symbols[gene][1]]
        buckets[hashlib.sha256(gene.encode()).digest()[0]][gene] = value
    parts = [compact(bucket) for bucket in buckets]
    offsets = [0]
    for part in parts:
        offsets.append(offsets[-1] + len(part))
    with path.open("wb") as out:
        out.write(compact(dict(format=2, release_id=release_id, revision=revision, offsets=offsets)) + b"\n")
        for part in parts:
            out.write(part)


def build(release, evidence, mercator, audit, output):
    manifest = json.loads((release / "manifest.json").read_text())
    register_path = ROOT / "curation/plot-code-spellings.json"
    register = defaultdict(dict)
    for rule in json.loads(register_path.read_text()):
        key = code_key(rule["code"])
        scope = rule.get("family") or rule["locus"]
        if key in register[scope]:
            raise ValueError(f"Duplicate spelling rule {key}")
        register[scope][key] = rule
    database = release / "annotations.sqlite"
    with closing(sqlite3.connect(database.resolve().as_uri() + "?mode=ro", uri=True)) as db:
        db.row_factory = sqlite3.Row
        genes = {
            r["gene_id"]: r
            for r in db.execute(
                "SELECT g.gene_id,g.species,g.names_json,v.symbol,v.gene_name,v.display_label "
                "FROM ann_gene g JOIN ann_values v USING(gene_id) ORDER BY g.gene_id"
            )
        }
        count = db.execute("SELECT COUNT(*) FROM ann_gene").fetchone()[0]
        if len(genes) != count or count != manifest["gene_count"]:
            raise ValueError("Catalogue and frozen locus inventory disagree")
        # Keep the accepted RefGen symbol independently of which source won the plot name.
        refgen_symbols = {}
        for gene, model, symbol in db.execute(
            "SELECT x.v4_gene_id,x.v5_gene_id,m.accepted_symbol FROM wimp_maize_v4_v5 x "
            "JOIN wimp_maize_v5_models m USING(v5_gene_id) WHERE x.auto_lookup=1 AND m.accepted_symbol IS NOT NULL"
        ):
            if code := short_token(symbol):
                if genes[gene]["species"] != "Zm" or gene in refgen_symbols:
                    raise ValueError(f"Invalid automatic RefGen v5 mapping for {gene}")
                refgen_symbols[gene] = (model, code)
        candidates, counts = load_candidates(db, genes, evidence, mercator)
        edges = {tuple(r) for r in db.execute("SELECT a,b FROM ann_edge WHERE a < b")}
        asymmetric = db.execute(
            "SELECT 1 FROM ann_edge e WHERE a=b OR NOT EXISTS(SELECT 1 FROM ann_edge f WHERE f.a=e.b AND f.b=e.a) LIMIT 1"
        ).fetchone()
        if asymmetric:
            raise ValueError("Direct-edge input is asymmetric or contains a self-edge")
    families = {}
    members = pq.read_table(release / "evolution_members.parquet", columns=["gene_id", "group_id", "assigned"])
    for row in members.to_pylist():
        if row["gene_id"] in genes and row["assigned"]:
            family = row["group_id"].split(":")[-1]
            if families.setdefault(row["gene_id"], family) != family:
                raise ValueError("Multiple assigned native families for one locus")
    issues, flags, ambiguous = [], defaultdict(set), set()

    def issue(gene, reason, source, detail):
        issues.append((gene, genes[gene]["species"], families.get(gene, ""), reason, source, detail))
        flags[gene].add(reason)
        if reason == "conflicting source codes":
            ambiguous.add(gene)

    neighbours = defaultdict(set)
    for a, b in sorted(edges):
        if genes[a]["species"] == genes[b]["species"]:
            raise ValueError(f"Within-species edge in direct orthologues {a} {b}")
        if not families.get(a) or families[a] != families.get(b):
            issue(a, "unverified family", "OrthoFinder", b)
            issue(b, "unverified family", "OrthoFinder", a)
            continue
        neighbours[a].add(b)
        neighbours[b].add(a)
    historical = audit_pairs(audit, edges)
    local = {}
    for gene in genes:
        local[gene] = local_label(
            candidates.get(gene, {}),
            families.get(gene, gene),
            register,
            lambda reason, src, detail, gene=gene: issue(gene, reason, src, detail),
            gene=gene,
        )
    standardise(local, candidates, families, register, issue)
    result = dict(local)
    for gene in genes:
        if gene not in ambiguous:
            result[gene] = inherit(
                gene,
                local[gene],
                neighbours[gene],
                local,
                spelling_rules(register, families.get(gene), gene),
                lambda reason, src, detail, gene=gene: issue(gene, reason, src, detail),
            )
    # Record each disagreeing biological pair once. Flag both endpoints in the per-locus report.
    for a, b in sorted(edges):
        left, right = result[a].code, result[b].code
        if left and right and code_key(left) != code_key(right):
            issue(a, "different partner code", "OrthoFinder", f"{left} | {b}={right}")
            flags[b].add("different partner code")
    summary = defaultdict(Counter)
    winners = defaultdict(Counter)
    with tsv(
        output / "plot-labels.tsv.gz",
        [
            "gene_id",
            "species",
            "orthogroup",
            "old_symbol",
            "old_dot_label",
            "old_abundance_code",
            "plot_code",
            "plot_dot_label",
            "assignment_source",
            "original_value",
            "source_record",
            "spelling_evidence",
            "supporting_source",
            "supporting_value",
            "supporting_record",
            "direct_donors",
            "review_flags",
            "refgen_v5_gene_id",
            "refgen_v5_symbol",
        ],
    ) as writer:
        for gene, row in genes.items():
            label, species = result[gene], row["species"]
            old_symbol = row["symbol"] or ""
            old_dot = old_symbol or row["gene_name"] or row["display_label"] or ""
            new_dot = label.code or row["gene_name"] or row["display_label"] or ""
            src = label.assignment
            support = label.refinement
            writer.writerow(
                [
                    gene,
                    species,
                    families.get(gene, ""),
                    old_symbol,
                    old_dot,
                    old_symbol,
                    label.code,
                    new_dot,
                    src.source if src else "",
                    src.raw if src else "",
                    src.record if src else "",
                    label.spelling,
                    support.source if support else "",
                    support.raw if support else "",
                    support.record if support else "",
                    " | ".join(label.donors),
                    " | ".join(sorted(flags.get(gene, ()))),
                    *refgen_symbols.get(gene, ("", "")),
                ]
            )
            totals = summary[species]
            totals["loci"] += 1
            totals["with_plot_code"] += bool(label.code)
            totals["fallback"] += not label.code
            totals["recovered_local_code"] += bool(label.code and not old_symbol and not label.donors)
            totals["case_only_change"] += bool(
                old_symbol and old_symbol != label.code and old_symbol.casefold() == label.code.casefold()
            )
            totals["orthology_assigned"] += bool(label.donors)
            totals["flagged_loci"] += bool(flags.get(gene))
            totals["abundance_label_changed"] += label.code != old_symbol
            totals["explicit_dot_label_changed"] += old_dot != new_dot
            winners[species][src.source if src else "Fallback"] += 1
    with tsv(
        output / "plot-label-conflicts.tsv.gz", ["gene_id", "species", "orthogroup", "reason", "source", "detail"]
    ) as writer:
        writer.writerows(sorted(issues))
    pair_counts = Counter()
    with tsv(
        output / "plot-label-pairs.tsv.gz",
        ["gene_a", "gene_b", "orthogroup", "code_a", "code_b", "source_a", "source_b", "comparison"],
    ) as writer:
        for a, b in sorted(edges):
            left, right = result[a], result[b]
            if left.code and right.code:
                comparison = "same code" if code_key(left.code) == code_key(right.code) else "different codes"
            else:
                comparison = "one code missing" if left.code or right.code else "both codes missing"
            writer.writerow(
                [
                    a,
                    b,
                    families.get(a, ""),
                    left.code,
                    right.code,
                    left.assignment.source if left.assignment else "",
                    right.assignment.source if right.assignment else "",
                    comparison,
                ]
            )
            pair_counts[comparison] += 1
    revision = digest(output / "plot-labels.tsv.gz")
    write_pack(output / "plot-labels.pack", manifest["release_id"], result, revision, refgen_symbols)
    report = dict(
        release_id=manifest["release_id"],
        revision=revision,
        species=summary,
        winning_sources=winners,
        source_rows=counts,
        verified_refgen_v5_short_symbols=len(refgen_symbols),
        direct_pairs=len(edges),
        pair_comparisons=pair_counts,
        historical_audit=historical,
        review_counts=Counter(row[3] for row in issues),
        inputs={
            p.name: digest(p)
            for p in (
                database,
                release / "evolution_members.parquet",
                evidence,
                register_path,
                ROOT / "curation/mercator-v9-checksums.json",
                release / "manifest.json",
                audit / "direct-orthologue-pairs.csv",
                audit / "flagged-genes.csv",
            )
        },
        files={p.name: digest(p) for p in sorted(output.iterdir())},
    )
    (output / "plot-label-summary.json").write_text(json.dumps(report, indent=2, sort_keys=True) + "\n")
    print(json.dumps({"revision": revision, "species": summary, "historical": historical}, indent=2))


if __name__ == "__main__":
    parser = argparse.ArgumentParser(description=__doc__)
    for arg in ("release", "evidence", "mercator", "audit", "output"):
        parser.add_argument("--" + arg, required=True, type=Path)
    args = parser.parse_args()
    if args.output.exists():
        parser.error("Choose a new output directory for this revision")
    args.output.parent.mkdir(parents=True, exist_ok=True)
    with tempfile.TemporaryDirectory(dir=args.output.parent) as tmp:
        stage = Path(tmp) / "labels"
        stage.mkdir()
        build(args.release, args.evidence, args.mercator, args.audit, stage)
        stage.rename(args.output)
