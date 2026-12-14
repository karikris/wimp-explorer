"""Build the locus annotation catalogue beside the frozen December release."""

import argparse
import csv
import gzip
import hashlib
import json
import re
import shutil
import sqlite3
from collections import Counter, defaultdict
from pathlib import Path

import pyarrow.parquet as pq

from wimp.annotation_catalogue import (
    DISPLAY_PRIORITY,
    FLAGS,
    NAME_COLUMNS,
    NATIVE_PRIORITY,
    SOURCES,
    agreement,
    arabidopsis_defline,
    distinct,
    family_name,
    key,
    select_label,
    source_label,
    suggestion_names,
    usable,
    weissmann_symbol,
)
from wimp.annotation_search import MATCH_FIELDS, SOURCES as SEARCH_SOURCES, symbol_key, words
from build_annotation_index import WEISSMANN

ROOT = Path(__file__).resolve().parents[1]
AUDIT = ROOT / "docs/evidence/refgen-v5"


def json_text(value):
    return json.dumps(value, ensure_ascii=False, separators=(",", ":"))


def checked(path, expected):
    with path.open("rb") as f:
        if hashlib.file_digest(f, "sha256").hexdigest() != expected:
            raise ValueError(f"Source checksum mismatch: {path.name}")
    return path


def records(path):
    with gzip.open(path, "rt") if path.suffix == ".gz" else path.open() as f:
        yield from csv.DictReader(f, delimiter="\t")


def maize_names(path):
    result = defaultdict(lambda: (set(), set()))
    with gzip.open(path, "rt") as f:
        for r in csv.DictReader(f):
            symbols, names = result[r["gene_model"]]
            for vals, field in [(symbols, "locus_symbol"), (names, "locus_name")]:
                v = r[field].strip()
                if v not in {"", "NULL", "-"}:
                    vals.add(v)
    return result


def load_assembly(cache, db, genes, native, evidence, compare):
    audit = json.loads((AUDIT / "audit.json").read_text())
    mapping = AUDIT / "maize-loci.tsv.gz"
    checked(mapping, audit["locus_table_sha256"])
    files = [
        "v4GO.gz",
        "v5GO.gz",
        "v5loci.gz",
        "B73v4_to_B73v5.tsv",
        "B73v5_to_B73v4.tsv",
        "maizemine-aliases.tsv",
        "v5protein.gz",
    ]
    for name in files:
        checked(cache / name, audit["external_inputs"][name]["sha256"])
    old = maize_names(cache / "v4GO.gz")
    new = maize_names(cache / "v5GO.gz")
    aliases = defaultdict(set)
    with gzip.open(cache / "v5loci.gz", "rt") as f:
        for row in csv.reader(f, delimiter="\t"):
            if not row or (len(row) == 1 and re.fullmatch(r"\(\d+ rows\)|\s*", row[0])):
                continue
            g, a = row
            if g in new and a.strip() not in {"", "NULL", "-"}:
                aliases[g].add(a.strip())

    def crosswalk(filename):
        with (cache / filename).open() as f:
            return defaultdict(
                set, {g: set(filter(None, targets.split(","))) for g, targets in csv.reader(f, delimiter="\t")}
            )

    pan, prev = crosswalk(files[3]), crosswalk(files[4])
    mine, mrev = defaultdict(set), defaultdict(set)
    with (cache / files[5]).open() as f:
        for target, gene, release in csv.reader(f, delimiter="\t"):
            if release != "AGPv4_Zm00001d.2":
                raise ValueError(release)
            mine[gene].add(target)
            mrev[target].add(gene)
    with gzip.open(cache / "v5protein.gz", "rt") as f:
        coding = {s[1:].split()[0].rsplit("_P", 1)[0] for s in f if s.startswith(">")}
    if not prev.keys() <= new.keys() or not mrev.keys() <= new.keys() or len(new) != 44303:
        raise ValueError("Official v5 model inventory does not reconcile")
    for g, (symbols, names) in sorted(new.items()):
        db.execute(
            "INSERT INTO wimp_maize_v5_models VALUES(?,?,?,?,?,?)",
            (
                g,
                distinct(usable(s, True) for s in symbols),
                distinct(usable(s, True) for s in names),
                json_text(sorted(symbols)),
                json_text(sorted(names)),
                json_text(sorted(aliases[g])),
            ),
        )
        for kind, vals in enumerate(([g], symbols, aliases[g], names)):
            for v in sorted(vals):
                db.execute("INSERT OR IGNORE INTO wimp_maize_v5_terms VALUES(?,?,?,?)", (symbol_key(v), g, kind, v))
    stats = Counter()
    for r in records(mapping):
        g = r["wimp_v4_id"]
        if genes[g][1] != "Zm":
            raise ValueError(g)
        ps, ms = pan.get(g, set()), mine[g]
        target_set = ps | ms
        old_sym, old_names = old.get(g, (set(), set()))
        native(g, "maizegdb_v4_annotation", old_sym, old_names)
        if old_sym or old_names:
            evidence(g, "MaizeGDB v4", g, old_sym, old_names)
        ambiguous = len(target_set) > 1 or any(len(prev[t] | mrev[t]) > 1 for t in target_set)
        if target_set:
            compare(g, "v4_v5_mapping_ambiguous", ambiguous)
        if ps and ms:
            compare(g, "mapping_sources_disagree", ps != ms)
        p_strict = len(ps) == 1 and prev[next(iter(ps))] == {g}
        m_strict = len(ms) == 1 and mrev[next(iter(ms))] == {g}
        approved = p_strict and m_strict and ps == ms
        if approved != bool(int(r["both_sources_reciprocal_same_target"])):
            raise ValueError(f"Frozen approval disagrees: {g}")
        stats.update(
            approved=int(approved),
            mine_only=int(bool(ms) and not ps),
            conflicting_reciprocal=int(p_strict and m_strict and ps != ms),
            maize_loci=1,
        )
        for t in sorted(target_set):
            ps_count, ms_count = len(ps), len(ms)
            protein = (
                int(t in r["v5_loci_encoding_exact_wimp_protein"].split(","))
                if int(r["in_wimp_nuclear_proteome"]) and t in coding
                else None
            )
            status = (
                "approved"
                if approved
                else "source_conflict"
                if ps and ms and ps != ms
                else "split_or_merge"
                if ambiguous
                else "single_source"
            )
            db.execute(
                "INSERT INTO wimp_maize_v4_v5 VALUES(?,?,?,?,?,?,?,?,?,?,?)",
                (
                    g,
                    t,
                    int(t in ps),
                    int(t in ms),
                    ps_count,
                    len(prev[t]),
                    ms_count,
                    len(mrev[t]),
                    int(approved),
                    status,
                    protein,
                ),
            )
            stats["candidate_pairs"] += 1
            if not approved:
                continue
            if protein is not None:
                compare(g, "protein_sequence_changed", not protein)
            sy, nm = new[t]
            native(g, "refgen_5_annotation", sy, nm)
            evidence(g, "RefGen_5", t, sy, nm)
            a, b = [v for v in sy if usable(v, True)], [v for v in old_sym if usable(v, True)]
            if a and b:
                compare(g, "v4_v5_symbol_disagreement", not agreement(a, b, r["wimp_symbol_aliases"].split("|")))
        if target_set:
            evidence(g, "Assembly mapping", g, sorted(ps), sorted(ms))
    if (stats["approved"], stats["mine_only"], stats["conflicting_reciprocal"], stats["maize_loci"]) != (
        26308,
        94,
        55,
        46430,
    ):
        raise ValueError(stats)
    return dict(stats, v5_models=len(new))


def build(release, legacy, cache, p14, dest, reverse=False):
    dest.mkdir(parents=True, exist_ok=False)
    pins = json.loads((ROOT / "curation/annotation-preview-inputs.json").read_text())
    checked(AUDIT / "audit.json", pins["mapping_audit_sha256"])
    manifest = json.loads((release / "manifest.json").read_text())
    audit = json.loads((AUDIT / "audit.json").read_text())
    checked(release / "manifest.json", audit["manifest_sha256"])
    checked(legacy / "protein-annotations.tsv.gz", pins["protein_report_sha256"])
    shutil.copyfile(legacy / "annotations.sqlite", dest / "annotations.build.sqlite")
    db = sqlite3.connect(dest / "annotations.build.sqlite")
    db.executescript("""
      PRAGMA journal_mode=OFF;
      CREATE TABLE wimp_maize_v5_models(v5_gene_id TEXT PRIMARY KEY,accepted_symbol TEXT,full_name TEXT,
        raw_symbols TEXT,raw_names TEXT,aliases TEXT) WITHOUT ROWID;
      CREATE TABLE wimp_maize_v5_terms(term_key TEXT,v5_gene_id TEXT,kind INTEGER,term TEXT,
        PRIMARY KEY(term_key,v5_gene_id,kind,term)) WITHOUT ROWID;
      CREATE TABLE wimp_maize_v4_v5(v4_gene_id TEXT,v5_gene_id TEXT,pan_genes INTEGER,maizemine INTEGER,
        pan_forward INTEGER,pan_reverse INTEGER,mine_forward INTEGER,mine_reverse INTEGER,auto_lookup INTEGER,
        mapping_status TEXT,protein_exact INTEGER,PRIMARY KEY(v4_gene_id,v5_gene_id)) WITHOUT ROWID;
      CREATE INDEX v5_reverse ON wimp_maize_v4_v5(v5_gene_id,v4_gene_id);
    """)
    fields = [*SOURCES, "display_label", "display_label_source", "annotation_review_flags", "comparisons_evaluated", *NAME_COLUMNS]
    db.execute(
        "CREATE TABLE ann_values(gene_id TEXT PRIMARY KEY," + ",".join(f + " TEXT" for f in fields) + ") WITHOUT ROWID"
    )
    genes = {
        g: (i, sp, json.loads(n)) for i, g, sp, n in db.execute("SELECT gid,gene_id,species,names_json FROM ann_gene")
    }
    frozen = {
        g["gene_id"]: g["species"]
        for g in pq.read_table(release / "genes.parquet", columns=["gene_id", "species"]).to_pylist()
    }
    if frozen != {g: v[1] for g, v in genes.items()} or len(genes) != 118932:
        raise ValueError("Base index does not match the frozen catalogue")
    pair_file = "relationship-audit/ortholog-pairs.csv"
    checked(release / pair_file, manifest["files"][pair_file])
    with (release / pair_file).open() as f:
        direct = {
            (r["gene_a"], r["gene_b"])
            for r in csv.DictReader(f)
            if r["current_type"] == "ortholog" and r["gene_a"] in genes and r["gene_b"] in genes
        }
    direct.update({(b, a) for a, b in direct})
    if direct != set(db.execute("SELECT a,b FROM ann_edge")):
        raise ValueError("Direct orthologue edges do not match the frozen inference")
    del direct
    values, comparisons, native_fields = defaultdict(dict), defaultdict(dict), defaultdict(dict)
    terms = dict(db.execute("SELECT term,tid FROM ann_term"))
    # The older TAIR index used a different Arabidopsis mapping. Replace its postings with P14.
    db.execute("DELETE FROM ann_link WHERE src=?", (SEARCH_SOURCES.index("Arabidopsis best hit"),))
    db.execute("ALTER TABLE ann_link ADD COLUMN field INTEGER NOT NULL DEFAULT 2")
    # The pinned base index predates field tags. Preserve its original aliases, BINs
    # and synonyms and classify the new release without editing the base snapshot.
    base_fields = {
        "WIMP curated": ("symbol", "gene_name"), "Nix": ("symbol", "gene_name"),
        "Weissmann 2021": ("alias", "literature_name"), "Locus": ("id", "id"),
        "Source identifier": ("alias", "alias"), "Mercator4": ("mercator_term", "mercator_term"),
        "Swiss-Prot": ("swiss_prot_name", "swiss_prot_name"), "Assembly": ("alias", "assembly_description"),
    }
    db.executemany(
        "UPDATE ann_link SET field=CASE kind WHEN 0 THEN ? ELSE ? END WHERE src=?",
        ((MATCH_FIELDS.index(a), MATCH_FIELDS.index(b), SEARCH_SOURCES.index(s)) for s, (a, b) in base_fields.items()),
    )
    db.execute("UPDATE ann_link SET kind=2 WHERE src=?", (SEARCH_SOURCES.index("Swiss-Prot"),))
    checks = {}
    evidence_file = gzip.open(dest / "annotation-evidence.tsv.gz", "wt")
    ev = csv.writer(evidence_file, delimiter="\t", lineterminator="\n")
    ev.writerow(["gene_id", "source", "source_record", "symbols_or_hits", "names_or_assignments"])

    def evidence(g, src, record, symbols, names):
        ev.writerow(
            [g, src, record, json_text(sorted(set(filter(None, symbols)))), json_text(sorted(set(filter(None, names))))]
        )

    def put(g, col, label):
        if col in values[g]:
            raise ValueError(f"Source assigned twice: {g} {col}")
        values[g][col] = label

    def compare(g, flag, failed):
        comparisons[g][flag] = comparisons[g].get(flag, False) or bool(failed)

    def term(g, text, src, kind, field):
        text = (text or "").strip()
        if not text:
            return
        tid = terms.get(text)
        if tid is None:
            tid = terms[text] = len(terms) + 1
            db.execute("INSERT INTO ann_term VALUES(?,?,?)", (tid, text, symbol_key(text)))
        db.execute(
            """INSERT INTO ann_link VALUES(?,?,?,?,?) ON CONFLICT(gid,tid,src) DO UPDATE SET
            kind=CASE WHEN kind=excluded.kind THEN kind ELSE 2 END, field=min(field,excluded.field)""",
            (genes[g][0], tid, SEARCH_SOURCES.index(src), kind, MATCH_FIELDS.index(field)),
        )
        if kind:
            db.executemany("INSERT OR IGNORE INTO ann_word VALUES(?,?)", ((w, tid) for w in set(words(text))))

    def native(g, col, symbols, names):
        maize = col in ("maizegdb_v4_annotation", "refgen_5_annotation")
        sym = distinct(usable(v, maize) for v in symbols)
        name = distinct(usable(v, maize) for v in names)
        native_fields[g][col] = (sym, name)
        put(g, col, sym or name)
        for v in sorted(symbols):
            term(g, v, SOURCES[col], 0, "symbol" if usable(v, maize) else "alias")
        for v in sorted(names):
            if usable(v, maize):
                term(g, v, SOURCES[col], 2, "gene_name")

    def specialists():
        assignments = defaultdict(set)
        alias = defaultdict(set)
        for batch in pq.ParquetFile(release / "aliases.parquet").iter_batches(columns=["gene_id", "alias"]):
            for r in batch.to_pylist():
                if r["alias"] in WEISSMANN:
                    alias[r["alias"]].add(r["gene_id"])
        for original, sym in WEISSMANN.items():
            (g,) = [original] if original in genes else alias[original]
            desc = (
                "Oxoglutarate/malate transporter 1"
                if "OMT" in sym
                else "Dicarboxylate transporter " + sym.split("DCT")[1]
            )
            assignments[g, "weissmann_annotation"].add((sym, desc, original))
        ndir = release / "nix-workbook"
        for filename in ["mapping_audit.parquet", "features.parquet"]:
            checked(ndir / filename, manifest["files"]["nix-workbook/" + filename])
        mapping = {r["feature_id"]: r["gene_ids"] for r in pq.read_table(ndir / "mapping_audit.parquet").to_pylist()}
        for r in pq.read_table(ndir / "features.parquet").to_pylist():
            ids = mapping[r["feature_id"]]
            if r["qc_tier"] != "T1" and len(ids) == 1 and ids[0] in genes and (r["name"] or r["protein_name"]):
                assignments[ids[0], "nix_annotation"].add(
                    (r["name"] or "", r["protein_name"] or "", r["protein_group"] + " · row " + str(r["source_row"]))
                )
        for (g, col), rows in sorted(assignments.items()):
            symbols, names = {x[0] for x in rows}, {x[1] for x in rows}
            if col == "weissmann_annotation":
                symbols = {weissmann_symbol(s, genes[g][1]) for s in symbols}
            native(g, col, symbols, names)
            for s, n, ref in sorted(rows):
                evidence(g, SOURCES[col], ref, [s], [n])
                if col == "weissmann_annotation":
                    term(g, s, SOURCES[col], 0, "alias")
                    term(g, n, SOURCES[col], 2, "literature_name")

    def arabidopsis():
        nhit = nsym = 0
        for sp, meta in pins["phytozome"]["species"].items():
            checked(p14 / meta["name"], meta["download_sha256"])
            path = p14 / (sp + "-joined.tsv.gz")
            checked(path, pins["joined_sha256"][path.name])
            loci = defaultdict(dict)
            for r in records(path):
                g, hit = r["locus"], r["Phytozome_Arabidopsis_hit"]
                if r["WIMP_match"] != "1" or not hit:
                    continue
                if genes[g][1] != sp:
                    raise ValueError(g)
                sym, desc = r["TAIR10_symbol_from_reference"], r["Phytozome_Arabidopsis_defline"]
                ref = r["transcript"] + " | " + r["protein"]
                evidence(g, "A. thaliana best hit", ref, [hit, sym], [desc])
                loci[g][ref] = (hit, sym, desc)
            nhit += len(loci)
            for g, hits in loci.items():
                rows = set(hits.values())
                symbols = {s for h, s, d in rows if s}
                nsym += bool(symbols)
                if len(hits) > 1:
                    compare(g, "isoform_annotation_disagreement", len({h for h, s, d in rows}) > 1)
                for h, s, d in sorted(rows):
                    term(g, h, "Arabidopsis best hit", 0, "arabidopsis_agi")
                    reference_alias = {"AT3G01310": "VIH2", "AT5G15070": "VIH1"}.get(h)
                    if reference_alias:
                        term(g, reference_alias, "Arabidopsis best hit", 0, "arabidopsis_symbol")
                    term(g, s, "Arabidopsis best hit", 0, "arabidopsis_symbol")
                    term(g, d, "Arabidopsis best hit", 1, "arabidopsis_description")
                # Disparate AGIs may still have the same supported functional label.
                descs = [arabidopsis_defline(d) for h, s, d in rows]
                label = source_label(symbols, descs)
                put(g, "arabidopsis_best_hit", label)
        if (nhit, nsym) != (87449, 42994):
            raise ValueError((nhit, nsym))
        checks["phytozome"] = {"loci_with_hit": nhit, "loci_with_symbol": nsym}

    def mercator():
        loci = defaultdict(lambda: defaultdict(set))
        for r in records(legacy / "protein-annotations.tsv.gz"):
            g, p = r["Gene ID"], r["Protein"]
            if g not in genes:
                continue
            family = family_name(r["Category name"], r["Component"], r["BIN"])
            swiss = usable(r["Swiss-Prot description"].partition(" OS=")[0])
            loci[g][p].add((family, swiss))
        for g, proteins in loci.items():
            sets = list(proteins.values())
            for i, col in enumerate(("mercator_family", "swiss_prot_name")):
                informative = [frozenset(x[i] for x in rows if x[i]) for rows in sets]
                available = [x for x in informative if x]
                if len(available) > 1:
                    compare(g, "isoform_annotation_disagreement", len(set(available)) > 1)
                possibles = set().union(*available)
                put(g, col, distinct(possibles))
                if possibles:
                    evidence(g, SOURCES[col], "protein-annotations.tsv.gz", [], possibles)
                if col == "mercator_family":
                    for v in sorted(possibles):
                        if v.casefold() != "membrane protein of unknown function":
                            term(g, v, "Mercator4", 2, "mercator_family")

    def assembly():
        checks["mapping"] = load_assembly(cache, db, genes, native, evidence, compare)

    importers = [specialists, assembly, arabidopsis, mercator]
    for importer in reversed(importers) if reverse else importers:
        print(importer.__name__, flush=True)
        importer()
    # Only native, locus-specific assignments can donate; freeze them before any transfer.
    donors = {}
    for g, cols in values.items():
        comparable = [(col, cols[col]) for col in NATIVE_PRIORITY if cols.get(col)]
        if comparable:
            donors[g] = comparable[0]
        for i, (c, a) in enumerate(comparable):
            for d, b in comparable[i + 1 :]:
                if {c, d} != {"refgen_5_annotation", "maizegdb_v4_annotation"}:
                    compare(g, "species_name_disagreement", not agreement([a], [b], genes[g][2]))
    adjacent = defaultdict(list)
    for a, b in db.execute("SELECT a,b FROM ann_edge ORDER BY a,b"):
        if b in donors and not select_label(values[a])[0] and genes[a][1] != genes[b][1]:
            adjacent[a].append(b)
    for g, group in adjacent.items():
        labels = [donors[b][1] for b in group]
        label = distinct(labels)
        if len(group) > 1:
            compare(g, "orthology_donors_disagree", label is None)
        for b in group:
            evidence(g, "OrthoFinder", b, [donors[b][1]], [SOURCES[donors[b][0]]])
        put(g, "orthology_annotation", label)
        if label:
            term(g, label, "OrthoFinder", 0, "orthology_name")

    wins = defaultdict(Counter)
    flags_by_species = defaultdict(Counter)
    with gzip.open(dest / "gene-annotations.tsv.gz", "wt") as f:
        out = csv.writer(f, delimiter="\t", lineterminator="\n")
        out.writerow(["gene_id", "species", *fields])
        for g, (gid, sp, names) in sorted(genes.items()):
            cols = values[g]
            label, source = select_label(cols)
            tested = [k for k in FLAGS if k in comparisons[g]]
            flags = [k for k in tested if comparisons[g][k]]
            tail = [
                *(cols.get(k) for k in SOURCES),
                label,
                source,
                json_text(flags) if tested else None,
                json_text(tested) if tested else None,
                *suggestion_names(native_fields.get(g, {}), names),
            ]
            db.execute("INSERT INTO ann_values VALUES(" + ",".join("?" for _ in [g, *tail]) + ")", [g, *tail])
            # Legacy index consumers read the same winning label; the review export retains all source fields.
            db.execute(
                "UPDATE ann_gene SET component=?,description=?,swiss=?,annotation_source=?,review=? WHERE gid=?",
                (
                    next((cols[k] for k in DISPLAY_PRIORITY if cols.get(k)), ""),
                    label or "",
                    cols.get("swiss_prot_name") or "",
                    source or "",
                    int(bool(flags)),
                    gid,
                ),
            )
            out.writerow([g, sp, *tail])
            wins[sp][source or "Unlabelled"] += 1
            flags_by_species[sp].update(flags)
            flags_by_species[sp]["flagged" if flags else "evaluated_clear" if tested else "not_compared"] += 1
    with gzip.open(dest / "orthologue-label-differences.tsv.gz", "wt") as f:
        writer = csv.writer(f, delimiter="\t", lineterminator="\n")
        writer.writerow(
            ["gene_id", "direct_orthologue", "display_label", "orthologue_label", "source", "orthologue_source"]
        )
        for a, b in db.execute("SELECT a,b FROM ann_edge WHERE a<b ORDER BY a,b"):
            la, sa = select_label(values[a])
            lb, sb = select_label(values[b])
            if la and lb and key(la) != key(lb):
                writer.writerow([a, b, la, lb, sa, sb])
    evidence_file.close()
    # Export the same rows and field names as the serving database.
    for table in ("wimp_maize_v5_models", "wimp_maize_v4_v5"):
        cur = db.execute("SELECT * FROM " + table + " ORDER BY 1,2")  # noqa: S608 -- two fixed MaizeGDB table names
        with gzip.open(dest / (table + ".tsv.gz"), "wt") as f:
            writer = csv.writer(f, delimiter="\t", lineterminator="\n")
            writer.writerow([d[0] for d in cur.description])
            writer.writerows(cur)
    db.commit()
    if db.execute("PRAGMA quick_check").fetchone()[0] != "ok":
        raise ValueError("Incomplete catalogue index")
    db.close()
    versions = {
        "Nix": manifest["nix_workbook"]["source_sha256"],
        "Weissmann 2021": pins["weissmann_doi"],
        "RefGen_5": "Zm00001eb.1",
        "MaizeGDB v4": "Zm00001d.2",
        "A. thaliana best hit": pins["phytozome"],
        "Swiss-Prot": "Mercator4 v9.0 job snapshots",
        "Mercator4": json.loads((ROOT / "curation/mercator-v9-checksums.json").read_text()),
        "OrthoFinder": manifest["relationship_contract"]["run_id"],
        "reference_aliases": {"AT3G01310": "VIH2", "AT5G15070": "VIH1", "study": "PMC4558690"},
        "maize_inputs": {
            k: v
            for k, v in audit["external_inputs"].items()
            if k
            in {
                "v4GO.gz",
                "v5GO.gz",
                "v5loci.gz",
                "B73v4_to_B73v5.tsv",
                "B73v5_to_B73v4.tsv",
                "maizemine-aliases.tsv",
                "v5protein.gz",
            }
        },
        "mapping_release": audit["locus_table_sha256"],
    }
    (dest / "catalogue.json").write_text(
        json.dumps(
            dict(
                priority={col: SOURCES[col] for col in DISPLAY_PRIORITY},
                search_fields=MATCH_FIELDS,
                display_priority=[SOURCES[col] for col in DISPLAY_PRIORITY],
                evidence_only={col: name for col, name in SOURCES.items() if col not in DISPLAY_PRIORITY},
                versions=versions,
                counts=checks,
                winners=wins,
                review=flags_by_species,
            ),
            indent=2,
        )
        + "\n"
    )
    shutil.copyfile(release / "evolution_members.parquet", dest / "evolution_members.parquet")
    (dest / "annotations.build.sqlite").rename(dest / "annotations.sqlite")


if __name__ == "__main__":
    p = argparse.ArgumentParser(description=__doc__)
    for name in ("release", "legacy", "cache", "p14", "dest"):
        p.add_argument(name, type=Path)
    p.add_argument("--reverse", action="store_true", help="Exercise the import-order acceptance check")
    build(**vars(p.parse_args()))
