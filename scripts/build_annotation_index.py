"""Build a release-local gene annotation index and review extracts from pinned inputs."""

import argparse
import csv
import gzip
import hashlib
import io
import json
import re
import shutil
import sqlite3
import zipfile
from collections import defaultdict
from pathlib import Path

import pyarrow.parquet as pq

from wimp.annotation_catalogue import weissmann_symbol
from wimp.annotation_search import SOURCES, symbol_key, words
from wimp.identifiers import normalized
from wimp.build import canonical

ROOT = Path(__file__).resolve().parents[1]
# Bare labels in Mercator v9 carry no searchable functional specificity.
GENERIC = {
    "not assigned",
    "not annotated",
    "annotated",
    "enzyme",
    "oxidoreductase",
    "transferase",
    "hydrolase",
    "lyase",
    "isomerase",
    "ligase",
    "translocase",
    "uncharacterised protein",
    "uncharacterized protein",
    "protein of unknown function",
    "membrane protein of unknown function",
}
WEISSMANN = {
    "GRMZM2G086258": "ZmDCT2",
    "GRMZM2G040933": "ZmDCT1",
    "GRMZM2G383088": "ZmOMT1",
    "Sobic.004G035500": "SbDCT4",
    "Sobic.007G226700": "SbDCT2.1",
    "Sobic.007G226800": "SbDCT2.2",
    "Sobic.002G233700": "SbDCT1",
    "Sobic.008G112300": "SbOMT1",
}


def build(release, raw, work, dest):
    dest.mkdir(parents=True, exist_ok=True)
    stage = dest / "annotations.build.sqlite"
    stage.unlink(missing_ok=True)
    db = sqlite3.connect(stage)
    db.executescript("""
      PRAGMA journal_mode=OFF;
      CREATE TABLE ann_gene(gid INTEGER PRIMARY KEY,gene_id TEXT UNIQUE,species TEXT,component TEXT,
       description TEXT,swiss TEXT,annotation_source TEXT,names_json TEXT,review INTEGER);
      CREATE TABLE ann_term(tid INTEGER PRIMARY KEY,term TEXT,skey TEXT);
      CREATE TABLE ann_link(gid INTEGER,tid INTEGER,src INTEGER,kind INTEGER,PRIMARY KEY(gid,tid,src)) WITHOUT ROWID;
      CREATE TABLE ann_word(word TEXT,tid INTEGER,PRIMARY KEY(word,tid)) WITHOUT ROWID;
      CREATE TABLE ann_edge(a TEXT,b TEXT,PRIMARY KEY(a,b)) WITHOUT ROWID;
    """)
    genes = {r["gene_id"]: r for r in pq.read_table(release / "genes.parquet").to_pylist()}
    ordinal = {g: i for i, g in enumerate(sorted(genes), 1)}
    terms = {}
    names, specialist, assignments = defaultdict(set), defaultdict(set), defaultdict(set)
    review = set()

    def add(g, text, source, kind):
        text = (text or "").strip()
        if not text or g not in ordinal:
            return
        if text not in terms:
            tid = terms[text] = len(terms) + 1
            db.execute("INSERT INTO ann_term VALUES(?,?,?)", (tid, text, symbol_key(text)))
        db.execute(
            """INSERT INTO ann_link VALUES(?,?,?,?) ON CONFLICT(gid,tid,src)
                   DO UPDATE SET kind=min(kind,excluded.kind)""",
            (ordinal[g], terms[text], SOURCES.index(source), kind),
        )

    for g, row in genes.items():
        add(g, g, "Locus", 0)
        add(g, row["description"], "Assembly", 1)
    manifest = json.loads((release / "manifest.json").read_text())
    public = set(manifest["public_datasets"])
    pending = set(manifest.get("curated_name_review", {}))
    cross = defaultdict(set)
    for batch in pq.ParquetFile(release / "aliases.parquet").iter_batches():
        for r in batch.to_pylist():
            g, a = r["gene_id"], r["alias"]
            if r["method"] == "namespaced_source_feature" and a.partition(":")[0] not in public:
                continue
            if r["method"] == "curated_symbol" and normalized(a) in pending:
                continue
            if a in WEISSMANN:
                cross[a].add(g)
            if r["method"] == "curated_symbol":
                names[g].add(a)
                add(g, a, "WIMP curated", 0)
            elif a != g and a:
                add(g, a, "Source identifier", 0)
    for a, sym in WEISSMANN.items():
        mapped = {a} if a in genes else cross[a]
        if len(mapped) != 1:
            raise ValueError((a, mapped))
        (g,) = mapped
        desc = (
            "Oxoglutarate/malate transporter 1" if "OMT" in sym else "Dicarboxylate transporter " + sym.split("DCT")[1]
        )
        specialist[g].add((sym, desc, "Weissmann 2021"))
        add(g, sym, "Weissmann 2021", 0)
        add(g, weissmann_symbol(sym, genes[g]["species"]), "Weissmann 2021", 0)
        add(g, desc, "Weissmann 2021", 1)
    audit = {r["feature_id"]: r for r in pq.read_table(release / "nix-workbook/mapping_audit.parquet").to_pylist()}
    for r in pq.read_table(release / "nix-workbook/features.parquet").to_pylist():
        ids = audit[r["feature_id"]]["gene_ids"]
        if len(ids) == 1 and r["qc_tier"] != "T1":
            g = ids[0]
            if r["name"] and r["protein_name"] and g in genes:
                specialist[g].add((r["name"], r["protein_name"], "Nix"))
                add(g, r["name"], "Nix", 0)
                add(g, r["protein_name"], "Nix", 1)
    with (dest / "specialist-evidence.tsv").open("w") as f:
        out = csv.writer(f, delimiter="\t")
        out.writerow(["Component", "Description", "Locus", "Source", "Source record"])
        for original in WEISSMANN:
            g = original if original in genes else next(iter(cross[original]))
            for symbol, desc, src in sorted(specialist[g]):
                if src == "Weissmann 2021":
                    out.writerow([symbol, desc, g, src, original + " · doi:10.1093/gbe/evaa251"])
        for row in pq.read_table(release / "nix-workbook/features.parquet").to_pylist():
            ids = audit[row["feature_id"]]["gene_ids"]
            if len(ids) == 1 and (row["name"], row["protein_name"], "Nix") in specialist.get(ids[0], set()):
                out.writerow(
                    [
                        row["name"],
                        row["protein_name"],
                        ids[0],
                        "Nix",
                        row["protein_group"] + " · row " + str(row["source_row"]),
                    ]
                )
    at = {r["id"]: r["description"] for r in csv.DictReader((work / "At_genes.tsv").open(), delimiter="\t")}
    for r in csv.DictReader((work / "groups.tsv").open(), delimiter="\t"):
        g, agi = r["gene"], r["agi"]
        if not agi:
            continue
        add(g, agi, "Arabidopsis best hit", 0)
        symbol, sep, desc = at.get(agi, "").partition(" | ")
        if sep:
            add(g, symbol, "Arabidopsis best hit", 0)
            add(g, desc, "Arabidopsis best hit", 1)
        for alias in {"AT3G01310": ["VIH2"], "AT5G15070": ["VIH1"]}.get(agi, []):
            add(g, alias, "Arabidopsis best hit", 0)
    checks = json.loads((ROOT / "curation/mercator-v9-checksums.json").read_text())
    with gzip.open(dest / "protein-annotations.tsv.gz", "wt") as f, (dest / "unmatched.tsv").open("w") as u:
        out = csv.writer(f, delimiter="\t")
        unmatched = csv.writer(u, delimiter="\t")
        out.writerow(
            [
                "Component",
                "Category name",
                "Swiss-Prot description",
                "Gene ID",
                "Species",
                "Protein",
                "BIN",
                "Functional hierarchy",
            ]
        )
        unmatched.writerow(["Species", "Source gene", "Canonical gene", "Protein"])
        for sp in ["Zm", "Sb", "Sv"]:
            path = raw / f"{sp}_table.zip"
            member, digest = checks[path.name]
            if hashlib.sha256(path.read_bytes()).hexdigest() != digest:
                raise ValueError(path)
            with zipfile.ZipFile(path) as z, z.open(member) as stream:
                for r in csv.DictReader(io.TextIOWrapper(stream), delimiter="\t", quoting=csv.QUOTE_NONE):
                    original = re.search(r"\bgene:(\S+)", r["Original description"])[1]
                    g = canonical(original)
                    code = r["Category code"]
                    cat = r["Category name"]
                    swiss = r["Swiss-Prot annotation"].partition(" OS=")[0].strip()
                    marker = re.search(r"\*\(([^()]+)\)", cat)
                    component = marker[1] if marker else ""
                    out.writerow([component, cat, swiss, g, sp, r["Sequence"], code, r["Functional hierarchy"]])
                    if genes.get(g, {}).get("species") != sp:
                        unmatched.writerow([sp, original, g, r["Sequence"]])
                        continue
                    informative = (
                        not code.startswith("99.")
                        and cat.lower() not in GENERIC
                        and not re.fullmatch(r"(?:EC\s*)?[\d.-]+", cat)
                    )
                    assignments[g].add(
                        (
                            component if informative else "",
                            cat if informative else "",
                            swiss,
                            code if informative else "",
                        )
                    )
                    if informative:
                        add(g, component, "Mercator4", 0)
                        add(g, cat, "Mercator4", 1)
                        add(g, code, "Mercator4", 0)
                        add(g, r["Functional hierarchy"], "Mercator4", 1)
                        ndh = re.fullmatch(r"Ndh([A-Z])", component)
                        if ndh:
                            add(g, "NDH subunit " + ndh[1], "Mercator4", 1)
                    add(g, swiss, "Swiss-Prot", 1)
    effective = {}
    evidence_keys = {}
    for g in genes:
        components, categories, swiss, codes = [sorted({row[i] for row in assignments[g] if row[i]}) for i in range(4)]
        locks = sorted(row for row in specialist[g] if row[2] == "Nix")
        if locks:
            components = sorted({s for s, d, p in locks})
            categories = sorted({d for s, d, p in locks})
            source = " / ".join(sorted({p for s, d, p in locks}))
            if len(locks) > 1:
                review.add(g)
        else:
            source = "Mercator4" if categories or swiss else ""
        label = " | ".join(categories or swiss)
        effective[g] = (" | ".join(components), label, " | ".join(swiss), source)
        evidence_keys[g] = (
            frozenset(map(symbol_key, components)),
            frozenset(codes),
            frozenset(map(symbol_key, categories or swiss)),
        )
    with (
        gzip.open(dest / "orthologue-review.tsv.gz", "wt") as f,
        gzip.open(dest / "orthologue-suggestions.tsv.gz", "wt") as fs,
    ):
        out = csv.writer(f, delimiter="\t")
        suggest = csv.writer(fs, delimiter="\t")
        out.writerow(
            [
                "Locus A",
                "Locus B",
                "Component A",
                "Component B",
                "Annotation A",
                "Annotation B",
                "Source A",
                "Source B",
                "BINs A",
                "BINs B",
            ]
        )
        suggest.writerow(["Unannotated locus", "Direct donor", "Donor annotation", "Donor source"])
        for r in csv.DictReader((release / "relationship-audit/ortholog-pairs.csv").open()):
            a, b = r["gene_a"], r["gene_b"]
            if r["current_type"] != "ortholog" or a not in genes or b not in genes:
                continue
            db.executemany("INSERT OR IGNORE INTO ann_edge VALUES(?,?)", [(a, b), (b, a)])
            ea, eb = effective[a], effective[b]
            if bool(ea[1]) != bool(eb[1]):
                missing, donor = (a, b) if eb[1] else (b, a)
                suggest.writerow([missing, donor, effective[donor][1], effective[donor][3]])
            if any(x and y and x != y for x, y in zip(evidence_keys[a], evidence_keys[b], strict=True)):
                review.update((a, b))
                out.writerow(
                    [
                        a,
                        b,
                        ea[0],
                        eb[0],
                        ea[1],
                        eb[1],
                        ea[3],
                        eb[3],
                        ",".join(sorted(evidence_keys[a][1])),
                        ",".join(sorted(evidence_keys[b][1])),
                    ]
                )
    db.executemany(
        "INSERT INTO ann_gene VALUES(?,?,?,?,?,?,?,?,?)",
        (
            (ordinal[g], g, genes[g]["species"], *effective[g], json.dumps(sorted(names[g])), int(g in review))
            for g in genes
        ),
    )
    for tid, text in db.execute("SELECT tid,term FROM ann_term WHERE tid IN (SELECT tid FROM ann_link WHERE kind=1)"):
        db.executemany("INSERT INTO ann_word VALUES(?,?)", ((w, tid) for w in set(words(text))))
    db.executescript(
        "CREATE INDEX ann_by_key ON ann_term(skey);CREATE INDEX ann_by_term ON ann_link(tid,kind,gid,src);"
    )
    db.commit()
    db.close()
    if (release / "evolution_members.parquet").is_file():
        shutil.copyfile(release / "evolution_members.parquet", dest / "evolution_members.parquet")
    stage.replace(dest / "annotations.sqlite")


if __name__ == "__main__":
    parser = argparse.ArgumentParser()
    for arg in ["release", "raw", "work", "dest"]:
        parser.add_argument(arg, type=Path)
    build(**vars(parser.parse_args()))
