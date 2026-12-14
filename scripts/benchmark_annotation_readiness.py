"""Measure cold startup and repeated /readyz latency against a release annotation SQLite index."""

import argparse
import hashlib
import json
import os
import shutil
import sqlite3
import statistics
import tempfile
import time
from pathlib import Path

from fastapi.testclient import TestClient

from wimp.annotation_search import SOURCES, symbol_key
from wimp.api import app
from wimp.build import write
from wimp.release_inventory import finalize
from wimp.relationships import ten_plant_contract


def _build_synthetic_release(root: Path, pad_rows: int) -> Path:
    release = root / "bench-release"
    obs_dir = release / "observations" / "dataset=denton"
    obs_dir.mkdir(parents=True)
    write(release / "datasets.parquet", [{"dataset_id": "denton", "label": "Denton", "species": "Zm", "assay": "RNA"}])
    write(release / "genes.parquet", [
        {"gene_id": "Zm00001d046170", "species": "Zm", "description": "PEPC1"},
        {"gene_id": "Zm00001d031850", "species": "Zm", "description": "PGR5"},
    ])
    write(release / "aliases.parquet", [
        {"alias": "PEPC1", "gene_id": "Zm00001d046170", "method": "curated_symbol"},
        {"alias": "PGR5", "gene_id": "Zm00001d031850", "method": "curated_symbol"},
    ])
    write(release / "links.parquet", [{"observation_id": "o1", "gene_id": "Zm00001d046170", "method": "direct"}])
    write(obs_dir / "part.parquet", [{
        "observation_id": "o1", "dataset_id": "denton", "species": "Zm", "feature_id": "Zm00001d046170",
        "effect": -2.5, "status": "observed", "effect_semantics": "direct",
    }])

    db_path = release / "annotations.sqlite"
    db = sqlite3.connect(db_path)
    try:
        db.executescript("""
            CREATE TABLE ann_gene(gid INTEGER PRIMARY KEY,gene_id TEXT UNIQUE,species TEXT,component TEXT,
              description TEXT,swiss TEXT,annotation_source TEXT,names_json TEXT,review INTEGER);
            CREATE TABLE ann_term(tid INTEGER PRIMARY KEY,term TEXT,skey TEXT);
            CREATE TABLE ann_word(word TEXT,tid INTEGER,PRIMARY KEY(word,tid)) WITHOUT ROWID;
            CREATE TABLE ann_link(gid INTEGER,tid INTEGER,src INTEGER,kind INTEGER,field INTEGER);
            CREATE TABLE ann_values(gene_id TEXT PRIMARY KEY,display_label TEXT,display_label_source TEXT,
              annotation_review_flags TEXT,comparisons_evaluated TEXT,symbol TEXT,symbol_source TEXT,
              gene_name TEXT,gene_name_source TEXT,swiss_prot_name TEXT,mercator_family TEXT) WITHOUT ROWID;
            CREATE TABLE wimp_maize_v5_models(v5_gene_id TEXT PRIMARY KEY,accepted_symbol TEXT,full_name TEXT,
              raw_symbols TEXT,raw_names TEXT,aliases TEXT) WITHOUT ROWID;
            CREATE TABLE wimp_maize_v5_terms(term_key TEXT,v5_gene_id TEXT,kind INTEGER,term TEXT,
              PRIMARY KEY(term_key,v5_gene_id,kind,term)) WITHOUT ROWID;
            CREATE TABLE wimp_maize_v4_v5(v4_gene_id TEXT,v5_gene_id TEXT,pan_genes INTEGER,maizemine INTEGER,
              pan_forward INTEGER,pan_reverse INTEGER,mine_forward INTEGER,mine_reverse INTEGER,auto_lookup INTEGER,
              mapping_status TEXT,protein_exact INTEGER,PRIMARY KEY(v4_gene_id,v5_gene_id)) WITHOUT ROWID;
            CREATE INDEX idx_ann_term_skey ON ann_term(skey);
            CREATE INDEX idx_ann_link_tid ON ann_link(tid, gid);
        """)
        base_genes = [
            (1, "Zm00001d046170", "Zm", "Phosphoenolpyruvate carboxylase 1", '["PEPC1"]', "PEPC1"),
            (2, "Zm00001d031850", "Zm", "Proton gradient regulation 5", '["PGR5"]', "PGR5"),
        ]
        for gid, gene_id, species, desc, names_json, sym in base_genes:
            db.execute("INSERT INTO ann_gene VALUES(?,?,?,'',?,'','WIMP curated',?,0)", (gid, gene_id, species, desc, names_json))
            db.execute("INSERT INTO ann_values VALUES(?,?,'WIMP curated','[]','[]',?,'WIMP curated',?,NULL,NULL,NULL)", (gene_id, desc, sym, desc))
        terms = [(1, "Zm00001d046170"), (2, "PEPC1"), (3, "Zm00001d031850"), (4, "PGR5")]
        links = [
            (1, 1, SOURCES.index("Locus"), 0, 0),
            (1, 2, SOURCES.index("WIMP curated"), 0, 1),
            (2, 3, SOURCES.index("Locus"), 0, 0),
            (2, 4, SOURCES.index("WIMP curated"), 0, 1),
        ]
        for tid, term in terms:
            db.execute("INSERT INTO ann_term VALUES(?,?,?)", (tid, term, symbol_key(term)))
        db.executemany("INSERT INTO ann_link VALUES(?,?,?,?,?)", links)

        # Pad the index to realistic multi-tens-of-MB production scale.
        if pad_rows > 0:
            filler = "chloroplast photosynthetic electron transport benchmark description " * 4
            db.executemany(
                "INSERT INTO ann_gene VALUES(?,?, 'Zm', '', ?, '', 'Assembly', '[]', 0)",
                [(i, f"ZmBench{i:07d}", filler) for i in range(10, 10 + pad_rows)],
            )
            db.executemany(
                "INSERT INTO ann_term VALUES(?,?,?)",
                [(i, f"ZmBench{i:07d}", f"zmbench{i:07d}") for i in range(10, 10 + pad_rows)],
            )
            db.executemany(
                "INSERT INTO ann_link VALUES(?,?,?,0,0)",
                [(i, i, SOURCES.index("Locus")) for i in range(10, 10 + pad_rows)],
            )
        db.commit()
    finally:
        db.close()

    buckets = [{} for _ in range(256)]
    for gid, label in (("Zm00001d046170", "PEPC1"), ("Zm00001d031850", "PGR5")):
        buckets[hashlib.sha256(gid.encode()).digest()[0]][gid] = label
    payload = bytearray()
    offsets = [0]
    for bucket in buckets:
        payload.extend(json.dumps(bucket, separators=(",", ":")).encode("utf-8"))
        offsets.append(len(payload))
    header = json.dumps(
        {"format": 2, "release_id": "bench-release", "revision": "a" * 64, "offsets": offsets},
        separators=(",", ":"),
    ).encode("utf-8") + b"\n"
    (release / "plot-labels.pack").write_bytes(header + bytes(payload))

    contract = ten_plant_contract()
    homology = release / "homology"
    homology.mkdir()
    (homology / "cohort.json").write_text(json.dumps({
        "run_id": contract["run_id"], "index_sha256": contract["source_index_sha256"],
        "plants": [{"species": s, "name": s} for s in contract["inference_species"]],
    }))
    manifest = {
        "release_id": "bench-release",
        "staging": False,
        "dataset_count": 1,
        "annotation_index": 3,
        "relationship_contract": contract,
        "files": finalize(release),
    }
    (release / "manifest.json").write_text(json.dumps(manifest, indent=2))
    return release


def benchmark(release: Path, polls: int = 30, prepared: bool = True) -> dict:
    db_size_mb = round((release / "annotations.sqlite").stat().st_size / (1024 * 1024), 2)
    prev_rel = os.environ.get("WIMP_RELEASE")
    prev_prep = os.environ.get("WIMP_PREPARED_PREVIEW")
    os.environ["WIMP_RELEASE"] = str(release)
    if prepared:
        os.environ["WIMP_PREPARED_PREVIEW"] = "1"
    else:
        os.environ.pop("WIMP_PREPARED_PREVIEW", None)
    try:
        t0 = time.perf_counter()
        with TestClient(app) as client:
            cold_startup_ms = round((time.perf_counter() - t0) * 1000, 2)
            ready_ms = []
            for _ in range(polls):
                ts = time.perf_counter()
                res = client.get("/readyz")
                if res.status_code != 200:
                    raise RuntimeError(f"/readyz failed with HTTP {res.status_code}: {res.text}")
                ready_ms.append((time.perf_counter() - ts) * 1000)
            search_ms = []
            for _ in range(min(polls, 10)):
                ts = time.perf_counter()
                res = client.get("/api/v2/search", params={"q": "PEPC1"})
                if res.status_code != 200:
                    raise RuntimeError(f"/api/v2/search failed with HTTP {res.status_code}: {res.text}")
                search_ms.append((time.perf_counter() - ts) * 1000)
        return {
            "release": str(release),
            "annotations_sqlite_mb": db_size_mb,
            "cold_startup_ms": cold_startup_ms,
            "readyz_polls": polls,
            "readyz_median_ms": round(statistics.median(ready_ms), 2),
            "readyz_p95_ms": round(sorted(ready_ms)[int(0.95 * (len(ready_ms) - 1))], 2),
            "readyz_max_ms": round(max(ready_ms), 2),
            "search_median_ms": round(statistics.median(search_ms), 2),
        }
    finally:
        if prev_rel is None:
            os.environ.pop("WIMP_RELEASE", None)
        else:
            os.environ["WIMP_RELEASE"] = prev_rel
        if prev_prep is None:
            os.environ.pop("WIMP_PREPARED_PREVIEW", None)
        else:
            os.environ["WIMP_PREPARED_PREVIEW"] = prev_prep


def main() -> int:
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--release", type=Path, default=None, help="Existing release directory with annotations.sqlite")
    parser.add_argument("--synthetic-rows", type=int, default=120000, help="Pad rows when building synthetic benchmark index")
    parser.add_argument("--polls", type=int, default=30, help="Number of /readyz polls to time")
    args = parser.parse_args()
    if args.release is not None:
        print(json.dumps(benchmark(args.release.resolve(), polls=args.polls), indent=2))
        return 0
    tmp = Path(tempfile.mkdtemp(prefix="wimp-readyz-bench-"))
    try:
        rel = _build_synthetic_release(tmp, args.synthetic_rows)
        print(json.dumps(benchmark(rel, polls=args.polls), indent=2))
    finally:
        shutil.rmtree(tmp, ignore_errors=True)
    return 0


if __name__ == "__main__":
    raise SystemExit(main())
