"""Exercise the runner through its CLI, including missing partners and overlapping gene-level flags."""

import csv
import hashlib
import json
import os
import sqlite3
import subprocess
import sys
from pathlib import Path

from wimp.annotation_catalogue import DISPLAY_PRIORITY, NAME_COLUMNS
from wimp.relationships import ten_plant_contract


def test_short_codes_on_direct_edges(tmp_path):
    database = tmp_path / "annotations.sqlite"
    rows = {
        "mA": (
            "Zm",
            dict(mercator_family="UPL3", arabidopsis_best_hit="UPL3", symbol="HUB", symbol_source="WIMP curated"),
        ),
        "sB": ("Sb", dict(arabidopsis_best_hit="upl3")),
        "vC": ("Sv", dict(nix_annotation="ASK1")),
        "sD": ("Sb", dict(mercator_family="NF-YA", swiss_prot_name="kinase family")),
        "vE": ("Sv", dict(symbol="4CL", symbol_source="WIMP curated")),
        "mF": ("Zm", dict(gene_name="HUB", gene_name_source="MaizeGDB v4")),
        "sG": ("Sb", dict(mercator_family="1234", swiss_prot_name="ALPHAB")),
        "vH": ("Sv", dict(mercator_family="DCT2.1")),
    }
    columns = (*DISPLAY_PRIORITY, *NAME_COLUMNS, "display_label")
    db = sqlite3.connect(database)
    with db:
        db.execute("CREATE TABLE ann_gene(gene_id PRIMARY KEY, species)")
        db.execute(f"CREATE TABLE ann_values(gene_id PRIMARY KEY, {', '.join(columns)})")
        db.execute("CREATE TABLE ann_edge(a, b, PRIMARY KEY(a,b))")
        for gene, (species, fields) in rows.items():
            db.execute("INSERT INTO ann_gene VALUES (?, ?)", (gene, species))
            values = [gene, *(fields.get(col) for col in columns)]
            db.execute(f"INSERT INTO ann_values VALUES ({', '.join('?' for _ in values)})", values)
        for a, b in (("mA", "sB"), ("mA", "vC"), ("mA", "sD"), ("mF", "sG"), ("sD", "vH")):
            db.executemany("INSERT INTO ann_edge VALUES (?, ?)", [(a, b), (b, a)])
    db.close()
    manifest = {
        "release_id": "fixture",
        "gene_count": len(rows),
        "relationship_contract": {
            **ten_plant_contract(),
            "species": ["Zm", "Sb", "Sv"],
            "default_scope": "direct_orthologs",
        },
        "files": {"annotations.sqlite": hashlib.sha256(database.read_bytes()).hexdigest()},
    }
    (tmp_path / "manifest.json").write_text(json.dumps(manifest))
    output = tmp_path / "results"
    env = {**os.environ, "PYTHONPATH": str(Path("src").resolve())}
    cmd = [
        sys.executable,
        "scripts/compare_short_code_orthologues.py",
        str(tmp_path),
        str(output),
        "--expect-coded-genes",
    ]
    rejected = subprocess.run([*cmd, "4"], env=env, capture_output=True, text=True)
    assert rejected.returncode and "Expected 4 coded genes, found 5" in rejected.stderr
    assert not output.exists()
    subprocess.run([*cmd, "5"], env=env, check=True)
    result = json.loads((output / "summary.json").read_text())
    assert result["genes"]["all_codes"]["All"] == {
        "coded_genes": 5,
        "no_direct_orthologue": 1,
        "all_partners_share_a_code": 1,
        "any_different": 2,
        "any_missing": 2,
        "both_different_and_missing": 1,
        "different_or_missing": 3,
        "any_partial_overlap": 2,
        "any_unequal_sets_or_missing": 4,
    }
    assert result["pairs"]["all_codes"] == {
        "identical": 0,
        "partial_overlap": 1,
        "different": 1,
        "missing": 2,
        "neither_coded": 1,
    }
    with (output / "coded-genes.csv").open() as stream:
        genes = {row["gene_id"]: row for row in csv.DictReader(stream)}
    assert set(genes) == {"mA", "sB", "vC", "vE", "mF"}
    assert json.loads(genes["mA"]["code_sources_json"])["UPL3"] == ["A. thaliana best hit", "Mercator4"]
    assert genes["mA"]["numbered_codes_identical"] == "1"
    assert genes["sB"]["all_codes_direct_orthologues"] == "1"
    assert genes["vE"]["all_codes_missing"] == "0"
    assert genes["mF"]["numbered_codes_direct_orthologues"] == ""
    with (output / "direct-orthologue-pairs.csv").open() as stream:
        pairs = list(csv.DictReader(stream))
    assert len(pairs) == 4
    assert {(row["gene_a"], row["gene_b"]) for row in pairs} == {
        ("mA", "sB"),
        ("mA", "vC"),
        ("mA", "sD"),
        ("mF", "sG"),
    }
