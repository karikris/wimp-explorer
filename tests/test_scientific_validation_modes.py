"""Keep the retired optimization defects covered without changing the release data."""

import ast
import gzip
import hashlib
import json
import sqlite3
import subprocess
import sys
from pathlib import Path

import pytest

ROOT = Path(__file__).resolve().parents[1]
MODES = [[], ["-O"], ["-OO"]]


@pytest.mark.parametrize("module", ["src/wimp/nix_workbook.py", "scripts/reconcile_phase5.py"])
def test_required_scientific_checks_are_not_debug_assertions(module):
    tree = ast.parse((ROOT / module).read_text())
    assert not any(isinstance(node, ast.Assert) for node in ast.walk(tree)), module


@pytest.mark.parametrize("flags", MODES, ids=["normal", "O", "OO"])
def test_nix_abundance_validation_survives_optimization(flags):
    code = """
import math
from wimp.nix_workbook import mean_se

if mean_se([None, 0, 2]) != (1, 1, 2):
    raise RuntimeError('Valid Nix measurements changed')
for invalid in (-1, math.nan, math.inf, True, '2'):
    try:
        mean_se([invalid])
    except ValueError:
        continue
    raise RuntimeError('Invalid abundance accepted: ' + repr(invalid))
print('valid control accepted; five invalid abundances rejected')
"""
    result = subprocess.run(  # noqa: S603 -- fixed Python regression in the current interpreter
        [sys.executable, *flags, "-c", code], cwd=ROOT, capture_output=True, text=True, check=False,
    )
    assert result.returncode == 0, result.stdout + result.stderr
    assert result.stdout.strip() == "valid control accepted; five invalid abundances rejected"


@pytest.mark.parametrize("flags", MODES, ids=["normal", "O", "OO"])
def test_phase5_lineage_validation_survives_optimization(tmp_path, flags):
    candidate, run = tmp_path / "candidate", tmp_path / "run"
    pair = ("SEVIR.1G000100", "Sobic.003G328100")
    inputs = run / "verified-inputs.json"
    index = run / "candidate/evolution/evolution.sqlite"
    native = run / "input/OrthoFinder/Results_cohort"
    log, output = native / "Log.txt", native / "Orthologs/Sv.tsv.gz"
    audit, proof = candidate / "relationship-audit/ortholog-pairs.csv", candidate / "inference/release.json"
    for path in (inputs, index, log, output, audit, proof):
        path.parent.mkdir(parents=True, exist_ok=True)
    inputs.write_text(json.dumps({"inputs": []}))
    index.write_bytes(b"synthetic index bytes")
    log.write_text("synthetic native log\n")
    with gzip.open(output, "wt") as handle:
        handle.write("Species\tSv\tOrthologs\nSb\t" + pair[0] + "\t" + pair[1] + "\n")
    audit.write_text("gene_a,gene_b,current_type\n" + ",".join(pair) + ",ortholog\n")
    with sqlite3.connect(candidate / "annotations.sqlite") as db:
        db.execute("CREATE TABLE ann_edge(a TEXT,b TEXT)")
        db.execute("INSERT INTO ann_edge VALUES (?,?)", pair)
    proof.write_text(json.dumps({
        "run_id": run.name,
        "input_receipt_sha256": hashlib.sha256(inputs.read_bytes()).hexdigest(),
        "index_sha256": hashlib.sha256(index.read_bytes()).hexdigest(),
        "native_log_sha256": hashlib.sha256(log.read_bytes()).hexdigest(),
    }))
    code = """
import sys
from pathlib import Path
from scripts.reconcile_phase5 import trace

candidate, run = map(Path, sys.argv[1:])
if trace(candidate, run)['run'] != run.name:
    raise RuntimeError('Valid lineage fixture rejected')
inputs = run / 'verified-inputs.json'
inputs.write_text(inputs.read_text() + '\\n')
try:
    trace(candidate, run)
except ValueError as error:
    if str(error) != 'Orthology checksum differs: inputs':
        raise
else:
    raise RuntimeError('Tampered lineage input accepted')
print('valid control accepted; changed lineage checksum rejected')
"""
    result = subprocess.run(  # noqa: S603 -- fixed Python regression with isolated fixture paths
        [sys.executable, *flags, "-c", code, str(candidate), str(run)],
        cwd=ROOT, capture_output=True, text=True, check=False,
    )
    assert result.returncode == 0, result.stdout + result.stderr
    assert result.stdout.strip() == "valid control accepted; changed lineage checksum rejected"
