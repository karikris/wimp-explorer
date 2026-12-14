"""Residue semantics must not invent matches or renumber gapped proteins."""

import json
import os
import shutil
import subprocess

import pytest


def test_php_residue_semantics_and_overview_cover_all_columns():
    php = os.environ.get("PHP_BIN") or shutil.which("php")
    if not php:
        pytest.skip("Supply PHP_BIN")
    code = r"""require 'hosting/shared/homology.php';$r=[];foreach([['A','A'],['A','D'],['A','-'],['-','A'],['X','X'],['A','X']] as $p)$r[]=\Wimp\Shared\proteinClass(...$p);echo json_encode([$r,\Wimp\Shared\proteinOverview('AA-XD','AAAAD',2)]);"""
    classes, bins = json.loads(subprocess.check_output([php, "-n", "-r", code]))
    assert classes == ["same", "different", "different", "gap", "unknown", "unknown"]
    assert [(b["start"], b["end"]) for b in bins] == [(0, 2), (2, 5)]
    totals = {k: sum(b["counts"][k] for b in bins) for k in classes}
    assert totals == dict(same=3, different=0, gap=1, unknown=1)


def test_packed_stream_checks_checksum_and_preserves_rows(tmp_path):
    import gzip
    import importlib.util

    php = os.environ.get("PHP_BIN") or shutil.which("php")
    if not php:
        pytest.skip("Supply PHP_BIN")
    spec = importlib.util.spec_from_file_location("homology_pack", "scripts/pack_homology_assets.py")
    module = importlib.util.module_from_spec(spec)
    spec.loader.exec_module(module)
    assets = tmp_path / "assets"
    family = assets / "families/OG000/OG0000001"
    family.mkdir(parents=True)
    (assets / "cohort.json").write_text(json.dumps(dict(run_id="test", index_sha256="test")))
    for name in ["meta", "genes", "pairs", "duplications"]:
        path = family / (name + (".json.gz" if name == "meta" else ".jsonl.gz"))
        path.write_bytes(gzip.compress(b'{"gene":"test","aligned":"A-X"}\n'))
    validation = tmp_path / "gate.json"
    validation.write_text(json.dumps(dict(run_id="test", index_sha256="test", passed=True, families=1, genes=1)))
    output = tmp_path / "packed"
    module.pack(assets, validation, output)
    code = r"""require 'hosting/shared/backend.php';require 'hosting/shared/homology.php';try{$s=\Wimp\Shared\homologStream($argv[1],'OG0000001','genes');echo stream_get_contents($s);}catch(\Wimp\Shared\HttpError $e){echo 'rejected:'.$e->status;}"""
    args = [php, "-n", "-r", code, str(output)]
    assert json.loads(subprocess.check_output(args)) == dict(gene="test", aligned="A-X")
    data = output / "packs/01.bin"
    data.write_bytes(data.read_bytes().replace(b"\x1f\x8b", b"\x1e\x8b"))
    assert subprocess.check_output(args) == b"rejected:409"
