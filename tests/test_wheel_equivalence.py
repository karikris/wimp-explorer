"""Step 3: Installed-wheel vs repository build equivalence and builder safety tests."""

from __future__ import annotations

import hashlib
import json
import os
import shutil
import subprocess
import threading
from pathlib import Path

import pyarrow.parquet as pq
import pytest

from _source_fixture import create_source_fixture
import wimp.build as build_mod
from wimp.wheel_environment import install_wheel, installed_dependencies, dependency_mismatches

ROOT = Path(__file__).resolve().parents[1]


def _read_release_tables(release: Path) -> dict[str, list[dict]]:
    tables: dict[str, list[dict]] = {}
    for name in ("genes.parquet", "aliases.parquet", "links.parquet", "curation.parquet", "datasets.parquet", "species.parquet"):
        tables[name] = pq.ParquetFile(release / name).read().to_pylist()
    for part in sorted(release.glob("observations/*/part.parquet")):
        rel = str(part.relative_to(release))
        tables[rel] = pq.ParquetFile(part).read().to_pylist()
    return tables


def _assert_expected_scientific_results(release: Path, proteome_digests: dict[str, str]) -> None:
    manifest = json.loads((release / "manifest.json").read_text(encoding="utf-8"))
    expected_naming_sha = hashlib.sha256((ROOT / "curation/gene_names.json").read_bytes()).hexdigest()
    assert manifest["naming_registry_sha256"] == expected_naming_sha
    for fname, digest in proteome_digests.items():
        assert manifest["source_inputs"][fname] == digest

    aliases = {(r["alias"], r["gene_id"], r["method"]) for r in pq.ParquetFile(release / "aliases.parquet").read().to_pylist()}
    # Independently specified expected curated symbols from curation/gene_names.json.
    for rbc_alias in ("rbcL", "RBCL", "RbcL", "Rubisco large subunit"):
        assert (rbc_alias, "ZemaCp032", "curated_symbol") in aliases
    assert ("PEPC1", "Zm00001d046170", "curated_symbol") in aliases

    # Friso 8.0 normalized to "8" and linked to ZemaCp032 via curated_plastid_reference.
    friso_obs = pq.ParquetFile(release / "observations/dataset=friso/part.parquet").read().to_pylist()
    assert [o["feature_id"] for o in friso_obs] == ["8"]
    friso_oid = friso_obs[0]["observation_id"]

    links = {(r["observation_id"], r["gene_id"], r["method"]) for r in pq.ParquetFile(release / "links.parquet").read().to_pylist()}
    assert (friso_oid, "ZemaCp032", "curated_plastid_reference") in links
    assert ("majeran08:2", "ZemaCp032", "curated_plastid_reference") in links
    assert ("majeran05:2", "ZemaCp032", "curated_plastid_reference") in links


def test_installed_wheel_and_repo_builds_produce_equivalent_scientific_results(tmp_path: Path):
    uv = shutil.which("uv")
    if not uv:
        pytest.skip("uv is required to build and install the isolated wheel")

    fixture = create_source_fixture(tmp_path / "source")
    source = fixture["source"]
    bez_sha = fixture["bez_sha256"]
    proteome_digests = fixture["proteome_digests"]

    # 1. Build directly from repository checkout.
    repo_out = tmp_path / "release-repo"
    build_mod.build(source, repo_out, staging=True, expected_bez_sha256=bez_sha)
    build_mod.validate(repo_out)
    _assert_expected_scientific_results(repo_out, proteome_digests)

    # 2. Build wheel and install into an isolated venv outside the checkout.
    wheel_dir = tmp_path / "dist"
    built = subprocess.run(
        [uv, "build", "--wheel", "--out-dir", str(wheel_dir)],
        cwd=ROOT,
        capture_output=True,
        text=True,
        check=False,
    )
    assert built.returncode == 0, built.stderr
    wheels = sorted(wheel_dir.glob("wimp-*.whl"))
    assert len(wheels) == 1

    venv_dir = tmp_path / "isolated-venv"
    venv_python, _ = install_wheel(wheels[0], venv_dir)
    inventory = installed_dependencies(venv_python)
    mismatches = dependency_mismatches(inventory)
    assert not mismatches, "Dependency environment mismatch before scientific comparison: " + "; ".join(mismatches)
    (tmp_path / "wheel-dependencies.json").write_text(json.dumps(inventory, indent=2) + "\n")

    clean_env = {k: v for k, v in os.environ.items() if k != "PYTHONPATH"}
    isolated_cwd = tmp_path / "outside-checkout"
    isolated_cwd.mkdir()

    # Confirm the isolated interpreter imports wimp from site-packages (not the repo checkout)
    # and can resolve packaged php_bundle + validation_hosted resources outside the checkout.
    probe = subprocess.run(
        [
            str(venv_python),
            "-c",
            (
                "import json, wimp; from pathlib import Path; "
                "from wimp.php_bundle import runtime_sources; "
                "from wimp.resources import packaged_sha256, packaged_text; "
                "print(json.dumps({"
                "'wimp_file': str(Path(wimp.__file__).resolve()), "
                "'runtime_count': len(runtime_sources()), "
                "'backend_sha': packaged_sha256('php_shared/backend.php', 'hosting/shared/backend.php'), "
                "'helper_len': len(packaged_text('validation_hosted.php', 'scripts/validation_hosted.php'))"
                "}))"
            ),
        ],
        cwd=isolated_cwd,
        env=clean_env,
        capture_output=True,
        text=True,
        check=False,
    )
    assert probe.returncode == 0, probe.stderr
    probe_data = json.loads(probe.stdout)
    assert not Path(probe_data["wimp_file"]).is_relative_to(ROOT)
    assert probe_data["runtime_count"] >= 20
    assert probe_data["backend_sha"] == hashlib.sha256((ROOT / "hosting/shared/backend.php").read_bytes()).hexdigest()
    assert probe_data["helper_len"] > 100

    # 3. Run installed `wimp build` and `wimp validate` CLI outside the checkout with PYTHONPATH cleared.
    wheel_out = tmp_path / "release-wheel"
    wimp_cli = venv_dir / "bin/wimp"
    run_build = subprocess.run(
        [
            str(wimp_cli),
            "build",
            "--source",
            str(source),
            "--output",
            str(wheel_out),
            "--staging",
            "--bez-workbook-sha256",
            bez_sha,
        ],
        cwd=isolated_cwd,
        env=clean_env,
        capture_output=True,
        text=True,
        check=False,
    )
    assert run_build.returncode == 0, run_build.stderr

    run_validate = subprocess.run(
        [str(wimp_cli), "validate", str(wheel_out)],
        cwd=isolated_cwd,
        env=clean_env,
        capture_output=True,
        text=True,
        check=False,
    )
    assert run_validate.returncode == 0, run_validate.stderr

    _assert_expected_scientific_results(wheel_out, proteome_digests)

    # 4. Assert full scientific equivalence between repo-checkout build and installed-wheel build.
    assert _read_release_tables(repo_out) == _read_release_tables(wheel_out)
    repo_manifest = json.loads((repo_out / "manifest.json").read_text(encoding="utf-8"))
    wheel_manifest = json.loads((wheel_out / "manifest.json").read_text(encoding="utf-8"))
    for key in (
        "schema_version", "adapter_version", "naming_registry_sha256", "source_inputs",
        "dataset_count", "retired_datasets", "observation_count", "gene_count", "source_workbook_sha256",
    ):
        assert wheel_manifest[key] == repo_manifest[key], f"Manifest drift for {key}"


def test_two_builds_targeting_same_destination_do_not_clobber(tmp_path: Path, monkeypatch):
    fixture = create_source_fixture(tmp_path / "source")
    source = fixture["source"]
    bez_sha = fixture["bez_sha256"]
    dest = tmp_path / "same-destination"

    # Synchronize two concurrent builds right before publishing to the same destination.
    barrier = threading.Barrier(2, timeout=15)
    real_publish = build_mod._publish_staging_dir

    def synchronized_publish(temp: Path, output: Path) -> None:
        barrier.wait()
        real_publish(temp, output)

    monkeypatch.setattr(build_mod, "_publish_staging_dir", synchronized_publish)

    outcomes: list[str] = []
    lock = threading.Lock()

    def worker() -> None:
        try:
            build_mod.build(source, dest, staging=True, expected_bez_sha256=bez_sha)
            outcome = "ok"
        except ValueError as exc:
            outcome = f"error:{exc}"
        with lock:
            outcomes.append(outcome)

    threads = [threading.Thread(target=worker), threading.Thread(target=worker)]
    for t in threads:
        t.start()
    for t in threads:
        t.join(timeout=30)

    assert sorted(outcomes)[0].startswith("error:Release already exists")
    assert sorted(outcomes)[1] == "ok"
    build_mod.validate(dest)
    assert list(tmp_path.glob(".*.building.*")) == []

    # Sequential second build targeting the same destination must also fail loudly.
    monkeypatch.setattr(build_mod, "_publish_staging_dir", real_publish)
    with pytest.raises(ValueError, match="Release already exists"):
        build_mod.build(source, dest, staging=True, expected_bez_sha256=bez_sha)


def test_interrupted_build_cleans_up_and_allows_clean_retry(tmp_path: Path, monkeypatch):
    fixture = create_source_fixture(tmp_path / "source")
    source = fixture["source"]
    bez_sha = fixture["bez_sha256"]
    dest = tmp_path / "retry-target"

    real_write = build_mod.write

    def interrupt_on_links(path: Path, rows):
        if path.name == "links.parquet":
            raise RuntimeError("Simulated mid-build interruption")
        return real_write(path, rows)

    monkeypatch.setattr(build_mod, "write", interrupt_on_links)
    with pytest.raises(RuntimeError, match="Simulated mid-build interruption"):
        build_mod.build(source, dest, staging=True, expected_bez_sha256=bez_sha)

    assert not dest.exists()
    assert list(tmp_path.glob(".*.building.*")) == []

    # Even if an orphaned temp dir from a prior hard crash exists, retry succeeds cleanly.
    orphan = tmp_path / ".retry-target.building.orphaned"
    orphan.mkdir()
    monkeypatch.setattr(build_mod, "write", real_write)
    build_mod.build(source, dest, staging=True, expected_bez_sha256=bez_sha)
    build_mod.validate(dest)
    _assert_expected_scientific_results(dest, fixture["proteome_digests"])


def test_duplicate_or_missing_species_proteome_fasta_fails_loudly(tmp_path: Path):
    fixture = create_source_fixture(tmp_path / "source")
    source = fixture["source"]
    bez_sha = fixture["bez_sha256"]
    proteomes = source / "thylakoid_scan/proteomes"

    # Two matching FASTAs for Zm must fail loudly rather than picking arbitrarily.
    duplicate = proteomes / "Zm_second.pep.fa.gz"
    shutil.copyfile(proteomes / "Zm_fixture.pep.fa.gz", duplicate)
    with pytest.raises(ValueError, match="Ambiguous proteome FASTA for species Zm"):
        build_mod.build(source, tmp_path / "ambig-out", staging=True, expected_bez_sha256=bez_sha)
    assert not (tmp_path / "ambig-out").exists()

    # Zero matching FASTAs for Zm must also fail loudly with a clear error.
    duplicate.unlink()
    (proteomes / "Zm_fixture.pep.fa.gz").unlink()
    with pytest.raises(ValueError, match="Missing proteome FASTA for species Zm"):
        build_mod.build(source, tmp_path / "missing-out", staging=True, expected_bez_sha256=bez_sha)
    assert not (tmp_path / "missing-out").exists()
