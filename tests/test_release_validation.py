"""Exercise the scientific release gate through real Parquet files and Python interpreters."""

import hashlib
import json
import os
from pathlib import Path
import subprocess
import sys
import tarfile

import duckdb
import pytest

from wimp import build
from wimp.release_archive import restore_science


ROOT = Path(__file__).resolve().parents[1]
PUBLIC_PART = "observations/dataset=public/part.parquet"


def test_prepare_requires_the_frozen_index_and_proteomes(tmp_path, tables, monkeypatch):
    monkeypatch.syspath_prepend(str(ROOT / "scripts"))
    from prepare_relationship_release import prepare, verify_inference_inputs

    base = write_release(tmp_path, tables)
    evolution = tmp_path / "evolution"
    evolution.mkdir()
    index = evolution / "evolution.sqlite"
    index.write_bytes(b"small index fixture")
    frozen = json.loads((ROOT / "config/ten_plant_reference.json").read_text())
    cohort = list(reversed(frozen["inputs"]))
    source = {"run_id": frozen["run_id"], "index_sha256": build.sha(index)}
    (evolution / "release.json").write_text(json.dumps(source))
    (evolution / "cohort.json").write_text(json.dumps(cohort))
    output = tmp_path / "unpublished"
    with pytest.raises(ValueError, match="Inference index differs"):
        prepare(base, evolution, output, None)
    assert not output.exists()

    # Exercise the positive path with a small index and the authentic ten proteome records.
    fixture_reference = {**frozen, "index_sha256": source["index_sha256"]}
    verify_inference_inputs(source, cohort, index, fixture_reference)
    changed_proteome = {**cohort[0], "sha256": "0" * 64}
    with pytest.raises(ValueError, match="proteomes"):
        verify_inference_inputs(source, [changed_proteome, *cohort[1:]], index, fixture_reference)
    with pytest.raises(ValueError, match="proteomes"):
        verify_inference_inputs(source, [cohort[1], *cohort[1:]], index, fixture_reference)
    index.write_bytes(b"changed after handoff")
    with pytest.raises(ValueError, match="Inference index"):
        verify_inference_inputs(source, cohort, index, fixture_reference)


@pytest.fixture(params=[(), ("-O",), ("-OO",)], ids=["normal", "O", "OO"])
def flags(request):
    return request.param


@pytest.fixture
def tables():
    return {
        "genes.parquet": [{"gene_id": "G1"}, {"gene_id": "G2"}],
        "datasets.parquet": [
            dict(dataset_id="public", default_selected=True, publication_status="published"),
            dict(dataset_id="retired", default_selected=False, publication_status="published"),
        ],
        PUBLIC_PART: [
            dict(dataset_id="public", observation_id="P1"),
            dict(dataset_id="public", observation_id="P2"),
        ],
        "observations/dataset=retired/part.parquet": [dict(dataset_id="retired", observation_id="R1")],
        "links.parquet": [dict(gene_id="G1", observation_id="P1")],
    }


def write_release(tmp_path, tables, *, legacy=False, **changes):
    release = tmp_path / "candidate"
    files = {}
    for name, rows in tables.items():
        path = release / name
        build.write(path, rows)
        files[name] = hashlib.sha256(path.read_bytes()).hexdigest()
    manifest = dict(release_id="candidate", staging=False, orthology_run="fixture", files=files, dataset_count=2)
    if not legacy:
        manifest.update(
            public_datasets=["public"], default_datasets=["public"], retired_datasets=["retired"],
            dataset_count=1, archive_dataset_count=2, observation_count=2, archive_observation_count=3,
        )
    manifest.update(changes)
    (release / "manifest.json").write_text(json.dumps(manifest))
    return release


def run_python(cwd, flags, *args):
    env = {**os.environ, "PYTHONPATH": str(ROOT / "src")}
    env.pop("PYTHONOPTIMIZE", None)
    return subprocess.run([sys.executable, *flags, *args], cwd=cwd, env=env, text=True, capture_output=True, timeout=60)


def run_validate(release, flags):
    return run_python(release.parent, flags, "-m", "wimp.cli", "validate", release)


def assert_rejected(result, reason):
    assert result.returncode != 0, result.stdout
    assert f"ReleaseValidationError: {reason}" in result.stderr, result.stderr
    assert "Release checks passed" not in result.stdout


@pytest.mark.parametrize("legacy", [False, True], ids=["current", "legacy"])
def test_valid_release(tmp_path, tables, legacy, flags):
    result = run_validate(write_release(tmp_path, tables, legacy=legacy), flags)
    assert result.returncode == 0, result.stderr
    assert result.stdout.strip() == "Release checks passed"


@pytest.mark.parametrize(("changes", "reason"), [
    ({"archive_dataset_count": 3}, "datasets row count: expected 3, got 2"),
    ({"legacy": True, "dataset_count": 1}, "datasets row count: expected 1, got 2"),
    ({"public_datasets": ["missing"]}, "public_datasets mismatch: expected ['missing'], got ['public']"),
    ({"default_datasets": []}, "default_datasets mismatch: expected [], got ['public']"),
    ({"public_datasets": ["retired"], "retired_datasets": ["public"], "observation_count": 1},
     "default_datasets outside public_datasets: ['public']"),
    ({"dataset_count": 2}, "dataset_count (public datasets): expected 2, got 1"),
    ({"observation_count": 3}, "observation_count (public observations): expected 3, got 2"),
    ({"archive_observation_count": 2}, "archive_observation_count: expected 2, got 3"),
])
def test_inconsistent_manifest(tmp_path, tables, changes, reason, flags):
    assert_rejected(run_validate(write_release(tmp_path, tables, **changes), flags), reason)


@pytest.mark.parametrize(("name", "change", "reason"), [
    ("genes.parquet", {"gene_id": "G1"}, "Distinct non-null genes.gene_id values: expected 2, got 1"),
    ("genes.parquet", {"gene_id": None}, "Distinct non-null genes.gene_id values: expected 2, got 1"),
    (PUBLIC_PART, {"observation_id": "P1"}, "Distinct non-null observations.observation_id values: expected 3, got 2"),
    ("datasets.parquet", {"dataset_id": "public"}, "Distinct non-null datasets.dataset_id values: expected 2, got 1"),
    ("datasets.parquet", {"publication_status": "draft"},
     "Unapproved publication state for dataset 'retired': 'draft'"),
    ("links.parquet", {"gene_id": "unknown"}, "links.gene_id without a matching genes.gene_id: expected 0, got 1"),
    ("links.parquet", {"observation_id": "unknown"},
     "links.observation_id without a matching observations.observation_id: expected 0, got 1"),
])
def test_invalid_data_with_matching_checksums(tmp_path, tables, name, change, reason, flags):
    tables[name][-1].update(change)
    assert_rejected(run_validate(write_release(tmp_path, tables), flags), reason)


@pytest.fixture
def changed_file(tmp_path, tables):
    release = write_release(tmp_path, tables)
    name = "genes.parquet"
    expected = json.loads((release / "manifest.json").read_text())["files"][name]
    tables[name][-1]["gene_id"] = "another-valid-id"
    build.write(release / name, tables[name])
    actual = hashlib.sha256((release / name).read_bytes()).hexdigest()
    assert expected != actual
    return release, f"Checksum mismatch for {name}: expected {expected}, got {actual}"


def test_changed_file(changed_file, flags):
    release, reason = changed_file
    assert_rejected(run_validate(release, flags), reason)


def test_optimized_packaging_rejects_before_creating_archive(tmp_path, changed_file):
    release, reason = changed_file
    output = tmp_path / "out" / "bundle.tar.gz"
    result = run_python(tmp_path, ("-O",), ROOT / "scripts/package.py", "--release", release, "--output", output)
    assert_rejected(result, reason)
    assert not output.parent.exists()


@pytest.fixture
def package_candidate(tmp_path, tables):
    release = write_release(tmp_path, tables)
    donor = tmp_path / "donor"
    donor.mkdir()
    for name in ("genes.parquet", "observations"):
        target = (release / name).rename(donor / name)
        (release / name).symlink_to(target, target_is_directory=target.is_dir())
    (release / "private-notes.txt").write_text("outside the scientific manifest")
    return release, donor


def package_cli(tmp_path, release, output):
    return run_python(tmp_path, ("-OO",), ROOT / "scripts/package.py", "--release", release, "--output", output)


def test_package_restores_without_symlink_donors(tmp_path, package_candidate):
    release, donor = package_candidate
    web_source = tmp_path / "web" / "src"
    web_source.mkdir(parents=True)
    (web_source / "index.astro").write_text("<title>Explorer</title>")
    output = tmp_path / "out" / "bundle.tar.gz"
    result = package_cli(tmp_path, release, output)
    assert result.returncode == 0, result.stderr
    donor.rename(tmp_path / "offline")
    assert not (release / "genes.parquet").exists() and not (release / PUBLIC_PART).exists()
    restored, manifest = restore_science(output, tmp_path / "clean", "candidate")
    assert (restored / "manifest.json").read_bytes() == (release / "manifest.json").read_bytes()
    with tarfile.open(output) as archive:
        members = archive.getmembers()
        expected = {f"releases/candidate/{name}" for name in ("manifest.json", *manifest["files"])}
        assert {m.name for m in members} == expected
        assert len(members) == len(expected)
        assert all(m.isreg() for m in members)
    for name, checksum in manifest["files"].items():
        assert hashlib.sha256((restored / name).read_bytes()).hexdigest() == checksum


def test_restore_science_reads_a_previous_mixed_bundle(tmp_path, tables):
    release = write_release(tmp_path, tables)
    old_bundle = tmp_path / "previous.tar.gz"
    app_file = tmp_path / "index.html"
    app_file.write_text("<title>Previous Explorer</title>")
    with tarfile.open(old_bundle, "w:gz") as archive:
        archive.add(app_file, arcname="web/index.html")
        archive.add(release, arcname="releases/candidate")

    destination = tmp_path / "clean"
    restored, manifest = restore_science(old_bundle, destination, "candidate")
    assert (restored / "manifest.json").read_bytes() == (release / "manifest.json").read_bytes()
    assert set(destination.iterdir()) == {destination / "releases"}
    for name, checksum in manifest["files"].items():
        assert hashlib.sha256((restored / name).read_bytes()).hexdigest() == checksum


@pytest.mark.parametrize("damage", ["missing_file", "missing_directory", "checksum", "incomplete_manifest"])
def test_failed_package_preserves_previous_archive(tmp_path, package_candidate, tables, damage):
    release, donor = package_candidate
    output = tmp_path / "bundle.tar.gz"
    assert package_cli(tmp_path, release, output).returncode == 0
    original = output.read_bytes()
    if damage == "missing_file":
        (donor / "genes.parquet").unlink()
        reason = "genes"
    elif damage == "missing_directory":
        (donor / "observations").rename(donor / "offline")
        reason = "observations"
    elif damage == "checksum":
        build.write(donor / "genes.parquet", [*tables["genes.parquet"], {"gene_id": "G3"}])
        reason = "Checksum mismatch for genes.parquet"
    else:
        path = release / "manifest.json"
        manifest = json.loads(path.read_bytes())
        del manifest["files"][PUBLIC_PART]
        path.write_text(json.dumps(manifest))
        build.validate(release)  # The donor still supplies the omitted partition to source-side queries.
        reason = "public_datasets mismatch"
    result = package_cli(tmp_path, release, output)
    assert result.returncode != 0 and reason in result.stderr, result.stderr
    assert output.read_bytes() == original
    assert not list(output.parent.glob(".wimp-package-*"))


def test_optimized_activation_preserves_current_release(tmp_path, changed_file):
    release, reason = changed_file
    previous = tmp_path / "previous"
    previous.mkdir()
    current = tmp_path / "current"
    current.symlink_to(previous.name, target_is_directory=True)
    result = run_python(tmp_path, ("-O",), ROOT / "scripts/activate.py", release, "--link", current)
    assert_rejected(result, reason)
    assert current.readlink() == Path(previous.name)
    assert not os.path.lexists(tmp_path / "current.next")


@pytest.mark.parametrize("case", ["valid", "count mismatch", "missing partitions"])
def test_connection_is_closed(tmp_path, tables, monkeypatch, case):
    release = write_release(tmp_path, tables, archive_dataset_count=3 if case == "count mismatch" else 2)
    con = duckdb.connect()
    monkeypatch.setattr(duckdb, "connect", lambda **kwargs: con)
    if case == "missing partitions":
        for path in (release / "observations").rglob("*.parquet"):
            path.unlink()
        with pytest.raises(duckdb.IOException):
            build.validate(release)
    elif case == "count mismatch":
        with pytest.raises(build.ReleaseValidationError):
            build.validate(release)
    else:
        assert build.validate(release) is None
    with pytest.raises(duckdb.ConnectionException):
        con.execute("SELECT 1")


def test_archived_serving_transport_in_every_python_mode(record_testsuite_property):
    from http.server import BaseHTTPRequestHandler, ThreadingHTTPServer
    from threading import Thread

    from wimp.expression_contract import ARCHIVED_DATASETS

    # Independent service-side contract, including the distinct export query strings.
    paths = ["v1/evidence", "v1/export", "v2/query", "v2/evidence", "v2/availability", "v2/measurements",
             "v2/export?kind=observations", "v2/export?kind=measurements", "v2/export?kind=translation"]
    expected = {(d, p) for d in ARCHIVED_DATASETS for p in paths}
    records = []
    fail = False

    class Recorder(BaseHTTPRequestHandler):
        def do_POST(self):
            body = json.loads(self.rfile.read(int(self.headers["Content-Length"])))
            dataset, = body["datasets"]
            path = self.path.removeprefix("/api/")
            status = 503 if fail and (dataset, path) == ("li", "v2/query") else 422
            self.send_response(status)
            self.end_headers()
            records.append(dict(path=path, dataset=dataset, status=status))

        def log_message(self, *args):
            pass

    check = """
import sys, json, httpx2
from scripts.verify_expression_release import archived_dataset_checks, ArchivedRequestFailure
with httpx2.Client(base_url=sys.argv[1], trust_env=False) as api:
    try:
        receipt = archived_dataset_checks(api, ["fixture"], "transport-fixture")
    except ArchivedRequestFailure as exc:
        print(json.dumps(exc.receipt))
        sys.exit(1)
print(json.dumps(receipt))
"""
    with ThreadingHTTPServer(("127.0.0.1", 0), Recorder) as server:
        thread = Thread(target=server.serve_forever, daemon=True)
        thread.start()
        try:
            for flags in ([], ["-O"], ["-OO"]):
                for fail in (False, True):
                    records.clear()
                    result = run_python(ROOT, flags, "-c", check, f"http://127.0.0.1:{server.server_port}")
                    assert result.returncode == int(fail), result.stderr
                    receipt = json.loads(result.stdout)
                    assert {(r["dataset"], r["path"]) for r in records} == expected
                    assert len(records) == len(expected) == receipt["issued"] == receipt["completed"]
                    assert receipt["outcomes"] == records
                    rejected = sum(r["status"] == 422 for r in records)
                    assert receipt["expected_rejections"] == rejected == len(records) - int(fail)
                    record_testsuite_property("archived_transport", json.dumps(dict(
                        mode=flags or ["normal"], injected_failure=fail, exit=result.returncode,
                        server_requests=len(records), server_422=rejected, server_503=len(records)-rejected,
                        receipt=receipt,
                    )))
        finally:
            server.shutdown()
            thread.join()



@pytest.mark.parametrize("flags", [[], ["-O"], ["-OO"]])
def test_local_staging_identifiers_and_php_values(tmp_path, flags, record_testsuite_property):
    import shutil

    php = os.environ.get("PHP_BIN") or shutil.which("php")
    if not php:
        pytest.skip("PHP CLI needed to evaluate the generated config")
    release = tmp_path / "input"
    release.mkdir()
    identity = "December O'Brien \\ $study"
    (release / "manifest.json").write_text(json.dumps(dict(
        release_id=identity, parent_release="2026-11-01-production-views-v1")))
    delta = release / "relationship-package"
    delta.mkdir()
    (delta / "schema.sql").write_text("SELECT 1;")
    mysql = tmp_path / "lab's $socket"
    cli = mysql / "root/usr/bin/mariadb"
    cli.parent.mkdir(parents=True)
    # Stand-in records every SQL invocation. It cannot connect to a database.
    cli.write_text("""#!/usr/bin/env python3
import sys
from pathlib import Path
base = Path(__file__).resolve().parents[3]
sql = sys.stdin.read()
with (base / "operations").open("a") as out:
    print(sql, file=out)
if sql.startswith("SHOW TABLES"):
    print((base / "table").read_text())
elif sql.startswith("SELECT SUM"):
    print("4096 4096")
""")
    cli.chmod(0o700)
    database = "wimp_relationship_candidate_dec_1"
    physical = mysql / "data" / database
    physical.mkdir(parents=True)
    (physical / "fixture.ibd").write_bytes(b"fixture")
    output = tmp_path / "generated"

    def stage(name):
        return run_python(ROOT, flags, "scripts/stage_relationship_mysql.py", "--release", release,
                          "--mysql-root", mysql, "--output", output, "--database", name)

    for name in ("wimp_relationship_candidate_", "review", database + "-backup", database + "x" * 64):
        result = stage(name)
        assert result.returncode and "Unsupported staging SQL identifier" in result.stderr
    bad_schema = "fixture-copy"
    annotation = run_python(ROOT, flags, "scripts/stage_annotation_mysql.py", cli,
                            "fixture", bad_schema, "fixture", tmp_path, release)
    rehearsal = run_python(ROOT, flags, "scripts/rehearse_relationship_cutover.py", "--package", tmp_path,
                           "--plan", tmp_path / "unused", "--mysql-root", mysql, "--php", php,
                           "--output", output, "--database", bad_schema)
    for rejected in (annotation, rehearsal):
        assert rejected.returncode != 0 and "Unsupported staging SQL identifier" in rejected.stderr
    log = mysql / "operations"
    assert not log.exists() and not output.exists()
    (mysql / "table").write_text("wimp_fixture-copy")
    result = stage(database)
    assert result.returncode and "Unsupported staging SQL identifier" in result.stderr
    assert log.read_text().splitlines() == ["SHOW TABLES FROM wimp_production_views_v1;"]
    (mysql / "table").write_text("wimp_fixture")
    result = stage(database)
    assert result.returncode == 0, result.stderr
    assert f"CREATE TABLE {database}.wimp_fixture" in log.read_text()
    config = output / "runtime/config.php"
    parsed = json.loads(subprocess.check_output([php, "-r", "echo json_encode(require $argv[1]);", config]))
    assert parsed == dict(dsn=f"mysql:unix_socket={mysql}/mysql.sock;dbname={database};charset=utf8mb4",
                          user="root", password="", release_id=identity)
    assert config.stat().st_mode & 0o777 == 0o600
    sql_calls = log.read_text().splitlines()[1:]
    assert len(sql_calls) == 5
    record_testsuite_property("staging_fixture", json.dumps(dict(
        mode=flags or ["normal"], accepted_schema=database, rejected_schemas=4, rejected_tables=1,
        rejected_before_create=True, php_roundtrip=True, mode_octal="0600", valid_sql_calls=len(sql_calls),
    )))


@pytest.mark.parametrize("flags", [[], ["-O"], ["-OO"]])
def test_annotation_search_rejects_duplicate_result(flags):
    code = """
from scripts import verify_annotation_catalogue as audit
row = {"gene_id": "fixture"}
audit.http = lambda *args: {"matches": [row, row]}
audit.verify_search_fields(None, None, "offline")
"""
    result = run_python(ROOT, flags, "-c", code)
    assert result.returncode != 0 and "ValueError: Duplicate annotation search result" in result.stderr


def test_duplicate_regular_members_rejected_before_serving_extract(tmp_path, monkeypatch):
    monkeypatch.syspath_prepend(str(ROOT / "scripts"))
    from qualify_observation_restore import extract

    # Ordinary duplicate files are sufficient to exercise rejection without a hostile payload.
    bundle = tmp_path / "repeat.tar"
    source = tmp_path / "page"
    source.write_text("sample")
    with tarfile.open(bundle, "w") as archive:
        for _ in range(2):
            archive.add(source, arcname="public/index.html")
    with pytest.raises(ValueError, match="Unexpected serving archive member"):
        extract(bundle, tmp_path / "restore")
    assert not list((tmp_path / "restore").iterdir())


def test_prepared_archive_inventory(tmp_path, monkeypatch):
    monkeypatch.syspath_prepend(str(ROOT / "scripts"))
    from package_serving import ANNOTATIONS, PUBLIC, package
    from qualify_observation_restore import extract
    from wimp.php_bundle import runtime_sources

    site, runtime, dist = (tmp_path / name for name in ("site", "runtime", "dist"))
    landing = "landing-0123456789abcdef.json.gz"
    for name in [*PUBLIC, landing, *("annotation-data/" + name for name in ANNOTATIONS), "review.md"]:
        path = site / name
        path.parent.mkdir(parents=True, exist_ok=True)
        path.write_text(landing)
    (dist / "_astro").mkdir(parents=True)
    (dist / "_astro/page.12345678.js").write_text("export {};")
    (site / "index.html").write_text(f'<script src="/_astro/page.12345678.js"></script>{landing}')
    cohort = "homology-fixture/cohort.json"
    (runtime / cohort).parent.mkdir(parents=True)
    (runtime / cohort).write_text("{}")
    for name in ("config.php", "plot-labels.pack", "build.log"):
        (runtime / name).write_text("fixture")
        (runtime / name).chmod(0o600)
    manifest = tmp_path / "manifest.json"
    manifest.write_text('{"release_id":"fixture"}')
    output = tmp_path / "candidate.tar.gz"
    package(site, runtime, dist, manifest, output)
    root = tmp_path / "restored"
    extract(output, root)
    expected = {"public/" + n for n in (*PUBLIC, landing, "api/index.php", "_astro/page.12345678.js")}
    expected.update("public/annotation-data/" + n for n in ANNOTATIONS)
    expected.update("runtime/" + n for n in (*runtime_sources(), cohort, "plot-labels.pack"))
    assert {p.relative_to(root).as_posix() for p in root.rglob("*") if p.is_file()} == expected
    assert all((root / name).stat().st_mode & 0o777 == 0o644 for name in expected)
    for name, source in runtime_sources().items():
        assert (root / "runtime" / name).read_bytes() == source.read_bytes()


def test_mixed_scientific_archive_rejects_duplicate_regular_member(tmp_path, tables):
    release = write_release(tmp_path, tables)
    archive_path = tmp_path / "duplicate.tar"
    with tarfile.open(archive_path, "w") as archive:
        archive.add(release, arcname="releases/candidate")
        archive.add(release / "genes.parquet", arcname="releases/candidate/genes.parquet")
    with pytest.raises(build.ReleaseValidationError, match="one regular archive member"):
        restore_science(archive_path, tmp_path / "clean", "candidate")
    assert not list((tmp_path / "clean").iterdir())
