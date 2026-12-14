"""Qualify a publication candidate through the installed wheel (wimp serve --prepared) and bind digests."""

from __future__ import annotations

import argparse
from contextlib import contextmanager
import csv
from datetime import datetime, timezone
import gzip
import hashlib
from html.parser import HTMLParser
import json
import os
from pathlib import Path
import re
import shutil
import socket
import sqlite3
import subprocess
import sys
import tarfile
import tempfile
import time
from urllib.error import HTTPError
from urllib.parse import urlencode
from urllib.request import urlopen
from zipfile import ZipFile

if __package__:
    from .browser_suite import ROOT, expected_executions, inventory, run_browser, selected_count, verify_report
    from .package_serving import ANNOTATIONS
    from .toolchain import executable
else:
    from browser_suite import ROOT, expected_executions, inventory, run_browser, selected_count, verify_report
    from package_serving import ANNOTATIONS
    from toolchain import executable

from wimp.policies import policy_for_release
from wimp.release_archive import scientific_files
from wimp.wheel_environment import installed_dependencies, uv_command

SERVING_ASSETS = ("manifest.json", "annotations.sqlite", "plot-labels.pack", "alias-index.pack")


def digest(path: Path) -> str:
    with path.open("rb") as handle:
        return hashlib.file_digest(handle, "sha256").hexdigest()


def require(condition: bool, message: str) -> None:
    if not condition:
        raise ValueError(message)


def serving_asset_digests(release: Path) -> dict[str, str]:
    digests = {}
    for name in SERVING_ASSETS:
        path = release / name
        if path.is_file():
            digests[name] = digest(path)
    require("manifest.json" in digests and "annotations.sqlite" in digests and "plot-labels.pack" in digests,
            "Prepared native release requires manifest.json, annotations.sqlite, and plot-labels.pack")
    # Prepared directories may add a separate family-pack delivery to the scientific archive.
    homology = release / "homology"
    candidates = [homology / "cohort.json", homology / "BUILD.json",
                  *sorted((homology / "packs").glob("*.json")), *sorted((homology / "packs").glob("*.bin"))]
    for path in candidates:
        if path.is_file():
            digests[path.relative_to(release).as_posix()] = digest(path)
    return digests


def verify_scientific_files(release: Path, manifest: dict, assets: dict) -> int:
    names = set(scientific_files(manifest)) - {"manifest.json"}
    require(bool(names), "Scientific file inventory is empty")
    # DuckDB discovers all tables and partitions under these globs at runtime.
    tables = {path.relative_to(release).as_posix() for pattern in ("*.parquet", "observations/*/*.parquet")
              for path in release.glob(pattern)}
    require(tables <= names, f"Unlisted scientific tables: {sorted(tables - names)}")
    for name in sorted(names):
        path = release / name
        require(path.is_file(), f"Scientific file missing: {name}")
        actual = assets[name] if name in assets else digest(path)
        require(actual == manifest["files"][name], f"Scientific file checksum mismatch: {name}")
    return len(names)


def wheel_members(wheel: Path) -> dict[str, str]:
    # Compare the decompressed bytes, including .dist-info metadata and RECORD.
    # ZIP timestamps, compression settings and member ordering can vary without changing the installation.
    members = {}
    with ZipFile(wheel) as archive:
        for info in archive.infolist():
            if info.is_dir():
                continue
            require(info.filename not in members, f"Duplicate wheel member: {info.filename}")
            with archive.open(info) as handle:
                members[info.filename] = hashlib.file_digest(handle, "sha256").hexdigest()
    require(bool(members), "Candidate wheel is empty")
    return members


def rebuild_wheel(wheel: Path, commit: str, work: Path) -> dict:
    source = work / "source"
    source.mkdir()
    archive = work / "source.tar"
    subprocess.run(  # noqa: S603 -- immutable Git object and a temporary destination
        [executable("git"), "archive", "--format=tar", f"--output={archive}", commit], cwd=ROOT, check=True,
    )
    with tarfile.open(archive) as tar:
        tar.extractall(source, filter="data")
    dist = work / "dist"
    subprocess.run(  # noqa: S603 -- independent build from the archived commit
        [executable("uv"), "build", "--python", sys.executable, "--wheel", "--out-dir", str(dist)], cwd=source, check=True,
    )
    built, = dist.glob("*.whl")
    expected = wheel_members(built)
    supplied = wheel_members(wheel)
    changed = sorted(name for name in supplied.keys() | expected.keys() if supplied.get(name) != expected.get(name))
    require(not changed, f"Wheel differs from clean source build at {commit}: {changed[:20]}")
    return {"commit": commit, "rebuilt_wheel_sha256": digest(built), "member_sha256": expected}


def frontend_digests(directory: Path) -> dict[str, str]:
    require((directory / "index.html").is_file(), f"Build the candidate frontend first: {directory}/index.html")
    require(not directory.is_symlink() and not any(p.is_symlink() for p in directory.rglob("*")), "Unexpected symlink in frontend")
    return {path.relative_to(directory).as_posix(): digest(path)
            for path in sorted(directory.rglob("*")) if path.is_file()}


def annotation_downloads(frontend: Path, release: Path, supplied: Path | None) -> Path:
    candidates = [supplied] if supplied is not None else [release / "annotation-data", frontend / "annotation-data"]
    for folder in candidates:
        if not folder.is_symlink() and all((folder / n).is_file() and not (folder / n).is_symlink() for n in ANNOTATIONS):
            return folder.resolve()
    raise ValueError("Supply --annotation-data with all eight published downloads from the candidate serving handoff")


def _stage_prepared_site(frontend: Path, site: Path, release: Path, manifest: dict, downloads: Path | None = None) -> None:
    """Copy the unbaked Astro build to a temporary serving tree and attach release annotation downloads."""
    shutil.copytree(frontend, site)
    ann_out = site / "annotation-data"
    if downloads is not None:
        require(bool(manifest.get("annotation_catalogue")) and json.loads((downloads / "catalogue.json").read_bytes())
                == manifest["annotation_catalogue"], "Annotation download catalogue differs from the candidate manifest")
        if ann_out.exists():
            shutil.rmtree(ann_out)
        ann_out.mkdir()
        for name in ANNOTATIONS:
            shutil.copyfile(downloads / name, ann_out / name)
        return
    ann_db = release / "annotations.sqlite"
    if manifest.get("annotation_catalogue") and ann_db.is_file():
        ann_out.mkdir(parents=True, exist_ok=True)
        cat_path = ann_out / "catalogue.json"
        if not cat_path.is_file():
            cat_path.write_text(json.dumps(manifest["annotation_catalogue"], indent=2) + "\n", encoding="utf-8")
        db = sqlite3.connect(ann_db.resolve().as_uri() + "?mode=ro", uri=True)
        try:
            for table in ("wimp_maize_v5_models", "wimp_maize_v4_v5"):
                target = ann_out / f"{table}.tsv.gz"
                if target.is_file():
                    continue
                exists = db.execute("SELECT 1 FROM sqlite_master WHERE type='table' AND name=?", (table,)).fetchone()
                if not exists:
                    continue
                cur = db.execute("SELECT * FROM " + table + " ORDER BY 1,2")  # noqa: S608 -- fixed MaizeGDB table names
                with gzip.open(target, "wt", encoding="utf-8") as handle:
                    writer = csv.writer(handle, delimiter="\t", lineterminator="\n")
                    writer.writerow([col[0] for col in cur.description])
                    writer.writerows(cur)
        finally:
            db.close()


def _bake_prepared_site(origin: str, site: Path) -> dict[str, str]:
    """Bake the landing view into the temporary serving copy while leaving web/dist untouched."""
    subprocess.run(  # noqa: S603 -- repository baking script with controlled loopback origin and temporary directory
        [executable("node"), str(ROOT / "web/scripts/bake-landing.mjs"), origin, str(site)],
        cwd=ROOT,
        check=True,
    )
    bundles = sorted(site.glob("landing-*.json.gz"))
    require(len(bundles) == 1, f"Expected one baked landing bundle in {site}, found {len(bundles)}")
    return {"index.html": digest(site / "index.html"), bundles[0].name: digest(bundles[0])}


class _LandingConfiguration(HTMLParser):
    def __init__(self):
        super().__init__()
        self.configs = []
        self.active = False

    def handle_starttag(self, tag, attrs):
        self.active = tag == "script" and dict(attrs).get("id") == "prep-release"
        if self.active:
            self.configs.append("")

    def handle_endtag(self, tag):
        if tag == "script":
            self.active = False

    def handle_data(self, data):
        if self.active:
            self.configs[-1] += data


def landing_configuration(index: bytes) -> dict:
    parser = _LandingConfiguration()
    parser.feed(index.decode("utf-8"))
    parser.close()
    require(len(parser.configs) == 1, "Expected exactly one baked landing configuration")
    return json.loads(parser.configs[0])


def verify_served_site(site: Path, raw: dict[str, str], manifest: dict, metadata: dict) -> dict[str, str]:
    hashes = frontend_digests(site)
    config = landing_configuration((site / "index.html").read_bytes())
    bundle = config["bundle"]
    require(re.fullmatch(r"/landing-[0-9a-f]{16}\.json\.gz", bundle), "Invalid landing bundle URL")
    name = bundle[1:]
    require(name in hashes and name == f"landing-{hashes[name][:16]}.json.gz", "Landing content address mismatch")
    base_files = {n for n in raw if not n.startswith("annotation-data/")}
    downloads = {f"annotation-data/{n}" for n in ANNOTATIONS}
    require(set(hashes) == base_files | downloads | {name}, "Unexpected or missing files in the staged frontend")
    require(all(hashes[n] == raw[n] for n in base_files - {"index.html"}), "Staged frontend differs from raw build")
    require(json.loads((site / "annotation-data/catalogue.json").read_bytes()) == manifest["annotation_catalogue"],
            "Staged annotation catalogue differs from release")
    require(metadata["release_id"] == manifest["release_id"] and metadata["files"] == manifest["files"]
            and metadata.get("prepared_reference") is True, "Captured metadata belongs to a different prepared release")
    for key in ("release_id", "selection_revision", "datasets", "species", "dataset_groups", "annotation_index",
                "prepared_reference", "plot_label_revision", "contributor_policy_revision"):
        require(config["metadata"].get(key) == metadata.get(key), f"Staged landing metadata differs: {key}")
    response = json.loads(gzip.decompress((site / name).read_bytes()))
    loci = [item["gene_id"] for item in json.loads((ROOT / "config/landing-genes.json").read_bytes())]
    datasets = sorted(d["dataset_id"] for d in metadata["datasets"])
    selection = {"release_id": manifest["release_id"], "selection_revision": metadata.get("selection_revision"),
                 "selection_mode": "explicit", "datasets": datasets}
    require(config["identifiers"] == loci and response["selection_provenance"] == selection
            and response["evidence"]["release_id"] == manifest["release_id"]
            and [r["input"] for r in response["evidence"]["results"]] == loci, "Staged landing release, genes or selection differs")
    for key in ("plot_label_revision", "contributor_policy_revision"):
        require(response.get(key) == metadata.get(key), f"Staged landing payload differs: {key}")
    return hashes


def _http_status(url: str) -> tuple[int, bytes]:
    try:
        with urlopen(url, timeout=10) as resp:  # noqa: S310 -- controlled loopback qualification server
            return resp.status, resp.read()
    except HTTPError as exc:
        return exc.code, exc.read()


def _wait_ready(origin: str, proc: subprocess.Popen, timeout: float = 30.0) -> dict:
    deadline = time.monotonic() + timeout
    while time.monotonic() < deadline:
        if proc.poll() is not None:
            raise RuntimeError(f"wimp serve exited prematurely with status {proc.returncode}")
        try:
            status, body = _http_status(origin + "/readyz")
            if status == 200:
                return json.loads(body.decode("utf-8"))
        except OSError:
            pass
        time.sleep(0.15)
    raise RuntimeError(f"Timed out waiting for {origin}/readyz")


def _write_unrelated_sqlite(db_path: Path) -> None:
    if db_path.exists():
        db_path.unlink()
    db = sqlite3.connect(db_path)
    try:
        db.execute("CREATE TABLE unrelated_control(id INTEGER PRIMARY KEY, note TEXT)")
        db.execute("INSERT INTO unrelated_control VALUES (1, 'negative-control')")
        db.commit()
    finally:
        db.close()


def _run_negative_controls(wimp_cli: Path, release: Path, clean_env: dict[str, str], probe_query: str = "PEPC1") -> dict:
    """Verify every negative control detects its intended failure on disposable copies."""
    controls = {}
    with tempfile.TemporaryDirectory(prefix="wimp-native-controls-") as tmp:
        tmp_path = Path(tmp)

        # Control 1: Unrelated SQLite file fails prepared startup before serving.
        bad_rel = tmp_path / "bad-release"
        shutil.copytree(release, bad_rel)
        _write_unrelated_sqlite(bad_rel / "annotations.sqlite")
        with socket.socket() as sock:
            sock.bind(("127.0.0.1", 0))
            bad_port = sock.getsockname()[1]
        bad_run = subprocess.run(  # noqa: S603 -- installed candidate wheel CLI with explicit argument list
            [str(wimp_cli), "serve", "--release", str(bad_rel), "--prepared", "--host", "127.0.0.1", "--port", str(bad_port)],
            cwd=tmp_path,
            env=clean_env,
            capture_output=True,
            text=True,
            timeout=20,
            check=False,
        )
        require(bad_run.returncode != 0 and "Prepared Explorer annotation index verification failed" in bad_run.stderr,
                "Unrelated annotation DB control did not trigger the intended startup error")
        controls["unrelated_annotation_db_blocked_startup"] = {"detected": True, "exit_code": bad_run.returncode}

        # Control 2: Post-startup replacement flips /readyz and /api/v2/search to 503, and restore recovers both to 200.
        swap_rel = tmp_path / "swap-release"
        shutil.copytree(release, swap_rel)
        backup = tmp_path / "annotations.sqlite.backup"
        shutil.copy2(swap_rel / "annotations.sqlite", backup)
        with socket.socket() as sock:
            sock.bind(("127.0.0.1", 0))
            swap_port = sock.getsockname()[1]
        origin = f"http://127.0.0.1:{swap_port}"
        proc = subprocess.Popen(  # noqa: S603 -- installed candidate wheel CLI with explicit argument list
            [str(wimp_cli), "serve", "--release", str(swap_rel), "--prepared", "--host", "127.0.0.1", "--port", str(swap_port)],
            cwd=tmp_path,
            env=clean_env,
            stdout=subprocess.DEVNULL,
            stderr=None,
        )
        try:
            _wait_ready(origin, proc)
            _write_unrelated_sqlite(swap_rel / "annotations.sqlite")
            s_ready, _ = _http_status(origin + "/readyz")
            s_search, _ = _http_status(origin + "/api/v2/search?" + urlencode({"q": probe_query}))
            require(s_ready == 503 and s_search == 503,
                    f"Post-startup swap control expected 503/503, got {s_ready}/{s_search}")
            shutil.copy2(backup, swap_rel / "annotations.sqlite")
            r_ready, _ = _http_status(origin + "/readyz")
            r_search, _ = _http_status(origin + "/api/v2/search?" + urlencode({"q": probe_query}))
            require(r_ready == 200 and r_search == 200,
                    f"Post-restore recovery control expected 200/200, got {r_ready}/{r_search}")
            controls["runtime_swap_and_recovery"] = {
                "detected": True,
                "swapped_status": {"readyz": s_ready, "search": s_search},
                "recovered_status": {"readyz": r_ready, "search": r_search},
            }
        finally:
            proc.terminate()
            try:
                proc.wait(timeout=10)
            except subprocess.TimeoutExpired:
                proc.kill()
                proc.wait(timeout=5)

    # Control 3: Stripping both Firefox execution and @cross-browser tag fails verify_report against discovery matrix.
    def _exec(project):
        return {"projectName": project, "status": "expected", "expectedStatus": "passed", "results": [{"status": "passed"}]}

    disc = inventory({
        "suites": [
            {"title": "a.spec.ts", "file": "a.spec.ts", "specs": [
                {"title": "s", "file": "a.spec.ts", "tags": ["synthetic"], "tests": [_exec("inventory")]},
                {"title": "p", "file": "a.spec.ts", "tags": ["prepared", "cross-browser"], "tests": [_exec("inventory")]},
            ]},
        ]
    })
    stripped_report = {
        "suites": [
            {"title": "a.spec.ts", "file": "a.spec.ts", "specs": [
                {"title": "p", "file": "a.spec.ts", "tags": ["prepared"], "tests": [_exec("prepared")]},
            ]},
        ],
        "stats": {"expected": 1, "skipped": 0, "unexpected": 0, "flaky": 0},
    }
    detected = False
    try:
        verify_report(stripped_report, disc, "prepared")
    except ValueError:
        detected = True
    require(detected, "Discovery matrix negative control failed to reject stripped Firefox/@cross-browser report")
    controls["discovery_matrix_firefox_drop"] = {"detected": True}
    return controls


def _install_wheel(wheel: Path, venv_dir: Path) -> tuple[Path, Path]:
    from wimp.wheel_environment import install_wheel
    return install_wheel(wheel, venv_dir)


def candidate_environment() -> dict[str, str]:
    # Use the release's own prepared assets, even if another server is configured in the shell.
    return {k: v for k, v in os.environ.items() if k != "PYTHONPATH" and not k.startswith("WIMP_")}


@contextmanager
def serving_wheel(wimp_cli: Path, release: Path, clean_env: dict[str, str], tmp_path: Path):
    with socket.socket() as sock:
        sock.bind(("127.0.0.1", 0))
        port = sock.getsockname()[1]
    origin = f"http://127.0.0.1:{port}"
    proc = subprocess.Popen(  # noqa: S603 -- installed candidate wheel CLI with explicit argument list
        [str(wimp_cli), "serve", "--release", str(release), "--prepared", "--host", "127.0.0.1", "--port", str(port)],
        cwd=tmp_path,
        env=clean_env,
        stdout=subprocess.DEVNULL,
        stderr=None,
    )
    try:
        yield origin, _wait_ready(origin, proc)
    finally:
        proc.terminate()
        try:
            proc.wait(timeout=10)
        except subprocess.TimeoutExpired:
            proc.kill()
            proc.wait(timeout=5)


def qualify_native(
    release: Path,
    wheel: Path,
    output: Path,
    *,
    run_browser_suite: bool = True,
    probe_query: str = "PEPC1",
    allow_dirty: bool = False,
    annotation_data: Path | None = None,
) -> dict:
    release = release.resolve()
    wheel = wheel.resolve()
    output = output.resolve()
    output.mkdir(parents=True, exist_ok=False)

    dirty = subprocess.check_output([executable("git"), "status", "--porcelain"], cwd=ROOT, text=True)  # noqa: S603 -- fixed git call
    require(allow_dirty or not dirty, "Native qualification requires a clean checkout unless --allow-dirty is set")
    commit = subprocess.check_output([executable("git"), "rev-parse", "HEAD"], cwd=ROOT, text=True).strip()  # noqa: S603 -- fixed git call

    manifest = json.loads((release / "manifest.json").read_text(encoding="utf-8"))
    assets = serving_asset_digests(release)
    try:
        pol = policy_for_release(release)
        policy_info = {"policy_id": pol["policy_id"], "policy_sha256": pol["policy_sha256"]}
    except ValueError:
        if run_browser_suite:
            raise
        policy_info = {"policy_id": None, "policy_sha256": None}

    register_path = ROOT / "docs/publication-planning/SCIENTIFIC_DECISION_REGISTER.md"
    clean_env = candidate_environment()
    frontend = ROOT / "web/dist"
    frontend_hashes = frontend_digests(frontend) if run_browser_suite else {}

    with tempfile.TemporaryDirectory(prefix="wimp-native-qualify-") as tmp:
        tmp_path = Path(tmp)
        site = output / ".partial-served-site"
        served_hashes = {}
        if run_browser_suite:
            downloads = annotation_downloads(frontend, release, annotation_data)
            _stage_prepared_site(frontend, site, release, manifest, downloads)
            clean_env["WIMP_WEB"] = str(site)
        wheel_proof = rebuild_wheel(wheel, commit, tmp_path) if run_browser_suite else None
        venv_python, wimp_cli = _install_wheel(wheel, tmp_path / "venv")
        dependency_inventory = installed_dependencies(venv_python)
        inventory_file = output / "dependencies.json"
        inventory_file.write_text(json.dumps(dependency_inventory, indent=2) + "\n", encoding="utf-8")

        # Validate release with installed wheel CLI outside checkout.
        val = subprocess.run(  # noqa: S603 -- installed candidate wheel CLI with explicit argument list
            [str(wimp_cli), "validate", str(release)],
            cwd=tmp_path,
            env=clean_env,
            capture_output=True,
            text=True,
            check=False,
        )
        require(val.returncode == 0, f"Installed wheel validation failed: {val.stderr}")

        with serving_wheel(wimp_cli, release, clean_env, tmp_path) as (origin, ready_body):
            require(ready_body.get("ok") is True and ready_body.get("release_id") == manifest["release_id"],
                    f"Unexpected /readyz payload: {ready_body}")
            meta_status, meta_bytes = _http_status(origin + "/api/v2/release")
            require(meta_status == 200, f"/api/v2/release returned HTTP {meta_status}")
            meta = json.loads(meta_bytes.decode("utf-8"))
            require(meta.get("prepared_reference") is True and meta.get("release_id") == manifest["release_id"]
                    and meta.get("files") == manifest["files"], "Native server advertised a different release or inventory")

            search_status, search_bytes = _http_status(origin + "/api/v2/search?" + urlencode({"q": probe_query}))
            require(search_status == 200, f"/api/v2/search?q={probe_query} returned HTTP {search_status}")
            search_data = json.loads(search_bytes.decode("utf-8"))
            require(bool(search_data.get("matches")), f"Search probe {probe_query!r} returned no matches")

            browser_summary = None
            baked_hashes = {}
            evidence_sha = {}
            if run_browser_suite:
                status, html = _http_status(origin + "/")
                require(status == 200 and hashlib.sha256(html).hexdigest() == frontend_hashes["index.html"],
                        "Native server did not serve the candidate frontend index")
                baked_hashes = _bake_prepared_site(origin, site)
                served_hashes = verify_served_site(site, frontend_hashes, manifest, meta)
                require(all(digest(downloads / n) == served_hashes[f"annotation-data/{n}"] for n in ANNOTATIONS),
                        "Annotation downloads changed during staging")
                baked_status, baked_html = _http_status(origin + "/")
                require(baked_status == 200 and hashlib.sha256(baked_html).hexdigest() == baked_hashes["index.html"],
                        "Native server did not serve the baked landing index")
                for name in [n for n in baked_hashes if n != "index.html"] + [f"annotation-data/{n}" for n in ANNOTATIONS]:
                    with urlopen(origin + "/" + name, timeout=120) as response:  # noqa: S310 -- controlled wheel server
                        require(hashlib.file_digest(response, "sha256").hexdigest() == served_hashes[name],
                                f"Native server did not serve staged bytes: {name}")
                browser_summary = run_browser(
                    "prepared",
                    output / "browser",
                    origin=origin,
                    release_id=manifest["release_id"],
                )
                evidence_sha = {
                    name: digest(output / "browser" / name)
                    for name in ("inventory.json", "playwright.json", "identity.json")
                }

        controls = _run_negative_controls(wimp_cli, release, clean_env, probe_query=probe_query)

    all_controls_ok = all(item.get("detected") is True for item in controls.values())
    browser_ok = (browser_summary is not None and browser_summary["passed"] > 0
                  and browser_summary["passed"] == browser_summary["expected_matrix_executions"]
                  and browser_summary["commit"] == commit and browser_summary["release_id"] == manifest["release_id"])
    end_assets = serving_asset_digests(release)
    require(end_assets == assets, "Native serving assets changed during qualification")
    scientific_count = verify_scientific_files(release, manifest, end_assets)
    if browser_ok:
        require(frontend_hashes == frontend_digests(frontend), "Native frontend changed during qualification")
        require(served_hashes == frontend_digests(site), "Staged native frontend changed during qualification")
        (output / "metadata.json").write_text(json.dumps(meta, sort_keys=True), encoding="utf-8")
        site.rename(output / "served-site")
    end_head = subprocess.check_output([executable("git"), "rev-parse", "HEAD"], cwd=ROOT, text=True).strip()  # noqa: S603 -- fixed git call
    end_dirty = subprocess.check_output([executable("git"), "status", "--porcelain"], cwd=ROOT, text=True)  # noqa: S603 -- fixed git call
    require(end_head == commit, "Checkout changed during native qualification")
    receipt = {
        "schema_version": 3,
        "passed": bool(all_controls_ok and browser_ok and not dirty and not end_dirty),
        "clean_checkout": not dirty and not end_dirty,
        "qualified_utc": datetime.now(timezone.utc).isoformat(),
        "commit": commit,
        "target": "native_prepared",
        "backend": "native_wheel_prepared",
        "database_engine": "duckdb+sqlite",
        "database_validation_note": (
            "Native qualification exercises installed-wheel DuckDB+SQLite prepared mode; "
            "prepared PHP restore uses MariaDB, and MySQL 8.4 parity is tested separately in CI."
        ),
        "release_id": manifest["release_id"],
        "wheel_file": wheel.name,
        "wheel_source_build": wheel_proof,
        "scientific_file_count": scientific_count,
        "python_version": sys.version,
        "uv_version": uv_command("--version").strip(),
        "dependencies": dependency_inventory,
        "dependencies_sha256": digest(inventory_file),
        "wheel_sha256": digest(wheel),
        "science_manifest_sha256": assets["manifest.json"],
        "science_policy": policy_info,
        "serving_assets_sha256": assets,
        "metadata_sha256": hashlib.sha256(json.dumps(meta, sort_keys=True).encode("utf-8")).hexdigest(),
        "probe_query": probe_query,
        "probe_match_count": len(search_data["matches"]),
        "browser": browser_summary,
        "frontend_sha256": frontend_hashes,
        "served_frontend_sha256": served_hashes,
        "baked_landing_sha256": baked_hashes,
        "evidence_sha256": evidence_sha,
        "negative_controls": controls,
        "release_criteria": {
            "serving_inventory_100_percent": browser_ok,
            "scientific_decision_register_present": register_path.is_file(),
            "scientific_decision_register_sha256": digest(register_path) if register_path.is_file() else None,
            "negative_controls_all_detected": all_controls_ok,
        },
    }
    (output / "receipt.json").write_text(json.dumps(receipt, indent=2) + "\n", encoding="utf-8")
    return receipt


def verify_native_receipt(release: Path, wheel: Path, output: Path, *, allow_dirty: bool = False) -> dict:
    release = release.resolve()
    wheel = wheel.resolve()
    output = output.resolve()
    receipt = json.loads((output / "receipt.json").read_text(encoding="utf-8"))
    require(receipt.get("passed") is True and receipt.get("target") == "native_prepared",
            "Native qualification receipt did not pass")
    if not allow_dirty:
        dirty = subprocess.check_output([executable("git"), "status", "--porcelain"], cwd=ROOT, text=True)  # noqa: S603 -- fixed git call
        require(not dirty, "Checkout is dirty")
    head = subprocess.check_output([executable("git"), "rev-parse", "HEAD"], cwd=ROOT, text=True).strip()  # noqa: S603 -- fixed git call
    require(receipt["commit"] == head, "Native receipt commit does not match HEAD")
    require(receipt["wheel_sha256"] == digest(wheel), "Native receipt wheel_sha256 does not match supplied wheel")
    assets = serving_asset_digests(release)
    require(receipt["science_manifest_sha256"] == assets["manifest.json"],
            "Native receipt science_manifest_sha256 does not match candidate manifest")
    require(receipt["serving_assets_sha256"] == assets,
            "Native receipt serving_assets_sha256 does not match candidate serving assets")
    controls = receipt.get("negative_controls", {})
    require(
        all(controls.get(k, {}).get("detected") is True for k in (
            "unrelated_annotation_db_blocked_startup",
            "runtime_swap_and_recovery",
            "discovery_matrix_firefox_drop",
        )),
        "Native receipt is missing required negative controls",
    )
    require(receipt.get("schema_version") == 3 and receipt.get("clean_checkout") is True
            and receipt.get("browser") is not None, "Native qualification requires a clean checkout and browser evidence")
    require(receipt["frontend_sha256"] == frontend_digests(ROOT / "web/dist"), "Native frontend differs from receipt")
    manifest = json.loads((release / "manifest.json").read_text(encoding="utf-8"))
    metadata = output / "metadata.json"
    require(metadata.is_file() and digest(metadata) == receipt["metadata_sha256"], "Native metadata differs from receipt")
    served = verify_served_site(output / "served-site", receipt["frontend_sha256"], manifest, json.loads(metadata.read_bytes()))
    require(served == receipt.get("served_frontend_sha256"), "Staged native frontend differs from receipt")
    require(receipt.get("baked_landing_sha256") == {k: v for k, v in served.items() if k == "index.html" or k.startswith("landing-")},
            "Baked landing digests differ from receipt")
    require(receipt.get("scientific_file_count") == verify_scientific_files(release, manifest, assets),
            "Native scientific file inventory count differs from receipt")
    build = receipt.get("wheel_source_build") or {}
    require(build.get("commit") == head and build.get("member_sha256") == wheel_members(wheel),
            "Wheel members differ from clean source build receipt")
    pol = policy_for_release(release)
    require(receipt["release_id"] == manifest["release_id"] and receipt["science_policy"] ==
            {"policy_id": pol["policy_id"], "policy_sha256": pol["policy_sha256"]}, "Native release or policy differs")
    inventory_file = output / "dependencies.json"
    require(receipt.get("dependencies_sha256") == digest(inventory_file)
            and receipt.get("dependencies") == json.loads(inventory_file.read_text(encoding="utf-8")),
            "Native wheel dependency inventory differs from receipt")
    folder = output / "browser"
    for name in ("inventory.json", "playwright.json", "identity.json"):
        require(receipt["evidence_sha256"][name] == digest(folder / name), f"Browser evidence differs: {name}")
    tags = json.loads((folder / "inventory.json").read_text(encoding="utf-8"))
    report = json.loads((folder / "playwright.json").read_text(encoding="utf-8"))
    identity = json.loads((folder / "identity.json").read_text(encoding="utf-8"))
    require(identity == {"target": "prepared", "release_id": receipt["release_id"]},
            "Browser ran against the wrong native release")
    count = verify_report(report, tags, "prepared")
    exp_selected = selected_count(tags, "prepared")
    exp_matrix = expected_executions(tags, "prepared")
    require(
        count == receipt["browser"]["passed"]
        and count == exp_matrix == receipt["browser"]["expected_matrix_executions"]
        and receipt["browser"]["commit"] == head
        and receipt["browser"].get("target") == identity["target"]
        and receipt["browser"].get("release_id") == identity["release_id"]
        and receipt["browser"]["selected"] == exp_selected
        and receipt["release_criteria"]["serving_inventory_100_percent"] is True,
        "Native receipt browser counts differ from discovery matrix",
    )
    return receipt


def main() -> int:
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("action", choices=("qualify", "verify"))
    parser.add_argument("--release", type=Path, required=True)
    parser.add_argument("--wheel", type=Path, required=True)
    parser.add_argument("--output", type=Path, required=True)
    parser.add_argument("--annotation-data", type=Path, help="Candidate's complete published annotation download directory for qualification")
    browser = parser.add_mutually_exclusive_group()
    browser.add_argument("--run-browser", dest="run_browser", action="store_true", default=True,
                         help="Run the prepared browser inventory (default)")
    browser.add_argument("--skip-browser", dest="run_browser", action="store_false",
                         help="Run diagnostic probes only; the resulting receipt cannot qualify a candidate")
    parser.add_argument("--probe-query", default="PEPC1")
    parser.add_argument("--allow-dirty", action="store_true")
    args = parser.parse_args()
    if args.action == "verify":
        receipt = verify_native_receipt(args.release, args.wheel, args.output, allow_dirty=args.allow_dirty)
        print("Verified native qualification", receipt["commit"], receipt["release_id"])
        return 0
    receipt = qualify_native(
        args.release,
        args.wheel,
        args.output,
        run_browser_suite=args.run_browser,
        probe_query=args.probe_query,
        allow_dirty=args.allow_dirty,
        annotation_data=args.annotation_data,
    )
    print(json.dumps(receipt, indent=2))
    return 0 if receipt["passed"] or not args.run_browser else 1


if __name__ == "__main__":
    raise SystemExit(main())
