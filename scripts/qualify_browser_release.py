"""Run the prepared browser suite on a fresh restore and bind its result to the candidate."""

import argparse
import hashlib
import json
import os
import re
import shutil
if __package__:
    from .toolchain import executable
else:
    from toolchain import executable
import subprocess
import sys
import tarfile
import tempfile
from datetime import datetime, timezone
from pathlib import Path
if __package__:
    from .http_reader import urlopen
else:
    from http_reader import urlopen

from browser_suite import ROOT, WEB, expected_executions, run_browser, selected_count, verify_report
from qualify_observation_restore import digest, require, restored_candidate

DELIVERY = ("science_archive", "serving_archive", "parent_sql", "annotation_sql", "support_sql")


def artifact_hashes(args, proof):
    require(proof["passed"] is True, "Observation restore qualification did not pass")
    hashes = {key: digest(getattr(args, key)) for key in DELIVERY}
    for key, value in hashes.items():
        name = key.removesuffix("_archive")
        require(value == proof["artifacts"][name]["sha256"], f"Delivery differs from qualified restore: {key}")
    return hashes


def commit_id():
    changes = subprocess.check_output([executable("git"), "status", "--porcelain"], cwd=ROOT, text=True)  # noqa: S603 -- repository qualification toolchain with separate arguments
    require(not changes, "Qualification needs a clean candidate checkout. Use a separate checkout for the release.")
    return subprocess.check_output([executable("git"), "rev-parse", "HEAD"], cwd=ROOT, text=True).strip()  # noqa: S603 -- repository qualification toolchain with separate arguments


def verify_site(origin, site, runtime, receipt):
    with urlopen(origin + "/api/v2/release", timeout=15) as response:
        receipt["metadata_sha256"] = hashlib.sha256(json.dumps(json.load(response), sort_keys=True).encode()).hexdigest()
    require(digest(runtime / "december-contributors.json") == digest(ROOT / "src/wimp/december-contributors.json"),
            "Candidate scientific contributor policy differs from the source checkout")
    public = {p.relative_to(site).as_posix(): digest(p) for p in site.rglob("*") if p.is_file()}
    php = {p.name: digest(p) for p in runtime.glob("*.php") if p.name != "config.php"}
    for name, value in php.items():
        require(digest(ROOT / "hosting/shared" / name) == value, f"Candidate PHP differs: {name}")
    require(public["api/index.php"] == digest(ROOT / "hosting/shared/annotation-a07.index.php"),
            "Candidate PHP entry differs from the source checkout")
    # The prepared PHP router handles legacy document redirects and its own search catalogue.
    for p in (WEB / "dist").rglob("*"):
        if not p.is_file():
            continue
        name = p.relative_to(WEB / "dist").as_posix()
        if name == "index.html" or name.startswith("gene-catalogue/"):
            continue
        if name not in public and p.suffix == ".html" and b'<meta http-equiv="refresh"' in p.read_bytes():
            continue
        require(public.get(name) == digest(p), f"Fresh candidate build differs from delivery: {name}")
    # Re-bake from this commit and restored data, then compare the actual delivery bytes.
    shutil.copyfile(WEB / "dist/index.html", site / "index.html")
    subprocess.run([executable("node"), WEB / "scripts/bake-landing.mjs", origin, site], cwd=ROOT, check=True)  # noqa: S603 -- repository qualification toolchain with separate arguments
    for name, expected in public.items():
        if name == "api/index.php":
            continue
        path = "/" + name.removesuffix("index.html") if name.endswith("/index.html") or name == "index.html" else "/" + name
        with urlopen(origin + path, timeout=30) as response:
            require(hashlib.sha256(response.read()).hexdigest() == expected, f"Candidate HTTP bytes differ: {name}")
    receipt["public_sha256"] = public
    receipt["private_sha256"] = {p.relative_to(runtime).as_posix(): digest(p) for p in runtime.rglob("*")
                                 if p.is_file() and p != runtime / "config.php"}


def missing_alignment(args, db, origin):
    # Only called on the disposable database yielded by restored_candidate, after the healthy suite.
    path = "/api/v2/homology/alignment?gene=Zm00001d021422&release_id=" + args.release_id
    with urlopen(origin + path, timeout=15) as response:
        group = json.load(response)["group_id"]
    require(re.fullmatch(r"OG[0-9]{7}", group), "Unrecognised histone orthofamily")
    count = db.execute(f"DELETE FROM wimp_family_frames WHERE family={int(group[2:])}; SELECT ROW_COUNT()", args.schema)  # noqa: S608 -- family identifier converted to int before isolated deletion
    require(count == "1", "Missing-alignment control must remove one family from the disposable restore")
    cmd = [executable("node"), WEB / "scripts/browser-preflight.mjs", "prepared", origin, args.release_id]
    probe = subprocess.run(cmd, capture_output=True, text=True, check=False)  # noqa: S603 -- repository qualification toolchain with separate arguments
    require(probe.returncode and "/api/v2/homology/alignment returned 404" in probe.stderr,
            "Missing-alignment control did not fail at the prepared prerequisite")
    return dict(group=group, status=404)


def qualify(args, receipt):
    proof = json.loads(args.restore_receipt.read_text())
    receipt.update(
        commit=commit_id(),
        target="prepared",
        backend="php_mariadb_prepared",
        database_engine="mariadb",
        database_validation_note="Prepared restore runs on MariaDB; MySQL 8.4 parity is tested separately in CI (tests/test_mysql84.py).",
        release_id=proof["release_id"],
        artifacts=artifact_hashes(args, proof),
        router_sha256=digest(args.router),
    )
    args.release_id, args.schema = proof["release_id"], proof["schema"]
    require(re.fullmatch(r"[a-z0-9-]+", args.release_id) and re.fullmatch(r"[a-z0-9_]+", args.schema),
            "Invalid qualified schema or release")
    web_run = args.output / "web-resolution"
    subprocess.run(  # noqa: S603 -- repository build helper, explicit paths
        [sys.executable, ROOT / "scripts/resolve_web_dependencies.py", "--output", web_run], cwd=ROOT, check=True,
    )
    receipt["web_resolution_sha256"] = {name: digest(web_run / name) for name in ("receipt.json", "package-lock.json")}
    with tempfile.TemporaryDirectory(prefix="wimp-browser-restore-") as tmp:
        work = Path(tmp) / "candidate"
        restored = {}
        try:
            with restored_candidate(args, work, restored) as (_, db, _, origin, _):
                manifest = restored["science_manifest_sha256"]
                require(manifest == proof["science_manifest_sha256"], "Different science manifest on restore")
                require(restored["runtime_sha256"] == proof["runtime_sha256"], "Different PHP runtime on restore")
                receipt["science_manifest_sha256"] = manifest
                site = work / "wimp-public/release-annotation-a07"
                runtime = work / "wimp-private/annotation-a07/runtime"
                verify_site(origin, site, runtime, receipt)
                receipt["browser"] = run_browser("prepared", args.output / "browser", origin=origin, release_id=args.release_id)
                receipt["missing_alignment_control"] = missing_alignment(args, db, origin)
        finally:
            for log, filename in [(work / "mariadb.log", "mariadb.log"),
                                  (work / "wimp-private/annotation-a07/php.log", "server.log")]:
                if log.exists():
                    shutil.copyfile(log, args.output / filename)
    receipt["evidence_sha256"] = {name: digest(args.output / "browser" / name)
                                  for name in ("inventory.json", "playwright.json", "identity.json")}
    register_path = ROOT / "docs/publication-planning/SCIENTIFIC_DECISION_REGISTER.md"
    receipt["release_criteria"] = {
        "serving_inventory_100_percent": receipt["browser"]["passed"] == receipt["browser"]["expected_matrix_executions"],
        "scientific_decision_register_sha256": digest(register_path) if register_path.is_file() else None,
        "negative_controls_detected": receipt["missing_alignment_control"]["status"] == 404,
    }
    require(commit_id() == receipt["commit"], "Checkout changed during browser qualification")


def verified_receipt(args, *, require_discovery_matrix=False):
    receipt = json.loads((args.output / "receipt.json").read_text())
    require(receipt.get("passed") is True and receipt.get("target") == "prepared", "Prepared receipt did not pass")
    require(receipt["commit"] == commit_id(), "Prepared receipt is for a different commit")
    proof = json.loads(args.restore_receipt.read_text())
    require(receipt["release_id"] == proof["release_id"] and receipt["science_manifest_sha256"] == proof["science_manifest_sha256"],
            "Prepared receipt has a different scientific release or manifest")
    require(receipt["artifacts"] == artifact_hashes(args, proof), "Prepared receipt covers different delivery files")
    require(receipt["router_sha256"] == digest(args.router), "Prepared receipt covers a different router")
    # Match the deployment inventories independently to the bytes in the qualified archive.
    archived = {"public": {}, "runtime": {}}
    with tarfile.open(args.serving_archive) as archive:
        for item in archive:
            group, _, name = item.name.partition("/")
            if group in archived and item.isfile():
                with archive.extractfile(item) as stream:
                    archived[group][name] = hashlib.file_digest(stream, "sha256").hexdigest()
    require(receipt["public_sha256"] == archived["public"] and receipt["private_sha256"] == archived["runtime"],
            "Receipt file inventories differ from the qualified serving archive")
    folder = args.output / "browser"
    for name in ("inventory.json", "playwright.json", "identity.json"):
        require(receipt["evidence_sha256"][name] == digest(folder / name), f"Browser evidence differs: {name}")
    tags = json.loads((folder / "inventory.json").read_text())
    report = json.loads((folder / "playwright.json").read_text())
    count = verify_report(report, tags, "prepared")
    expected_selected = selected_count(tags, "prepared")
    expected_matrix = expected_executions(tags, "prepared")
    if require_discovery_matrix:
        web_run = args.output / "web-resolution"
        web_lock = digest(web_run / "package-lock.json")
        resolution = json.loads((web_run / "receipt.json").read_text(encoding="utf-8"))
        require(resolution.get("status") == "passed" and resolution.get("lock_sha256") == web_lock
                and receipt.get("web_resolution_sha256") == {
                    "receipt.json": digest(web_run / "receipt.json"), "package-lock.json": web_lock,
                }, "Prepared browser receipt has a different web dependency resolution")
        require(expected_matrix is not None and expected_matrix == receipt["browser"].get("expected_matrix_executions"),
                "Publication comparison requires discovery-time browser matrix evidence")
    require(count == receipt["browser"]["passed"]
            and (expected_matrix is None or count == expected_matrix)
            and receipt["browser"].get("selected", expected_selected) == expected_selected
            and receipt["browser"]["commit"] == receipt["commit"],
            "Receipt differs from Playwright results")
    require(json.loads((folder / "identity.json").read_text()) == {"target": "prepared", "release_id": proof["release_id"]},
            "Browser ran against the wrong release")
    require(receipt["missing_alignment_control"]["status"] == 404, "Missing-alignment control did not pass")
    return receipt


def arguments(parser):
    for key in (*DELIVERY, "restore_receipt", "router", "output"):
        parser.add_argument("--" + key.replace("_", "-"), type=Path, required=True)


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("action", choices=("qualify", "verify"))
    arguments(parser)
    parser.add_argument("--php", default=os.environ.get("PHP_BIN", "php"))
    parser.add_argument("--mariadb-basedir", type=Path, default=Path(os.environ.get("WIMP_MARIADB_BASEDIR", "/usr")))
    args = parser.parse_args()
    if args.action == "verify":
        receipt = verified_receipt(args)
        print("Verified prepared browser qualification", receipt["commit"], receipt["release_id"])
        return
    args.output.mkdir(parents=True, exist_ok=False)
    path = args.output / "receipt.json"
    receipt = {"passed": False, "started_utc": datetime.now(timezone.utc).isoformat()}
    try:
        qualify(args, receipt)
        receipt["passed"] = True
    except Exception as error:
        receipt["error"] = str(error)
        raise
    finally:
        receipt["finished_utc"] = datetime.now(timezone.utc).isoformat()
        temporary = path.with_suffix(".tmp")
        temporary.write_text(json.dumps(receipt, indent=2) + "\n")
        temporary.replace(path)


if __name__ == "__main__":
    from wimp.runtime import check_release_runtime
    check_release_runtime()
    main()
