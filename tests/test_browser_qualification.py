"""Regression tests for fail-closed browser discovery, reporting and publication."""

import json
from pathlib import Path
from types import SimpleNamespace

import pytest


@pytest.fixture
def suite(monkeypatch):
    monkeypatch.syspath_prepend(str(Path(__file__).resolve().parents[1] / "scripts"))
    import browser_suite
    return browser_suite


def report(tags, statuses=("passed",)):
    test = {"projectName": "prepared", "status": "expected", "expectedStatus": "passed",
            "results": [{"status": status} for status in statuses]}
    return {"suites": [{"title": "example.spec.ts", "specs": [{"title": "alignment", "tags": tags, "tests": [test]}]}]}


@pytest.mark.parametrize("tags", [[], ["prepared", "both"], ["unrecognised"]])
def test_unclassified_or_conflicting_target_fails_discovery(suite, tags):
    with pytest.raises(ValueError, match="exactly one"):
        suite.inventory(report(tags))


def test_empty_target_fails_discovery(suite):
    with pytest.raises(ValueError, match="no tests for synthetic"):
        suite.inventory(report(["prepared"]))


@pytest.mark.parametrize("statuses", [[], ["skipped"], ["failed"], ["failed", "passed"]])
def test_missing_skipped_failed_and_retried_cases_cannot_qualify(suite, statuses):
    document = report(["both"], statuses)
    with pytest.raises(ValueError, match="did not pass on its first attempt"):
        suite.verify_report(document, suite.inventory(document), "prepared")


def test_filter_cannot_silently_remove_a_required_case(suite):
    document = report(["both"])
    expected = suite.inventory(document)
    assert suite.verify_report(document, expected, "prepared") == 1
    with pytest.raises(ValueError, match="Wrong prepared inventory"):
        suite.verify_report({"suites": []}, expected, "prepared")


@pytest.mark.parametrize("split_specs", [True, False])
def test_cross_browser_prepared_report_counts_each_project_execution(suite, split_specs):
    def execution(project, status="passed"):
        return {"projectName": project, "status": "expected" if status == "passed" else "unexpected",
                "expectedStatus": "passed", "results": [{"status": status}]}

    inventory_doc = {
        "suites": [
            {"title": "single.spec.ts", "file": "single.spec.ts", "specs": [
                {"title": "single-project", "file": "single.spec.ts", "tags": ["both"], "tests": [execution("inventory")]},
            ]},
            {"title": "cross.spec.ts", "file": "cross.spec.ts", "specs": [
                {"title": "cross-case", "file": "cross.spec.ts", "tags": ["prepared", "cross-browser"],
                 "tests": [execution("inventory")]},
            ]},
        ]
    }
    classification = suite.inventory(inventory_doc)
    cross_specs = (
        [
            {"title": "cross-case", "file": "cross.spec.ts", "tags": ["prepared", "cross-browser"],
             "tests": [execution("prepared")]},
            {"title": "cross-case", "file": "cross.spec.ts", "tags": ["prepared", "cross-browser"],
             "tests": [execution("prepared-firefox")]},
        ]
        if split_specs else
        [
            {"title": "cross-case", "file": "cross.spec.ts", "tags": ["prepared", "cross-browser"],
             "tests": [execution("prepared"), execution("prepared-firefox")]},
        ]
    )
    run_doc = {
        "suites": [
            {"title": "single.spec.ts", "file": "single.spec.ts", "specs": [
                {"title": "single-project", "file": "single.spec.ts", "tags": ["both"], "tests": [execution("prepared")]},
            ]},
            {"title": "cross.spec.ts", "file": "cross.spec.ts", "specs": cross_specs},
        ],
        "stats": {"expected": 3, "skipped": 0, "unexpected": 0, "flaky": 0},
    }
    assert suite.verify_report(run_doc, classification, "prepared") == 3

    # Missing Firefox project must fail.
    missing_firefox = {
        "suites": [
            run_doc["suites"][0],
            {"title": "cross.spec.ts", "file": "cross.spec.ts", "specs": [
                {"title": "cross-case", "file": "cross.spec.ts", "tags": ["prepared", "cross-browser"],
                 "tests": [execution("prepared")]},
            ]},
        ],
        "stats": {"expected": 2, "skipped": 0, "unexpected": 0, "flaky": 0},
    }
    with pytest.raises(ValueError, match="Missing or repeated browser project"):
        suite.verify_report(missing_firefox, classification, "prepared")

    # Duplicate same-project spec must still fail.
    duplicate_project = {
        "suites": [
            run_doc["suites"][0],
            {"title": "cross.spec.ts", "file": "cross.spec.ts", "specs": [
                {"title": "cross-case", "file": "cross.spec.ts", "tags": ["prepared", "cross-browser"],
                 "tests": [execution("prepared")]},
                {"title": "cross-case", "file": "cross.spec.ts", "tags": ["prepared", "cross-browser"],
                 "tests": [execution("prepared")]},
            ]},
        ],
        "stats": {"expected": 3, "skipped": 0, "unexpected": 0, "flaky": 0},
    }
    with pytest.raises(ValueError, match="Duplicate test name"):
        suite.verify_report(duplicate_project, classification, "prepared")

    # Mismatched Playwright stats count must fail.
    bad_stats = {**run_doc, "stats": {"expected": 2, "skipped": 0, "unexpected": 0, "flaky": 0}}
    with pytest.raises(ValueError, match="Playwright stats"):
        suite.verify_report(bad_stats, classification, "prepared")


def test_verified_receipt_accepts_multi_project_prepared_counts(suite, tmp_path, monkeypatch):
    import tarfile
    import qualify_browser_release as release

    commit = "c" * 40
    monkeypatch.setattr(release, "commit_id", lambda: commit)
    deliveries = {}
    for key in release.DELIVERY:
        path = tmp_path / f"{key}.bin"
        if key == "serving_archive":
            with tarfile.open(path, "w:gz") as archive:
                payload = tmp_path / "index.html"
                payload.write_bytes(b"ok")
                archive.add(payload, arcname="public/index.html")
                runtime_file = tmp_path / "backend.php"
                runtime_file.write_bytes(b"<?php")
                archive.add(runtime_file, arcname="runtime/backend.php")
        else:
            path.write_bytes(key.encode())
        deliveries[key] = path
    router = tmp_path / "router.htaccess"
    router.write_bytes(b"RewriteEngine On\n")
    restore_receipt = tmp_path / "restore.json"
    restore_receipt.write_text(json.dumps({
        "passed": True,
        "release_id": "rel-1",
        "science_manifest_sha256": "m" * 64,
        "artifacts": {key.removesuffix("_archive"): {"sha256": release.digest(path)}
                      for key, path in deliveries.items()},
    }))
    out = tmp_path / "qualify"
    browser = out / "browser"
    browser.mkdir(parents=True)
    classification = {
        "single.spec.ts › single": "both",
        "cross.spec.ts › cross": "prepared",
    }
    playwright_report = {
        "suites": [
            {"title": "single.spec.ts", "file": "single.spec.ts", "specs": [
                {"title": "single", "file": "single.spec.ts", "tags": ["both"], "tests": [
                    {"projectName": "prepared", "status": "expected", "expectedStatus": "passed",
                     "results": [{"status": "passed"}]},
                ]},
            ]},
            {"title": "cross.spec.ts", "file": "cross.spec.ts", "specs": [
                {"title": "cross", "file": "cross.spec.ts", "tags": ["prepared", "cross-browser"], "tests": [
                    {"projectName": "prepared", "status": "expected", "expectedStatus": "passed",
                     "results": [{"status": "passed"}]},
                ]},
                {"title": "cross", "file": "cross.spec.ts", "tags": ["prepared", "cross-browser"], "tests": [
                    {"projectName": "prepared-firefox", "status": "expected", "expectedStatus": "passed",
                     "results": [{"status": "passed"}]},
                ]},
            ]},
        ],
        "stats": {"expected": 3, "skipped": 0, "unexpected": 0, "flaky": 0},
    }
    (browser / "inventory.json").write_text(json.dumps(classification))
    (browser / "playwright.json").write_text(json.dumps(playwright_report))
    (browser / "identity.json").write_text(json.dumps({"target": "prepared", "release_id": "rel-1"}))
    args = SimpleNamespace(**deliveries, restore_receipt=restore_receipt, router=router, output=out)
    proof = json.loads(restore_receipt.read_text())
    receipt = {
        "passed": True,
        "target": "prepared",
        "commit": commit,
        "release_id": "rel-1",
        "science_manifest_sha256": "m" * 64,
        "artifacts": release.artifact_hashes(args, proof),
        "router_sha256": release.digest(router),
        "public_sha256": {"index.html": release.digest(tmp_path / "index.html")},
        "private_sha256": {"backend.php": release.digest(tmp_path / "backend.php")},
        "evidence_sha256": {name: release.digest(browser / name) for name in ("inventory.json", "playwright.json", "identity.json")},
        "browser": {"commit": commit, "selected": 2, "passed": 3, "skipped": 0, "failed": 0, "flaky": 0},
        "missing_alignment_control": {"status": 404},
    }
    (out / "receipt.json").write_text(json.dumps(receipt))
    verified = release.verified_receipt(args)
    assert verified["browser"]["passed"] == 3
    assert verified["browser"]["selected"] == 2


def test_release_routers_select_matching_php_and_frontend():
    from pathlib import Path
    import re

    shared = Path(__file__).resolve().parents[1] / "hosting/shared"
    for router in shared.glob("*.routes.htaccess"):
        name = router.name.removesuffix(".routes.htaccess")
        entry = shared / (name + ".index.php")
        rules = router.read_text().splitlines()
        for suffix in ("api/index.php", "index.html"):
            first = next(line for line in rules if re.search(r" release-[^/]+/" + re.escape(suffix) + r" \[END\]$", line))
            assert f" release-{name}/{suffix} " in first, router
        assert f"'/release-{name}'" in entry.read_text()
