"""Inventory every browser test and run the complete project for one data contract."""

import argparse
import json
import os
import socket
if __package__:
    from .toolchain import executable
else:
    from toolchain import executable
import subprocess
import sys
from pathlib import Path

ROOT = Path(__file__).resolve().parents[1]
WEB = ROOT / "web"
CLI = [WEB / "node_modules/.bin/playwright", "test"]
TARGETS = {"synthetic", "prepared", "both"}


def cases(report):
    def walk(suite, parents):
        path = [*parents, suite["title"]]
        suite_file = suite.get("file", "")
        for spec in suite.get("specs", []):
            entry = {**spec, "file": spec.get("file") or suite_file, "tests": list(spec.get("tests", []))}
            yield " › ".join([*path, spec["title"]]), entry
        for child in suite.get("suites", []):
            yield from walk(child, path)

    result = {}
    if report.get("errors"):
        raise ValueError(f"Playwright reported errors: {report['errors']}")
    for suite in report["suites"]:
        for name, spec in walk(suite, []):
            if name in result:
                existing = result[name]
                existing_projects = {t["projectName"] for t in existing["tests"]}
                incoming_projects = [t["projectName"] for t in spec["tests"]]
                if (not incoming_projects
                        or len(incoming_projects) != len(set(incoming_projects))
                        or not existing_projects.isdisjoint(incoming_projects)
                        or spec["file"] != existing["file"]
                        or sorted(spec.get("tags", [])) != sorted(existing.get("tags", []))):
                    raise ValueError(f"Duplicate test name: {name}")
                result[name] = {**existing, "tests": [*existing["tests"], *spec["tests"]]}
            else:
                result[name] = spec
    return result


def inventory(report):
    cases_map = {}
    matrix = []
    for name, spec in cases(report).items():
        tags = TARGETS.intersection(spec["tags"])
        if len(tags) != 1:
            raise ValueError(f"Assign exactly one browser target to {name}, found {sorted(tags)}")
        target_tag = tags.pop()
        cross = "cross-browser" in spec.get("tags", [])
        backends = ("synthetic", "prepared") if target_tag == "both" else (target_tag,)
        projects_by_backend = {}
        for backend in backends:
            projects = [backend, f"{backend}-firefox"] if cross else [backend]
            projects_by_backend[backend] = projects
            for project in projects:
                matrix.append({
                    "test": name,
                    "backend": backend,
                    "project": project,
                    "browser": "firefox" if project.endswith("-firefox") else "chromium",
                })
        cases_map[name] = {
            "target": target_tag,
            "tags": sorted(spec.get("tags", [])),
            "cross_browser": cross,
            "projects": projects_by_backend,
        }
    for target in ("synthetic", "prepared"):
        if not any(entry["target"] in (target, "both") for entry in cases_map.values()):
            raise ValueError(f"Browser inventory has no tests for {target}")
    return {"schema_version": 2, "cases": cases_map, "matrix": matrix}


def _inventory_entries(classification):
    """Support both discovery v2 matrix inventories and legacy flat {name: target} dicts."""
    if isinstance(classification, dict) and classification.get("schema_version") == 2 and "cases" in classification:
        return classification["cases"], True
    entries = {
        name: {"target": tag, "tags": [tag], "cross_browser": None, "projects": None}
        for name, tag in classification.items()
    }
    return entries, False


def selected_count(classification, target):
    entries, _ = _inventory_entries(classification)
    return sum(entry["target"] in (target, "both") for entry in entries.values())


def expected_executions(classification, target):
    entries, is_v2 = _inventory_entries(classification)
    if not is_v2:
        return None
    total = 0
    for entry in entries.values():
        if entry["target"] in (target, "both"):
            total += len(entry["projects"][target])
    return total


def verify_report(report, classification, target):
    entries, is_v2 = _inventory_entries(classification)
    expected = {name for name, entry in entries.items() if entry["target"] in (target, "both")}
    actual = cases(report)
    if not expected or expected != actual.keys():
        raise ValueError(f"Wrong {target} inventory. Missing {sorted(expected - actual.keys())}, "
                         f"extra {sorted(actual.keys() - expected)}")
    executed = {}
    for name, spec in actual.items():
        entry = entries[name]
        if is_v2:
            projects = set(entry["projects"][target])
            if entry["cross_browser"] and "cross-browser" not in spec.get("tags", []):
                raise ValueError(f"Discovery required @cross-browser for {name}, but execution report lost the tag")
        else:
            projects = {target}
            if target in {"prepared", "synthetic"} and "cross-browser" in spec["tags"]:
                projects.add(f"{target}-firefox")
        if sorted(t["projectName"] for t in spec["tests"]) != sorted(projects):
            raise ValueError(f"Missing or repeated browser project for {name}: "
                             f"expected {sorted(projects)}, got {sorted(t['projectName'] for t in spec['tests'])}")
        for test in spec["tests"]:
            key = (test["projectName"], spec["file"], name)
            if key in executed:
                raise ValueError(f"Duplicate executed browser test: {key}")
            if (test["expectedStatus"] != "passed" or test["status"] != "expected"
                    or [r["status"] for r in test["results"]] != ["passed"]):
                raise ValueError(f"{target} test did not pass on its first attempt: {name}")
            executed[key] = test
    stats = report.get("stats")
    if stats is not None and (
            stats.get("expected") != len(executed)
            or stats.get("skipped", 0) != 0
            or stats.get("unexpected", 0) != 0
            or stats.get("flaky", 0) != 0):
        raise ValueError(f"Playwright stats {stats} do not match verified executions ({len(executed)})")
    return len(executed)


def run_browser(target, output, *, release=None, origin=None, release_id=None):
    output = output.resolve()
    output.mkdir(parents=True, exist_ok=False)
    env = dict(os.environ, CI="1")
    env.pop("PLAYWRIGHT_JSON_OUTPUT_FILE", None)
    env.pop("WIMP_BROWSER_REPORT_DIR", None)
    listing = subprocess.check_output([*CLI, "--list", "--reporter=json"], cwd=WEB,  # noqa: S603 -- repository Playwright CLI and git run with argument lists
                                      env=dict(env, WIMP_BROWSER_TARGET="inventory"))
    classification = inventory(json.loads(listing))
    (output / "inventory.json").write_text(json.dumps(classification, indent=2, ensure_ascii=False) + "\n")
    env.update(WIMP_BROWSER_TARGET=target, WIMP_BROWSER_REPORT_DIR=str(output))
    if target == "synthetic":
        env.pop("WIMP_BASE_URL", None)
        env.pop("WIMP_WEB", None)
        with socket.socket() as handle:
            handle.bind(("127.0.0.1", 0))
            port = handle.getsockname()[1]
        env.update(WIMP_TEST_PORT=str(port), WIMP_TEST_RELEASE=str(release.resolve()))
    else:
        env.update(WIMP_BASE_URL=origin, WIMP_EXPECT_RELEASE=release_id)
    with (output / "browser.log").open("w") as log:
        run = subprocess.run([*CLI, "--workers=1", "--retries=0"], cwd=WEB, env=env, stdout=log,  # noqa: S603 -- repository Playwright CLI and git run with argument lists
                             stderr=subprocess.STDOUT, check=False)
    report_path = output / "playwright.json"
    if report_path.is_file():
        report = json.loads(report_path.read_text())
        stats = report["stats"]
        summary = dict(commit=subprocess.check_output([executable("git"), "rev-parse", "HEAD"], cwd=ROOT, text=True).strip(),  # noqa: S603 -- repository Playwright CLI and git run with argument lists
                       target=target, selected=selected_count(classification, target),
                       expected_matrix_executions=expected_executions(classification, target),
                       passed=stats["expected"], skipped=stats["skipped"], failed=stats["unexpected"], flaky=stats["flaky"])
        if (output / "identity.json").exists():
            summary.update(json.loads((output / "identity.json").read_text()))
        (output / "summary.json").write_text(json.dumps(summary, indent=2) + "\n")
        print(json.dumps(summary), flush=True)
        if target == "synthetic" and env.get("GITHUB_STEP_SUMMARY"):
            with open(env["GITHUB_STEP_SUMMARY"], "a") as stream:
                stream.write("Browser qualification\n\n```json\n" + json.dumps(summary, indent=2) + "\n```\n")
    if run.returncode or not report_path.is_file():
        print((output / "browser.log").read_text()[-12000:], file=sys.stderr)
        raise RuntimeError(f"{target} browser execution failed. See {output}")
    verified = verify_report(report, classification, target)
    if verified != summary["passed"]:
        raise ValueError(f"{target} verified executions ({verified}) differ from Playwright stats ({summary['passed']})")
    return summary


if __name__ == "__main__":
    parser = argparse.ArgumentParser(description="Qualify the local synthetic fixture on a fresh loopback server.")
    parser.add_argument("--release", type=Path, required=True)
    parser.add_argument("--output", type=Path, required=True)
    args = parser.parse_args()
    run_browser("synthetic", args.output, release=args.release)
