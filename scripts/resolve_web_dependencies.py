"""Qualify floating npm requirements against the unchanged Astro client and save the exact graph."""

import argparse
import fcntl
import hashlib
import json
import os
from pathlib import Path
import re
import shutil
import subprocess
import tempfile

from toolchain import executable

ROOT = Path(__file__).resolve().parents[1]
WEB = ROOT / "web"
VIEWER = "react-msaview"
ANSI = re.compile(r"\x1b\[[0-9;]*m")


def write_json(path, value):
    path.write_text(json.dumps(value, indent=2, ensure_ascii=False) + "\n", encoding="utf-8")


def viewer_failure(step, log):
    text = ANSI.sub("", log)
    if step == "build":
        return "Check the JBrowseMSA" in text or bool(re.search(r"ENOENT[^\n]*/react-msaview/", text))
    diagnostics = re.findall(r"^([^\n]+?):\d+:\d+ - error ts\(\d+\): (.+)$", text, re.MULTILINE)
    count = re.search(r"^- (\d+) errors?\s*$", text, re.MULTILINE)
    return bool(count and int(count[1]) == len(diagnostics) and diagnostics and all(
        path in {"src/scripts/alignment-viewer.ts", "src/scripts/alignment-export.ts", "src/scripts/homologs.ts"}
        and ("MsaViewModel" in message or "MSAViewerProps" in message)
        for path, message in diagnostics
    ))


def alternatives(versions, floor, first, previous):
    minimum = tuple(map(int, floor.split(".")))
    stable = sorted((tuple(map(int, v.split("."))) for v in versions if re.fullmatch(r"\d+\.\d+\.\d+", v)),
                    reverse=True)
    eligible = [".".join(map(str, v)) for v in stable if v >= minimum]
    heads = {}
    for version in eligible:
        heads.setdefault(version.split(".")[0], version)
    candidates = [v for v in dict.fromkeys([*heads.values(), *eligible]) if v != first and v != previous]
    # Bound repeated full Astro builds. Reserve one attempt for the previous working viewer on a fresh dependency graph.
    return candidates[:8] + ([previous] if previous in eligible and previous != first else [])


def run(npm, args, cwd, log):
    with log.open("w", encoding="utf-8") as stream:
        result = subprocess.run([npm, *args], cwd=cwd, stdout=stream, stderr=subprocess.STDOUT, check=False)  # noqa: S603
    return result.returncode


def prepare(npm, project, manifest, version, output, attempt):
    for name in (".astro", "dist"):
        if (project / name).exists():
            shutil.rmtree(project / name)
    chosen = json.loads(json.dumps(manifest))
    if version:
        chosen["dependencies"][VIEWER] = version
    write_json(project / "package.json", chosen)
    lock = project / "package-lock.json"
    lock.unlink(missing_ok=True)
    steps = {"resolve": ["install", "--package-lock-only", "--no-audit", "--no-fund"],
             "replay": ["ci", "--no-audit", "--no-fund"], "check": ["run", "check"], "build": ["run", "build"]}
    for step, args in steps.items():
        log = output / f"{attempt['number']:02}-{step}.log"
        code = run(npm, args, project, log)
        attempt["steps"][step] = {"exit_code": code, "log": log.name}
        if code:
            if step in {"check", "build"} and viewer_failure(step, log.read_text(encoding="utf-8", errors="replace")):
                attempt["result"] = "viewer_incompatible"
                return False
            raise RuntimeError(f"{step} failed. See {log}")
        if step == "resolve":
            resolved = json.loads(lock.read_text(encoding="utf-8"))
            attempt["viewer"] = resolved["packages"][f"node_modules/{VIEWER}"]["version"]
            # Restore declared ranges before npm ci verifies the exact graph from an empty node_modules.
            resolved["packages"][""]["dependencies"] = manifest["dependencies"].copy()
            write_json(lock, resolved)
            write_json(project / "package.json", manifest)
    attempt["result"] = "passed"
    return True


def install_outputs(project):
    # Both trees are staged on the same filesystem. Restore earlier outputs if either rename fails.
    previous = []
    installed = []
    try:
        for name in ("node_modules", "dist"):
            target = WEB / name
            original = project / f"previous-{name}"
            if target.exists() or target.is_symlink():
                target.rename(original)
                previous.append((original, target))
            (project / name).rename(target)
            installed.append(target)
    except OSError:
        for target in reversed(installed):
            target.rename(project / target.name)
        for original, target in reversed(previous):
            original.rename(target)
        raise


def qualify(output):
    output = output.resolve()
    output.mkdir(parents=True, exist_ok=True)
    if any(output.iterdir()) or output.is_relative_to(WEB):
        raise ValueError("Use an empty receipt directory outside web")
    npm = executable("npm")
    manifest = json.loads((WEB / "package.json").read_text(encoding="utf-8"))
    archived = json.loads((WEB / "package-lock.json").read_text(encoding="utf-8"))
    previous = archived["packages"][f"node_modules/{VIEWER}"]["version"]
    floor = manifest["dependencies"][VIEWER].removeprefix(">=")
    node = executable("node")
    node_version = subprocess.check_output([node, "--version"], text=True).strip()  # noqa: S603
    npm_version = subprocess.check_output([npm, "--version"], text=True).strip()  # noqa: S603
    receipt = {"status": "failed", "node": node_version, "npm": npm_version, "selection_order": "latest, newest stable per major, earlier stable releases, archived viewer",
               "attempts": []}
    with tempfile.TemporaryDirectory(dir=ROOT, prefix=".wimp-web-") as work:
        project = Path(work)
        # Sibling of web so relative imports of the repository's config, resources and Methods still resolve.
        shutil.copytree(WEB, project, dirs_exist_ok=True, ignore=shutil.ignore_patterns(
            "node_modules", "dist", ".astro", "test-results", "playwright-report", "package-lock.json"))
        candidates = [None]
        try:
            for index, version in enumerate(candidates, 1):
                attempt = {"number": index, "requested_viewer": version or manifest["dependencies"][VIEWER], "steps": {}}
                receipt["attempts"].append(attempt)
                if prepare(npm, project, manifest, version, output, attempt):
                    lock = project / "package-lock.json"
                    shutil.copyfile(lock, output / lock.name)
                    shutil.copyfile(project / "package.json", output / "package.json")
                    receipt["lock_sha256"] = hashlib.sha256(lock.read_bytes()).hexdigest()
                    dist = project / "dist"
                    files = sorted(path for path in dist.rglob("*") if path.is_file())
                    if not (dist / "index.html").is_file() or not files:
                        raise RuntimeError("Astro produced no reviewable index in dist")
                    receipt["dist_sha256"] = {path.relative_to(dist).as_posix(): hashlib.sha256(path.read_bytes()).hexdigest()
                                              for path in files}
                    # Concurrent qualifiers stage independently. Serialize the final paired replacement.
                    descriptor = os.open(WEB, os.O_RDONLY)
                    try:
                        fcntl.flock(descriptor, fcntl.LOCK_EX)
                        install_outputs(project)
                    finally:
                        os.close(descriptor)
                    receipt.update(status="passed", selected_viewer=attempt["viewer"])
                    return
                if index == 1:
                    result = subprocess.run([npm, "view", VIEWER, "versions", "--json"], cwd=project, check=True,  # noqa: S603
                                            capture_output=True, text=True)
                    candidates.extend(alternatives(json.loads(result.stdout), floor, attempt["viewer"], previous))
            raise RuntimeError(f"No qualified viewer in {len(candidates)} tested dependency graphs. See {output}")
        finally:
            write_json(output / "receipt.json", receipt)


if __name__ == "__main__":
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--output", required=True, type=Path)
    qualify(parser.parse_args().output)
