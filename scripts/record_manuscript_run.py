"""Archive a clean Git revision and fingerprint a separately staged directory of manuscript evidence."""

import argparse
import hashlib
from importlib.metadata import distributions
import json
from pathlib import Path
import platform
import sqlite3
import subprocess
import tempfile
import unicodedata

if __package__:
    from .toolchain import executable
else:
    from toolchain import executable

ROOT = Path(__file__).resolve().parents[1]


def git(*args, root=ROOT, **kwargs):
    return subprocess.run(  # noqa: S603 -- fixed git subcommands and explicit paths
        [executable("git"), *args], cwd=root, check=True, stdout=subprocess.PIPE, **kwargs
    ).stdout.decode().strip()


def fingerprint(path):
    with path.open("rb") as stream:
        return {"bytes": path.stat().st_size, "sha256": hashlib.file_digest(stream, "sha256").hexdigest()}


def inventory(folder):
    if not folder.is_dir():
        raise ValueError(f"Evidence directory missing: {folder}")
    files = {}
    for path in sorted(folder.rglob("*")):
        if path.is_symlink():
            raise ValueError(f"Stage the actual file instead of a symbolic link: {path}")
        if path.is_file():
            files[path.relative_to(folder).as_posix()] = fingerprint(path)
        elif not path.is_dir():
            raise ValueError(f"Unexpected non-regular evidence entry: {path}")
    if not files:
        raise ValueError("Stage the input manifests, resolved environments and qualification evidence first")
    return files


def record(evidence, output, root=ROOT):
    if output.exists():
        raise FileExistsError(f"Choose a new output directory: {output}")
    files = inventory(evidence)
    if git("status", "--porcelain", root=root):
        raise ValueError("Record from a clean checkout of the candidate")
    commit = git("rev-parse", "HEAD", root=root)
    output.parent.mkdir(parents=True, exist_ok=True)
    with tempfile.TemporaryDirectory(dir=output.parent) as tmp:
        staged = Path(tmp) / "provenance"
        staged.mkdir()
        source = staged / "source.tar"
        git("archive", "--format=tar", f"--output={source}", commit, root=root)
        packages = sorted((d.metadata["Name"], d.version) for d in distributions())
        receipt = {
            "schema_version": 1, "candidate_commit": commit,
            "source_archive": fingerprint(source),
            "orchestration_environment": {
                "python": platform.python_version(), "implementation": platform.python_implementation(),
                "platform": platform.platform(), "machine": platform.machine(),
                "sqlite": sqlite3.sqlite_version, "unicode": unicodedata.unidata_version,
                "distributions": [{"name": name, "version": version} for name, version in packages],
            },
            "evidence_files": files,
        }
        (staged / "run.json").write_text(json.dumps(receipt, indent=2) + "\n", encoding="utf-8")
        verify(evidence, staged)
        staged.rename(output)
    return commit


def verify(evidence, output):
    receipt = json.loads((output / "run.json").read_text(encoding="utf-8"))
    if receipt.get("schema_version") != 1:
        raise ValueError("Unsupported manuscript evidence format")
    source = output / "source.tar"
    if source.is_symlink() or fingerprint(source) != receipt["source_archive"]:
        raise ValueError("Source archive differs")
    with source.open("rb") as stream:
        embedded = git("get-tar-commit-id", root=output, stdin=stream)
    if embedded != receipt["candidate_commit"]:
        raise ValueError("Source archive commit differs")
    actual = inventory(evidence)
    expected = receipt["evidence_files"]
    changed = sorted(k for k in actual.keys() | expected.keys() if actual.get(k) != expected.get(k))
    if changed:
        raise ValueError("Evidence inventory differs: " + ", ".join(changed))
    return embedded


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("action", choices=("record", "verify"))
    parser.add_argument("--artifacts", type=Path, required=True)
    parser.add_argument("--output", type=Path, required=True, help="Sibling directory for source.tar and run.json")
    args = parser.parse_args()
    evidence, output = args.artifacts.resolve(), args.output.resolve()
    if evidence.is_relative_to(output) or output.is_relative_to(evidence):
        parser.error("Use separate directories for staged artifacts and provenance")
    action = record if args.action == "record" else verify
    print(action(evidence, output))


if __name__ == "__main__":
    main()
