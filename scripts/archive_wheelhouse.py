"""Collect the wheels for an observed WIMP environment and test a clean offline installation."""

import argparse
import json
from pathlib import Path
import platform
import re
import shutil
import subprocess
import sys
import tempfile

from record_manuscript_run import executable, fingerprint


def package_versions(rows):
    inventory = {}
    for row in rows:
        name, version = row["name"], row["version"]
        if not re.fullmatch(r"[A-Za-z0-9][A-Za-z0-9._-]*", name) or not re.fullmatch(r"[A-Za-z0-9][A-Za-z0-9.!+_-]*", version):
            raise ValueError(f"Unexpected distribution name or version: {name!r}, {version!r}")
        key = re.sub(r"[-_.]+", "-", name).lower()
        if key in inventory:
            raise ValueError(f"Duplicate distribution in observed inventory: {key}")
        inventory[key] = version
    if "wimp" not in inventory:
        raise ValueError("The selected environment must contain WIMP")
    return inventory


def uv(*args, capture=False):
    return subprocess.run(  # noqa: S603 -- explicit arguments, including validated distribution names and versions
        [executable("uv"), *args], check=True, text=True, stdout=subprocess.PIPE if capture else None
    )


def archive(dependencies, candidate, output, native_receipt=None):
    if output.exists():
        raise FileExistsError(f"Choose a new output directory: {output}")
    if native_receipt:
        native = json.loads(native_receipt.read_text(encoding="utf-8"))
        if (native.get("passed") is not True or native.get("target") != "native_prepared"
                or native.get("wheel_sha256") != fingerprint(candidate)["sha256"]
                or native.get("dependencies_sha256") != fingerprint(dependencies)["sha256"]):
            raise ValueError("Supplied wheel and dependency inventory must match the passed native receipt")
    observed = package_versions(json.loads(dependencies.read_text(encoding="utf-8")))
    if candidate.suffix != ".whl":
        raise ValueError("Supply the wheel built for the qualified candidate")
    output.parent.mkdir(parents=True, exist_ok=True)
    with tempfile.TemporaryDirectory(dir=output.parent) as temporary:
        work = Path(temporary)
        staged = work / "archive"
        wheels = staged / "wheels"
        wheels.mkdir(parents=True)
        shutil.copyfile(candidate, wheels / candidate.name)
        # Only this archival download uses the versions already observed in the qualification run.
        requirements = [f"{k}=={v}" for k, v in sorted(observed.items()) if k != "wimp"]
        if requirements:
            uv("tool", "run", "--python", sys.executable, "--from", "pip>=25", "pip", "download",
               "--no-deps", "--only-binary=:all:", "--dest", str(wheels), *requirements)
        paths = sorted(wheels.glob("*.whl"))
        env = work / "replay"
        uv("venv", "--no-python-downloads", "--python", sys.executable, str(env))
        python = str(env / ("Scripts/python.exe" if sys.platform == "win32" else "bin/python"))
        uv("pip", "install", "--offline", "--no-cache", "--no-index", "--python", python,
           "--find-links", str(wheels), *map(str, paths))
        uv("pip", "check", "--python", python)
        actual = package_versions(json.loads(uv("pip", "list", "--python", python, "--format", "json", capture=True).stdout))
        if actual != observed:
            raise ValueError("Offline installation differs from the observed distribution inventory")
        receipt = {
            "platform": platform.platform(), "machine": platform.machine(), "python": platform.python_version(),
            "candidate_wheel": candidate.name, "native_receipt_sha256": fingerprint(native_receipt)["sha256"] if native_receipt else None, "inventory_sha256": fingerprint(dependencies)["sha256"],
            "installed_versions": actual, "wheels": {p.name: fingerprint(p) for p in paths},
        }
        (staged / "offline-install.json").write_text(json.dumps(receipt, indent=2) + "\n", encoding="utf-8")
        staged.rename(output)


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--dependencies", required=True, type=Path, help="Wheel qualifier dependencies.json or uv pip list JSON")
    parser.add_argument("--wheel", required=True, type=Path)
    parser.add_argument("--output", required=True, type=Path)
    parser.add_argument("--native-receipt", type=Path, help="Bind this wheelhouse to a passed native qualification")
    args = parser.parse_args()
    archive(args.dependencies.resolve(), args.wheel.resolve(), args.output.resolve(), args.native_receipt)


if __name__ == "__main__":
    main()
