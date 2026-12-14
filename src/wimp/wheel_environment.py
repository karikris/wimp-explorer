"""Install candidate wheels from declared dependency ranges and describe the environment."""

import importlib.metadata
import json
import shutil
import subprocess
import sys
from pathlib import Path


def uv_command(*args):
    uv = shutil.which("uv")
    if uv is None:
        raise RuntimeError("uv is required to prepare the isolated wheel environment")
    result = subprocess.run(  # noqa: S603 -- explicit uv command and operator-selected wheel/environment paths
        [uv, *map(str, args)], capture_output=True, text=True, check=False,
    )
    if result.returncode:
        raise RuntimeError(f"Wheel environment command failed: {args[0]}\n{result.stdout}{result.stderr}")
    return result.stdout


def install_wheel(wheel: Path, environment: Path) -> tuple[Path, Path]:
    uv_command("venv", "--python", Path(sys.executable).resolve(), environment)
    python = environment / "bin/python"
    uv_command("pip", "install", "--upgrade", "--python", python, wheel)
    uv_command("pip", "check", "--python", python)
    return python, environment / "bin/wimp"


def installed_dependencies(python: Path) -> list[dict[str, str]]:
    return json.loads(uv_command("pip", "list", "--python", python, "--format", "json"))


def dependency_mismatches(installed: list[dict[str, str]]) -> list[str]:
    """Compare the wheel's runtime packages with the checkout environment used for science."""
    mismatches = []
    for package in installed:
        name, expected = package["name"], package["version"]
        if name == "wimp":
            continue
        try:
            actual = importlib.metadata.version(name)
        except importlib.metadata.PackageNotFoundError:
            actual = "missing"
        if actual != expected:
            mismatches.append(f"{name}: checkout={actual}, wheel={expected}")
    return mismatches
