"""Failures in dependency preparation must precede scientific qualification."""
from pathlib import Path
from types import SimpleNamespace

import pytest

from wimp import wheel_environment


def test_install_failure_reports_installer_output_and_stops(monkeypatch, tmp_path):
    commands = []
    monkeypatch.setattr(wheel_environment.shutil, "which", lambda name: "/usr/bin/uv")

    def run(argv, **kwargs):
        commands.append(argv)
        return SimpleNamespace(returncode=0 if argv[1] == "venv" else 1,
                               stdout="", stderr="No solution found: dependency unavailable")

    monkeypatch.setattr(wheel_environment.subprocess, "run", run)
    with pytest.raises(RuntimeError, match="dependency unavailable"):
        wheel_environment.install_wheel(Path("candidate.whl"), tmp_path / "venv")
    assert len(commands) == 2
    assert "--upgrade" in commands[-1] and "--offline" not in commands[-1]


def test_mismatched_dependencies_are_identified_before_comparison(monkeypatch):
    monkeypatch.setattr(wheel_environment.importlib.metadata, "version", lambda name: "2.0")
    assert wheel_environment.dependency_mismatches([{"name": "numpy", "version": "3.0"}]) == [
        "numpy: checkout=2.0, wheel=3.0"
    ]
    assert wheel_environment.dependency_mismatches([{"name": "numpy", "version": "2.0"}]) == []
