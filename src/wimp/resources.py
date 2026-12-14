"""Fail-closed package resource resolution for both installed wheels and editable repository checkouts."""

from __future__ import annotations

import hashlib
from importlib.resources import files
from pathlib import Path


def _repo_root() -> Path | None:
    here = Path(__file__).resolve()
    if here.parent.parent.name == "src":
        return here.parents[2]
    return None


def packaged_file(package_rel: str, repo_rel: str) -> Path:
    """Return a concrete file Path from the installed wheel, falling back only in editable src/ checkouts."""
    resource = files("wimp").joinpath(*package_rel.split("/"))
    if resource.is_file():
        return Path(str(resource))
    root = _repo_root()
    if root is not None:
        candidate = root / repo_rel
        if candidate.is_file():
            return candidate
    raise FileNotFoundError(f"Required WIMP package resource missing: {package_rel} ({repo_rel})")


def packaged_dir(package_rel: str, repo_rel: str) -> Path:
    """Return a concrete directory Path from the installed wheel, falling back only in editable src/ checkouts."""
    resource = files("wimp").joinpath(*package_rel.split("/"))
    if resource.is_dir():
        return Path(str(resource))
    root = _repo_root()
    if root is not None:
        candidate = root / repo_rel
        if candidate.is_dir():
            return candidate
    raise FileNotFoundError(f"Required WIMP package resource directory missing: {package_rel} ({repo_rel})")


def packaged_bytes(package_rel: str, repo_rel: str) -> bytes:
    return packaged_file(package_rel, repo_rel).read_bytes()


def packaged_text(package_rel: str, repo_rel: str, *, encoding: str = "utf-8") -> str:
    return packaged_file(package_rel, repo_rel).read_text(encoding=encoding)


def packaged_sha256(package_rel: str, repo_rel: str) -> str:
    return hashlib.sha256(packaged_bytes(package_rel, repo_rel)).hexdigest()
