"""Validate the scientific contents of a distribution after a clean extraction."""

import json
import tarfile
from pathlib import Path, PurePosixPath

from .build import ReleaseValidationError, validate


def release_prefix(release_id):
    if not release_id or PurePosixPath(release_id).name != release_id or release_id in (".", ".."):
        raise ReleaseValidationError(f"Invalid release directory name: {release_id!r}")
    return PurePosixPath("releases", release_id)


def scientific_files(manifest):
    """Keep archive names relative to the release, even when their source bytes live elsewhere."""
    files = manifest["files"]
    if not isinstance(files, dict) or "manifest.json" in files:
        raise ReleaseValidationError("Invalid scientific file manifest")
    for name in files:
        path = PurePosixPath(name)
        if not path.parts or path.is_absolute() or ".." in path.parts or name != path.as_posix():
            raise ReleaseValidationError(f"Invalid scientific file name: {name!r}")
    return ["manifest.json", *sorted(files)]


def restore_science(archive_path: Path, destination: Path, release_id: str):
    prefix = release_prefix(release_id)
    destination.mkdir()  # A previous installation must never satisfy a missing archive member.
    regular = set()
    with tarfile.open(archive_path) as archive:
        members = []
        for member in archive.getmembers():
            path = PurePosixPath(member.name)
            if not path.is_relative_to(prefix):
                continue  # Older bundles also contain application files.
            relative = path.relative_to(prefix)
            if ".." in relative.parts:
                raise ReleaseValidationError(f"Invalid scientific archive path: {member.name!r}")
            members.append(member)
            if member.isdir():
                continue
            name = relative.as_posix()
            if not member.isreg() or name in regular:
                raise ReleaseValidationError(f"Expected one regular archive member for {name}")
            regular.add(name)
        archive.extractall(destination, members=members, filter="data")

    release = destination / prefix
    manifest = json.loads((release / "manifest.json").read_bytes())
    if manifest["release_id"] != release_id or manifest["staging"] is not False:
        raise ReleaseValidationError("Wrong scientific release")
    expected = scientific_files(manifest)
    for name in expected:
        file = (release / name).resolve()
        if name not in regular or not file.is_relative_to(release.resolve()) or not file.is_file():
            raise ReleaseValidationError(f"Missing restored scientific file {name}")
    extra = regular.difference(expected)
    if extra:
        raise ReleaseValidationError(f"Undeclared scientific files in archive: {sorted(extra)}")
    validate(release)
    return release, manifest
