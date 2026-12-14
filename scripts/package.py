"""Package and verify the manifest and scientific data for a WIMP release."""

import argparse
import json
import tarfile
import tempfile
from pathlib import Path

from wimp.build import ReleaseValidationError, validate
from wimp.release_archive import release_prefix, restore_science, scientific_files


def package(release: Path, output: Path):
    original_manifest = (release / "manifest.json").read_bytes()
    manifest = json.loads(original_manifest)
    prefix = release_prefix(manifest["release_id"])
    names = scientific_files(manifest)
    validate(release)
    if manifest["staging"] or not manifest["orthology_run"]:
        raise SystemExit("Refusing to package an incomplete staging release")
    output.parent.mkdir(parents=True, exist_ok=True)
    with tempfile.TemporaryDirectory(dir=output.parent, prefix=".wimp-package-") as temporary:
        work = Path(temporary)
        candidate = work / "bundle.tar.gz"
        # Scientific releases can link to individual files or whole partition directories.
        with tarfile.open(candidate, "w:gz", dereference=True) as tar:
            for name in names:
                path = release / name
                if not path.is_file():
                    raise ReleaseValidationError(f"Missing scientific source file {name}")
                tar.add(path, arcname=str(prefix / name), recursive=False)
        restored, _ = restore_science(candidate, work / "restore", manifest["release_id"])
        if (restored / "manifest.json").read_bytes() != original_manifest:
            raise ReleaseValidationError("Scientific manifest changed during packaging")
        candidate.replace(output)


if __name__ == "__main__":
    from wimp.runtime import check_release_runtime
    check_release_runtime()
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--release", type=Path, required=True)
    parser.add_argument("--output", type=Path, default=Path(".local/wimp-deploy.tar.gz"))
    args = parser.parse_args()
    package(args.release, args.output)
    print(args.output)
