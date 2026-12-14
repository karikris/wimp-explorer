"""Package the verified views delta runtime, without copying production evidence."""

import argparse
import json
import shutil
from pathlib import Path
from wimp.php_bundle import copy_frontend, copy_runtime
from wimp.build import sha, validate


def package(release, capacity, output):
    validate(release)
    manifest = json.loads((release / "manifest.json").read_text())
    report = json.loads(capacity.read_text())
    if not (report["release_id"] == manifest["release_id"]):
        raise ValueError("Validation failed: report['release_id'] == manifest['release_id']")
    if not (report["capacity_gate_passed"]):
        raise ValueError("Validation failed: report['capacity_gate_passed']")
    if not (report["database_filesystem_allocated_bytes"] <= 400000000):
        raise ValueError("Validation failed: report['database_filesystem_allocated_bytes'] <= 400000000")
    if not (report["largest_table_filesystem_allocated_bytes"] <= 200000000):
        raise ValueError("Validation failed: report['largest_table_filesystem_allocated_bytes'] <= 200000000")
    if not (report["data_indexes_free_bytes"] <= 400000000):
        raise ValueError("Validation failed: report['data_indexes_free_bytes'] <= 400000000")
    if not (report["largest_table_allocated_bytes"] <= 200000000):
        raise ValueError("Validation failed: report['largest_table_allocated_bytes'] <= 200000000")
    if not (report["backend_sha256"] == sha(Path("hosting/shared/backend.php"))):
        raise ValueError("Validation failed: report['backend_sha256'] == sha(Path('hosting/shared/backend.php'))")
    if not (report["views_sha256"] == sha(Path("hosting/shared/views.php"))):
        raise ValueError("Validation failed: report['views_sha256'] == sha(Path('hosting/shared/views.php'))")
    if not (report["registry_sha256"] == sha(Path("config/visualisations.json"))):
        raise ValueError("Validation failed: report['registry_sha256'] == sha(Path('config/visualisations.json'))")
    if not (report["schema_sha256"] == sha(Path("hosting/shared/views-schema.sql"))):
        raise ValueError("Validation failed: report['schema_sha256'] == sha(Path('hosting/shared/views-schema.sql'))")
    if output.exists():
        raise ValueError("Choose an unused package path")
    copy_frontend(Path("web/dist"), output / "wimp-public", manifest["release_id"])
    public = output / "wimp-public"
    private = output / "wimp-private"
    private.mkdir()
    if not ((public / "gene-catalogue" / (manifest["release_id"] + ".bin")).exists()):
        raise ValueError("Validation failed: (public / 'gene-catalogue' / (manifest['release_id'] + '.bin')).exists()")
    copy_runtime(private, release)
    shutil.copy("hosting/shared/.htaccess", public / ".htaccess")
    (public / "api").mkdir(exist_ok=True)
    shutil.copy("hosting/shared/index.php", public / "api/index.php")
    (output / "BUILD.json").write_text(
        json.dumps(
            dict(
                release_id=manifest["release_id"],
                capacity_verification=report,
                files={str(p.relative_to(output)): sha(p) for p in sorted(output.rglob("*")) if p.is_file()},
            ),
            indent=2,
        )
        + "\n"
    )


if __name__ == "__main__":
    p = argparse.ArgumentParser(description=__doc__)
    for flag in ["release", "capacity", "output"]:
        p.add_argument("--" + flag, type=Path, required=True)
    a = p.parse_args()
    package(a.release, a.capacity, a.output)
