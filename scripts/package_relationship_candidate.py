"""Create a reviewable, checksum-bound deployment package; never upload or activate it."""

import argparse
import json
import re
from pathlib import Path
import shutil
from wimp.php_bundle import copy_frontend, copy_runtime
from wimp.build import sha, validate

if __name__ == "__main__":
    p = argparse.ArgumentParser(description=__doc__)
    for n in ["release", "parity", "capacity", "browser", "homology", "output"]:
        p.add_argument("--" + n, type=Path, required=True)
    a = p.parse_args()
    validate(a.release)
    manifest = json.loads((a.release / "manifest.json").read_text())
    parity = json.loads(a.parity.read_text())
    capacity = json.loads(a.capacity.read_text())
    browser = json.loads(a.browser.read_text())
    if not (parity["passed"] and parity["manifest_sha256"] == sha(a.release / "manifest.json")):
        raise ValueError("Validation failed: parity['passed'] and parity['manifest_sha256'] == sha(a.release / 'manifest.json')")
    if not (capacity["capacity_gate_passed"] and capacity["release_id"] == manifest["release_id"]):
        raise ValueError("Validation failed: capacity['capacity_gate_passed'] and capacity['release_id'] == manifest['release_id']")
    if not (capacity["database_filesystem_allocated_bytes"] <= 400000000
        and capacity["largest_table_filesystem_allocated_bytes"] <= 200000000):
        raise ValueError("Validation failed: capacity['database_filesystem_allocated_bytes'] <= 400000000 and capacity['largest_table_filesystem_allocated_bytes'] <= 200000000")
    if not (browser["passed"] and browser["release_id"] == manifest["release_id"]):
        raise ValueError("Validation failed: browser['passed'] and browser['release_id'] == manifest['release_id']")
    homology=json.loads((a.homology/'BUILD.json').read_text())
    if not (homology['passed'] and homology['run_id']==manifest['relationship_contract']['run_id']):
        raise ValueError("Validation failed: homology['passed'] and homology['run_id'] == manifest['relationship_contract']['run_id']")
    if not (homology['index_sha256']==manifest['relationship_contract']['source_index_sha256']):
        raise ValueError("Validation failed: homology['index_sha256'] == manifest['relationship_contract']['source_index_sha256']")
    for name, digest in browser["source_hashes"].items():
        if not (sha(Path(name)) == digest):
            raise ValueError('Application changed after acceptance: ' + name)
    a.output.mkdir(parents=True, exist_ok=False)
    shutil.copytree(a.release / "relationship-package", a.output / "database-delta")
    copy_frontend(Path("web/dist"), a.output / "wimp-public", manifest["release_id"])
    private = a.output / "wimp-private"
    private.mkdir()
    copy_runtime(private, a.release)
    assets = private / ('homology-' + manifest['release_id'])
    for name, checksum in homology["files"].items():
        if not re.fullmatch(r"cohort\.json|packs/[0-9]{2}\.(bin|json)", name):
            raise ValueError(f"Unexpected packed homology file {name}")
        source = a.homology / name
        if sha(source) != checksum:
            raise ValueError(f"Homology digest changed: {name}")
        target = assets / name
        target.parent.mkdir(parents=True, exist_ok=True)
        shutil.copyfile(source, target)
    for source in [a.parity, a.capacity, a.browser]:
        shutil.copyfile(source, a.output / source.name)
    shutil.copyfile("docs/identifiers-and-orthology.md", a.output / "IDENTIFIERS-AND-ORTHOLOGY.md")
    shutil.copyfile("docs/developer/hosting.md", a.output / "DEPLOYMENT.md")
    operations = a.output / 'operations'
    operations.mkdir()
    shutil.copyfile('scripts/relationship_maintenance.php',operations/'relationship_maintenance.php')
    (a.output / "BUILD.json").write_text(
        json.dumps(
            dict(
                release_id=manifest["release_id"],
                parent_release=manifest["parent_release"],
                review_required=True,
                production_modified=False,
                capacity_verification=capacity,
                homology_validation=homology,
                files={str(f.relative_to(a.output)): sha(f) for f in a.output.rglob("*") if f.is_file()},
            ),
            indent=2,
        )
    )
    print(a.output)
