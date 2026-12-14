"""Select the scientific release used by local builds and verification."""

import argparse
import json
import os
from pathlib import Path
from wimp.build import validate

p = argparse.ArgumentParser(description=__doc__)
p.add_argument("release", type=Path)
p.add_argument("--link", type=Path, default=Path("releases/current"))
a = p.parse_args()
release = a.release.resolve()
validate(release)
if json.loads((release / "manifest.json").read_text())["staging"]:
    raise SystemExit("Staging releases cannot be activated")
a.link.parent.mkdir(parents=True, exist_ok=True)
temp = a.link.with_name(a.link.name + ".next")
if temp.is_symlink():
    temp.unlink()
temp.symlink_to(os.path.relpath(release, a.link.parent.resolve()), target_is_directory=True)
os.replace(temp, a.link)
print(f"Selected {release.name} at {a.link}.")
