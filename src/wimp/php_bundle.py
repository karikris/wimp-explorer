"""Files read by the shared PHP entry points, including lazily loaded route modules."""

import json
import re
import shutil
from pathlib import Path

from .resources import packaged_dir, packaged_file

SHARED = packaged_dir("php_shared", "hosting/shared")
MODULES = (
    "backend.php", "views.php", "bezrutczyk.php", "plot-labels.php", "relationships.php",
    "unicode-lower.json", "alias-index.php", "annotation-search.php", "assembly.php", "homology.php", "december-evidence.php",
    "annotation-assembly-aliases.sql", "annotation-fields-search.sql", "annotation-id-prefix.sql",
    "annotation-search.sql", "similar-genes.sql", "suggestion-fields.sql", "config.example.php",
)


def runtime_sources():
    return {**{name: SHARED / name for name in MODULES},
            "december-contributors.json": packaged_file("december-contributors.json", "src/wimp/december-contributors.json"),
            "ten_plant_reference.json": packaged_file("ten_plant_reference.json", "config/ten_plant_reference.json"),
            "retired-docs.json": packaged_file("retired-docs.json", "config/retired-docs.json"),
            "evidence-metadata.json": packaged_file("evidence-metadata.json", "config/evidence-metadata.json"),
            "visualisations.json": packaged_file("visualisations.json", "config/visualisations.json")}


def copy_runtime(private, release):
    sources = runtime_sources()
    for pack in ("plot-labels.pack", "alias-index.pack"):
        if (release / pack).is_file():
            sources[pack] = release / pack
    for name, source in sources.items():
        shutil.copyfile(source, private / name)
        (private / name).chmod(0o644)


PUBLIC = (
    "index.html", "annotations/index.html", "images/monash-university-logo.svg",
    "images/og-landing-dot-plot.png",
)


def remove_retired_docs(public):
    """Remove former documentation paths from an explicitly selected staging tree."""
    roots = json.loads(packaged_file("retired-docs.json", "config/retired-docs.json").read_text(encoding="utf-8"))
    for name in roots:
        if name in {".", ".."} or Path(name).name != name:
            raise ValueError("Invalid retired documentation root")
        old = public / name
        if old.is_symlink():
            old.unlink()
        elif old.is_dir():
            shutil.rmtree(old)
        elif old.is_file():
            old.unlink()


def _scan_astro_document(document, roots, by_name, names, visited):
    if document.is_symlink() or not any(document.resolve().is_relative_to(root.resolve()) for root in roots):
        raise ValueError(f"Expected local build output: {document.name}")
    source = document.read_text(encoding="utf-8")
    for name in re.findall(r"/_astro/([\w.-]+\.(?:js|css|json|svg|gz))\b", source):
        if name not in by_name:
            raise ValueError(f"Active page refers to missing Astro chunk {name}")
    discovered = []
    for name in names.findall(source):
        if name in visited:
            continue
        if not re.fullmatch(r"[\w.-]+[.-][\w-]{8}\.(js|css|json|svg|gz)", name):
            raise ValueError(f"Unexpected Astro output {name}")
        visited.add(name)
        if by_name[name].suffix in {".js", ".css"}:
            discovered.append(by_name[name])
    return discovered


def astro_assets(dist, pages=None):
    assets = sorted((dist / "_astro").iterdir())
    if not assets:
        raise ValueError("Empty Astro build")
    by_name = {asset.name: asset for asset in assets}
    names = re.compile(r"(?<![\w.-])(?:" + "|".join(re.escape(name) for name in by_name) + r")(?![\w.-])")
    visited = set()
    pages = pages or dist
    pending = [pages / name for name in PUBLIC if name.endswith(".html") and (pages / name).is_file()]
    while pending:
        pending.extend(_scan_astro_document(pending.pop(), (dist, pages), by_name, names, visited))
    if not visited:
        raise ValueError("No Astro assets referenced by the built pages")
    for name in sorted(visited):
        yield "_astro/" + name, by_name[name]


def copy_frontend(dist, public, release_id):
    """Include the built Explorer and its matching search catalogue."""
    if Path(release_id).name != release_id:
        raise ValueError("Invalid release name")
    files = dict(astro_assets(dist))
    for name in (*PUBLIC, f"gene-catalogue/{release_id}.bin"):
        if (dist / name).is_file():
            files[name] = dist / name
    for name, source in files.items():
        if source.is_symlink() or not source.resolve().is_relative_to(dist.resolve()):
            raise ValueError(f"Expected built file {name}")
    remove_retired_docs(public)
    for name, source in files.items():
        target = public / name
        target.parent.mkdir(parents=True, exist_ok=True)
        shutil.copyfile(source, target)
    # Astro empties dist for each build. Remove retired chunks only from this staging tree.
    asset_dir = public / "_astro"
    for old in asset_dir.iterdir():
        if old.is_file() and "_astro/" + old.name not in files:
            old.unlink()
