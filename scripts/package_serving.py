"""Package the baked 8022 site and prepared PHP runtime for an empty restore."""

import argparse
import json
import os
import re
import tarfile
import tempfile
from pathlib import Path

from wimp.php_bundle import PUBLIC, SHARED, astro_assets, runtime_sources

ANNOTATIONS = ("annotation-evidence.tsv.gz", "catalogue.json", "gene-annotations.tsv.gz",
               "orthologue-label-differences.tsv.gz", "protein-annotations.tsv.gz", "unmatched.tsv",
               "wimp_maize_v4_v5.tsv.gz", "wimp_maize_v5_models.tsv.gz")


def package(site, runtime, dist, manifest, output):
    release = json.loads(manifest.read_bytes())
    cohort = release.get("homology_assets_release", release["release_id"])
    if not re.fullmatch(r"[A-Za-z0-9_-]+", cohort):
        raise ValueError("Invalid cohort release")
    catalogue = site / "annotation-data/catalogue.json"
    if "annotation_catalogue" in release and json.loads(catalogue.read_bytes()) != release["annotation_catalogue"]:
        raise ValueError("Public annotation catalogue differs from the candidate manifest")
    landing, = set(re.findall(r'landing-[0-9a-f]{16}\.json\.gz', (site / "index.html").read_text()))
    public = {name: site / name for name in (*PUBLIC, landing)}
    public.update({"annotation-data/" + n: site / "annotation-data" / n for n in ANNOTATIONS})
    public.update(astro_assets(dist, site))
    public["api/index.php"] = SHARED / "annotation-a07.index.php"
    private = runtime_sources()
    if release.get("alias_index") or (runtime / "alias-index.pack").is_file():
        private["alias-index.pack"] = runtime / "alias-index.pack"
    for name in ("plot-labels.pack", f"homology-{cohort}/cohort.json"):
        private[name] = runtime / name
    with tempfile.TemporaryDirectory(dir=output.parent) as work:
        candidate = Path(work) / "serving.tar.gz"
        with tarfile.open(candidate, "w:gz") as archive:
            for folder, files in (("public", public), ("runtime", private)):
                for name, source in sorted(files.items()):
                    if source.is_symlink() or not source.is_file():
                        raise ValueError(f"Expected regular file {name}")
                    with source.open("rb") as stream:
                        member = tarfile.TarInfo(f"{folder}/{name}")
                        member.size = os.fstat(stream.fileno()).st_size
                        member.mode = 0o644
                        archive.addfile(member, stream)
        candidate.replace(output)


if __name__ == "__main__":
    from wimp.runtime import check_release_runtime
    check_release_runtime()
    parser = argparse.ArgumentParser(description=__doc__)
    for key in ("site", "runtime", "dist", "manifest", "output"):
        parser.add_argument("--" + key, type=Path, required=True)
    args = parser.parse_args()
    package(**vars(args))
