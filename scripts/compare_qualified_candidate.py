"""Compare the verified native wheel with a separate, freshly restored PHP/MariaDB candidate."""

import argparse
import gzip
import hashlib
import json
import os
import re
import tarfile
import tempfile
from pathlib import Path

from build_catalogue import build_catalogue
from compare_backends import BackendHttpClient, compare_backends, require_rescaling_coverage
from package_serving import ANNOTATIONS
from qualify_browser_release import arguments, commit_id, verified_receipt
from qualify_native_release import (
    _install_wheel,
    candidate_environment,
    digest,
    landing_configuration,
    require,
    serving_wheel,
    verify_native_receipt,
)
from qualify_observation_restore import restored_candidate
from wimp.php_bundle import PUBLIC
from wimp.wheel_environment import installed_dependencies


def versions(inventory):
    return sorted((row["name"], row["version"]) for row in inventory)


def baked_evidence(index, compressed, name, release_id):
    config = landing_configuration(index)
    require(config.pop("bundle") == "/" + name and config["metadata"]["release_id"] == release_id,
            "Baked landing index points to a different bundle or release")
    require(name == f"landing-{hashlib.sha256(compressed).hexdigest()[:16]}.json.gz",
            "Landing filename differs from its content digest")
    payload = json.loads(gzip.decompress(compressed))
    require(payload["selection_provenance"]["release_id"] == release_id, "Baked query belongs to another release")
    return config, payload


def landing_name(inventory):
    names = [name for name in inventory if re.fullmatch(r"landing-[0-9a-f]{16}\.json\.gz", name)]
    require(len(names) == 1, "Expected exactly one baked landing bundle")
    return names[0]


def verify_shared_frontend(raw, native_raw, native, public, release):
    """Check source-built files and immutable shared downloads; each server bakes its own query."""
    require("index.html" in raw and native_raw == raw, "Native and PHP raw Astro builds differ")
    shared = {name: sha for name, sha in public.items() if name != "api/index.php"}
    required = set(PUBLIC) | {f"annotation-data/{name}" for name in ANNOTATIONS}
    require(required <= shared.keys(), f"PHP delivery lacks frontend files: {sorted(required - shared.keys())}")
    # The two generated files have their own release, configuration and query checks below.
    php_bundle, native_bundle = landing_name(shared), landing_name(native)
    for name in ("index.html", php_bundle):
        shared.pop(name)
    require(any(name.startswith("_astro/") for name in raw), "Missing clean Astro assets")
    changed = sorted(name for name in raw.keys() & shared.keys() if raw[name] != shared[name])
    require(not changed, f"Shared frontend differs from the clean Astro build: {changed}")
    expected = {**raw, **shared}
    expected.pop("index.html")
    served = {name: sha for name, sha in native.items() if name not in {"index.html", native_bundle}}
    require("index.html" in native, "Native site lacks the baked index")
    catalogues = {name for name in expected.keys() | served.keys() if name.startswith("gene-catalogue/")}
    if catalogues:
        with tempfile.TemporaryDirectory(prefix="wimp-gene-catalogue-") as directory:
            catalogue = build_catalogue(release, Path(directory))
            name = f"gene-catalogue/{catalogue.name}"
            require(catalogues == {name}, "Unexpected release in static gene catalogue")
            value = digest(catalogue)
            require(name not in expected or expected[name] == value, "Gene catalogue differs from candidate science")
            expected[name] = value
    changed = sorted(name for name in expected.keys() | served.keys() if expected.get(name) != served.get(name))
    require(not changed, f"Native frontend differs from final qualified site: {changed}")
    return native_bundle, php_bundle


def compare_baked_sites(native_site, serving_archive, native_bundle, php_bundle, release_id):
    native = baked_evidence((native_site / "index.html").read_bytes(), (native_site / native_bundle).read_bytes(),
                            native_bundle, release_id)
    with tarfile.open(serving_archive) as archive:
        with archive.extractfile("public/index.html") as index, archive.extractfile("public/" + php_bundle) as bundle:
            php = baked_evidence(index.read(), bundle.read(), php_bundle, release_id)
    require(native[0] == php[0], "The two baked landing pages advertise different metadata or identifiers")
    require(native[1] == php[1], "The two baked landing queries contain different values")
    return {"native_bundle": native_bundle, "php_bundle": php_bundle, "release_id": release_id,
            "same_metadata_and_query": True}


def compare(args):
    native = verify_native_receipt(args.native_release, args.wheel, args.native_receipt)
    prepared = verified_receipt(args, require_discovery_matrix=True)
    keys = ("commit", "release_id", "science_manifest_sha256")
    require(all(native[key] == prepared[key] for key in keys), "Native and prepared receipts cover different candidates")
    web = json.loads((args.output / "web-resolution/receipt.json").read_text(encoding="utf-8"))
    native_bundle, php_bundle = verify_shared_frontend(
        web["dist_sha256"], native["frontend_sha256"], native["served_frontend_sha256"],
        prepared["public_sha256"], args.native_release,
    )
    landing = compare_baked_sites(args.native_receipt / "served-site", args.serving_archive,
                                 native_bundle, php_bundle, native["release_id"])
    proof = json.loads(args.restore_receipt.read_text(encoding="utf-8"))
    args.schema, args.release_id = proof["schema"], proof["release_id"]
    with tempfile.TemporaryDirectory(prefix="wimp-compare-candidate-") as directory:
        work = Path(directory)
        restored = {}
        with restored_candidate(args, work / "restore", restored) as (science, _, _, php_origin, _):
            require(restored["science_manifest_sha256"] == native["science_manifest_sha256"], "Restored science changed")
            python, wimp = _install_wheel(args.wheel.resolve(), work / "venv")
            env = candidate_environment()
            with serving_wheel(wimp, args.native_release.resolve(), env, work) as (native_origin, ready):
                require(native_origin != php_origin and ready == {"ok": True, "release_id": args.release_id},
                        "Expected separate native and PHP servers for the same candidate")
                results = compare_backends(
                    science, BackendHttpClient(native_origin), BackendHttpClient(php_origin),
                    contributor_id=args.contributor_id, friso_feature=args.friso_feature,
                    one_sided_gene=args.one_sided_gene, one_sided_dataset=args.one_sided_dataset,
                    nix_gene=args.nix_gene, nix_dataset=args.nix_dataset,
                )
            resolved = installed_dependencies(python)
            require(versions(resolved) == versions(native["dependencies"]),
                    "Second wheel environment differs from the qualified native environment")
    require_rescaling_coverage(results)
    require(commit_id() == native["commit"], "Checkout changed during comparison")
    return {
        **results, "baked_landing": landing, "commit": native["commit"], "wheel_sha256": digest(args.wheel),
        "native_receipt_sha256": digest(args.native_receipt / "receipt.json"),
        "prepared_receipt_sha256": digest(args.output / "receipt.json"),
        "restore_receipt_sha256": digest(args.restore_receipt),
        "dependencies": resolved,
        "php_version": restored["php_version"], "database_version": restored["database_version"],
    }


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    # --output is the existing prepared browser qualification directory, as in its verify command.
    arguments(parser)
    parser.add_argument("--php", default=os.environ.get("PHP_BIN", "php"))
    parser.add_argument("--mariadb-basedir", type=Path, default=Path(os.environ.get("WIMP_MARIADB_BASEDIR", "/usr")))
    parser.add_argument("--native-release", type=Path, required=True)
    parser.add_argument("--native-receipt", type=Path, required=True, help="Native qualification directory")
    parser.add_argument("--wheel", type=Path, required=True)
    parser.add_argument("--comparison-report", type=Path, required=True, help="New JSON evidence file")
    parser.add_argument("--contributor-id", default="PEPC1")
    parser.add_argument("--friso-feature", default="8")
    parser.add_argument("--one-sided-gene", required=True)
    parser.add_argument("--one-sided-dataset", required=True)
    parser.add_argument("--nix-gene", required=True)
    parser.add_argument("--nix-dataset", default="nix2026_ribaq_ml")
    args = parser.parse_args()
    result = compare(args)
    args.comparison_report.parent.mkdir(parents=True, exist_ok=True)
    with args.comparison_report.open("x", encoding="utf-8") as handle:
        json.dump(result, handle, indent=2, sort_keys=True)
        handle.write("\n")
    print(f"Verified {result['release_id']} at {result['commit']}")


if __name__ == "__main__":
    main()
