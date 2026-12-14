"""Replay the cleanup candidate's recorded scientific API comparison independently of its baked landing page."""

import argparse
import json
from pathlib import Path

from compare_backends import BackendHttpClient, compare_backends, require_rescaling_coverage
from replay_ten_plant_panels import EVIDENCE, release_manifest, require_record
from wimp.build import validate

DOMAINS = (
    "contributor_ids", "reversed_friso_locus_order", "one_sided_abundance", "nix_exclusions",
    "five_documented_wimp_q_value_rescalings", "csv_selection_replay", "csv_explicit_selection_replay",
)


def replay(release, native, php):
    reference = json.loads((EVIDENCE / "paired-science.json").read_bytes())
    release_manifest(release, reference)
    if native.base_url == php.base_url:
        raise ValueError("Supply distinct origins for the installed wheel and restored PHP")
    validate(release)
    result = compare_backends(
        release, native, php, contributor_id=reference["contributor_ids"]["identifier"],
        friso_feature=reference["reversed_friso_locus_order"]["feature_id"],
        one_sided_observation=reference["one_sided_abundance"]["observation_id"],
        nix_gene=reference["nix_exclusions"]["gene_id"], nix_dataset=reference["nix_exclusions"]["dataset_id"],
    )
    require_rescaling_coverage(result)
    for key in ("passed", "release_id", "science_manifest_sha256", *DOMAINS):
        require_record(result[key], reference[key], key)
    return {**result, "scope": "scientific-api-replay", "landing_comparison": "not_executed",
            "native_origin": native.base_url, "php_origin": php.base_url}


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--release", type=Path, required=True, help="Authenticated scientific release directory")
    parser.add_argument("--native-origin", required=True, help="Running isolated installed wheel")
    parser.add_argument("--php-origin", required=True, help="Running isolated prepared PHP/MariaDB server")
    parser.add_argument("--output", type=Path, required=True, help="New evidence file")
    args = parser.parse_args()
    report = replay(args.release, BackendHttpClient(args.native_origin), BackendHttpClient(args.php_origin))
    args.output.parent.mkdir(parents=True, exist_ok=True)
    with args.output.open("x", encoding="utf-8") as out:
        json.dump(report, out, indent=2, allow_nan=False)
        out.write("\n")
    print(f"Verified source-backed scientific API results in {args.output}")


if __name__ == "__main__":
    main()
