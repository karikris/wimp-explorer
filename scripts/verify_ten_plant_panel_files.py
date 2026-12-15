"""Verify the manuscript deposit, and optionally the release host's original inputs."""
import argparse
import hashlib
import json
from pathlib import Path

EVIDENCE = Path(__file__).resolve().parents[1] / "docs/evidence/ten-plant-manuscript"
ORIGINAL_SCRIPTS = ("capture-panels.py", "compare-science.py", "prepare-php.py",
                    "qualify-php.py", "render-panels.cjs")
SUMMARIES = ("delivery-inputs.json", "donor-verification.json", "native-ortholog-input.json",
             "panel-values.json", "proteomes.json", "qualification-receipts.json", "reported-failures.json")
PANELS = ("petc.svg", "john-abundances.svg", "majeran-ndhh.svg", "og0017354.png")
BEZ = "Datasets/Bezrytczyk et al 2021/Bezrutczyk_2021_re-analysis.xlsx"
DEPOSITED_BEZ = "docs/bezrutczyk-reanalysis/Bezrutczyk_2021_re-analysis.xlsx"


def check_file(path, expected):
    if not path.is_file():
        raise ValueError(f"Missing file: {path}")
    with path.open("rb") as stream:
        observed = hashlib.file_digest(stream, "sha256").hexdigest()
    if observed != expected["sha256"] or (
        "bytes" in expected and path.stat().st_size != expected["bytes"]
    ):
        raise ValueError(f"Unexpected file: {path} (observed SHA-256 {observed})")


def check_panel_report(path, expected):
    # Restore just the two historical link targets in memory before checking the archived digest.
    archived = path.read_bytes()
    for current, original in (
        ("orthofinder/proteome-checksums.tsv", "james/proteome-checksums.tsv"),
        ("MATERIALSMETHODS.md", "MaterialsMethods.md"),
    ):
        link = f"](../../../{current})".encode()
        if archived.count(link) != 1 or not (path.parents[3] / current).is_file():
            raise ValueError(f"Missing report link or target: {current}")
        archived = archived.replace(link, f"](../../../{original})".encode(), 1)
    if len(archived) != expected["bytes"] or hashlib.sha256(archived).hexdigest() != expected["sha256"]:
        raise ValueError(f"Unexpected panel report: {path}")


def verify(original_scripts=None, input_roots=(), bez=None):
    inventory = json.loads((EVIDENCE / "run.json").read_text())["evidence_files"]
    check_panel_report(EVIDENCE / "PANEL-REPRODUCTION.md", inventory["PANEL-REPRODUCTION.md"])
    files = {f"summaries/{name}": EVIDENCE / name for name in SUMMARIES}
    files.update({f"rendered-panels/{name}": EVIDENCE / "panels" / name for name in PANELS})
    for name in ("paired-science.json", "phase5-retained-archive.json"):
        files[f"qualification/{name}"] = EVIDENCE / name
    for name in inventory:
        if name.startswith("resolved-environments/records/"):
            files[name] = EVIDENCE / "environment" / name.removeprefix("resolved-environments/records/")
    if original_scripts:
        files.update({f"qualification/{name}": original_scripts / name for name in ORIGINAL_SCRIPTS})
    for name, path in files.items():
        check_file(path, inventory[name])
    print(f"Verified {len(files) + 1} files against the archived run inventory.")

    inputs = {row["filename"]: row["expected_sha256"] for row in
              json.loads((EVIDENCE / "panel-values.json").read_text())["inputs"]}
    check_file(bez or EVIDENCE.parents[2] / DEPOSITED_BEZ, {"sha256": inputs[BEZ]})
    print(f"Verified Bezrutczyk reanalysis {inputs[BEZ]}")
    if input_roots:
        for name, digest in inputs.items():
            candidates = [root / name for root in input_roots if (root / name).is_file()]
            if not candidates:
                raise ValueError(f"Missing scientific input: {name}")
            for path in candidates:
                check_file(path, {"sha256": digest})
        print(f"Verified {len(inputs)} scientific inputs.")


if __name__ == "__main__":
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--original-scripts", type=Path, help="Archive's qualification directory")
    parser.add_argument("--input-root", action="append", type=Path, default=[],
                        help="Root containing recorded relative input paths (repeatable)")
    parser.add_argument("--bez-workbook", type=Path, help="Verify the exact WIMP reanalysis for deposit")
    args = parser.parse_args()
    try:
        verify(args.original_scripts, args.input_root, args.bez_workbook)
    except (OSError, KeyError, ValueError) as error:
        parser.exit(1, f"{error}\n")
