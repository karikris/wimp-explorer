"""Verify and index a completed ten-plant OrthoFinder run."""

import argparse
import hashlib
import json
from pathlib import Path
import re


def sha(path):
    with path.open("rb") as handle:
        return hashlib.file_digest(handle, "sha256").hexdigest()


PLANTS = {
    "Ag": "Andropogon gerardii",
    "Ca": "Cenchrus americanus",
    "Cp": "Cenchrus purpureus",
    "Pn": "Paspalum notatum",
    "Sb": "Sorghum bicolor",
    "Si": "Setaria italica",
    "Ssp": "Saccharum spontaneum",
    "Sv": "Setaria viridis",
    "Tt": "Themeda triandra",
    "Zm": "Zea mays",
}


def index_run(run, output, indexer_commit):
    frozen = json.loads((Path(__file__).resolve().parents[1] / "config/ten_plant_reference.json").read_text())
    if run.name != frozen["run_id"]:
        raise ValueError("Unexpected inference run")
    if not re.fullmatch("[a-f0-9]{16}", run.name):
        raise ValueError("Expected an immutable run ID")
    result = run / "input/OrthoFinder/Results_cohort"
    log = result / "Log.txt"
    if "OrthoFinder run completed" not in log.read_text():
        raise ValueError("OrthoFinder has not completed")
    inputs = frozen["inputs"]
    files = sorted((run / "input").glob("*.fa"))
    if {p.stem for p in files} != set(PLANTS) or {row["species"] for row in inputs} != set(PLANTS) or len(inputs) != 10:
        raise ValueError("Unexpected input species")
    for row in inputs:
        path = run / "input" / f"{row['species']}.fa"
        if sha(path) != row["sha256"]:
            raise ValueError(f"An input FASTA changed after verification: {path.name}")

    from wimp.orthofinder_index import build_index

    output.mkdir(parents=True, exist_ok=False)
    index = output / "evolution.sqlite"
    stats = build_index(result, run / "input", index)
    if stats["genes"] != sum(row["genes"] for row in inputs):
        raise ValueError("Unexpected native input total")
    command = (run / "command.txt").read_text().strip()

    def save(name, data):
        (output / f"{name}.json").write_text(json.dumps(data, indent=2) + "\n")

    save("cohort", inputs)
    save("plan", {"plants": [dict(species=sp, name=name) for sp, name in PLANTS.items()]})
    save("native", dict(run_id=run.name, result=str(result)))
    save(
        "release",
        dict(
            schema_version=1,
            run_id=run.name,
            indexer_commit=indexer_commit,
            **stats,
            input_manifest_sha256=sha(Path(__file__).resolve().parents[1] / "config/ten_plant_reference.json"),
            native_log_sha256=sha(log),
            orthofinder_version="3.2",
            command=command,
            executables=(run / "tool-sha256.txt").read_text().splitlines(),
            orthofinder_species_tree_sha256=sha(result / "Species_Tree/SpeciesTree_rooted.txt"),
        ),
    )
    print(json.dumps(dict(run_id=run.name, **stats)), flush=True)


if __name__ == "__main__":
    parser = argparse.ArgumentParser(description=__doc__)
    for argument in ("run", "output"):
        parser.add_argument(f"--{argument}", type=Path, required=True)
    parser.add_argument("--indexer-commit", required=True)
    args = parser.parse_args()
    index_run(args.run.resolve(), args.output.resolve(), args.indexer_commit)
