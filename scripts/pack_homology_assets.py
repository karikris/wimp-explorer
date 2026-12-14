"""Freeze integrity-checked family gzip frames into bounded, seekable private packs."""

import argparse
import hashlib
import json
from collections import defaultdict
from pathlib import Path


def pack(assets, validation, output):
    gate = json.loads(validation.read_text())
    cohort = json.loads((assets / "cohort.json").read_text())
    if not (gate["passed"] and gate["run_id"] == cohort["run_id"] and gate["index_sha256"] == cohort["index_sha256"]):
        raise ValueError("Validation failed: gate['passed'] and gate['run_id'] == cohort['run_id'] and (gate['index_sha256'] == cohort['index_sha256'])")
    output.mkdir(parents=True, exist_ok=False)
    packs = output / "packs"
    packs.mkdir()
    groups = defaultdict(list)
    for directory in (assets / "families").glob("*/*"):
        groups[directory.name[-2:]].append(directory)
    if not (sum(map(len, groups.values())) == gate["families"]):
        raise ValueError("Validation failed: sum(map(len, groups.values())) == gate['families']")
    for bucket, directories in sorted(groups.items()):
        index = {}
        with (packs / (bucket + ".bin")).open("wb") as target:
            for directory in sorted(directories):
                family = {}
                for name in ["meta", "genes", "pairs", "duplications"]:
                    source = directory / (name + (".json.gz" if name == "meta" else ".jsonl.gz"))
                    data = source.read_bytes()
                    if not (0 < len(data) <= 64 * 1024 * 1024):
                        raise ValueError('Validation failed: 0 < len(data) <= 64 * 1024 * 1024')
                    family[name] = dict(offset=target.tell(), bytes=len(data), sha256=hashlib.sha256(data).hexdigest())
                    target.write(data)
                index[directory.name] = family
        (packs / (bucket + ".json")).write_text(json.dumps(index, separators=(",", ":")))
    cohort["pack_format"] = 1
    (output / "cohort.json").write_text(json.dumps(cohort, separators=(",", ":")))
    files = {
        str(p.relative_to(output)): hashlib.sha256(p.read_bytes()).hexdigest() for p in output.rglob("*") if p.is_file()
    }
    receipt = dict(
        run_id=cohort["run_id"],
        index_sha256=cohort["index_sha256"],
        families=gate["families"],
        genes=gate["genes"],
        validation_sha256=hashlib.sha256(validation.read_bytes()).hexdigest(),
        files=files,
        bytes=sum(p.stat().st_size for p in output.rglob("*") if p.is_file()),
        passed=True,
    )
    (output / "BUILD.json").write_text(json.dumps(receipt, indent=2) + "\n")
    print(receipt["families"], receipt["genes"], receipt["bytes"])
    return receipt


if __name__ == "__main__":
    p = argparse.ArgumentParser(description=__doc__)
    for name in ["assets", "validation", "output"]:
        p.add_argument("--" + name, type=Path, required=True)
    a = p.parse_args()
    pack(a.assets.resolve(), a.validation.resolve(), a.output.resolve())
