"""Curate expression on top of the frozen ten-plant archive, without changing inference."""

import argparse
from collections import Counter
import json
import os
from pathlib import Path
from tempfile import TemporaryDirectory

import pyarrow.parquet as pq

from wimp.adapters import CALACE_CORRECTIONS, DATASETS, TAUSTA_NOTE, adapt, john_rows, tausta_tip
from wimp.bezrutczyk import WORKBOOK, _write, verify_workbook
from wimp.build import sha, validate
from wimp.expression_contract import ARCHIVED_DATASETS, CHOTE_SOURCE, DECEMBER_2_DEFAULT_DATASETS, PUBLIC_DATASETS
from wimp.policies import load_policy
from wimp.validation_sources import FILES

ROOT = Path(__file__).resolve().parents[1]

# The archived December 2 dataset record predates the revised footnote served by the annotation release.
DECEMBER_2_CALACE_NOTE = (
    "A data output error in the Perseus results provided by Calace et al. (2021) (Calace et al 2021.xlsx) "
    "resulted in five q-values (2, 8, 76, 105 and 952) falling outside the valid range of 0–1. "
    "These values were corrected by dividing them by 1,000, while the corresponding p-values and effect sizes remained unchanged."
)


def read(path):
    return pq.ParquetFile(path).read().to_pylist()


def part(root, dataset):
    return root / "observations" / f"dataset={dataset}" / "part.parquet"


def curate(root, source, manifest, *, policy="december-2026-12-02"):
    resolved_policy = policy if isinstance(policy, dict) else load_policy(policy)
    specs = {d["dataset_id"]: d for d in DATASETS}
    calace = part(root, "calace")
    rows = read(calace)
    changed = Counter()
    for row in rows:
        raw = json.loads(row["source_json"])
        q = adapt(specs["calace"], raw, row["source_row"], policy=resolved_policy)["q"]
        if q != row["q"]:
            key = (row["feature_id"].upper(), raw["acc"])
            if CALACE_CORRECTIONS.get(key) != row["q"] or q != row["q"] / 1000:
                raise ValueError(f"Unexpected Calace change at {key}")
            changed[key] += 1
            row["q"] = q
    if changed != Counter(CALACE_CORRECTIONS.keys()):
        raise ValueError("Expected the five known Calace corrections exactly once")
    _write(calace, rows, pq.read_schema(calace))

    john = part(root, "john")
    rows = read(john)
    kept = john_rows(rows, lambda row: row["feature_id"])
    if [r["observation_id"] for r in rows if not r["feature_id"].strip()] != ["john:35216"]:
        raise ValueError("Unexpected John source row")
    _write(john, kept, pq.read_schema(john))

    workbook = source / "Denton 2017.xls"
    tip = list(tausta_tip(workbook, specs["tausta_p9cm"], policy=resolved_policy))
    section = read(part(root, "tausta_p4cm"))
    if {r["source_row"]: r["feature_id"] for r in tip} != {r["source_row"]: r["feature_id"] for r in section}:
        raise ValueError("Tausta gene order differs between sections")
    _write(part(root, "tausta_p9cm"), tip, pq.read_schema(calace))
    links = root / "links.parquet"
    records = read(links)
    if any(r["observation_id"] == "john:35216" for r in records):
        raise ValueError("Blank John row acquired a gene link")
    records.extend([dict(r, observation_id=r["observation_id"].replace("tausta_p4cm:", "tausta_p9cm:", 1))
                    for r in records if r["observation_id"].startswith("tausta_p4cm:")])
    _write(links, records, pq.read_schema(links))
    aliases = root / "aliases.parquet"
    records = read(aliases)
    records.extend([dict(r, alias=r["alias"].replace("tausta_p4cm:", "tausta_p9cm:", 1))
                    for r in records if r["alias"].startswith("tausta_p4cm:")])
    _write(aliases, records, pq.read_schema(aliases))

    # Preserve the verified S1 file hash, sheet and row under its publication title.
    te = root / "translation_effects.parquet"
    records = read(te)
    for row in records:
        row["source_file"] = CHOTE_SOURCE
    _write(te, records, pq.read_schema(te))

    datasets = root / "datasets.parquet"
    records = read(datasets)
    records.append(dict(specs["tausta_p9cm"], abundance_unit="TPM", source_file=workbook.name,
                        source_sheet="Tausta_2014", source_sha256=sha(workbook)))
    if {r["dataset_id"] for r in records} != PUBLIC_DATASETS | ARCHIVED_DATASETS:
        raise ValueError("Unexpected dataset inventory")
    refs = json.loads((ROOT / "curation/publication_references.json").read_text())
    dois = json.loads((ROOT / "curation/publication_dois.json").read_text())
    for d in records:
        key = d["dataset_id"]
        d["default_selected"] = key in DECEMBER_2_DEFAULT_DATASETS
        if key not in PUBLIC_DATASETS:
            continue
        if key in dois:
            d.update(reference=refs[key], citation_doi=dois[key], citation_url="https://doi.org/" + dois[key])
        if key.startswith("chote_"):
            d.update(label=specs[key]["label"], experiment_family=specs[key]["experiment_family"])
        if key.startswith("nix2026_ribaq_"):
            ppfd = 300 if key.endswith("_ml") else 600
            d.update(label=f"Nix et al. 2026 · {ppfd} µmol m⁻² s⁻¹", exclusive_group=None,
                     source_workbook="Supplementary_Tables_S1-S17.xlsx", workbook_sha256=d["source_sha256"])
        else:
            filename, sheets = FILES[key]
            digest = sha(source / filename)
            manifest["source_inputs"][filename] = digest
            d.update(source_workbook=CHOTE_SOURCE if key.startswith("chote_") else filename,
                     source_sheet=sheets, workbook_sha256=digest)
        if key == "calace":
            d["note"] = DECEMBER_2_CALACE_NOTE
        if key == "tausta_p9cm":
            d["note"] = TAUSTA_NOTE
    fields = dict.fromkeys(k for d in records for k in d)
    _write(datasets, [{k: d.get(k) for k in fields} for d in records])

    counts = {pq.ParquetFile(path).read(columns=["dataset_id"])[0][0].as_py(): pq.read_metadata(path).num_rows
              for path in (root / "observations").glob("*/*.parquet")}
    manifest.update(
        retired_datasets=sorted(ARCHIVED_DATASETS), public_datasets=sorted(PUBLIC_DATASETS),
        default_datasets=sorted(DECEMBER_2_DEFAULT_DATASETS), dataset_count=len(PUBLIC_DATASETS),
        archive_dataset_count=len(counts), archive_observation_count=sum(counts.values()),
        observation_count=sum(counts[k] for k in PUBLIC_DATASETS), effect_orientation="log2(BS/M)",
    )
    if resolved_policy.get("stamp_manifest", False):
        manifest["tausta_section14_unresolved"] = resolved_policy["tausta_section14_unresolved"]
        manifest["science_policy_id"] = resolved_policy["policy_id"]
        manifest["science_policy_sha256"] = resolved_policy["policy_sha256"]


def build(base, source, output, *, policy="december-2026-12-02"):
    resolved_policy = policy if isinstance(policy, dict) else load_policy(policy)
    verify_workbook(source / WORKBOOK)
    frozen = json.loads((ROOT / "config/ten_plant_reference.json").read_text())
    parent_hash = sha(base / "manifest.json")
    if parent_hash != frozen["science_manifest_sha256"]:
        raise ValueError("Expected the pinned ten-plant parent")
    if output.exists():
        raise ValueError(f"Release already exists: {output}")
    validate(base)
    manifest = json.loads((base / "manifest.json").read_text())
    parent = manifest["release_id"]
    output.parent.mkdir(parents=True, exist_ok=True)
    with TemporaryDirectory(dir=output.parent) as temp:
        root = Path(temp) / output.name
        # Link only the validated inventory. Installation packages from the previous build are excluded.
        for name in manifest["files"]:
            path = root / name
            path.parent.mkdir(parents=True, exist_ok=True)
            os.link(base / name, path)
        curate(root, source, manifest, policy=resolved_policy)
        manifest.update(release_id=output.name, parent_release=parent, parent_manifest_sha256=parent_hash,
                        homology_assets_release=output.name)
        files = {p.relative_to(root).as_posix(): sha(p) for p in sorted(root.rglob("*"))
                 if p.is_file() and p.name != "release_inventory.parquet"}
        inventory = root / "release_inventory.parquet"
        _write(inventory, [dict(path=path, sha256=digest) for path, digest in files.items()])
        files[inventory.name] = sha(inventory)
        manifest["files"] = files
        (root / "manifest.json").write_text(json.dumps(manifest, indent=2, ensure_ascii=False) + "\n")
        validate(root)
        root.rename(output)
    print(f"{output.name}: {manifest['dataset_count']} datasets, {manifest['observation_count']} public observations")


if __name__ == "__main__":
    parser = argparse.ArgumentParser(description=__doc__)
    for arg in ("base", "source", "output"):
        parser.add_argument(arg, type=Path)
    parser.add_argument("--policy", default="december-2026-12-02", help="Explicit scientific policy ID")
    args = parser.parse_args()
    build(args.base, args.source, args.output, policy=args.policy)
