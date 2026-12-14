"""Export canonical full-protein display records and MAFFT job receipts for DuckDB."""

import argparse
import gzip
import json
from pathlib import Path

import pyarrow as pa
import pyarrow.parquet as pq


def export(assets, jobs, validation, output):
    gate = json.loads(validation.read_text())
    if not (gate["passed"]):
        raise ValueError("Validation failed: gate['passed']")
    output.mkdir(parents=True, exist_ok=False)
    schema = pa.schema(
        [
            ("run_id", pa.string()),
            ("group_id", pa.string()),
            ("species", pa.string()),
            ("gene_id", pa.string()),
            ("sequence_sha256", pa.string()),
            ("sequence", pa.string()),
            ("aligned", pa.string()),
            ("alignment_source", pa.string()),
        ]
    )
    count = 0
    batch = []
    families = []
    family_schema = pa.schema(
        [
            ("run_id", pa.string()),
            ("group_id", pa.string()),
            ("meta_json", pa.string()),
            ("ortholog_assertions_json", pa.string()),
            ("duplications_json", pa.string()),
        ]
    )
    with (
        pq.ParquetWriter(output / "protein_alignments.parquet", schema, compression="zstd") as writer,
        pq.ParquetWriter(output / "family_evidence.parquet", family_schema, compression="zstd") as evidence,
    ):
        for directory in sorted((assets / "families").glob("*/*")):
            meta = json.load(gzip.open(directory / "meta.json.gz", "rt"))
            families.append(
                dict(
                    run_id=meta["run_id"],
                    group_id=meta["group_id"],
                    meta_json=json.dumps(meta, separators=(",", ":")),
                    ortholog_assertions_json=gzip.open(directory / "pairs.jsonl.gz", "rt").read(),
                    duplications_json=gzip.open(directory / "duplications.jsonl.gz", "rt").read(),
                )
            )
            if len(families) >= 100:
                evidence.write_table(pa.Table.from_pylist(families, schema=family_schema))
                families = []
            for line in gzip.open(directory / "genes.jsonl.gz", "rt"):
                r = json.loads(line)
                batch.append(
                    dict(
                        run_id=meta["run_id"],
                        group_id=meta["group_id"],
                        species=r["species"],
                        gene_id=r["gene"],
                        sequence_sha256=r["sequence_sha256"],
                        sequence=r["sequence"],
                        aligned=r["aligned"],
                        alignment_source=meta["alignment_source"],
                    )
                )
                count += 1
                if len(batch) >= 1000:
                    writer.write_table(pa.Table.from_pylist(batch, schema=schema))
                    batch = []
        if batch:
            writer.write_table(pa.Table.from_pylist(batch, schema=schema))
        if families:
            evidence.write_table(pa.Table.from_pylist(families, schema=family_schema))
    if not (count == gate["genes"]):
        raise ValueError("Validation failed: count == gate['genes']")
    records = []
    for path in sorted(jobs.glob("OG*/receipt.json")):
        r = json.loads(path.read_text())
        records.append(
            dict(
                run_id=gate["run_id"],
                group_id=r["group"],
                state=r["state"],
                sequence_set_sha256=r["sequence_set_sha256"],
                receipt_json=json.dumps(r, separators=(",", ":")),
            )
        )
    if not (len(records) == 11816 and all(r["state"] == "complete" for r in records)):
        raise ValueError("Validation failed: len(records) == 11816 and all((r['state'] == 'complete' for r in records))")
    pq.write_table(pa.Table.from_pylist(records), output / "alignment_jobs.parquet", compression="zstd")
    (output / "receipt.json").write_text(
        json.dumps(dict(run_id=gate["run_id"], genes=count, jobs=len(records), passed=True), indent=2) + "\n"
    )
    print(count, len(records))


if __name__ == "__main__":
    p = argparse.ArgumentParser(description=__doc__)
    for name in ["assets", "jobs", "validation", "output"]:
        p.add_argument("--" + name, type=Path, required=True)
    a = p.parse_args()
    export(a.assets.resolve(), a.jobs.resolve(), a.validation.resolve(), a.output.resolve())
