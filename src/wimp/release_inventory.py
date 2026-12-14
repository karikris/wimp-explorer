"""Inventory final scientific bytes, following directory links in annotation children."""

import hashlib
import os
from pathlib import Path

import pyarrow as pa
import pyarrow.parquet as pq


def digest(path):
    with path.open("rb") as handle:
        return hashlib.file_digest(handle, "sha256").hexdigest()


def finalize(root):
    rows = []
    for base, _, names in os.walk(root, followlinks=True):
        for name in names:
            path = Path(base, name)
            rel = path.relative_to(root).as_posix()
            if rel not in {"release_inventory.parquet", "manifest.json"}:
                rows.append(dict(path=rel, size=path.stat().st_size, sha256=digest(path)))
    rows.sort(key=lambda row: row["path"])
    inventory = root / "release_inventory.parquet"
    pq.write_table(pa.Table.from_pylist(rows), inventory, compression="zstd")
    return {**{r["path"]: r["sha256"] for r in rows}, inventory.name: digest(inventory)}
