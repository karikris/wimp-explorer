"""Independently admit an annotation child, including scientific files under directory links."""

import argparse
import hashlib
import json
from pathlib import Path

import duckdb


def verify(root):
    files = json.loads((root / "manifest.json").read_text())["files"]
    inventory = "release_inventory.parquet"
    paths = list(root.iterdir())
    actual = {}
    while paths:
        path = paths.pop()
        if path.is_dir():
            paths.extend(path.iterdir())
        elif path != root / "manifest.json":
            with path.open("rb") as handle:
                actual[path.relative_to(root).as_posix()] = (
                    hashlib.file_digest(handle, "sha256").hexdigest(),
                    path.stat().st_size,
                )
    if {p: h for p, (h, _) in actual.items()} != files:
        raise ValueError("manifest digest or path mismatch")
    del actual[inventory]
    with duckdb.connect() as db:
        records = db.execute("SELECT path,sha256,size FROM read_parquet(?)", [str(root / inventory)]).fetchall()
    if len(records) != len(actual) or {p: (h, size) for p, h, size in records} != actual:
        raise ValueError("inventory digest, size or path mismatch")
    return len(actual)


if __name__ == "__main__":
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("root", type=Path)
    print(verify(parser.parse_args().root), "scientific files verified")
