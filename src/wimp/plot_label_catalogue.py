"""Read the release-bound display catalogue used by the PHP and Python adapters."""

import hashlib
import json
import re
from pathlib import Path


class PlotLabelCatalogue:
    def __init__(self, path: Path, release_id: str):
        with path.open("rb") as source:
            header = json.loads(source.readline(16384))
            data = source.read()
        offsets = header.get("offsets", [])
        if (header.get("release_id") != release_id or type(header.get("format")) is not int or header["format"] not in (1, 2)
                or not re.fullmatch(r"[0-9a-f]{64}", header.get("revision", ""))
                or len(offsets) != 257 or any(type(i) is not int for i in offsets)
                or offsets != sorted(offsets) or offsets[0] != 0 or offsets[-1] != len(data)):
            raise ValueError("Invalid plot-label release or index")
        self.revision = header["revision"]
        self._data = data
        self._offsets = offsets
        self._buckets = {}

    def attach(self, genes):
        for gene in genes:
            gene_id = gene["gene_id"]
            bucket = hashlib.sha256(gene_id.encode()).digest()[0]
            if bucket not in self._buckets:
                start, end = self._offsets[bucket:bucket + 2]
                self._buckets[bucket] = json.loads(self._data[start:end])
            entry = self._buckets[bucket][gene_id]
            if isinstance(entry, list):
                if len(entry) != 2 or not isinstance(entry[1], str) or not entry[1]:
                    raise ValueError("Invalid RefGen v5 symbol entry")
                entry, gene["refgen_v5_symbol"] = entry
            if entry is not None and not isinstance(entry, str):
                raise ValueError("Invalid plot code")
            gene["plot_code"] = entry
            if gene.get("relationship_by_seed") is not None:
                gene["direct_orthologue_of"] = sorted({r["source_gene"] for r in gene["relationship_by_seed"]
                                                      if r["relationship_type"] == "ortholog"})
