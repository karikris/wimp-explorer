"""Read the immutable OrthoFinder family frames used by the shared host."""

import gzip
import hashlib
import json
import os
import re
from collections import Counter, defaultdict
from pathlib import Path

from fastapi import HTTPException

from .service import EvidenceUnavailable
from .visualisations import EVIDENCE_METADATA


class FamilyFrames:
    def __init__(self, store):
        self.store = store
        self.root = Path(os.environ.get("WIMP_HOMOLOGY_ROOT", store.path / "homology"))
        contract = store.manifest.get("relationship_contract", {})
        if not contract:
            raise HTTPException(404, "Homology assets unavailable for this release")
        if not (self.root / "cohort.json").is_file():
            raise HTTPException(503, "Homolog assets are not installed for this release")
        expected = store.manifest.get("homology_build_sha256")
        self.files = {}
        if expected:
            build_path = self.root / "BUILD.json"
            if not build_path.is_file():
                raise HTTPException(503, "Homolog assets are not installed for this release")
            raw = build_path.read_bytes()
            if hashlib.sha256(raw).hexdigest() != expected:
                raise HTTPException(409, "Homology pack manifest differs from release")
            self.files = json.loads(raw)["files"]
        self.cohort = json.loads(self.verified("cohort.json"))
        self.plants = [row["species"] for row in self.cohort["plants"]]
        if (self.cohort["run_id"] != contract.get("run_id") or
            self.cohort["index_sha256"] != contract.get("source_index_sha256") or
            sorted(self.plants) != sorted(contract["inference_species"])):
            raise HTTPException(409, "Homolog assets do not match the relationship release")

    def verified(self, name):
        path = self.root / name
        if not path.is_file():
            raise HTTPException(404, "Family assets unavailable")
        raw = path.read_bytes()
        if self.files and hashlib.sha256(raw).hexdigest() != self.files.get(name):
            raise HTTPException(409, "Homology index differs from release")
        return raw

    def _open_family(self, group):
        base = self.root / "packs" / group[-2:]
        frames = json.loads(self.verified(f"packs/{group[-2:]}.json")).get(group)
        if frames is None:
            raise HTTPException(404, "Family unavailable")
        bin_path = base.with_suffix(".bin")
        if not bin_path.is_file():
            raise HTTPException(404, "Family assets unavailable")
        return Family(self, group, bin_path, frames)

    def _gene_group(self, gene):
        rows = self.store.query("SELECT group_id FROM evolution_members WHERE gene_id=? ORDER BY group_id", [gene])
        if not rows:
            return None
        prefix = self.cohort["run_id"] + ":"
        group = rows[0]["group_id"]
        if not isinstance(group, str) or not group.startswith(prefix):
            raise HTTPException(409, "Family membership belongs to another inference run")
        return group[len(prefix):]

    def family(self, gene, group=None):
        if group is None:
            group = self._gene_group(gene)
            if group is None:
                raise HTTPException(404, "No OrthoFinder family for this locus")
        if not re.fullmatch(r"OG[0-9]{7}", group):
            raise HTTPException(422, "Invalid family identifier")
        return self._open_family(group)

    def family_for_gene(self, gene, fallback_group=None):
        group = self._gene_group(gene) or fallback_group or ""
        if not re.fullmatch(r"OG[0-9]{7}", group):
            raise HTTPException(404, "No nuclear OrthoFinder family for this identifier")
        return self._open_family(group)


class Family:
    def __init__(self, archive, group, path, frames):
        self.archive, self.path, self.frames = archive, path, frames
        self.meta = json.loads(self.read("meta"))
        if self.meta["run_id"] != archive.cohort["run_id"] or self.meta["group_id"] != group:
            raise HTTPException(409, "Family does not match the inference release")
        self.genes = self.rows("genes")
        self.width = {len(r["aligned"]) for r in self.genes if r["aligned"] is not None}
        if len(self.width) > 1 or len(self.genes) != self.meta["genes"]:
            raise HTTPException(409, "Inconsistent alignment dimensions")

    def read(self, name):
        frame = self.frames.get(name)
        if (not isinstance(frame, dict) or not isinstance(frame.get("bytes"), int) or not isinstance(frame.get("offset"), int)
                or not 0 < frame["bytes"] <= 64 * 1024**2 or frame["offset"] < 0
                or frame["offset"] + frame["bytes"] > self.path.stat().st_size):
            raise HTTPException(409, "Invalid family asset index")
        with self.path.open("rb") as stream:
            stream.seek(frame["offset"])
            raw = stream.read(frame["bytes"])
        if len(raw) != frame["bytes"]:
            raise HTTPException(503, "Truncated family asset")
        if hashlib.sha256(raw).hexdigest() != frame["sha256"]:
            raise HTTPException(409, "Family asset integrity failed")
        return gzip.decompress(raw)

    def rows(self, name):
        return [json.loads(line) for line in self.read(name).splitlines()]

    def alignment(self, labels):
        store = self.archive.store
        rows = [dict(key=r["species"] + "_" + r["gene"], gene=r["gene"], species=r["species"], aligned=r["aligned"],
                     **({"sequence": r["sequence"]} if r["aligned"] is None else {})) for r in self.genes]
        response = dict(release_id=store.manifest["release_id"], run_id=self.meta["run_id"], group_id=self.meta["group_id"],
                        alignment_state=self.meta["alignment_state"], columns=next(iter(self.width), 0), tree=self.meta.get("tree"),
                        cohort=[{k: p[k] for k in ("species", "name")} for p in self.archive.cohort["plants"]], rows=rows)
        if labels and store.plot_labels:
            ids = [r["gene"] for r in rows if r["species"] in set(EVIDENCE_METADATA["species"])]
            genes = store.query("SELECT gene_id FROM genes WHERE gene_id IN (SELECT unnest(?))", [ids])
            try:
                store.plot_labels.attach(genes)
            except (KeyError, ValueError, TypeError) as exc:
                raise EvidenceUnavailable("Incomplete release plot-label catalogue") from exc
            response.update(plot_codes={g["gene_id"]: g["plot_code"] for g in genes},
                            refgen_v5_symbols={g["gene_id"]: g["refgen_v5_symbol"] for g in genes if "refgen_v5_symbol" in g})
        return response

    def page(self, gene, plants, offset, start, width):
        anchor = next((r for r in self.genes if r["gene"] == gene), None)
        if not anchor or set(plants) - set(self.archive.plants) or width not in {60, 100, 160}:
            raise HTTPException(422, "Invalid family selection")
        orthologs = set()
        for row in self.rows("pairs"):
            left, right = (json.loads(row[k]) for k in ("left_genes", "right_genes"))
            if gene in left:
                orthologs.update(right)
            if gene in right:
                orthologs.update(left)
        duplications = defaultdict(list)
        for row in self.rows("duplications"):
            left, right = ([s.split("_", 1)[1] for s in json.loads(row[k])] for k in ("left_genes", "right_genes"))
            for other in right if gene in left else left if gene in right else []:
                duplications[other].append({k: row[k] for k in ("node", "support", "kind")})
        selected = [r for r in self.genes if r["species"] in plants]
        patterns = {r["sequence_sha256"]: r["aligned"][start:start+width] for r in selected if r["aligned"] is not None}
        ref = anchor["aligned"]
        descriptions = {"query": "query", "ortholog": "OrthoFinder predicted ortholog", "paralog": "OrthoFinder predicted paralog",
                        "unresolved": "OrthoFinder family member; relationship unresolved"}

        def window(row, is_anchor=False):
            text = row["aligned"]
            item = {k: v for k, v in row.items() if k not in {"aligned", "sequence"}}
            item.update(alignment_window=text[start:start+width] if text is not None else None,
                        alignment_length=len(text or ""), residue_start=len(text[:start].replace("-", "")) if text is not None else (0 if is_anchor else None))
            if not is_anchor:
                locus = row["gene"]
                kind = "query" if locus == gene else "ortholog" if locus in orthologs else "paralog" if locus in duplications else "unresolved"
                item.update(relationship_type=kind, relationship=descriptions[kind], duplication_evidence=duplications.get(locus, []),
                            overview=overview(text, ref), protein_length=len(row["sequence"]),
                            raw_window=row["sequence"][start:start+width] if text is None else None)
            return item

        occupancy, conservation = [], []
        for col in range(len((ref or "")[start:start+width])):
            counts = Counter(s[col] for s in patterns.values() if s[col] != "-")
            occupancy.append(sum(counts.values()))
            conservation.append(max((v for aa, v in counts.items() if aa in AMINO_ACIDS), default=0))
        return {**self.meta, "release_id": self.archive.store.manifest["release_id"], "cohort": self.archive.cohort["plants"],
                "inference_plants": self.archive.plants, "selected_plants": plants, "filtered_genes": len(selected),
                "rows": [window(r) for r in selected[offset:offset+100]], "anchor": window(anchor, True), "offset": offset,
                "next_offset": offset+100 if offset+100 < len(selected) else None, "start": start, "width": width,
                "unique_patterns": len(patterns), "occupancy": occupancy, "conservation": conservation}


AMINO_ACIDS = "ACDEFGHIKLMNPQRSTVWYUO"


def overview(sequence, anchor):
    if not sequence or anchor is None:
        return []
    bins = min(len(sequence), 160)
    result = []
    for i in range(bins):
        start, end = i*len(sequence)//bins, (i+1)*len(sequence)//bins
        counts = dict.fromkeys(("same", "different", "gap", "unknown"), 0)
        for aa, ref in zip(sequence[start:end], anchor[start:end], strict=True):
            key = ("gap" if aa == "-" else "unknown" if aa not in AMINO_ACIDS or ref not in AMINO_ACIDS+"-"
                   else "same" if aa == ref else "different")
            counts[key] += 1
        result.append(dict(start=start, end=end, counts=counts))
    return result
