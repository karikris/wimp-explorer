"""Fetch Phytozome P14 annotation tables once per species; keep bulk data outside Git.

Usage: python fetch_phytozome_examples.py LOCAL_OUTPUT_DIR TAIR10_PEPTIDES.fa.gz MEMBERSHIP.tsv.gz
"""

import csv
import fcntl
import gzip
import hashlib
import json
import re
import shutil
import time
from collections import Counter, defaultdict
from pathlib import Path
from urllib.request import urlopen

from phytozome_compare import locus

BUNDLES = {
    "Zm": ("Zmays", "Zmays_493_RefGen_V4", 493),
    "Sb": ("Sbicolor", "Sbicolor_454_v3.1.1", 454),
    "Sv": ("Sviridis", "Sviridis_500_v2.1", 500),
}
EXAMPLES = {
    "Zm00001d031850",
    "Zm00001d038163",
    "Sobic.007G161500",
    "Sobic.006G057866",
    "SEVIR.6G259600",
    "SEVIR.2G115600",
    "SEVIR.9G004600",
    "SEVIR.5G085400",
}
TAIR_SHA = "084775e9ad341b0a133ff2d51c68f19a697f2d4a325cd8751ef548c418a3643d"
COLUMNS = [
    "species",
    "locus",
    "original_locus",
    "transcript",
    "protein",
    "Phytozome_Arabidopsis_hit",
    "Phytozome_Arabidopsis_defline",
    "TAIR10_symbol_from_reference",
    "WIMP_match",
]


def fetch(url, dest):
    if not url.startswith(("https://portal.nersc.gov/", "https://files.jgi.doe.gov/")):
        raise ValueError("Unrecognised Phytozome source")
    for attempt in range(4):
        try:
            with urlopen(url, timeout=60) as response, dest.open("wb") as f:  # noqa: S310 -- restricted HTTPS publication hosts
                shutil.copyfileobj(response, f)
            return
        except OSError:
            if attempt == 3:
                raise
            time.sleep(2**attempt)


def snapshot(path, value):
    tmp = path.with_suffix(".tmp")
    tmp.write_text(json.dumps(value, indent=2, sort_keys=True) + "\n")
    tmp.replace(path)


def symbols(path):
    if hashlib.sha256(path.read_bytes()).hexdigest() != TAIR_SHA:
        raise ValueError("TAIR10 peptide snapshot differs")
    lookup = defaultdict(set)
    with gzip.open(path, "rt") as f:
        for line in f:
            if not line.startswith(">"):
                continue
            gene = re.search(r"\bgene:(\S+)", line)
            symbol = re.search(r"\bgene_symbol:(.*?)(?= [a-z_]+:|$)", line.rstrip())
            if gene and symbol and symbol[1] and not re.fullmatch(r"AT[1-5CM]G\d+(?:\.\d+)?", symbol[1], re.I):
                lookup[gene[1]].add(symbol[1].strip())
    return lookup


def run(folder, tair, membership):
    folder.mkdir(parents=True, exist_ok=True)
    with (folder / "worker.lock").open("w") as lock:
        fcntl.flock(lock, fcntl.LOCK_EX | fcntl.LOCK_NB)
        status = {"status": "running", "species": {}, "reference_sha256": TAIR_SHA}
        state = folder / "status.json"
        snapshot(state, status)
        try:
            lookup = symbols(tair)
            with gzip.open(membership, "rt") as f:
                catalogue = {(r["species"], r["gene_id"]) for r in csv.DictReader(f, delimiter="\t")}
            examples = []
            for sp, (taxon, prefix, gid) in BUNDLES.items():
                filename = prefix + ".P14.annotation_info.txt.gz"
                url = f"https://portal.nersc.gov/cfs/plant/phytozome_bundle/{taxon}/{filename}"
                meta_url = f"https://files.jgi.doe.gov/phytozome_file_list/?genome_id={gid}"
                meta = folder / (sp + "-portal.json")
                fetch(meta_url, meta)
                data = json.loads(meta.read_text())
                if not data.get("organisms"):
                    raise ValueError(f"Empty portal catalogue for {sp}")
                entries = [r for o in data["organisms"] for r in o["files"] if r["file_name"] == filename]
                hashes = {r["md5sum"] for r in entries}
                if len(hashes) > 1:
                    raise ValueError(f"Conflicting JGI checksums: {sp}")
                raw = folder / filename
                if not raw.is_file() or (hashes and hashlib.md5(raw.read_bytes(), usedforsecurity=False).hexdigest() not in hashes):
                    tmp = folder / (filename + ".part")
                    fetch(url, tmp)
                    tmp.replace(raw)
                if hashes and hashlib.md5(raw.read_bytes(), usedforsecurity=False).hexdigest() not in hashes:
                    raise ValueError(f"Download does not match the JGI API digest for {sp}")
                source_rows = Counter()
                matched = set()
                with_hit = set()
                with_symbol = set()
                tmp = folder / (sp + ".building.tsv.gz")
                with gzip.open(raw, "rt") as f, gzip.open(tmp, "wt", newline="") as out:
                    rd = csv.DictReader(f, delimiter="\t")
                    required = {
                        "locusName",
                        "transcriptName",
                        "peptideName",
                        "Best-hit-arabi-name",
                        "Best-hit-arabi-defline",
                    }
                    if not required.issubset(rd.fieldnames or []):
                        raise ValueError(f"Unexpected annotation header: {sp}")
                    w = csv.writer(out, delimiter="\t", lineterminator="\n")
                    w.writerow(COLUMNS)
                    for r in rd:
                        if None in r or r["Best-hit-arabi-defline"] is None:
                            raise ValueError(f"Malformed row {rd.line_num}")
                        original = r["locusName"]
                        g = locus(sp, original)
                        hit = r["Best-hit-arabi-name"]
                        desc = r["Best-hit-arabi-defline"]
                        key = hit.partition(".")[0]
                        symbol = " | ".join(sorted(lookup.get(key, ())))
                        joined = (sp, g) in catalogue
                        values = [
                            sp,
                            g,
                            original,
                            r["transcriptName"],
                            r["peptideName"],
                            hit,
                            desc,
                            symbol,
                            int(joined),
                        ]
                        w.writerow(values)
                        source_rows["all"] += 1
                        if joined:
                            matched.add(g)
                            if hit:
                                with_hit.add(g)
                            if symbol:
                                with_symbol.add(g)
                            if g in EXAMPLES:
                                examples.append(values)
                        else:
                            source_rows["unmatched_rows"] += 1
                if not matched:
                    raise ValueError(f"Zero exact locus matches for {sp}")
                tmp.replace(folder / (sp + "-joined.tsv.gz"))
                status["species"][sp] = {
                    "name": filename,
                    "url": url,
                    "api": meta_url,
                    "provider_md5": next(iter(hashes), None),
                    "download_sha256": hashlib.sha256(raw.read_bytes()).hexdigest(),
                    "rows": source_rows["all"],
                    "unmatched_rows": source_rows["unmatched_rows"],
                    "matched_loci": len(matched),
                    "loci_with_hit": len(with_hit),
                    "loci_with_joined_symbol": len(with_symbol),
                }
                snapshot(state, status)
            if {r[1] for r in examples} != EXAMPLES:
                raise ValueError("Missing expected example loci")
            with (folder / "phytozome-examples.tsv").open("w") as f:
                w = csv.writer(f, delimiter="\t", lineterminator="\n")
                w.writerow(COLUMNS)
                w.writerows(sorted(examples))
            status["status"] = "complete"
        except Exception as exc:
            status.update(status="failed", error=str(exc))
            raise
        finally:
            snapshot(state, status)


if __name__ == "__main__":
    import argparse

    parser = argparse.ArgumentParser(description=__doc__)
    for name in ("output", "tair10", "membership"):
        parser.add_argument(name, type=Path)
    args = parser.parse_args()
    run(args.output, args.tair10, args.membership)
