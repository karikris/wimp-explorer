"""Build a compact, public gene-name catalogue from a released gene table."""

import argparse
import gzip
import json
from pathlib import Path

from wimp.build import connect
from wimp.identifiers import normalized


def build_catalogue(release, output):
    manifest = json.loads((release / "manifest.json").read_text())
    con = connect(release)
    try:
        rows = con.execute("""SELECT g.gene_id,g.species,g.description,
            list(DISTINCT a.alias ORDER BY a.alias) FILTER(WHERE a.method='curated_symbol')
            FROM genes g LEFT JOIN aliases a USING(gene_id)
            GROUP BY g.gene_id,g.species,g.description ORDER BY g.species,g.gene_id""").fetchall()
    finally:
        con.close()
    blocked=manifest.get('curated_name_review', {})
    rows=[(gene,species,description,[name for name in names or [] if normalized(name) not in blocked]) for gene,species,description,names in rows]
    data = json.dumps(dict(release_id=manifest["release_id"], genes=rows),
                      ensure_ascii=False, separators=(",", ":")).encode()
    output.mkdir(parents=True, exist_ok=True)
    target = output / (manifest["release_id"] + ".bin")
    target.write_bytes(gzip.compress(data, mtime=0))
    print(f"{target}: {len(rows)} genes, {target.stat().st_size:,} bytes compressed")
    return target


if __name__ == "__main__":
    p = argparse.ArgumentParser(description=__doc__)
    p.add_argument("--release", type=Path, required=True)
    p.add_argument("--output", type=Path, default=Path("web/public/gene-catalogue"))
    args = p.parse_args()
    build_catalogue(args.release.resolve(), args.output)
