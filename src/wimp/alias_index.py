"""Release-bound substring index. Bit positions follow the v1 length/spelling order."""

import gzip
import hashlib
import json
import struct
import tempfile
from pathlib import Path

from .identifiers import normalized


def _write_pack(destination, prefix, header, body, *, overwrite):
    destination.parent.mkdir(parents=True, exist_ok=True)
    digest = hashlib.sha256()
    digest.update(prefix)
    digest.update(header)

    def write_stream(output):
        output.write(prefix)
        output.write(header)
        while chunk := body.read(65536):
            digest.update(chunk)
            output.write(chunk)

    if overwrite:
        with tempfile.NamedTemporaryFile(dir=destination.parent, delete=False) as staged:
            temp_path = Path(staged.name)
            try:
                write_stream(staged)
            except BaseException:
                temp_path.unlink(missing_ok=True)
                raise
        temp_path.replace(destination)
    else:
        with destination.open("xb") as output:
            write_stream(output)
    return digest.hexdigest()


def build_alias_index(rows, release_id, target, *, overwrite=False):
    offsets = {}
    page_offsets = []
    grams = {}
    page = []
    with tempfile.TemporaryFile() as body:
        def frame(data):
            start = body.tell()
            body.write(gzip.compress(data, compresslevel=4, mtime=0))
            return [start, body.tell() - start]

        for rank, (alias,) in enumerate(rows):
            key = normalized(alias)
            for token in {key[i:i+n] for n in (1, 2, 3) for i in range(len(key)-n+1)}:
                # Sparse segments avoid allocating a release-sized bitmap for every rare token.
                segment = grams.setdefault(token, {}).setdefault(rank//2048, bytearray(256))
                segment[rank%2048//8] |= 1 << (rank%8)
            page.append([alias, key])
            if len(page) == 128:
                page_offsets.append(frame(json.dumps(page, ensure_ascii=False).encode()))
                page.clear()
        if page:
            page_offsets.append(frame(json.dumps(page, ensure_ascii=False).encode()))
        for token, segments in grams.items():
            bits = bytearray((max(segments)+1)*256)
            for n, segment in segments.items():
                bits[n*256:(n+1)*256] = segment
            offsets[token] = frame(bits)
        header = json.dumps(dict(release=release_id, pages=page_offsets, grams=offsets), ensure_ascii=False,
                            separators=(",", ":")).encode()
        body.seek(0)
        return _write_pack(Path(target), struct.pack(">I", len(header)), header, body, overwrite=overwrite)
