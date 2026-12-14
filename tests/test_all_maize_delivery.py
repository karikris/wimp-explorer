"""A retained search pack must preserve every decoded page and gram bitmap."""

import json
import os
from pathlib import Path
import subprocess
import sys

sys.path.insert(0, str(Path(__file__).resolve().parents[1] / "scripts"))
from prepare_all_maize_delivery import alias_packs_equal  # noqa: E402


def build_pack(path, seed, aliases=None, release="candidate"):
    program = "from wimp.alias_index import build_alias_index;import json,sys;build_alias_index([(x,) for x in json.loads(sys.argv[1])],sys.argv[2],sys.argv[3])"
    subprocess.run([sys.executable, "-c", program, json.dumps(aliases or ["PGR5", "PEPC1", "PGRL1alpha"]), release, str(path)],
                   env={**os.environ, "PYTHONHASHSEED": str(seed)}, check=True)


def test_search_pack_identity_is_independent_of_python_set_iteration(tmp_path):
    left, right = tmp_path / "first.pack", tmp_path / "second.pack"
    build_pack(left, 1)
    build_pack(right, 2)
    assert left.read_bytes() != right.read_bytes()
    assert alias_packs_equal(left, right)


def test_search_pack_reuse_rejects_changed_aliases_and_release(tmp_path):
    left, changed, other_release = [tmp_path / name for name in ("first", "changed", "other")]
    build_pack(left, 1)
    build_pack(changed, 1, ["PGR5", "PEPC2", "PGRL1alpha"])
    build_pack(other_release, 1, release="different-candidate")
    assert not alias_packs_equal(left, changed)
    assert not alias_packs_equal(left, other_release)
