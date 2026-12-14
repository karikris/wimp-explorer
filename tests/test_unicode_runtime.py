import json
import os
from pathlib import Path
import platform
import unicodedata
import shutil
import subprocess

import duckdb
import pytest

from wimp.identifiers import ALIAS_KEY_SQL, _historical_key, normalized, register_identifier_key
from wimp.runtime import check_release_runtime

ROOT = Path(__file__).resolve().parents[1]
CASES = json.loads((ROOT / "tests/fixtures/unicode-identifier-keys.json").read_text())


def test_release_runtime():
    assert check_release_runtime() == {
        "implementation": "CPython", "python": platform.python_version(), "unicode": unicodedata.unidata_version,
    }


def test_portable_identifier_keys(monkeypatch):
    # Exercise the alternate implementation even when CI has the Unicode 16 built-ins.
    monkeypatch.setattr(unicodedata, "unidata_version", "future")
    for raw, expected in CASES:
        assert _historical_key(raw) == normalized(raw) == expected
    # Garay capital letter (Unicode 16) and a Unicode 17 capital added after the frozen table.
    assert normalized("\U00010D50") == "\U00010D70"
    assert normalized("\uA7CE") == "\uA7CE"


def test_identifier_corpus():
    with duckdb.connect() as db:
        register_identifier_key(db)
        raw = [value for value, _ in CASES]
        keys = db.execute(f"SELECT {ALIAS_KEY_SQL} FROM unnest(?) AS t(alias)", [raw]).fetchall()
    assert [(normalized(value), key[0]) for value, key in zip(raw, keys, strict=True)] == [
        (expected, expected) for _, expected in CASES
    ]


@pytest.mark.parametrize("flags", [[], ["-n"]], ids=["configured-php", "no-extensions"])
def test_php_identifier_corpus(flags):
    php = os.environ.get("PHP_BIN") or shutil.which("php")
    if not php:
        pytest.skip("PHP CLI required")
    code = r"""require $argv[1];
    $inputs=json_decode(stream_get_contents(STDIN),true,flags:JSON_THROW_ON_ERROR);
    echo json_encode(array_map('Wimp\\Shared\\normalized',$inputs),JSON_THROW_ON_ERROR);"""
    run = subprocess.run([php, *flags, "-r", code, str(ROOT / "hosting/shared/backend.php")],
                         input=json.dumps([raw for raw, _ in CASES]), text=True, capture_output=True, check=True)
    assert json.loads(run.stdout) == [key for _, key in CASES]


def test_prepared_preview_rejects_missing_assets(monkeypatch, synthetic_release):
    from fastapi.testclient import TestClient
    from wimp.api import app

    monkeypatch.setenv("WIMP_ALLOW_STAGING", "1")
    monkeypatch.setenv("WIMP_RELEASE", str(synthetic_release))
    monkeypatch.setenv("WIMP_PREPARED_PREVIEW", "1")
    with pytest.raises(RuntimeError, match="annotation index and plot-label catalogue"), TestClient(app):
        pytest.fail("An incomplete release must fail at startup")


def test_search_cache_is_shared_and_release_bound(tmp_path, synthetic_release, monkeypatch):
    from wimp.build import write
    from wimp.service import Store

    monkeypatch.delenv("WIMP_PLOT_LABELS_FILE", raising=False)
    query = "SELECT alias FROM search_aliases WHERE skey=? ORDER BY alias"
    for visible in ("first", "second"):
        release = tmp_path / visible
        shutil.copytree(synthetic_release, release)
        manifest = release / "manifest.json"
        manifest.write_text(json.dumps(dict(json.loads(manifest.read_text()), public_datasets=[visible])))
        write(release / "aliases.parquet", [
            dict(alias=name, gene_id="ZmTest", method=method)
            for name, method in [("AA-β", "symbol"), ("AA_Beta", "symbol"),
                                 ("first:X", "namespaced_source_feature"), ("second:X", "namespaced_source_feature")]
        ])
        store = Store(release, pooled=True)
        try:
            # Historical, unpooled callers compute the same suggestions on demand.
            old = Store(release)
            assert old.search_aliases("aabeta") == store.search_aliases("aabeta") == [{"alias": "AA-β"}]
            with store.connection() as first, store.connection() as second:
                for con in (first, second):
                    assert con.execute("SELECT current_setting('threads')").fetchone() == (2,)
                    assert con.execute(query, ["aabeta"]).fetchall() == [("AA-β",)]
                    assert con.execute("SELECT alias FROM search_aliases WHERE contains(skey, ':x')").fetchall() == [
                        (visible + ":X",)
                    ]
        finally:
            store.close()
