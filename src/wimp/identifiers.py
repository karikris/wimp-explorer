"""Comparison keys for identifiers. Keep the release spelling in returned records."""

import json
import re
import unicodedata
from functools import cache

from .resources import packaged_text


@cache
def _historical_patterns():
    classes = json.loads(packaged_text("identifier-properties.json", "src/wimp/identifier-properties.json"))
    cased, ignorable = classes["cased"], classes["case_ignorable"]
    space, word = classes["space"], classes["word"]
    lower = json.loads(packaged_text("php_shared/unicode-lower.json", "hosting/shared/unicode-lower.json"))
    lower.update({chr(point): chr(point + 32) for point in range(65, 91)})
    trim = re.compile(f"^[{space}]+|[{space}]+\\Z")
    sigma = re.compile(f"([{cased}][{ignorable}]*)Σ(?![{ignorable}]*[{cased}])")
    separator = re.compile(f"(?<=[a-z0-9])[{space}_-]+(?=(?:alpha|beta|gamma)(?![{word}]))")
    return trim, sigma, str.maketrans(lower), separator


def _historical_key(text):
    trim, sigma, lower, separator = _historical_patterns()
    trimmed = trim.sub("", text)
    folded = sigma.sub(r"\1ς", trimmed).translate(lower)
    return separator.sub("", folded.replace("α", "alpha").replace("β", "beta").replace("γ", "gamma"))


def normalized(text):
    # Preserve Unicode 16 identifier semantics when a newer interpreter changes its built-in character database.
    if unicodedata.unidata_version != "16.0.0" and not text.isascii():
        return _historical_key(text)
    folded = text.strip().lower().replace("α", "alpha").replace("β", "beta").replace("γ", "gamma")
    return re.sub(r"(?<=[a-z0-9])[\s_-]+(?=(?:alpha|beta|gamma)\b)", "", folded)


# DuckDB uses simple casing. Send non-printable, non-ASCII, and chained Greek-name
# inputs (such as A-alpha-beta, where a consuming regex misses the second separator)
# through the same Unicode implementation as the query; most rows use the SQL path.
ALIAS_KEY_SQL = """CASE WHEN regexp_full_match(alias, '[ -~]*')
    AND NOT regexp_matches(lower(alias), '(?:alpha|beta|gamma)[ _-]+(?:alpha|beta|gamma)\\b')
    THEN regexp_replace(lower(trim(alias)), '([a-z0-9])[ _-]+(alpha|beta|gamma)\\b', '\\1\\2', 'g')
    ELSE wimp_identifier_key(alias) END"""


# Every key chooses one display spelling per locus and mapping method.
SEARCH_ALIASES_SQL = f"""SELECT DISTINCT skey, alias FROM (
    SELECT {ALIAS_KEY_SQL} AS skey, gene_id, method, min(alias) AS alias
    FROM aliases GROUP BY ALL)"""  # noqa: S608 -- fixed normalization expression


def register_identifier_key(connection):
    connection.create_function("wimp_identifier_key", normalized, ["VARCHAR"], "VARCHAR")
