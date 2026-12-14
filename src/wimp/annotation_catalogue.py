"""Deterministic locus-level labels for the annotation preview."""

import re
from collections import defaultdict

from .identifiers import normalized
from .visualisations import EVIDENCE_METADATA

SOURCES = {
    "nix_annotation": "Nix",
    "weissmann_annotation": "Weissmann 2021",
    "refgen_5_annotation": "RefGen_5",
    "maizegdb_v4_annotation": "MaizeGDB v4",
    "arabidopsis_best_hit": "A. thaliana best hit",
    "swiss_prot_name": "Swiss-Prot",
    "mercator_family": "Mercator4",
    "orthology_annotation": "OrthoFinder",
}
NATIVE_PRIORITY = ("weissmann_annotation", "nix_annotation", "refgen_5_annotation", "maizegdb_v4_annotation")
NAME_COLUMNS = ("symbol", "symbol_source", "gene_name", "gene_name_source")
DISPLAY_PRIORITY = (
    *NATIVE_PRIORITY,
    "arabidopsis_best_hit",
    "swiss_prot_name",
    "mercator_family",
    "orthology_annotation",
)
FLAGS = (
    "v4_v5_symbol_disagreement",
    "v4_v5_mapping_ambiguous",
    "mapping_sources_disagree",
    "protein_sequence_changed",
    "species_name_disagreement",
    "isoform_annotation_disagreement",
    "orthology_donors_disagree",
)
MARKER = re.compile(
    r"^(?:cl\S*_\S+|(?:IDP|TIDP|pco|umc|csu|gpm|PZA|mmp)\S*|GRMZM\S*|Zm00001\S*|LOC\d+\S*|[A-Z]{1,4}_?\d{5,}(?:\.\d+)?|\d+)$",
    re.I,
)
GENERIC = re.compile(
    r"^(?:null|na|n/a|-+|unknown(?: function)?|(?:uncharacteri[sz]ed|hypothetical|predicted|putative|unknown)(?: (?:protein|gene))(?: [\w.-]+)?|(?:conserved )?protein of unknown function|not (?:assigned|annotated)|annotated|(?:conserved |putative |hypothetical )?protein|component|subunit|regulatory protein|enzyme|oxidoreductase|transferase|hydrolase|lyase|isomerase|ligase|translocase|(?:EC\s*)?[\d.-]+)$",
    re.I,
)


def key(value):
    return re.sub(r"[\W_]", "", normalized(value.casefold()))


def usable(value, maize=False):
    value = (value or "").strip()
    return value if value and not GENERIC.fullmatch(value) and not (maize and MARKER.fullmatch(value)) else None


def distinct(values):
    """Do not break ties among incompatible assignments by input order."""
    by_key = defaultdict(list)
    for value in sorted(set(filter(None, values))):
        by_key[key(value)].append(value)
    if len(by_key) == 1:
        return next(iter(by_key.values()))[0]
    return None


def source_label(symbols, names, maize=False):
    return distinct(usable(x, maize) for x in symbols) or distinct(usable(x, maize) for x in names)


def weissmann_symbol(published, species):
    """Trim the matching plant prefix on a curated transporter symbol, preserving copy suffixes."""
    if species in EVIDENCE_METADATA["species"] and published.startswith(species):
        symbol = published[len(species):]
        if re.fullmatch(r"(?:DCT|OMT)\d+(?:\.\d+)*", symbol):
            return symbol
    return published


def suggestion_names(assignments, curated):
    """Select each native field independently, with its own source."""
    result = []
    for i in (0, 1):
        value, source = next(
            ((assignments[col][i], SOURCES[col]) for col in NATIVE_PRIORITY if col in assignments and assignments[col][i]),
            (None, None),
        )
        if i == 0 and value is None:
            value = distinct(usable(name) for name in curated)
            source = "WIMP curated" if value else None
        result.extend((value, source))
    return result


def select_label(columns):
    for column in DISPLAY_PRIORITY:
        if value := columns.get(column):
            if column == "arabidopsis_best_hit":
                value = "A. thaliana best hit: " + value
            elif column == "swiss_prot_name":
                value = "Similar to " + value
            elif column == "mercator_family" and not value.casefold().endswith("family"):
                value += " family"
            elif column == "orthology_annotation":
                value = "Orthologue of " + value
            return value, SOURCES[column]
    return None, None


def arabidopsis_defline(raw):
    """Remove Phytozome classification prefixes and keep informative description segments."""
    text = re.sub(r"^\(\d+ of \d+\)\s*", "", raw.strip())
    text = re.sub(r"^(?:[A-Z][A-Z0-9_.:-]*\d[A-Z0-9_.:-]*(?://)?)+\s+-\s+", "", text)
    segments = []
    for segment in text.split(" // "):
        part = segment.strip()
        if (
            not usable(part)
            or re.fullmatch(r"(?:DUF\d+|[A-Z]{2,}\d{3,})(?:\s*\(.*?\))?", part, re.I)
            or re.match(
                r"^(?:(?:putative|conserved|plant|predicted) )*(?:(?:protein|domain|family) (?:of )?unknown function|uncharacteri[sz]ed(?: conserved)? protein|hypothetical protein)\b",
                part,
                re.I,
            )
        ):
            continue
        if part not in segments:
            segments.append(part)
    return " // ".join(segments) or None


def family_name(category, component, code):
    if not code or code.split(".")[0] == "99" or not usable(category):
        return None
    # The component often distinguishes a specific subunit within a generic leaf.
    return usable(component) or usable(category)


def agreement(left, right, aliases=()):
    """An explicit set of curated synonyms bridges two otherwise distinct labels."""
    a, b, aliases = ({key(x) for x in values if x} for values in (left, right, aliases))
    return bool(a & b or (a & aliases and b & aliases))
