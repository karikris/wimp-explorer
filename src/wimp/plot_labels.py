"""Resolve presentation codes independently of the study annotations used in WIMP cards."""

import re
import unicodedata

from .identifiers import normalized
from collections import Counter, defaultdict
from dataclasses import dataclass, replace

from .annotation_catalogue import MARKER, usable

PRIORITY = (
    "Weissmann 2021",
    "Nix",
    "RefGen_5",
    "MaizeGDB v4",
    "WIMP curated",
    "Assembly",
    "A. thaliana best hit",
    "Swiss-Prot",
    "Mercator4",
    "OrthoFinder",
)
DONOR_SOURCES = frozenset(PRIORITY[:6])
TOKEN = re.compile(r"[A-Za-zΑΒαβ][A-Za-z0-9ΑΒαβ]*(?:[.;_-][A-Za-z0-9ΑΒαβ]+)*")
ACCESSION = re.compile(
    r"(?:AT[1-5MC]G\d+(?:\.\d+)?|OG\d+|(?:SEVIR|Sobic|SORBI|ENSRNA|ZemaCp|ZeamMp|AC\d{5}|"
    r"PF\d{5}|IPR\d{5}|PTHR\d|DUF\d|Zm000|GRMZM|LOC\d).*|"
    r"[OPQ]\d[A-Z0-9]{3}\d|[A-NR-Z]\d(?:[A-Z][A-Z0-9]{2}\d){1,2})",
    re.I,
)
PROSE = re.compile(
    r"(?:.*[-_])?(?:protein|like|related|transcription|binding|subunit|family|domain|putative|fragment|precursor|unknown)",
    re.I,
)


def code_key(text):
    """Fold supported Greek spellings while retaining accession punctuation and copy numbers."""
    return normalized(unicodedata.normalize("NFC", text).casefold())


def short_token(value, *, assembly=False):
    s = value.strip()
    if assembly and s.endswith("|"):
        s = s[:-1].rstrip()
    if not (2 <= len(s) <= 40 and TOKEN.fullmatch(s) and usable(s) and not MARKER.fullmatch(s)):
        return None
    if ACCESSION.fullmatch(s) or PROSE.fullmatch(s):
        return None
    # An assembly description is free text. Require an acronym, not a short English word.
    if assembly and sum(letter.isupper() for letter in s) < 2:
        return None
    return s


@dataclass(frozen=True, slots=True)
class Candidate:
    code: str
    source: str
    raw: str
    record: str


@dataclass(frozen=True, slots=True)
class Label:
    assignment: Candidate | None = None
    code: str = ""
    spelling: str = ""
    donors: tuple = ()
    refinement: Candidate | None = None


def spelling_rules(register, family, gene):
    return {**register.get(family, {}), **register.get(gene, {})}


def local_label(candidates, family, register, issue, gene=None):
    for source in PRIORITY[:-1]:
        choices = candidates.get(source, {})
        if not choices:
            continue
        keys = {code_key(c) for c in choices}
        if len(keys) > 1:
            issue("conflicting source codes", source, " | ".join(sorted(choices)))
            return Label()
        item = choices[min(choices)]
        # A reviewed family distinction requires an independently curated subtype at this locus.
        for entry in spelling_rules(register, family, gene).values():
            if code_key(entry.get("broad_code", "")) != code_key(item.code):
                continue
            for alias in candidates.get("WIMP curated", {}).values():
                if code_key(alias.code) == code_key(entry["code"]):
                    return Label(item, entry["code"], entry["evidence"], refinement=alias)
        return Label(item, item.code)
    return Label()


def standardise(labels, candidates, groups, register, issue):
    # Count distinct loci per spelling at the highest-priority source for each family/code.
    votes = defaultdict(lambda: defaultdict(Counter))
    witnesses = {}
    for gene, sources in candidates.items():
        group = groups.get(gene, gene)
        for source, choices in sources.items():
            for spelling in choices:
                votes[group, code_key(spelling)][PRIORITY.index(source)][spelling] += 1
                witness_key = group, source, spelling
                witness = (gene, choices[spelling].record)
                if witness_key not in witnesses or witness < witnesses[witness_key]:
                    witnesses[witness_key] = witness
    for gene, label in labels.items():
        if not label.code:
            continue
        group = groups.get(gene, gene)
        key = code_key(label.code)
        if entry := spelling_rules(register, group, gene).get(key):
            labels[gene] = replace(label, code=entry["code"], spelling=entry["evidence"])
            continue
        sources = votes[group, key]
        rank = min(sources)
        counts = sources[rank]
        most = max(counts.values())
        spellings = sorted(s for s, n in counts.items() if n == most)
        if len(counts) > 1:
            issue(gene, "spelling variation", PRIORITY[rank], " | ".join(sorted(counts)))
        source, spelling = PRIORITY[rank], spellings[0]
        locus, record = witnesses[group, source, spelling]
        attribution = " · ".join(dict.fromkeys([source, locus, record]))
        labels[gene] = replace(label, code=spelling, spelling=attribution)


def inherit(gene, own, donors, local, group_rules, issue):
    """Take one step from independently assigned, direct cross-species partners."""
    if own.assignment and own.assignment.source in DONOR_SOURCES:
        return own
    named = [
        (g, local[g]) for g in sorted(donors) if local[g].assignment and local[g].assignment.source in DONOR_SOURCES
    ]
    if not named:
        return own
    codes = {code_key(label.code) for _, label in named}
    if len(codes) != 1:
        issue("direct donors disagree", "OrthoFinder", " | ".join(f"{g}={v.code}" for g, v in named))
        return own
    label = named[0][1]
    if own.assignment:
        # Only a documented broad family assignment can be refined by unanimous subtype donors.
        entry = group_rules.get(code_key(label.code), {})
        if own.assignment.source != "Mercator4" or code_key(entry.get("broad_code", "")) != code_key(own.code):
            return own
    ids = tuple(g for g, _ in named)
    candidate = Candidate(label.code, "OrthoFinder", label.code, " | ".join(ids))
    entry = group_rules.get(code_key(label.code), {})
    return Label(candidate, entry.get('code', label.code), entry.get('evidence', label.spelling), ids, own.assignment)
