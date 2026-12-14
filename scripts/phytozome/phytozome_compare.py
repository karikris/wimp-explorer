"""Normalise Phytozome P14 identifiers to WIMP loci (0e31bc2)."""

import re


def locus(sp, raw):
    if sp == "Sv":
        m = re.fullmatch(r"SEVIR[._](\d+G\d+)(?:v2)?", raw, re.I)
        if m:
            return "SEVIR." + m[1].upper()
    if sp == "Sb":
        m = re.fullmatch(r"SORBI_3(\d{3}G\d+)", raw, re.I)
        if m:
            return "Sobic." + m[1].upper()
    return raw
