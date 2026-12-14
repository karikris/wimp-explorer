"""Regenerate the fixed character classes used by the published identifier keys."""

import json
import re
import sys
import unicodedata
from itertools import groupby
from pathlib import Path

ROOT = Path(__file__).resolve().parents[1]


def regex_class(points):
    ranges = []
    for _, group in groupby(enumerate(points), key=lambda item: item[1] - item[0]):
        members = [item[1] for item in group]
        first, last = members[0], members[-1]
        ranges.append(re.escape(chr(first)) if first == last else f"{re.escape(chr(first))}-{re.escape(chr(last))}")
    return "".join(ranges)


def main():
    # This generator reconstructs a versioned data asset, independent of the runtime used to build a release.
    if unicodedata.unidata_version != "16.0.0":
        raise ValueError("Regenerating the historical identifier properties requires Unicode 16.0.0")
    classes = {name: [] for name in ("cased", "case_ignorable", "space", "word")}
    for point in range(sys.maxunicode + 1):
        char = chr(point)
        # Final sigma uses the preceding cased character, skipping case-ignorable characters first.
        if (char + "Σ").lower().endswith("ς"):
            classes["cased"].append(point)
        elif ("A" + char + "Σ").lower().endswith("ς"):
            classes["case_ignorable"].append(point)
        if char.isspace():
            classes["space"].append(point)
        if char.isalnum() or char == "_":
            classes["word"].append(point)
    output = {name: regex_class(points) for name, points in classes.items()}
    (ROOT / "src/wimp/identifier-properties.json").write_text(json.dumps(output, ensure_ascii=True) + "\n",
                                                              encoding="utf-8")


if __name__ == "__main__":
    main()
