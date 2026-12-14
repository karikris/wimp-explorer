"""Render fixed Apache redirects from the same published destinations as Astro and both HTTP servers."""
import argparse
import json
import re
from pathlib import Path

ROOT = Path(__file__).resolve().parents[1]
BEGIN = "# BEGIN generated documentation redirects"
END = "# END generated documentation redirects"
RETIRED_BEGIN = "# BEGIN retired documentation routes"
RETIRED_END = "# END retired documentation routes"
CONSOLIDATED_DOCS_RULE = re.compile(r"^RewriteRule\s+\^docs/\([^)]*data-sources[^)]*\)", re.M)
LEGACY_REDIRECT_RULE = re.compile(r"^RewriteRule\s+\S+\s+/docs/data-sources/\s+\[[^\]]*R=301", re.M)


def generated(root=ROOT):
    config = json.loads((root / "config/docs-redirects.json").read_text())
    rules = [BEGIN]
    suffix = r"(?:/index\.html|/)?$"
    for old, target in config["roots"].items():
        rules.append(f"RewriteRule ^{re.escape(old)}{suffix} {target} [R=301,QSA,L]")
    for prefix in config["prefixes"]:
        for topic, url in config["topics"].items():
            target = url.partition("#")[0]
            rules.append(f"RewriteRule ^{re.escape(prefix + topic)}{suffix} {target}?wimp-topic={topic} [R=301,QSA,L]")
    return "\n".join([*rules, END])


def retired_rules(root=ROOT):
    roots = json.loads((root / "config/retired-docs.json").read_text())
    names = "|".join(re.escape(name) for name in roots)
    return f"{RETIRED_BEGIN}\nRewriteRule ^(?:release-[^/]+/)?(?:{names})(?:/|$) - [R=404,L]\n{RETIRED_END}"


def uses_consolidated_docs(path, source, root=ROOT):
    shared = root / "hosting/shared"
    if path == shared / ".htaccess":
        return RETIRED_BEGIN not in source
    if path == root / "hosting/live-public/.htaccess":
        return (path.parent / "docs/data-sources/index.html").is_file()
    return bool(CONSOLIDATED_DOCS_RULE.search(source))


def sync_routes(root=ROOT, *, write=False):
    shared = root / "hosting/shared"
    candidates = [shared / ".htaccess", root / "hosting/live-public/.htaccess", *sorted(shared.glob("*.routes.htaccess"))]
    block = generated(root)
    pattern = re.escape(BEGIN) + ".*?" + re.escape(END)
    checked = []
    for path in candidates:
        if not path.is_file():
            continue
        source = path.read_text()
        if path == shared / ".htaccess" and (root / "config/retired-docs.json").is_file():
            retirement = retired_rules(root)
            if retirement not in source or BEGIN in source:
                raise ValueError(f"Current router lacks the retired documentation rules: {path}")
            checked.append((path, False))
            continue
        if uses_consolidated_docs(path, source, root):
            result, count = re.subn(pattern, lambda _: block, source, flags=re.S)
            if count != 1:
                raise ValueError(f"Missing or repeated documentation redirect block in {path}")
            if source != result:
                if not write:
                    raise ValueError(f"Regenerate {path} with scripts/docs_routes.py --write")
                path.write_text(result)
            checked.append((path, True))
        else:
            if BEGIN in source or END in source:
                if not write:
                    raise ValueError(f"Pre-consolidation router must not contain consolidated docs redirects: {path}")
                result = re.sub(pattern + r"\n?", "", source, flags=re.S)
                path.write_text(result)
                source = result
            if LEGACY_REDIRECT_RULE.search(source):
                raise ValueError(f"Pre-consolidation router redirects to missing /docs/data-sources/: {path}")
            checked.append((path, False))
    return checked


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--write", action="store_true")
    args = parser.parse_args()
    sync_routes(ROOT, write=args.write)


if __name__ == "__main__":
    main()
