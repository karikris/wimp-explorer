"""Validate every scientific documentation source excerpt and cross-check Python symbols via AST."""

import argparse
import ast
from functools import partial
from http.server import SimpleHTTPRequestHandler, ThreadingHTTPServer
import json
import sys
import threading
from urllib.error import HTTPError
from urllib.request import urlopen
from pathlib import Path

ROOT = Path(__file__).resolve().parents[1]
CONFIG_PATH = ROOT / "config/docs-evidence-excerpts.json"
OUTPUT_DIR = Path("docs/evidence/code-excerpts")


def _bracket_delta(line: str) -> int:
    depth = 0
    quote: str | None = None
    escaped = False
    for ch in line:
        if quote is not None:
            if escaped:
                escaped = False
            elif ch == "\\":
                escaped = True
            elif ch == quote:
                quote = None
            continue
        if ch == "#":
            break
        if ch in ('"', "'"):
            quote = ch
        elif ch in "([{":
            depth += 1
        elif ch in ")]}":
            depth -= 1
    return depth


def _python_ast_span(source: str, symbol: str) -> tuple[int, int] | str:
    tree = ast.parse(source)
    spans: list[tuple[int, int]] = []
    for node in tree.body:
        if isinstance(node, (ast.FunctionDef, ast.AsyncFunctionDef)) and node.name == symbol:
            start = min([node.lineno, *(d.lineno for d in node.decorator_list)])
            spans.append((start, node.end_lineno or node.lineno))
        elif isinstance(node, ast.Assign):
            if any(isinstance(t, ast.Name) and t.id == symbol for t in node.targets):
                spans.append((node.lineno, node.end_lineno or node.lineno))
        elif isinstance(node, ast.AnnAssign) and isinstance(node.target, ast.Name) and node.target.id == symbol:
            spans.append((node.lineno, node.end_lineno or node.lineno))
    if not spans:
        return f"AST missing top-level symbol {symbol!r}"
    if len(spans) > 1:
        return f"AST found {len(spans)} top-level definitions for {symbol!r}"
    return spans[0]


def _find_symbol_range(file: str, lines: list[str], symbol: str) -> tuple[int, int] | str:
    if file.endswith(".py"):
        def_prefix = f"def {symbol}("
        assign_prefix = f"{symbol} ="
        matches = [i for i, line in enumerate(lines) if line.startswith(def_prefix) or line.startswith(assign_prefix)]
        if not matches:
            return f"Missing Python symbol '{symbol}' in {file}"
        if len(matches) > 1:
            return f"Ambiguous Python symbol '{symbol}' in {file} ({len(matches)} definitions)"
        start = matches[0]
        if lines[start].startswith(def_prefix):
            end = len(lines)
            for i in range(start + 1, len(lines)):
                if lines[i] and not lines[i][0].isspace():
                    end = i
                    break
            while end > start and not lines[end - 1].strip():
                end -= 1
            return start, end
        depth = 0
        for i in range(start, len(lines)):
            depth += _bracket_delta(lines[i])
            if depth <= 0:
                return start, i + 1
        return f"Unclosed Python assignment '{symbol}' in {file}"

    if file.endswith((".ts", ".php")):
        prefixes = (f"function {symbol}(", f"export function {symbol}(")
        matches = [i for i, line in enumerate(lines) if line.startswith(prefixes)]
        if not matches:
            return f"Missing function '{symbol}' in {file}"
        if len(matches) > 1:
            return f"Ambiguous function '{symbol}' in {file} ({len(matches)} definitions)"
        start = matches[0]
        if lines[start].rstrip().endswith("}"):
            return start, start + 1
        for i in range(start + 1, len(lines)):
            if lines[i].startswith("}"):
                return start, i + 1
        return f"Unclosed function '{symbol}' in {file}"

    return f"Unsupported symbol extraction for {file} ('{symbol}')"


def _extract_one(spec: dict, root: Path, cache: dict[str, str]) -> tuple[str, int, int] | str:
    file = spec.get("file", "")
    path = root / file
    if not file or not path.is_file():
        return f"Missing documentation source: {file}"
    source = cache.setdefault(file, path.read_text(encoding="utf-8"))
    lines = source.rstrip().split("\n")

    if "symbol" in spec:
        symbol = spec["symbol"]
        found = _find_symbol_range(file, lines, symbol)
        if isinstance(found, str):
            return found
        start, end = found
        if file.endswith(".py"):
            ast_span = _python_ast_span(source, symbol)
            if isinstance(ast_span, str):
                return f"{ast_span} in {file}"
            if ast_span != (start + 1, end):
                return (
                    f"Line span mismatch for Python symbol '{symbol}' in {file}: "
                    f"text={start + 1}–{end} vs AST={ast_span[0]}–{ast_span[1]}"
                )
    else:
        first = spec.get("first")
        if not first:
            return f"Excerpt in {file} must specify 'symbol' or 'first'"
        start = next((i for i, line in enumerate(lines) if line.lstrip().startswith(first)), -1)
        if start < 0:
            return f"Missing documentation evidence in {file} at {first}"
        until = spec.get("until")
        if until is None:
            end = len(lines)
        else:
            end = next((i for i in range(start + 1, len(lines)) if lines[i].lstrip().startswith(until)), -1)
            if end <= start:
                return f"Missing end marker '{until}' in {file} after {first}"
        while end > start and not lines[end - 1].strip():
            end -= 1

    if start < 0 or end <= start:
        return f"Empty documentation evidence in {file}"
    body = "\n".join(lines[start:end])
    return f"{file} (lines {start + 1}–{end})\n{body}", start + 1, end


def validate_excerpts(root: Path = ROOT, config: dict | None = None, *, check_outputs: bool = True):
    if config is None:
        config = json.loads((root / "config/docs-evidence-excerpts.json").read_text(encoding="utf-8"))
    errors: list[str] = []
    rendered: dict[str, str] = {}
    cache: dict[str, str] = {}
    total = 0
    for topic, specs in config.items():
        blocks: list[str] = []
        for idx, spec in enumerate(specs, 1):
            total += 1
            outcome = _extract_one(spec, root, cache)
            if isinstance(outcome, str):
                errors.append(f"[{topic} #{idx}] {outcome}")
            else:
                blocks.append(outcome[0])
        rendered[topic] = "\n\n".join(blocks) + "\n"

    if check_outputs:
        for topic, text in rendered.items():
            output = root / OUTPUT_DIR / (topic + ".txt")
            if not output.is_file() or output.read_text(encoding="utf-8") != text:
                errors.append(f"Regenerate {output.relative_to(root)} with scripts/check_docs_excerpts.py --write")
        errors.extend(glossary_errors(root))
    return rendered, errors, total


def glossary_errors(root: Path) -> list[str]:
    """Every abundance unit shown on plots must have a row in the documentation glossary."""
    units = json.loads((root / "config/abundance-units.json").read_text(encoding="utf-8"))
    glossary = root / "docs/glossary.md"
    if not glossary.is_file():
        return ["Missing docs/glossary.md"]
    text = glossary.read_text(encoding="utf-8")
    return [f"Add a row for the unit '{unit}' to docs/glossary.md" for unit in units if f"| {unit} |" not in text]


def verify_built_dist(dist_dir: Path, rendered: dict[str, str], *, http_check: bool = False) -> list[str]:
    """Verify retired article outputs are absent, including their HTTP routes."""
    roots = json.loads((ROOT / "config/retired-docs.json").read_text())
    errors = [f"Retired documentation remains in build: {dist_dir / name}"
              for name in roots if (dist_dir / name).exists()]
    if errors or not http_check:
        return errors

    class QuietHandler(SimpleHTTPRequestHandler):
        def log_message(self, format, *args):  # noqa: A002
            return

    handler = partial(QuietHandler, directory=str(dist_dir))
    server = ThreadingHTTPServer(("127.0.0.1", 0), handler)
    thread = threading.Thread(target=server.serve_forever, daemon=True)
    thread.start()
    try:
        paths = [f"/{name}/index.html" for name in roots]
        paths.extend(f"/docs/evidence/{topic}.txt" for topic in rendered)
        for path in paths:
            url = f"http://127.0.0.1:{server.server_address[1]}{path}"
            try:
                with urlopen(url, timeout=10) as response:  # noqa: S310 -- isolated loopback static verification server
                    status = response.status
            except HTTPError as response:
                status = response.code
            if status != 404:
                errors.append(f"Expected HTTP 404 for retired documentation: {url}, got {status}")
    finally:
        server.shutdown()
        server.server_close()
        thread.join(timeout=5)
    return errors


def main(argv: list[str] | None = None) -> int:
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--write", action="store_true", help="Regenerate the repository code excerpts")
    parser.add_argument("--check-dist", type=Path, help="Verify the build excludes retired website documentation")
    parser.add_argument("--http-check", action="store_true", help="Verify retired built URLs return HTTP 404")
    args = parser.parse_args(argv)
    rendered, errors, total = validate_excerpts(check_outputs=not args.write)
    if args.write and not errors:
        (ROOT / OUTPUT_DIR).mkdir(parents=True, exist_ok=True)
        for topic, text in rendered.items():
            (ROOT / OUTPUT_DIR / (topic + ".txt")).write_text(text, encoding="utf-8")
    if args.check_dist is not None and not errors:
        errors.extend(verify_built_dist(args.check_dist, rendered, http_check=args.http_check))
    if errors:
        print(f"Documentation excerpt validation failed ({len(errors)} error(s) across {total} excerpts):", file=sys.stderr)
        for err in errors:
            print(f"  - {err}", file=sys.stderr)
        return 1
    summary = ", ".join(f"{topic}={len(text.splitlines())} lines" for topic, text in rendered.items())
    if args.check_dist is not None and not errors:
        print("Verified built documentation retirement" + (" over HTTP 404." if args.http_check else "."))
    print(f"Verified all {total} documentation excerpts across {len(rendered)} topics ({summary}).")
    return 0


if __name__ == "__main__":
    raise SystemExit(main())
