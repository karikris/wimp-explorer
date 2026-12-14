"""Read-only launch checks against the public origin, including optional main-site links."""

import argparse
from contextlib import ExitStack
import csv
import gzip
import io
import json
import ipaddress
import socket
import zlib
from datetime import datetime, timezone
from html.parser import HTMLParser
from pathlib import Path
from urllib.parse import urljoin, urlsplit
from unittest.mock import patch

import httpx2 as httpx

from wimp.publication import publication_allowed


class Page(HTMLParser):
    def __init__(self, html):
        super().__init__()
        self.links, self.assets, self.refresh = [], [], None
        self.feed(html)

    def handle_starttag(self, tag, attrs):
        a = dict(attrs)
        if tag == "a" and a.get("href"):
            self.links.append(a["href"].rstrip("/"))
        if tag == "script" and a.get("src"):
            self.assets.append(a["src"])
        if tag == "link" and a.get("rel") == "stylesheet" and a.get("href"):
            self.assets.append(a["href"])
        if tag == "meta" and a.get("http-equiv", "").lower() == "refresh":
            self.refresh = a.get("content", "")


def require(condition, message):
    if not condition:
        raise ValueError(message)


def verify(client, origin, expected_release, main_site=None):
    origin = origin.rstrip("/")
    checks = []

    def get(path):
        response = client.get(origin + path)
        response.raise_for_status()
        require(str(response.url).startswith(origin + "/"), "Application redirected to another origin")
        return response

    require(get("/healthz").json().get("ok") is True, "Health endpoint failed")
    ready = get("/readyz").json()
    require(ready.get("ok") is True and ready.get("release_id") == expected_release, "Wrong or incomplete release")
    release = get("/api/v1/release").json()
    require(release.get("release_id") == expected_release and release.get("staging") is False, "Not a public release")
    require(len(release["datasets"]) == release["dataset_count"], "Dataset catalogue is incomplete")
    require(all(publication_allowed(d) for d in release["datasets"]), "Unapproved publication state")
    checks.append("health, readiness and public release")

    html = get("/").text
    require("Where Is My Protein?" in html, "Wrong website at application origin")
    page = Page(html)
    require(page.assets, "Frontend assets are missing")
    for asset in page.assets:
        require(asset.startswith("/"), "Unexpected external frontend asset")
        response = get(asset)
        require("text/html" not in response.headers.get("content-type", ""), "Asset request returned an HTML page")
    checks.append("frontend HTML, JavaScript and stylesheets")

    catalogue = json.loads(gzip.decompress(get(f"/gene-catalogue/{expected_release}.bin").content))
    require(catalogue["release_id"] == expected_release, "Wrong gene catalogue release")
    require(len(catalogue["genes"]) == release["gene_count"], "Gene catalogue is incomplete")
    checks.append("matching gene-name catalogue")

    selection = {"identifiers": ["PGR5", "RBCL", "PEPC1"], "release_id": expected_release}
    response = client.post(origin + "/api/v1/evidence", json=selection)
    response.raise_for_status()
    evidence = response.json()
    require(evidence.get("release_id") == expected_release and evidence.get("staging") is False, "Wrong evidence release")
    require([r["input"] for r in evidence["results"]] == selection["identifiers"], "Incomplete gene response")
    require(all(r["status"] == "resolved" and r["points"] for r in evidence["results"]), "Known-gene lookup failed")
    ids = {p["observation_id"] for r in evidence["results"] for p in r["points"]}
    response = client.post(origin + "/api/v1/export", json=selection)
    response.raise_for_status()
    rows = list(csv.DictReader(io.StringIO(response.text)))
    require({r["observation_id"] for r in rows} == ids and len(rows) == len(ids), "CSV source rows are missing or duplicated")
    require(all(r["release_id"] == expected_release for r in rows), "Wrong CSV release")
    checks.append("PGR5/RBCL/PEPC1 evidence and deduplicated source CSV")

    if main_site:
        response = client.get(main_site.rstrip("/") + "/")
        response.raise_for_status()
        require(Page(response.text).links.count(origin) >= 2, "Main-site navigation/footer are not connected")
        response = client.get(main_site.rstrip("/") + "/wimp/")
        response.raise_for_status()
        if str(response.url).rstrip("/") != origin:
            refresh = Page(response.text).refresh
            require(refresh is not None and ";" in refresh, "Old /wimp/ page does not redirect")
            delay, destination = refresh.split(";", 1)
            require(float(delay) == 0 and destination.lower().startswith("url="), "WIMP redirect is not immediate")
            require(urljoin(str(response.url), destination[4:].strip(" '\"")).rstrip("/") == origin, "Wrong WIMP redirect destination")
        checks.append("main-site direct navigation/footer and /wimp/ redirect")
    return checks


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--origin", default="https://wimp.plantenergy.com.au")
    parser.add_argument("--expected-release", required=True)
    parser.add_argument("--main-site", help="Check after publishing the main-site navigation change")
    parser.add_argument("--resolve", help="Use a verified server IP while local DNS caches propagate; TLS still checks the hostname")
    parser.add_argument("--report", type=Path, default=Path(".local/launch-check.json"))
    args = parser.parse_args()
    url = urlsplit(args.origin)
    if url.scheme != "https" and not (url.scheme == "http" and url.hostname in {"localhost", "127.0.0.1"}):
        parser.error("Use verified HTTPS, or HTTP only for a local demo")
    if args.resolve:
        try:
            ipaddress.ip_address(args.resolve)
        except ValueError:
            parser.error("--resolve requires an IP address")
    report = dict(origin=args.origin, release_id=args.expected_release,
                  checked_at=datetime.now(timezone.utc).isoformat(), ready=False)
    if args.resolve:
        report["resolution_override"] = args.resolve
        report["dns_note"] = "Server/TLS check with an explicit address; this does not check public DNS propagation"
    try:
        with ExitStack() as stack:
            if args.resolve:
                resolver = socket.getaddrinfo

                def lookup(host, port, *positional, **named):
                    return resolver(args.resolve if host == url.hostname else host, port, *positional, **named)

                stack.enter_context(patch("socket.getaddrinfo", lookup))
            client = stack.enter_context(httpx.Client(timeout=30, follow_redirects=True))
            report["checks"] = verify(client, args.origin, args.expected_release, args.main_site)
        report["ready"] = True
    except (httpx.HTTPError, ValueError, KeyError, TypeError, OSError, zlib.error) as exc:
        report["error"] = str(exc)
    args.report.parent.mkdir(parents=True, exist_ok=True)
    args.report.write_text(json.dumps(report, indent=2) + "\n")
    print(json.dumps(report, indent=2))
    return 0 if report["ready"] else 1


if __name__ == "__main__":
    raise SystemExit(main())
