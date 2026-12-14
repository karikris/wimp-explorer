"""HTTP-only urllib requests used by release verification tools."""
from urllib.parse import urlsplit
from urllib.request import HTTPRedirectHandler, Request, build_opener


def http_url(url):
    parts = urlsplit(url)
    if parts.scheme not in {"http", "https"} or not parts.hostname:
        raise ValueError("Expected an absolute HTTP(S) URL")
    return url


class HttpRedirect(HTTPRedirectHandler):
    def redirect_request(self, req, fp, code, msg, headers, newurl):
        return super().redirect_request(req, fp, code, msg, headers, http_url(newurl))


def request(url, *args, **kwargs):
    return Request(http_url(url), *args, **kwargs)  # noqa: S310 -- validated HTTP(S) scheme


def urlopen(resource, *, timeout):
    http_url(resource.full_url if isinstance(resource, Request) else resource)
    return build_opener(HttpRedirect()).open(resource, timeout=timeout)
