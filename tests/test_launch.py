"""Ensure a healthy endpoint cannot hide a broken public deployment."""

import gzip
import importlib.util
import json
from pathlib import Path

import httpx2 as httpx
import pytest

spec = importlib.util.spec_from_file_location("verify_launch", Path("scripts/verify_launch.py"))
launch = importlib.util.module_from_spec(spec)
spec.loader.exec_module(launch)


def fixture_server(*, duplicate_csv=False, redirect_app=False, wrong_catalogue=False):
    def respond(request):
        path = request.url.path
        if request.url.host == "lab.example":
            if path == "/wimp/":
                return httpx.Response(200, text='<meta http-equiv="refresh" content="0;url=https://tool.example">')
            return httpx.Response(200, text='<a href="https://tool.example">WIMP</a><a href="https://tool.example">WIMP footer</a>')
        if redirect_app and path == "/readyz":
            return httpx.Response(302, headers={"location": "https://lab.example/"})
        if path == "/healthz":
            return httpx.Response(200, json={"ok": True})
        if path == "/readyz":
            return httpx.Response(200, json={"ok": True, "release_id": "test"})
        if path == "/api/v1/release":
            return httpx.Response(200, json={"release_id": "test", "staging": False, "dataset_count": 1,
                                            "datasets": [{"publication_status": "published"}], "gene_count": 1})
        if path == "/":
            return httpx.Response(200, text='Where Is My Protein?<script src="/app.js"></script>')
        if path == "/app.js":
            return httpx.Response(200, content=b"/* frontend fixture */", headers={"content-type": "text/javascript"})
        if path.endswith(".bin"):
            data = dict(release_id="old" if wrong_catalogue else "test", genes=[["gene", "Zm", "test gene", []]])
            return httpx.Response(200, content=gzip.compress(json.dumps(data).encode()))
        if path == "/api/v1/evidence":
            ids = json.loads(request.content)["identifiers"]
            return httpx.Response(200, json=dict(release_id="test", staging=False,
                results=[dict(input=i, status="resolved", points=[{"observation_id": "shared:2"}]) for i in ids]))
        if path == "/api/v1/export":
            text = "release_id,observation_id\ntest,shared:2\n" + ("test,shared:2\n" if duplicate_csv else "")
            return httpx.Response(200, text=text)
        raise AssertionError(path)
    return httpx.Client(transport=httpx.MockTransport(respond), follow_redirects=True)


def test_public_launch_checks_include_main_navigation_and_deduplicated_shared_observations():
    with fixture_server() as client:
        checks = launch.verify(client, "https://tool.example", "test", "https://lab.example")
    assert len(checks) == 5


@pytest.mark.parametrize("options,reason", [
    ({"duplicate_csv": True}, "CSV source rows"),
    ({"redirect_app": True}, "another origin"),
    ({"wrong_catalogue": True}, "catalogue release"),
])
def test_launch_gate_rejects_partial_or_misrouted_deployments(options, reason):
    with fixture_server(**options) as client, pytest.raises(ValueError, match=reason):
        launch.verify(client, "https://tool.example", "test")
