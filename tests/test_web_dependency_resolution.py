"""Only a demonstrated viewer incompatibility may trigger a new npm selection."""

from pathlib import Path

import pytest


@pytest.fixture
def resolver(monkeypatch):
    monkeypatch.syspath_prepend(str(Path(__file__).resolve().parents[1] / "scripts"))
    import resolve_web_dependencies
    return resolve_web_dependencies


def test_only_viewer_diagnostics_can_trigger_fallback(resolver):
    viewer = "src/scripts/alignment-export.ts:3:5 - error ts(2551): Missing property on MsaViewModel."
    unrelated = "src/pages/index.astro:4:12 - error ts(2307): Cannot find module 'missing'."
    assert resolver.viewer_failure("check", viewer + "\n- 1 error\n")
    assert not resolver.viewer_failure("check", viewer + "\n" + unrelated + "\n- 2 errors\n")
    assert not resolver.viewer_failure("check", viewer + "\n- 3 errors\n")
    assert not resolver.viewer_failure("build", "Cannot read the release catalogue")
    assert resolver.viewer_failure("build", "[wimp-msa-canvas] Check the JBrowseMSA overview raster")


def test_retries_preserve_floor_and_try_newest_release_in_each_major_first(resolver):
    releases = ["9.9.9", "11.2.0", "11.3.1", "12.0.0", "12.1.0", "13.4.0", "14.0.0-beta.1"]
    assert resolver.alternatives(releases, "11.2.0", "13.4.0", "11.2.0") == [
        "12.1.0", "11.3.1", "12.0.0", "11.2.0",
    ]


def test_incompatible_viewer_can_leave_previous_installation_intact(tmp_path, monkeypatch, resolver):
    web, work = tmp_path / "web", tmp_path / "work"
    web.mkdir()
    work.mkdir()
    for name in ("node_modules", "dist"):
        (web / name).mkdir()
        (web / name / "prior.txt").write_text("original")
    (work / "node_modules").mkdir()
    monkeypatch.setattr(resolver, "WEB", web)
    with pytest.raises(FileNotFoundError):
        resolver.install_outputs(work)
    assert all((web / name / "prior.txt").read_text() == "original" for name in ("node_modules", "dist"))
