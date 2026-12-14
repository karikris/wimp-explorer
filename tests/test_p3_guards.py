"""Regression guards for P3 polish, SEO, OG social image and developer ergonomics (#17-#18)."""

from pathlib import Path
import struct
import subprocess
import tomllib

import openpyxl
import pytest

from wimp import bezrutczyk, nix_workbook
from wimp.php_bundle import PUBLIC

ROOT = Path(__file__).resolve().parents[1]


def test_head_canonical_og_image_and_charset_order():
    site_head = (ROOT / "web/src/components/SiteHead.astro").read_text(encoding="utf-8")
    markup = site_head.split("---", 2)[2].lstrip()
    assert markup.startswith('<meta charset="utf-8" />')
    assert "Astro.site" in site_head
    assert '<link rel="canonical" href={canonical} />' in site_head
    for meta in (
        'property="og:image"',
        'property="og:image:width" content="1200"',
        'property="og:image:height" content="630"',
        'property="og:url"',
        'name="twitter:card" content="summary_large_image"',
        'name="twitter:image"',
    ):
        assert meta in site_head

    bake = (ROOT / "web/scripts/bake-landing.mjs").read_text(encoding="utf-8")
    assert "head.querySelector('meta[charset]')" in bake
    assert "charset.after(bootstrap, style)" in bake

    og_path = ROOT / "web/public/images/og-landing-dot-plot.png"
    assert og_path.is_file()
    raw = og_path.read_bytes()
    assert raw[:8] == b"\x89PNG\r\n\x1a\n"
    width, height = struct.unpack(">II", raw[16:24])
    assert (width, height) == (1200, 630)
    assert len(raw) < 300_000
    assert "images/og-landing-dot-plot.png" in PUBLIC


def test_cwd_independent_node_validation_scripts(tmp_path):
    for script in ("validation_plot.mjs", "validation_visible_csv.mjs"):
        res = subprocess.run(
            ["node", str(ROOT / "scripts" / script)],
            cwd=tmp_path,
            capture_output=True,
            text=True,
            check=False,
        )
        assert res.returncode == 0, res.stderr


def test_explorer_summary_card_and_selection_warning_guards():
    explorer = (ROOT / "web/src/scripts/explorer.ts").read_text(encoding="utf-8")
    assert "function summaryCard(result:Result,tests?:DatasetTests)" in explorer
    assert "const stats=result.summary.tests??tests;" in explorer
    assert "summaryCard(r,tests)" in explorer
    assert "let selectionWarning='';" in explorer
    assert "const warning=selectionWarning?selectionWarning+' ':'';" in explorer


def test_plot_labels_php_constructor_closes_file_on_error():
    php = (ROOT / "hosting/shared/plot-labels.php").read_text(encoding="utf-8")
    ctor = php.split("public function __construct", 1)[1].split("public function __destruct", 1)[0]
    assert "try {" in ctor
    assert "catch (\\Throwable" in ctor
    assert "fclose($this->file);" in ctor


def test_scripts_use_resolved_executables_and_ruff_config_matches_ci():
    qualify = (ROOT / "scripts/qualify_browser_release.py").read_text(encoding="utf-8")
    assert '["node",' not in qualify
    assert 'executable("node")' in qualify

    pyproject = tomllib.loads((ROOT / "pyproject.toml").read_text(encoding="utf-8"))
    selected = set(pyproject["tool"]["ruff"]["lint"]["select"])
    assert {"S", "B", "BLE", "PLW"} <= selected


def test_openpyxl_ragged_rows_in_bezrutczyk_and_nix_workbook(tmp_path):
    cols = ("Gene_ID_B73v4", "Status", "log2_BS_over_M", "M_mean_SCT_UMI", "BS_mean_SCT_UMI", "Extra")
    for mod in (bezrutczyk, nix_workbook):
        assert mod._row_dict(cols, ("G1", "Tested", 1.5), "sheet:2") == {
            "Gene_ID_B73v4": "G1",
            "Status": "Tested",
            "log2_BS_over_M": 1.5,
            "M_mean_SCT_UMI": None,
            "BS_mean_SCT_UMI": None,
            "Extra": None,
        }
        assert mod._row_dict(cols, ("G1", "Tested", 1.5, 1.0, 2.0, None, None), "sheet:2")["Extra"] is None
        with pytest.raises(ValueError, match="Unexpected extra column values"):
            mod._row_dict(cols, ("G1", "Tested", 1.5, 1.0, 2.0, None, "unexpected"), "sheet:2")

    # End-to-end openpyxl read_only=True ragged rows check on both readers.
    bez_xlsx = tmp_path / "bez.xlsx"
    wb = openpyxl.Workbook()
    ws = wb.active
    ws.title = bezrutczyk.SHEET
    ws.append(["Gene_ID_B73v4", "Status", "log2_BS_over_M", "M_mean_SCT_UMI", "BS_mean_SCT_UMI", "Notes"])
    ws.append(["Zm00001d000001", "Not detected"])
    ws.append(["Zm00001d000002", "Tested", 2.25, 1.0, 4.75])
    wb.save(bez_xlsx)
    parsed = bezrutczyk.read_workbook(bez_xlsx)
    assert len(parsed) == 2
    assert parsed[0][1]["Notes"] is None and parsed[0][1]["M_mean_SCT_UMI"] is None
    assert parsed[1][1]["log2_BS_over_M"] == 2.25 and parsed[1][1]["Notes"] is None

    nix_xlsx = tmp_path / "nix.xlsx"
    wb2 = openpyxl.Workbook()
    ws2 = wb2.active
    ws2.title = "Table S1"
    for _ in range(3):
        ws2.append(["preamble"])
    ws2.append(["Protein", "ValA", "ValB", "TrailingNote"])
    ws2.append(["P1", 10.0])
    wb2.save(nix_xlsx)
    ro = openpyxl.load_workbook(nix_xlsx, read_only=True, data_only=True)
    try:
        rows = nix_workbook.table(ro, "Table S1")
    finally:
        ro.close()
    assert rows == [{"Protein": "P1", "ValA": 10.0, "ValB": None, "TrailingNote": None, "_excel_row": 5}]
