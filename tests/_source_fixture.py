"""Self-contained minimal source-to-release fixture builder for build, wheel, policy, and alias tests."""

from __future__ import annotations

import csv
import gzip
import hashlib
import struct
from pathlib import Path

import openpyxl

from wimp.bezrutczyk import SHEET as BEZ_SHEET, WORKBOOK as BEZ_WORKBOOK


def _biff_record(record_type: int, payload: bytes) -> bytes:
    return struct.pack("<HH", record_type, len(payload)) + payload


def write_biff5_xls(path: Path, sheet_name: str, rows: list[list[object]]) -> None:
    """Write a minimal BIFF5 .xls workbook directly readable by xlrd.open_workbook()."""
    bof_wb = _biff_record(0x0809, struct.pack("<HHHH", 0x0500, 0x0005, 0x0000, 0x0000))
    codepage = _biff_record(0x0042, struct.pack("<H", 1252))
    name_bytes = sheet_name.encode("latin-1")
    eof = _biff_record(0x000A, b"")
    bs_header_len = 4 + 4 + 2 + 1 + len(name_bytes)
    sheet_offset = len(bof_wb) + len(codepage) + bs_header_len + len(eof)
    boundsheet = _biff_record(0x0085, struct.pack("<IHB", sheet_offset, 0, len(name_bytes)) + name_bytes)

    sheet_recs = [_biff_record(0x0809, struct.pack("<HHHH", 0x0500, 0x0010, 0x0000, 0x0000))]
    for r_idx, row in enumerate(rows):
        for c_idx, val in enumerate(row):
            if val is None or val == "":
                continue
            if isinstance(val, (int, float)) and not isinstance(val, bool):
                sheet_recs.append(_biff_record(0x0203, struct.pack("<HHHd", r_idx, c_idx, 0, float(val))))
            else:
                text = str(val).encode("latin-1")
                sheet_recs.append(_biff_record(0x0204, struct.pack("<HHHH", r_idx, c_idx, 0, len(text)) + text))
    sheet_recs.append(eof)
    path.parent.mkdir(parents=True, exist_ok=True)
    path.write_bytes(bof_wb + codepage + boundsheet + eof + b"".join(sheet_recs))


def _write_csv(path: Path, fieldnames: list[str], rows: list[dict[str, object]]) -> None:
    path.parent.mkdir(parents=True, exist_ok=True)
    with path.open("w", newline="", encoding="utf-8") as handle:
        writer = csv.DictWriter(handle, fieldnames=fieldnames)
        writer.writeheader()
        for row in rows:
            writer.writerow(row)


def _write_tsv(path: Path, rows: list[list[str]]) -> None:
    path.parent.mkdir(parents=True, exist_ok=True)
    with path.open("w", newline="", encoding="utf-8") as handle:
        writer = csv.writer(handle, delimiter="\t")
        writer.writerows(rows)


def create_source_fixture(
    root: Path,
    *,
    extra_friso_rows: list[dict[str, object]] | None = None,
    extra_denton_rows: list[dict[str, object]] | None = None,
    extra_li_rows: list[dict[str, object]] | None = None,
    extra_genes: dict[str, list[list[str]]] | None = None,
) -> dict[str, object]:
    """Create a complete minimal WIMP source tree exercising every adapter, crosswalk, proteome, and curated gene."""
    root.mkdir(parents=True, exist_ok=True)
    work = root / "thylakoid_scan/work"
    proteomes = root / "thylakoid_scan/proteomes"
    cache = root / "scripts/cache"
    proteomes.mkdir(parents=True, exist_ok=True)

    species_genes = {
        "Zm": [
            ["id", "chrom", "description"],
            ["Zm00001d046170", "9", "Phosphoenolpyruvate carboxylase 1"],
            ["Zm00001d031850", "1", "Proton gradient regulation 5"],
            ["Zm00001d000001", "1", "Tausta Section 14 unresolved fixture locus"],
            ["ZemaCp032", "Pt", "Rubisco large subunit (rbcL)"],
        ],
        "Sv": [
            ["id", "chrom", "description"],
            ["SEVIR.1G068400", "1", "Aldehyde dehydrogenase 5F1"],
            ["SEVIR.6G259600", "6", "Proton gradient regulation 5"],
        ],
        "Sb": [
            ["id", "chrom", "description"],
            ["Sobic.001G000100", "1", "Sorghum test locus"],
        ],
    }
    if extra_genes:
        for sp, rows in extra_genes.items():
            species_genes[sp].extend(rows)

    proteome_digests: dict[str, str] = {}
    for sp, rows in species_genes.items():
        _write_tsv(work / f"{sp}_genes.tsv", rows)
        fasta_path = proteomes / f"{sp}_fixture.pep.fa.gz"
        lines = []
        for row in rows[1:]:
            gid = row[0]
            lines.append(f">{gid}_P001 gene:{gid}\nMPEPTIDESEQ\n")
        with gzip.open(fasta_path, "wt", encoding="utf-8") as handle:
            handle.write("".join(lines))
        proteome_digests[fasta_path.name] = hashlib.sha256(fasta_path.read_bytes()).hexdigest()

    # B73 v3 <-> v4 crosswalks (including one AF accession mapping)
    _write_tsv(cache / "B73v3_to_B73v4.tsv", [
        ["GRMZM2G083841", "Zm00001d046170"],
        ["AF000001.1_FG001", "Zm00001d031850"],
    ])
    _write_tsv(cache / "B73v4_to_B73v3.tsv", [
        ["Zm00001d046170", "GRMZM2G083841"],
        ["Zm00001d031850", "AF000001.1_FG001"],
    ])

    # Cross-species_M-vs-BS_expression.xlsx (M vs BS Summary)
    summary_wb = openpyxl.Workbook()
    ws = summary_wb.active
    ws.title = "M vs BS Summary"
    for _ in range(4):
        ws.append(["Header"] + [""] * 15)
    ws.append(["PGR5"] + [""] * 15)
    ws.append(["", "Denton 2017", "", "Zm00001d031850", "*", "", "", "", "", "", "", "", "", "", "", "Fixture PGR5"])
    summary_wb.save(root / "Cross-species_M-vs-BS_expression.xlsx")

    # Bezrutczyk workbook
    bez_path = root / BEZ_WORKBOOK
    bez_path.parent.mkdir(parents=True, exist_ok=True)
    bez_wb = openpyxl.Workbook()
    bws = bez_wb.active
    bws.title = BEZ_SHEET
    bws.append([
        "Gene_ID_B73v4", "Status", "log2_BS_over_M", "M_mean_SCT_UMI", "BS_mean_SCT_UMI",
        "BS_pct_cells_detected", "M_pct_cells_detected", "Published_description",
    ])
    bws.append(["Zm00001d046170", "Tested", -2.5, 40.0, 7.0, 0.2, 0.9, "PEPC1"])
    bez_wb.save(bez_path)
    bez_sha256 = hashlib.sha256(bez_path.read_bytes()).hexdigest()

    # Denton 2017.xls (Tausta_2014 sheet) — includes 1 observed row + 1 Section 14 unresolved row
    write_biff5_xls(root / "Denton 2017.xls", "Tausta_2014", [
        ["Gene", "M.Section_14_tpm", "BS.Section_14_tpm", "BS.vs.M.Section14_logFC", "BS.vs.M.Section14_FDR"],
        ["Zm00001d046170", 100.0, 25.0, -2.0, 0.001],
        ["Zm00001d000001", "", "", 0.0, 1.0],
    ])

    # Study CSV caches
    _write_csv(cache / "chote.csv", [
        "id", "rna_M_mean", "rna_BS_mean", "rna_M_se", "rna_BS_se", "rna_cutoff", "rna_l2", "rna_fdr",
        "ribo_M_mean", "ribo_BS_mean", "ribo_M_se", "ribo_BS_se", "ribo_cutoff", "ribo_l2", "ribo_fdr",
    ], [{
        "id": "Zm00001d046170", "rna_M_mean": 100, "rna_BS_mean": 25, "rna_M_se": 2, "rna_BS_se": 1,
        "rna_cutoff": "yes", "rna_l2": -2.0, "rna_fdr": 0.001,
        "ribo_M_mean": 80, "ribo_BS_mean": 20, "ribo_M_se": 2, "ribo_BS_se": 1,
        "ribo_cutoff": "yes", "ribo_l2": -2.0, "ribo_fdr": 0.002,
    }])

    denton_rows = [
        {"id": "Zm00001d046170", "M_mean": 120, "BS_mean": 30, "M_se": 3, "BS_se": 1, "n_sig": 5, "min_fdr": 0.0001},
        {"id": "Zm00001d031850", "M_mean": 10, "BS_mean": 40, "M_se": 1, "BS_se": 2, "n_sig": 4, "min_fdr": 0.001},
    ]
    if extra_denton_rows:
        denton_rows.extend(extra_denton_rows)
    _write_csv(cache / "denton.csv", ["id", "M_mean", "BS_mean", "M_se", "BS_se", "n_sig", "min_fdr"], denton_rows)

    _write_csv(cache / "borba_6h.csv", ["id", "M_mean", "BS_mean", "log2_BS_M_deseq2", "padj"], [
        {"id": "Zm00001d046170", "M_mean": 90, "BS_mean": 22, "log2_BS_M_deseq2": -2.03, "padj": 0.0005},
    ])
    _write_csv(cache / "borba_10h.csv", ["id", "M_mean", "BS_mean", "log2_BS_M_deseq2", "padj"], [
        {"id": "Zm00001d046170", "M_mean": 95, "BS_mean": 20, "log2_BS_M_deseq2": -2.25, "padj": 0.0002},
    ])
    _write_csv(cache / "tausta_m1cm.csv", ["id", "M_mean", "BS_mean", "log2_BS_M", "FDR"], [
        {"id": "Zm00001d046170", "M_mean": 60, "BS_mean": 30, "log2_BS_M": -1.0, "FDR": 0.01},
    ])
    _write_csv(cache / "tausta_p4cm.csv", ["id", "M_mean", "BS_mean", "log2_BS_M", "FDR"], [
        {"id": "Zm00001d046170", "M_mean": 80, "BS_mean": 20, "log2_BS_M": -2.0, "FDR": 0.005},
    ])
    li_rows = [{"id": "Zm00001d046170", "M_mean": 50, "BS_mean": 12.5, "acc": "ARCH_ONLY_ACC"}]
    if extra_li_rows:
        li_rows.extend(extra_li_rows)
    _write_csv(cache / "li_denton.csv", ["id", "M_mean", "BS_mean", "acc"], li_rows)
    _write_csv(cache / "chang_denton.csv", ["id", "M_mean", "BS_mean", "log2_BS_M", "FDR"], [
        {"id": "Zm00001d046170", "M_mean": 40, "BS_mean": 10, "log2_BS_M": -2.0, "FDR": 0.01},
    ])
    _write_csv(cache / "chang_john.csv", ["id", "M_mean", "BS_mean", "log2_BS_M", "padj"], [
        {"id": "Zm00001d046170", "M_mean": 40, "BS_mean": 10, "log2_BS_M": -2.0, "padj": 0.01},
    ])
    _write_csv(cache / "majeran08.csv", ["id", "M_sc", "BS_sc", "ratio", "M_n", "BS_n", "AT"], [
        {"id": "NP_043033", "M_sc": 10, "BS_sc": 40, "ratio": 4.0, "M_n": 3, "BS_n": 3, "AT": "ATCG00490"},
    ])

    friso_rows = [
        {"id": "8.0", "group": "Zm00001d046170; ATCG00490", "M_nsaf": 0.013, "BS_nsaf": 0.031, "log2": 1.22, "acc": ""},
    ]
    if extra_friso_rows:
        friso_rows.extend(extra_friso_rows)
    _write_csv(cache / "friso.csv", ["id", "group", "M_nsaf", "BS_nsaf", "log2", "acc"], friso_rows)

    _write_csv(cache / "majeran2005.csv", ["id", "ratio_BS_M", "AT"], [
        {"id": "TC233714", "ratio_BS_M": 2.0, "AT": "ATCG00490"},
    ])
    _write_csv(cache / "manandhar.csv", ["id", "M_mean", "BS_mean", "p"], [
        {"id": "Zm00001d046170", "M_mean": 20, "BS_mean": 5, "p": 0.02},
    ])
    # John requires exactly one blank gene ID row.
    _write_csv(cache / "john.csv", ["id", "M_mean", "BS_mean", "logFC", "FDR"], [
        {"id": "Sevir.1G068400", "M_mean": 50, "BS_mean": 25, "logFC": -1.0, "FDR": 0.01},
        {"id": "", "M_mean": 0, "BS_mean": 0, "logFC": 0, "FDR": 1},
    ])
    _write_csv(cache / "calace.csv", ["id", "acc", "p", "q", "diff", "M_mean", "BS_mean"], [
        {"id": "Sevir.1G068400", "acc": "A0A4U6W5Q6", "p": 0.00446, "q": 2, "diff": -0.8, "M_mean": 13.7, "BS_mean": 7.9},
    ])
    _write_csv(cache / "doring.csv", ["id", "M_mean", "BS_mean", "log2", "q"], [
        {"id": "Sobic.001G000100", "M_mean": 40, "BS_mean": 10, "log2": 2.0, "q": 0.001},
    ])
    _write_csv(cache / "emms.csv", ["id", "M_mean", "BS_mean"], [
        {"id": "Sobic.001G000100", "M_mean": 32, "BS_mean": 8},
    ])

    return {
        "source": root,
        "bez_sha256": bez_sha256,
        "proteome_digests": proteome_digests,
    }
