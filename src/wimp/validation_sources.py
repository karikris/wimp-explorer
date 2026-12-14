"""Independent readers for supplied study tables, never production caches/adapters.

Column selections are explicit and retained as audit provenance. These readers
verify the stated import convention, not the biological validity of a study.
"""

import math
from functools import lru_cache
from pathlib import Path

import pandas as pd


FILES = {
    "chote_rna": ("Chowtewutmontri 2023.xlsx", "S12; S13"),
    "chote_ribo": ("Chowtewutmontri 2023.xlsx", "S12; S5"),
    "denton": ("Denton 2017.xls", "Denton_2016"),
    "borba_6h": ("Datasets/Borba et al 2023/Borba et al 2023.xlsx", "Supp_Table2; Supp_Table3"),
    "borba_10h": ("Datasets/Borba et al 2023/Borba et al 2023.xlsx", "Supp_Table2; Supp_Table3"),
    "tausta_m1cm": ("Denton 2017.xls", "Tausta_2014"),
    "tausta_p4cm": ("Denton 2017.xls", "Tausta_2014"),
    "tausta_p9cm": ("Denton 2017.xls", "Tausta_2014"),
    "li": ("Denton 2017.xls", "Li_2010"),
    "chang_d": ("Denton 2017.xls", "Chang_2012"),
    "chang_j": ("Datasets/John et al 2014/John et al 2014.xlsx", "maizemesophyll; maizebundlesheath"),
    "bez": ("Datasets/Bezrytczyk et al 2021/Bezrutczyk_2021_re-analysis.xlsx", "Data_BS_vs_M"),
    "majeran08": ("Majeran et al 2008/SupplementalTables1-2-3-4-5-6-7-8-revised.xls", "supplemental table 7"),
    "friso": ("Frisio et al 2010/152694supplemental_tables-submit.xls", "Supplemental-table_3"),
    "majeran05": ("Datasets/Majeran et al 2005/Majeran et al 2005.xlsx", "Sheet1"),
    "manandhar": ("Datasets/Manandhar-Shrestha et al 2013/Manandhar-Shrestha et al 2013.XLSX", "Sheet1"),
    "john": ("Denton 2017.xls", "John_2014"),
    "calace": ("Calace et al 2021.xlsx", "Perseus output; Raw data"),
    "doring": ("Doring et al 2016 Sorghum supplemental.xlsx", "Tabelle1"),
    "emms": ("Datasets/Emms et al 2016/Emms et al 2016 .tpmss.tsv", "TSV"),
}
CONVENTIONS = {
    "chote_rna": "S13 Our RNA-seq log2 BS/M when cutoff yes and FDR supplied; otherwise log2 of S12 means",
    "chote_ribo": "S5 log2 BS/M when cutoff yes and FDR supplied; otherwise log2 of S12 means",
    "denton": "log2(BS/M), means over five gradient slices, not biological replicates",
    "borba_6h": "Source DE log2 M/BS negated once; otherwise log2(BS/M) from TPM means; 6 h",
    "borba_10h": "Source DE log2 M/BS negated once; otherwise log2(BS/M) from TPM means; 10 h",
    "tausta_m1cm": "Denton reanalysis BS.vs.M.Section4_logFC retained",
    "tausta_p4cm": "Denton reanalysis BS.vs.M.Section9_logFC retained",
    "tausta_p9cm": "Denton reanalysis BS.vs.M.Section14_logFC retained",
    "li": "log2(BS/M) from Denton reanalysis section 14 TPM; not the original Li DE list",
    "chang_d": "Denton reanalysis BS.vs.M_logFC retained",
    "chang_j": "John reanalysis Log2FoldChange(BS/M) retained",
    "bez": "Workbook log2_BS_over_M retained directly for all tested genes; untested genes retain detection status",
    "majeran08": "log2 of study BS/M ratio, not ratio of spectral counts",
    "friso": "Published log2(BS/M) NSAF retained, with no inferred magnitude clipping",
    "majeran05": "log2 of Total Average BS:M Ratio",
    "manandhar": "log2(BS/M) of source replicate means, not mean replicate ratios",
    "john": "Denton reanalysis BS.vs.M_logFC retained; CPM from complete library totals",
    "calace": "Perseus Difference BS_M retained when p supplied, otherwise abundance-mean log2(BS/M); PC01-04 BS",
    "doring": "Published log2 M/BS negated once; one-sided means have no finite effect",
    "emms": "log2(BS/M) of rounded Atlas TPM; blank treated as zero under supplied import convention",
}


def finite(value):
    try:
        result = float(value)
        return result if math.isfinite(result) else None
    except (ValueError, TypeError):
        return None


def log_ratio(m, bs):
    return round(math.log(bs / m, 2), 2) if m is not None and bs is not None and m > 0 and bs > 0 else None


def moments(frame, columns):
    block = frame[columns].apply(pd.to_numeric, errors="coerce")
    # Reproduce the documented nominal-design denominator. Missing replicate
    # counts are separately reported: agreement does not endorse that choice.
    return block.mean(axis=1), block.std(axis=1, ddof=1) / math.sqrt(len(columns)), block.notna().sum(axis=1)


class SourceReader:
    def __init__(self, root, *, exclude_unresolved_section14=False):
        self.exclude_unresolved_section14 = exclude_unresolved_section14
        self.root = Path(root)

        self.sheet = lru_cache(maxsize=16)(self._sheet)

    def _sheet(self, file, name=0, header=0):
        # Read only the requested sheet of the large compilation.
        return pd.read_excel(self.root / file, sheet_name=name, header=header)

    def rows(self, ds):
        file, sheet = FILES[ds]
        out = []

        def add(feature, row, values, *, tab=sheet, columns="", cluster="", partial_replicates=False):
            out.append(
                dict(
                    feature_id="" if pd.isna(feature) else str(feature).strip(),
                    cluster=cluster,
                    sheet=tab,
                    source_row=int(row),
                    source_columns=columns,
                    values=values,
                    partial_replicates=bool(partial_replicates),
                )
            )

        if ds.startswith("chote"):
            df = self.sheet(file, "S12", None)
            model_sheet, start, model_cols = ("S13", 0, (1, 2, 3)) if ds.endswith("rna") else ("S5", 0, (7, 8, 9))
            model = self.sheet(file, model_sheet, None)
            model = {str(r[0]): (i + 1, r) for i, r in model.iterrows() if str(r[0]).startswith("Zm")}
            cols = (
                (list(range(19, 22)), list(range(22, 25)))
                if ds.endswith("rna")
                else (list(range(7, 10)), list(range(10, 13)))
            )
            ms, se_m, nm = moments(df, cols[0])
            bs, se_b, nb = moments(df, cols[1])
            for i, r in df.iterrows():
                if not str(r[0]).startswith("Zm"):
                    continue
                effect = log_ratio(finite(ms[i]), finite(bs[i]))
                model_row = None
                if str(r[0]) in model:
                    model_row, v = model[str(r[0])]
                    if str(v[model_cols[0]]).lower() == "yes" and finite(v[model_cols[2]]) is not None:
                        effect = finite(v[model_cols[1]])
                add(
                    r[0],
                    i + 1,
                    dict(m=finite(ms[i]), bs=finite(bs[i]), m_se=finite(se_m[i]), bs_se=finite(se_b[i]), effect=effect),
                    columns=f"S12 zero-based columns {cols}; {model_sheet} row {model_row}, columns {model_cols}",
                    partial_replicates=nm[i] < 3 or nb[i] < 3,
                )
        elif ds in {"denton", "tausta_m1cm", "tausta_p4cm", "tausta_p9cm", "li", "chang_d", "john"}:
            df = self.sheet(file, sheet)
            if ds == "denton":
                mc = [f"M.Slice_{i}_tpm" for i in range(1, 6)]
                bc = [f"BS.Slice_{i}_tpm" for i in range(1, 6)]
            elif ds == "john":
                df = df.copy()
                for c in [f"{ct}.{i}_counts" for ct in ("M", "BS") for i in (1, 2, 3)]:
                    values = pd.to_numeric(df[c], errors="coerce")
                    df[c] = values / values.sum() * 1e6
                mc = [f"M.{i}_counts" for i in (1, 2, 3)]
                bc = [f"BS.{i}_counts" for i in (1, 2, 3)]
            else:
                section = "4" if ds == "tausta_m1cm" else "9" if ds == "tausta_p4cm" else "14"
                mc = ["M_tpm"] if ds == "chang_d" else [f"M.Section_{section}_tpm"]
                bc = ["BS_tpm"] if ds == "chang_d" else [f"BS.Section_{section}_tpm"]
            ms, sm, nm = moments(df, mc)
            bs, sb, nb = moments(df, bc)
            for i, r in df.iterrows():
                if ds == "john" and pd.isna(r.iloc[0]):
                    continue
                effect = log_ratio(finite(ms[i]), finite(bs[i]))
                model = (
                    "BS.vs.M_logFC"
                    if ds in {"john", "chang_d"}
                    else f"BS.vs.M.Section{section}_logFC"
                    if ds.startswith("tausta")
                    else None
                )
                if model:
                    effect = finite(r[model])
                if (self.exclude_unresolved_section14 and ds == "tausta_p9cm"
                        and nm[i] == 0 and nb[i] == 0 and effect == 0 and finite(r["BS.vs.M.Section14_FDR"]) == 1):
                    effect = None
                values = dict(m=finite(ms[i]), bs=finite(bs[i]), effect=effect)
                if ds in {"john", "denton"}:
                    values.update(m_se=finite(sm[i]), bs_se=finite(sb[i]))
                add(
                    r.iloc[0],
                    i + 2,
                    values,
                    columns=f"{mc}; {bc}; model={model}",
                    partial_replicates=nm[i] < len(mc) or nb[i] < len(bc),
                )
        elif ds.startswith("borba"):
            df = self.sheet(file, "Supp_Table2", 1)
            de = self.sheet(file, "Supp_Table3", 1)
            time = 6 if ds.endswith("6h") else 10
            ids = set(df["Gene identifier"].astype(str))
            models = {}
            for i, r in de.iterrows():
                if r["Time-point"] != time:
                    continue
                raw = str(r["Gene identifier"])
                key = raw if raw in ids else raw[:-1]
                if key not in ids or key in models:
                    raise ValueError("Borba source identifier restoration is ambiguous")
                models[key] = (i + 3, r)
            mc = [f"M{time}-{i}" for i in (1, 2, 3)]
            bc = [f"BS{time}-{i}" for i in (1, 2, 3)]
            ms, sm, nm = moments(df, mc)
            bs, sb, nb = moments(df, bc)
            for i, r in df.iterrows():
                key = str(r["Gene identifier"])
                effect = log_ratio(finite(ms[i]), finite(bs[i]))
                model_row = None
                if key in models:
                    model_row, v = models[key]
                    if finite(v["p-adj"]) is not None:
                        effect = -float(v["log2FoldChange"])
                add(
                    key,
                    i + 3,
                    dict(m=finite(ms[i]), bs=finite(bs[i]), m_se=finite(sm[i]), bs_se=finite(sb[i]), effect=effect),
                    tab="Supp_Table2",
                    columns=f"{mc}; {bc}; Supp_Table3 row {model_row}, negated log2FoldChange",
                    partial_replicates=nm[i] < 3 or nb[i] < 3,
                )
        elif ds == "chang_j":
            seen = set()
            for tab in ("maizemesophyll", "maizebundlesheath"):
                for i, r in self.sheet(file, tab).iterrows():
                    if r["ID"] in seen:
                        continue
                    seen.add(r["ID"])
                    add(
                        r["ID"],
                        i + 2,
                        dict(
                            m=finite(r["Maize M TPM"]),
                            bs=finite(r["Maize BS TPM"]),
                            effect=finite(r["Log2FoldChange(BS/M)"]),
                        ),
                        tab=tab,
                        columns="Maize M TPM; Maize BS TPM; Log2FoldChange(BS/M); source SD is not SE",
                    )
        elif ds == "bez":
            for i, r in self.sheet(file, sheet).iterrows():
                tested = r["Status"] == "Tested"
                add(
                    r["Gene_ID_B73v4"], i + 2,
                    dict(effect=finite(r["log2_BS_over_M"]) if tested else None,
                         m=finite(r["M_mean_SCT_UMI"]) if tested else None,
                         bs=finite(r["BS_mean_SCT_UMI"]) if tested else None),
                    tab=sheet, cluster="BS vs M (combined)",
                    columns="Gene_ID_B73v4; Status; log2_BS_over_M; M_mean_SCT_UMI; BS_mean_SCT_UMI",
                )
        elif ds == "majeran08":
            for i, r in self.sheet(file, sheet, None).iterrows():
                if i < 2 or not str(r[0]).strip() or pd.isna(r[0]):
                    continue
                m, b = finite(r[13]), finite(r[16])
                effect = log_ratio(1, finite(r[26]))
                if (m and b == 0) or (b and m == 0):
                    effect = None
                add(
                    r[0],
                    i + 1,
                    dict(m=m, bs=b, effect=effect),
                    columns="N: M counts; Q: BS counts; AA: study BS/M ratio",
                )
        elif ds == "friso":
            for i, r in self.sheet(file, sheet, 1).iterrows():
                key = r["best gene model or group id"]
                if pd.isna(key) or str(key) == "":
                    continue
                m, b = finite(r["average M (nSAF)"]), finite(r["average BS (nSAF)"])
                add(
                    key,
                    i + 3,
                    dict(
                        m=None if m is None else m * 1000,
                        bs=None if b is None else b * 1000,
                        effect=finite(r["log2(BS/M) NSAF"]),
                    ),
                    columns="best gene model or group id; average M/BS (nSAF) ×1000; log2(BS/M) NSAF",
                )
        elif ds == "majeran05":
            for i, r in self.sheet(file).iterrows():
                key = " ".join(str(r["ZmGI Accession"]).split())
                add(
                    key,
                    i + 2,
                    dict(effect=log_ratio(1, finite(r["Total Average BS:M Ratio"]))),
                    columns="ZmGI Accession; Total Average BS:M Ratio",
                )
        elif ds == "manandhar":
            df = self.sheet(file, 0, None)
            mc = [4, 5]
            bc = [11, 12, 13]
            ms, sm, nm = moments(df, mc)
            bs, sb, nb = moments(df, bc)
            for i, r in df.iterrows():
                if i < 4 or pd.isna(r[0]) or pd.isna(r[1]):
                    continue
                add(
                    r[0],
                    i + 1,
                    dict(
                        m=finite(ms[i]),
                        bs=finite(bs[i]),
                        m_se=finite(sm[i]),
                        bs_se=finite(sb[i]),
                        effect=log_ratio(finite(ms[i]), finite(bs[i])),
                    ),
                    columns="E:F M replicates; L:N BS replicates",
                    partial_replicates=nm[i] < 2 or nb[i] < 3,
                )
        elif ds == "doring":
            for i, r in self.sheet(file, sheet).iterrows():
                m, b, model = finite(r["M_rpkm"]), finite(r["B_rpkm"]), finite(r["log2(Fold_change)"])
                add(
                    r["locusName"],
                    i + 2,
                    dict(m=m, bs=b, effect=round(-model, 2) if model is not None and m and b else None),
                    columns="M_rpkm; B_rpkm; -log2(Fold_change)",
                )
        elif ds == "emms":
            df = pd.read_csv(self.root / file, sep="\t", comment="#")
            for i, r in df.iterrows():
                if not str(r["Gene ID"]).startswith("SORBI_3"):
                    continue
                m = finite(r["leaf mesophyll"])
                b = finite(r["bundle sheath"])
                m = m if m is not None else 0.0
                b = b if b is not None else 0.0
                add(
                    "Sobic." + r["Gene ID"][7:],
                    i + 1,
                    dict(m=m, bs=b, effect=log_ratio(m, b)),
                    columns="Gene ID; leaf mesophyll; bundle sheath; row is data-row ordinal (comments excluded)",
                )
        elif ds == "calace":
            raw = self.sheet(file, "Raw data").drop_duplicates("Accession").copy()
            po = self.sheet(file, "Perseus output")
            mc = [f"Abundances (Normalized): PC0{i}" for i in (5, 6, 7, 8)]
            bc = [f"Abundances (Normalized): PC0{i}" for i in (1, 2, 3, 4)]
            ms, sm, nm = moments(raw, mc)
            bs, sb, nb = moments(raw, bc)
            lookup = {r["Accession"]: i for i, r in raw.iterrows()}
            tested = set()

            def values(i, effect):
                return dict(m=finite(ms[i]), bs=finite(bs[i]), m_se=finite(sm[i]), bs_se=finite(sb[i]), effect=effect)

            for j, r in po.iterrows():
                acc = r["Accession_Uniprot"]
                tested.add(acc)
                i = lookup.get(acc)
                if i is None:
                    add(
                        r["gen_phytozome"],
                        j + 2,
                        dict(
                            m=None, bs=None, m_se=None, bs_se=None, effect=finite(r["Student's T-test Difference BS_M"])
                        ),
                        tab="Perseus output",
                        columns="Accession unmatched in Raw data",
                    )
                    continue
                add(
                    r["gen_phytozome"],
                    j + 2,
                    values(i, finite(r["Student's T-test Difference BS_M"])),
                    tab="Perseus output",
                    columns=f"Perseus Difference BS_M; Raw data row {i + 2}; PC05-08 M / PC01-04 BS",
                    partial_replicates=nm[i] < 4 or nb[i] < 4,
                )
            for i, r in raw.iterrows():
                import re

                match = re.search(r"GN=SEVIR_(\w+?)v2", str(r["Description"]))
                if r["Accession"] not in tested and match:
                    add(
                        "Sevir." + match[1],
                        i + 2,
                        values(i, log_ratio(finite(ms[i]), finite(bs[i]))),
                        tab="Raw data",
                        columns="PC05-08 M / PC01-04 BS; excluded from Perseus",
                        partial_replicates=nm[i] < 4 or nb[i] < 4,
                    )
        else:
            raise ValueError(f"No independent reader for {ds}")
        # RNA rows with zero expression have no plotted effect even when a model
        # reports a fold change. This is the documented inclusion rule.
        for row in out:
            v = row["values"]
            if (
                ds not in {"majeran08", "friso", "majeran05", "manandhar", "calace", "bez"}
                and v.get("m") == 0
                and v.get("bs") == 0
            ):
                v["effect"] = None
        return out
