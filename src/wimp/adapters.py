"""Explicit, side-effect-free published-data adapters. No source code is executed."""

import math
import re

import xlrd

from .bezrutczyk import METADATA as BEZRUTCZYK_METADATA, observation as bezrutczyk_observation
from .policies import load_policy

# key, label, cache, species, assay, metric, sample design, test rule
SPECS = [
    ("chote_rna", "Chotewutmontri and Barkan 2021 RNA-seq", "chote", "Zm", "RNA", "RPKM", "3M/3BS", "DESeq2 FDR < 0.05"),
    (
        "chote_ribo",
        "Chotewutmontri and Barkan 2021 Ribo-seq",
        "chote",
        "Zm",
        "Ribo",
        "footprint RPKM",
        "3M/3BS",
        "DESeq2 FDR < 0.05",
    ),
    (
        "denton",
        "Denton 2017",
        "denton",
        "Zm",
        "RNA",
        "TPM",
        "5 gradient slices",
        "At least 3/5 slices FDR < 0.05; slices are not replicates",
    ),
    (
        "borba_6h",
        "Borba 2023 (6 h)",
        "borba_6h",
        "Zm",
        "RNA",
        "TPM",
        "3M/3BS",
        "DESeq2 padj < 0.01; significant-only test list",
    ),
    (
        "borba_10h",
        "Borba 2023 (10 h)",
        "borba_10h",
        "Zm",
        "RNA",
        "TPM",
        "3M/3BS",
        "DESeq2 padj < 0.01; significant-only test list",
    ),
    (
        "tausta_m1cm",
        "Tausta 2014 (−1 cm)",
        "tausta_m1cm",
        "Zm",
        "RNA",
        "TPM",
        "2M/2BS",
        "Denton reanalysis edgeR FDR < 0.05",
    ),
    (
        "tausta_p4cm",
        "Tausta 2014 (+4 cm)",
        "tausta_p4cm",
        "Zm",
        "RNA",
        "TPM",
        "2M/2BS",
        "Denton reanalysis edgeR FDR < 0.05",
    ),
    ("tausta_p9cm", "Tausta 2014 (+9 cm, leaf tip)", None, "Zm", "RNA", "TPM", "2M/2BS",
     "Denton reanalysis edgeR FDR < 0.05"),
    ("li", "Li 2010", "li_denton", "Zm", "RNA", "TPM", "2M/2BS", "No comparable test; values from Denton reanalysis"),
    (
        "chang_d",
        "Chang 2012 (Denton reanalysis)",
        "chang_denton",
        "Zm",
        "RNA",
        "TPM",
        "1M/1BS",
        "No significance used; n=1",
    ),
    (
        "chang_j",
        "Chang 2012 (John 2014 reanalysis)",
        "chang_john",
        "Zm",
        "RNA",
        "TPM",
        "unknown",
        "DE-only list; no comparable test",
    ),
    (
        "bez",
        "Bezrutczyk 2021 (scRNA-seq)",
        "bezrutczyk",
        "Zm",
        "Marker",
        "log2 cluster vs others",
        "cells",
        "Marker FDR < 0.05; not direct BS/M",
    ),
    (
        "majeran08",
        "Majeran 2008",
        "majeran08",
        "Zm",
        "Protein",
        "spectral counts",
        "study counts",
        "No per-protein test; limited membrane proteome",
    ),
    (
        "friso",
        "Friso 2010",
        "friso",
        "Zm",
        "Protein",
        "nSAF × 1000",
        "pooled",
        "No per-protein test; retain source effects without clipping",
    ),
    (
        "majeran05",
        "Majeran 2005",
        "majeran2005",
        "Zm",
        "Protein",
        "BS:M ratio",
        "unknown",
        "No per-protein test; 111 soluble proteins",
    ),
    (
        "manandhar",
        "Manandhar-Shrestha 2013",
        "manandhar",
        "Zm",
        "Protein",
        "% spectral counts",
        "2M/3BS",
        "t-test p < 0.05; name-only mapping",
    ),
    ("john", "John 2014", "john", "Sv", "RNA", "CPM", "3M/3BS", "edgeR FDR < 0.05"),
    (
        "calace",
        "Calace 2021",
        "calace",
        "Sv",
        "Protein",
        "normalized abundance",
        "4M/4BS",
        "Perseus p < 0.05 and |log2FC| ≥ 1",
    ),
    ("doring", "Doring 2016", "doring", "Sb", "RNA", "RPKM", "1M/1BS", "q < 0.01; n=1"),
    (
        "emms",
        "Emms 2016",
        "emms",
        "Sb",
        "RNA",
        "TPM (rounded Atlas mean)",
        "3M/3BS means only",
        "No test; rounded Expression Atlas means",
    ),
]
DATASETS = [
    dict(zip(("dataset_id", "label", "cache", "species", "assay", "metric", "sample_design", "test_rule"), s, strict=True))
    for s in SPECS
]
for d in DATASETS:
    d["publication_status"] = "published"
    d["experiment_family"] = (
        "Chang 2012"
        if d["dataset_id"].startswith("chang")
        else "Chotewutmontri and Barkan 2021"
        if d["dataset_id"].startswith("chote")
        else "Borba 2023"
        if d["dataset_id"].startswith("borba")
        else d["label"]
    )
    if d["dataset_id"] == "bez":
        d.update(BEZRUTCZYK_METADATA)


CALACE_CORRECTIONS = {
    ("SEVIR.1G068400", "A0A4U6W5Q6"): 2,
    ("SEVIR.1G202400", "A0A4U6WDF7"): 8,
    ("SEVIR.7G312801", "A0A4U6U0I2"): 76,
    ("SEVIR.2G375800", "A0A4U6W1W4"): 105,
    ("SEVIR.2G059700", "A0A4V6DAU8"): 952,
}
CALACE_NOTE = (
    "A data error in the Perseus results (Calace et al 2021.xlsx) resulted in five q-values "
    "(2, 8, 76, 105 and 952) exceeding the valid range of 0–1. These values were corrected by dividing "
    "them by 1,000, with the corresponding p-values and effect sizes left unchanged."
)
TAUSTA_NOTE = "The leaf-tip M and BS samples were first reported by Li et al. (2010)."

for dataset in DATASETS:
    dataset["note"] = {"calace": CALACE_NOTE, "tausta_p9cm": TAUSTA_NOTE}.get(dataset["dataset_id"])


def tausta_tip(path, dataset, *, policy=None):
    columns = ("M.Section_14_tpm", "BS.Section_14_tpm", "BS.vs.M.Section14_logFC", "BS.vs.M.Section14_FDR")
    with xlrd.open_workbook(str(path), on_demand=True) as book:
        sheet = book.sheet_by_name("Tausta_2014")
        header = sheet.row_values(0)
        indexes = [0, *(header.index(column) for column in columns)]
        fields = ("id", "M_mean", "BS_mean", "log2_BS_M", "FDR")
        for index in range(1, sheet.nrows):
            source = dict(zip(fields, (sheet.cell_value(index, i) for i in indexes), strict=True))
            row = adapt(dataset, source, index + 1, policy=policy)
            row["source_file"] = "Denton 2017.xls"
            yield row


def john_rows(rows, gene_id):
    kept = [row for row in rows if str(gene_id(row) or "").strip()]
    if len(rows) - len(kept) != 1:
        raise ValueError("John 2014 extraction expected exactly one blank gene ID")
    return kept


def number(value):
    try:
        x = float(value)
        return x if math.isfinite(x) else None
    except (ValueError, TypeError):
        return None


def ratio(m, b):
    return round(math.log2(b / m), 2) if m is not None and b is not None and m > 0 and b > 0 else None


def threshold_significance(value, cutoff):
    return ("significant" if value < cutoff else "not_significant") if value is not None else "unavailable"


def adapt_chote(k, r, state, get):
    pre = "rna" if k == "chote_rna" else "ribo"
    state["m"], state["b"], state["mse"], state["bse"] = (
        get(f"{pre}_{x}") for x in ("M_mean", "BS_mean", "M_se", "BS_se")
    )
    state["effect"] = ratio(state["m"], state["b"])
    if r[f"{pre}_cutoff"].lower() == "yes" and get(f"{pre}_fdr") is not None:
        state["effect"], state["q"], state["origin"] = get(f"{pre}_l2"), get(f"{pre}_fdr"), "study_model"
        state["sig"] = "significant" if state["q"] < 0.05 else "not_significant"


def adapt_denton(_k, _r, state, get):
    count = get("n_sig")
    state["sig"] = "unavailable"
    if count is not None and count.is_integer() and 0 <= count <= 5:
        state["sig"] = "significant" if count >= 3 else "not_significant"
    state["q"] = get("min_fdr")


def adapt_borba(_k, _r, state, get):
    q = get("padj")
    state["q"] = q
    if q is not None:
        state["effect"], state["origin"] = get("log2_BS_M_deseq2"), "study_model"
        explicit_flip = state.get("policy", {}).get("borba_sign_flipped_flag", "explicit_true") == "explicit_true"
        state["flipped"] = explicit_flip and state["effect"] is not None  # The source extractor already negated M/BS.
        state["sig"] = ("significant" if q < 0.01 else "not_significant") if 0 <= q <= 1 else "unavailable"
    else:
        state["sig"] = "not_significant"


def adapt_tausta(k, _r, state, get):
    effect, q = get("log2_BS_M"), get("FDR")
    # Section 14 supplies zero/FDR one without either TPM. Model fit is unresolved under exclusion policies.
    exclude_unresolved = state.get("policy", {}).get("tausta_section14_unresolved", "exclude") == "exclude"
    if exclude_unresolved and k == "tausta_p9cm" and state["m"] is None and state["b"] is None and effect == 0 and q == 1:
        effect = None
    state.update(effect=effect, q=q, origin="study_model", sig=threshold_significance(q, 0.05))


def adapt_chang(k, _r, state, get):
    state.update(effect=get("log2_BS_M"), origin="study_model", q=get("FDR" if k == "chang_d" else "padj"))


def adapt_majeran08(_k, r, state, get):
    m, b, v = get("M_sc"), get("BS_sc"), get("ratio")
    state.update(
        m=m, b=b, origin="study_ratio",
        effect=None if (m and b == 0) or (b and m == 0) else ratio(1, v),
    )
    if v is None and not m and not b:
        state["detail"] += "; source text ratio without counts: " + r["ratio"]


def adapt_friso(_k, _r, state, get):
    feat = str(state["feature"])
    normalize_ids = state.get("policy", {}).get("friso_numeric_ids", "normalized_integer") == "normalized_integer"
    if normalize_ids and feat.endswith(".0") and feat[:-2].isdigit():
        state["feature"] = feat[:-2]
    m, b = get("M_nsaf"), get("BS_nsaf")
    # The supplied README says ±3.32, but the actual supplement/cache
    # contains effects from -7.35 to +4.53. Magnitude alone is not censoring.
    state.update(
        m=m * 1000 if m is not None else None,
        b=b * 1000 if b is not None else None,
        effect=get("log2"), origin="study_ratio", clipped=False,
    )


def adapt_majeran05(_k, _r, state, get):
    state.update(effect=ratio(1, get("ratio_BS_M")), origin="study_ratio")


def adapt_manandhar(_k, _r, state, get):
    p = get("p")
    state.update(p=p, sig=threshold_significance(p, 0.05))


def adapt_john(_k, _r, state, get):
    q = get("FDR")
    state.update(effect=get("logFC"), q=q, origin="study_model", sig=threshold_significance(q, 0.05))


def adapt_calace(_k, r, state, get):
    p, q = get("p"), get("q")
    if q is not None and not 0 <= q <= 1:
        key = (str(state["feature"]).upper(), r.get("acc"))
        if CALACE_CORRECTIONS.get(key) != q:
            raise ValueError(f"Undocumented Calace q-value at {key}: {q}")
        q = q / 1000
    state.update(p=p, q=q)
    if p is not None:
        effect = get("diff")
        state.update(
            effect=effect, origin="study_model",
            sig="significant" if p < 0.05 and abs(effect or 0) >= 1 else "not_significant",
        )


def adapt_doring(_k, _r, state, get):
    q, log2 = get("q"), get("log2")
    state.update(
        q=q, flipped=True, origin="study_model", sig=threshold_significance(q, 0.01),
        effect=round(-log2, 2) if log2 is not None and state["m"] and state["b"] else None,
    )


_EXACT_ADAPTERS = {
    "denton": adapt_denton,
    "majeran08": adapt_majeran08,
    "friso": adapt_friso,
    "majeran05": adapt_majeran05,
    "manandhar": adapt_manandhar,
    "john": adapt_john,
    "calace": adapt_calace,
    "doring": adapt_doring,
}
_PREFIX_ADAPTERS = (
    ("chote", adapt_chote),
    ("borba", adapt_borba),
    ("tausta", adapt_tausta),
    ("chang", adapt_chang),
)


def _adapt_study(k, r, state):
    get = lambda key: number(r.get(key))  # noqa: E731
    handler = _EXACT_ADAPTERS.get(k) or next((fn for prefix, fn in _PREFIX_ADAPTERS if k.startswith(prefix)), None)
    if handler is not None:
        handler(k, r, state, get)


def observation_status(m, b, effect):
    if m and b == 0:
        return "M_only"
    if b and m == 0:
        return "BS_only"
    if m == 0 and b == 0:
        return "zero_both"
    return "unavailable" if effect is None else "observed"


def effective_value(status, assay, effect):
    # Keep model value in source_json; both-zero means are not expression evidence.
    return None if status == "zero_both" and assay in ("RNA", "Ribo") else effect


def _sample_counts(k, ds, r):
    sample_match = re.match(r"(\d+)M/(\d+)BS", ds["sample_design"])
    n_m, n_bs = (int(sample_match[1]), int(sample_match[2])) if sample_match else (None, None)
    sample_unit = "replicate" if sample_match else ds["sample_design"]
    if k == "denton":
        return 5, 5, "gradient_slice"
    if k == "majeran08":
        m_n, bs_n = number(r.get("M_n")), number(r.get("BS_n"))
        return (int(m_n) if m_n is not None else None, int(bs_n) if bs_n is not None else None, "study_counts")
    return n_m, n_bs, sample_unit


def adapt(ds, r, line, *, policy=None):
    k = ds["dataset_id"]
    if k == "bez":
        return bezrutczyk_observation(r, line)
    resolved_policy = policy if isinstance(policy, dict) else load_policy(policy)
    m, b, mse, bse = (number(r.get(x)) for x in ("M_mean", "BS_mean", "M_se", "BS_se"))
    state = dict(
        m=m, b=b, mse=mse, bse=bse, effect=ratio(m, b), p=None, q=None, sig="not_tested",
        origin="means", semantics="direct", clipped=False, flipped=False,
        feature=r.get("id", r.get("TC", "")), detail=ds["test_rule"], cluster="",
        policy=resolved_policy,
    )
    _adapt_study(k, r, state)
    status = observation_status(state["m"], state["b"], state["effect"])
    effect = effective_value(status, ds["assay"], state["effect"])
    n_m, n_bs, sample_unit = _sample_counts(k, ds, r)
    return dict(
        observation_id=f"{k}:{line}",
        dataset_id=k,
        species=ds["species"],
        feature_id=str(state["feature"]),
        cluster=state["cluster"],
        m=state["m"],
        bs=state["b"],
        m_se=state["mse"],
        bs_se=state["bse"],
        effect=effect,
        metric=ds["metric"],
        sample_design=ds["sample_design"],
        n_m=n_m,
        n_bs=n_bs,
        sample_unit=sample_unit,
        significance=state["sig"],
        p=state["p"],
        q=state["q"],
        effect_origin=state["origin"],
        effect_semantics=state["semantics"],
        clipped=state["clipped"],
        sign_flipped=state["flipped"],
        status=status,
        detail=state["detail"],
        source_file=f"{ds['cache']}.csv",
        source_row=line,
        source_json=__import__("json").dumps(r, ensure_ascii=False),
        summary_eligible=effect is not None and state["semantics"] == "direct" and not state["clipped"] and status == "observed",
    )
