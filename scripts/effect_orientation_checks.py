"""Compare evidence from releases that served different effect orientations."""

ARCHIVE_ORIENTATION = "log2(BS/M)"
LEGACY_ORIENTATION = "log2(M/BS)"


def archive_sign(orientation):
    return {ARCHIVE_ORIENTATION: 1, LEGACY_ORIENTATION: -1}[orientation or ARCHIVE_ORIENTATION]


def archive_dataset(dataset):
    if dataset.get("effect_unit") != LEGACY_ORIENTATION:
        return dataset
    return dict(
        dataset,
        effect_unit=ARCHIVE_ORIENTATION,
        effect_column="log2_BS_over_M",
        test_rule=dataset["test_rule"].replace(LEGACY_ORIENTATION, ARCHIVE_ORIENTATION),
    )


def archive_point(point, orientation):
    semantics = point["effect_semantics"]
    if semantics not in {"direct", "XTAIL log2(BS/M TE)", "XTAIL log2(M/BS TE)"}:
        return point
    point = dict(point)
    sign = archive_sign(orientation)
    column = "log2_BS_over_M" if sign == 1 else "log2_M_over_BS"
    if column in point:
        if not (point.pop(column) == point["effect"]):
            raise ValueError("Validation failed: point.pop(column) == point['effect']")
    for field in ("effect", "rna_effect", "ribo_effect"):
        if point.get(field) is not None:
            point[field] *= sign
    if semantics.startswith("XTAIL "):
        point["effect_semantics"] = "XTAIL log2(BS/M TE)"
    if "detail" in point:
        point["detail"] = (
            point["detail"]
            .replace(
                "Combined M/BS comparison from the workbook; all tested effects retained.",
                "Combined BS/M comparison; workbook log2 effect retained without filtering or conversion.",
            )
            .replace("Effects are displayed in the source M/BS orientation.", "Source M/BS effect negated once.")
            .replace("displayed as log2(M/BS TE)", "displayed as log2(BS/M TE)")
        )
    return point
