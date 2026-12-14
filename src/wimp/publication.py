"""Explicit publication admission shared by builds and launch verification."""


def publication_allowed(dataset):
    # Preserve the separately admitted Nix workbook sources in current releases.
    if dataset.get("dataset_id") in {"nix2026_ribaq_ml", "nix2026_ribaq_hl"}:
        return (
            dataset.get("publication_status") == "user_supplied"
            and dataset.get("source_authorization") == "user_requested_workbook_replacement"
            and dataset.get("source_sha256") == "5466c3eec6a47e47b29581fb4ab3808648190c50e90e31e0d9175221fb6474af"
            and dataset.get("source_version") == "nix_ribaq_workbook_v1"
            and bool(dataset.get("citation"))
        )
    if dataset.get("dataset_id") != "nix2026_cl":
        return dataset.get("publication_status") == "published"
    doi = "10.1101/2024.11.28.625945"
    return (
        dataset.get("publication_status") == "preprint"
        and dataset.get("citation_doi") == doi
        and str(dataset.get("preprint_version")) == "2"
        and dataset.get("preprint_date") == "2026-07-15"
        and bool(dataset.get("citation"))
        and dataset.get("citation_url") == "https://doi.org/" + doi
    )
