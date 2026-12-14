import pytest
from wimp.publication import publication_allowed


def nix():
    return dict(
        dataset_id="nix2026_cl",
        publication_status="preprint",
        citation_doi="10.1101/2024.11.28.625945",
        preprint_version="2",
        preprint_date="2026-07-15",
        citation="Nix et al., version 2",
        citation_url="https://doi.org/10.1101/2024.11.28.625945",
    )


def test_only_the_explicit_versioned_preprint_is_admitted():
    assert publication_allowed(nix())
    assert publication_allowed(dict(dataset_id="existing", publication_status="published"))
    assert not publication_allowed(dict(nix(), dataset_id="another_cache"))


@pytest.mark.parametrize(
    "change",
    [
        dict(publication_status="published"),
        dict(citation_doi="wrong"),
        dict(preprint_version="3"),
        dict(preprint_date=None),
        dict(citation=""),
        dict(citation_url=None),
    ],
)
def test_preprint_admission_requires_the_pinned_metadata(change):
    assert not publication_allowed(dict(nix(), **change))
