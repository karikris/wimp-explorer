# Setup and build

This page covers running WIMP locally, the test suites, and building a data release from the source files.

## Repository layout

| Path | Contents |
| --- | --- |
| `src/wimp/` | Python package: dataset adapters, release builder, validation, API |
| `scripts/` | Build, packaging, verification and reproduction scripts |
| `config/`, `curation/` | Dataset metadata, units, display settings, curated gene names and references |
| `hosting/` | PHP reader, SQL schema and web-server configuration |
| `web/` | Astro front end and browser tests |
| `tests/` | Python tests |
| `orthofinder/` | Records of the OrthoFinder run (log, citations, sequence and species IDs, input checksums) |
| `docs/` | User and methods documentation; `docs/evidence/` holds code excerpts, the maize v4–v5 table and saved API responses used by the reproduction scripts |

## Requirements

- Python ≥ 3.14.5, with [uv](https://docs.astral.sh/uv/)
- Node ≥ 22.23.4 and npm ≥ 9.6.5
- For browser tests: Chromium and Firefox via Playwright
- For the PHP reader: PHP with PDO MySQL, and MySQL or MariaDB

Python dependencies are declared with lower bounds in `pyproject.toml`; CI installs the newest compatible versions. Record the resolved versions for any run whose results you report.

## Install

```sh
uv venv --python '>=3.14.5' .venv
uv pip install --upgrade --python .venv/bin/python -e '.[dev,paper]'
uv pip check --python .venv/bin/python
. .venv/bin/activate
python -m wimp.runtime
npm ci --prefix web
```

## Run the explorer with synthetic data

The repository includes a synthetic test release (24 loci, release ID `SYNTHETIC-CI-ONLY`). Its values are test data, not study data.

```sh
mkdir -p .local
python scripts/contract_fixture.py --output .local/ci
python scripts/build_catalogue.py --release .local/ci
npm run build --prefix web
WIMP_ALLOW_STAGING=1 wimp serve --release .local/ci --host 127.0.0.1 --port 8090
```

Open <http://127.0.0.1:8090>. The service also exposes `/healthz` and `/api/v2/release`.

## Tests

```sh
ruff check src tests scripts
pytest -q
npm run check --prefix web
npm run build --prefix web
npx --prefix web playwright install --with-deps chromium firefox
python scripts/browser_suite.py --release .local/ci --output .local/browser-synthetic
```

Browser tests are tagged `@synthetic`, `@prepared` or `@both`; the synthetic set runs in CI on every push. Set `WIMP_TEST_RELEASE` to a real data release to run the tests that need study data.

The documentation code excerpts in `docs/evidence/code-excerpts/` are checked against the source in CI. After changing a quoted function or a unit definition in `config/abundance-units.json`, regenerate them:

```sh
python scripts/check_docs_excerpts.py --write
python scripts/check_docs_excerpts.py
```

## Build a data release

The commands below create a new release under `publication-2026-12-07`. This policy excludes the 23 unresolved Tausta coefficients described in [Datasets](../datasets.md#tausta-et-al-2014). The designated manuscript candidate is `2026-12-07-all-maize-pub-v1`. Restore its exact delivery if available; otherwise reconstruct and qualify a distinct release if the manifest differs. The checksummed cleanup delivery described in [Reproducing results](reproducing-results.md#against-a-full-release) is a historical comparison baseline.

Building a release needs the original study files (the source handoff) and the completed OrthoFinder run, neither of which is in the repository. Use new, empty output directories each time; the builders refuse to overwrite.

```sh
wimp build --source "$source" --output "$expression" --policy publication-2026-12-07
python scripts/index_ten_plant_run.py --run "$run" --output "$indexed" --indexer-commit "$(git rev-parse HEAD)"
python scripts/prepare_relationship_release.py --base "$expression" --evolution "$indexed" --output "$release" --packed-homology "$packed_cohort"
wimp validate "$release"
python scripts/verify_ten_plant_provenance.py --repo . --release "$release" --output "$artifacts/ten-plant.json"
```

- `wimp build` checks the source workbook checksums and records the processing policy in the release manifest.
- `index_ten_plant_run.py` checks all ten input proteomes and rejects an incomplete run.
- `prepare_relationship_release.py` links maize, sorghum and *S. viridis* genes using the ten-species OrthoFinder results. It is not a separate three-species analysis.

To rebuild the gene-label catalogue used by the plots, from a release, the annotation evidence export, the Mercator4 outputs and the ortholog-label audit:

```sh
PYTHONPATH=src python scripts/build_plot_labels.py --release "$release_dir" \
  --evidence "$catalogue_dir/annotation-evidence.tsv.gz" --mercator "$mercator_dir" \
  --audit "$short_code_audit_dir" --output "$output_dir"
```

Packaging and serving a release are described in [Releases](releases.md) and [Hosting](hosting.md).

## Adding a dataset

A new dataset needs:

- an adapter in `src/wimp/adapters.py` that reads the source file and returns M and BS abundances, the log₂(BS/M) value and its origin (fitted coefficient, published ratio or ratio of means), and the study's significance values;
- an entry in the dataset metadata, including its unit, test rule and citation;
- identifier mapping to the reference annotation of its species;
- regression tests with known values from the source file;
- an entry in [Datasets](../datasets.md) using the same fields as the existing entries.

Adding a species also needs its proteome and a new OrthoFinder analysis. Keep gene IDs stable between releases, and do not treat two analyses of the same samples as independent datasets.
