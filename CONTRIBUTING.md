# Contributing to WIMP

Use GitHub Issues for questions, corrections and bug reports. Include the software version, scientific release ID, selection and expected result when reporting a discrepancy. Please send [security reports](SECURITY.md) privately.

Follow [Setup and build](docs/developer/setup-and-build.md) to install the tools and run WIMP with synthetic data. From the repository root, run the checks relevant to your change.

```sh
python scripts/docs_routes.py
python scripts/check_docs_excerpts.py
ruff check src scripts tests
python -m pytest -q
npm run check --prefix web
npm run build --prefix web
```

In a pull request, describe the change, the tests you ran and any checks you skipped. Include a regression test for a bug fix. For scientific changes, identify the source and explain how the change affects the reported measurements. Keep historical release records intact and exclude unpublished study files, credentials and database dumps.
