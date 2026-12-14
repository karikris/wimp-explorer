# Upstream verification

GitHits was used during implementation; private source and datasets were not submitted.

- OrthoFinder v3.2, commit c2142b862aea0ea8cfad71a32764572e4b086aa6, README lines 10–60: final root groups in Orthogroups/Orthogroups.tsv; `-pof` enables pairwise Orthologs files; final groups differ from intermediate MCL groups. https://github.com/OrthoFinder/OrthoFinder/blob/v3.2/README.md
- Same README lines 77–126: pinned installation from the release bundle and version verification. Downloaded official Linux bundle, installed in isolated Python 3.12 environment.
- DuckDB Python documentation, GitHits search for pypi:duckdb resolved 2.0.0: independent connections, read_only/config settings and read_parquet. https://duckdb.org/docs/2.0/clients/python/overview

GitHits evidence validates upstream assumptions, not local implementation or scientific conclusions. Local tests and phase records provide those checks.

Implementation checks:
- GitHits pkg_vulns: pypi:duckdb@2.0.0, no affected active advisories (3 non-affecting).
- pypi:fastapi@0.162.0, no affected active advisories; 11 resolved transitive versions checked.
- npm:astro@7.3.5, no affected active advisories; 176 resolved transitive versions checked. Local npm audit also reports zero vulnerabilities. Registry graphs are not a complete local reachability audit.
- GitHits FastAPI testing documentation confirms TestClient context management for lifespan events. https://fastapi.tiangolo.com/reference/testclient/
- GitHits Astro imports documentation confirms public files are copied untouched; no source datasets are placed there. https://docs.astro.build/en/guides/imports/

OrthoFinder execution uses the official Linux x86-64 v3.2 release bundle, with its bundled DIAMOND/MAFFT/FastTree binaries, and an isolated Python 3.12 environment. The exact Python dependency pins are recorded beside this document; local installation paths are intentionally omitted from Git. Run input checksums and commands are saved in .local/orthology/provenance.json.

Frontend tests pin Playwright 1.63.0 and override playwright-core to that same version so axe and the runner share the same Page types. Both runtime browser tests and Astro TypeScript checks pass; npm audit reports no vulnerabilities.

Additional GitHits advisory checks: pandas 2.3.3 and pyarrow 26.0.0 have no affecting active advisories (one and five non-affecting advisories respectively). GitHits verified OrthoFinder's configurable `cmd_line_fast` / `n_seqs_use_fast` handling at v3.2; the active run retains its original MAFFT configuration to preserve the analysis already underway.

HostPapa shared-hosting edition: repository inspection confirmed webpupu uses local Astro builds, certificate-verified FTPS, and PHP wrappers loading private files outside document roots. GitHits inspected PHP PDO MySQL prepared-statement implementation; local tests use native PDO prepared statements and a SELECT-only database account. PHP/MySQL parity tests compare the full source observations, homologs, primary selection and mean/SE against DuckDB, including empty filters, unknown IDs and CSV exports. No private code, local paths or credentials were sent to GitHits.

HostPapa/cPanel primary sources and the PostgreSQL storage-counter caveat are recorded in HOSTING-ASSESSMENT.md. Capacity evidence is a full local MariaDB import, including clustered indexes and filesystem allocation; compressed archive sizes were not used as a quota test.

Gene discovery and averaging: GitHits checked Python statistics.mean/stdev definitions at https://docs.python.org/3/library/statistics.html and gzip DecompressionStream/Response composition at https://developer.mozilla.org/en-US/docs/Web/API/Compression_Streams_API. The local catalogue uses that browser decoding path; hand-calculated fixtures and browser tests verify application results. HostPapa now has separate measured installed-size evidence after its complete import and additive metadata update (hostpapa-mysql-capacity.json); the local filesystem measurement remains the conservative packaging gate.

Publication: GitHits verified Astro's static redirect/meta-refresh behaviour at https://docs.astro.build/en/guides/routing/ and unchanged copying of public assets at https://docs.astro.build/en/guides/images/. Local builds verify an immediate /wimp/ redirect; real browsers follow the published main-site entry points into WIMP. The footer SVG is identical to webpupu's source asset and loads correctly on the deployed tool. Upstream evidence supports framework behaviour; live launch evidence is recorded separately in launch.json.
