# Hosting

The public site is a static Astro build served alongside a PHP reader that queries a MySQL or MariaDB database. Data preparation, validation and the OrthoFinder analysis all run offline; the web host only serves a prepared release.

## Components

| Component | Role |
| --- | --- |
| Astro static site | Search page, plots and annotation browser (HTML, CSS, JavaScript) |
| PHP reader (`hosting/shared/`) | API that returns measurements, gene suggestions, homolog data and downloads for one release |
| Database | The release's tables; schema in [`hosting/shared/schema.sql`](../../hosting/shared/schema.sql) (InnoDB) |
| Pre-rendered landing page | The first dot plot (PEPC, RBCS and PetC, set in `config/landing-genes.json`), so the page shows data before JavaScript loads |

## Configuration

- Keep the PHP configuration file outside the web root, readable only by the web server (mode 0600). Start from `hosting/shared/config.example.php`.
- Use a database account with SELECT permission only.
- Keep server logs and database credentials outside the web root.

## Building the site

1. Build the gene catalogue against the release, then the Astro site:

   ```sh
   python scripts/build_catalogue.py --release "$release"
   npm run build --prefix web
   ```

2. Serve the release locally and pre-render the landing page against it:

   ```sh
   node web/scripts/bake-landing.mjs "http://127.0.0.1:$port" "$site"
   ```

3. Add the annotation downloads to `$site/annotation-data/`, then build the serving archive with `scripts/package_serving.py` ([Releases](releases.md#package-a-release)).

Re-render the landing page whenever the release or the front end changes.

## Health checks

- `/healthz` reports that the process is running.
- `/readyz` opens the configured release, reads the dataset list, checks the gene, alias and link tables and decodes one stored measurement. It returns HTTP 503 if any required table is missing.
- Each response carries an `X-Request-ID` header; quote it when reporting an error. Requests that fail or take more than 250 ms are logged with this ID.
