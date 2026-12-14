"""Read-only release-bound HTTP API. No SQL or filesystem paths accepted from clients."""

import json
import logging
import os
import re
import sqlite3
import time
import uuid
from contextlib import asynccontextmanager
from pathlib import Path

import duckdb
from fastapi import FastAPI, HTTPException, Query, Request
from fastapi.responses import JSONResponse
from fastapi.staticfiles import StaticFiles
from pydantic import Field

from .visualisations import EVIDENCE_METADATA, registry_resource
from .expression_contract import dataset_selection
from .exports import observation_csv
from .service import EFFECT_ORIENTATION, EvidenceUnavailable, SelectionLimitExceeded, Store, display_dataset, normalized, orient_evidence
from .production_views import DatasetSelection, ExportSelectionV2, router as production_router



@asynccontextmanager
async def lifespan(app):
    path = Path(os.environ.get("WIMP_RELEASE", "releases/current")).resolve()
    store = Store(path, pooled=True)
    try:
        if store.manifest["staging"] and os.environ.get("WIMP_ALLOW_STAGING") != "1":
            raise RuntimeError("Staging release cannot be served; complete OrthoFinder first")
        if os.environ.get("WIMP_PREPARED_PREVIEW") == "1":
            from .homology import FamilyFrames
            if not store.plot_labels or store.manifest.get("annotation_index", 0) < 3 or not (path / "annotations.sqlite").is_file():
                raise RuntimeError("Prepared Explorer requires the release annotation index and plot-label catalogue")
            try:
                store.check_annotation_index(require_digest=True, force_digest=True)
            except EvidenceUnavailable as exc:
                raise RuntimeError(f"Prepared Explorer annotation index verification failed: {exc}") from exc
            cohort = FamilyFrames(store).cohort
            store.manifest.update(prepared_reference=True, homology_cohort=cohort)
        elif store.manifest.get("annotation_index", 0) >= 1 or store.manifest.get("prepared_reference"):
            files = store.manifest.get("files")
            has_bound_index = (
                bool(store.manifest.get("prepared_reference"))
                or not store.manifest.get("staging")
                or (path / "annotations.sqlite").exists()
                or (isinstance(files, dict) and "annotations.sqlite" in files)
            )
            if has_bound_index:
                if store.manifest.get("prepared_reference") and not store.plot_labels:
                    raise RuntimeError("Prepared Explorer requires the release annotation index and plot-label catalogue")
                try:
                    store.check_annotation_index(force_digest=True)
                except EvidenceUnavailable as exc:
                    raise RuntimeError(f"Release annotation index verification failed: {exc}") from exc
        app.state.store = store
        yield
    finally:
        store.close()
        app.state.store = None


app = FastAPI(
    title="WIMP evidence API", version="1.0.0", lifespan=lifespan,
    docs_url="/api/docs", swagger_ui_oauth2_redirect_url="/api/docs/oauth2-redirect",
)


API_CSP = "default-src 'none'; frame-ancestors 'self'"
SITE_CSP = (
    "default-src 'self'; script-src 'self' 'unsafe-inline'; style-src 'self' 'unsafe-inline'; "
    "img-src 'self' data: blob:; font-src 'self' data:; worker-src 'self' blob:; "
    "connect-src 'self'; object-src 'none'; base-uri 'self'; frame-ancestors 'self'"
)


@app.middleware("http")
async def record_service_event(request: Request, call_next):
    started = time.monotonic()
    request_id = uuid.uuid4().hex
    failure = None
    try:
        response = await call_next(request)
        if response.status_code >= 400:
            failure = "release_unavailable" if response.status_code >= 500 else "request_rejected"
    except (EvidenceUnavailable, duckdb.Error, sqlite3.Error, OSError) as exc:
        failure = "observation_integrity" if isinstance(exc, EvidenceUnavailable) else "database_unavailable"
        response = JSONResponse({"detail": "WIMP evidence is unavailable."}, status_code=503)
    except Exception:  # noqa: BLE001 -- sanitize unexpected server errors at the HTTP boundary
        failure = "internal_error"
        response = JSONResponse({"detail": "WIMP is unavailable."}, status_code=500)
    response.headers["X-Request-ID"] = request_id
    response.headers.setdefault("X-Content-Type-Options", "nosniff")
    response.headers.setdefault("X-Frame-Options", "SAMEORIGIN")
    response.headers.setdefault("Referrer-Policy", "strict-origin-when-cross-origin")
    response.headers.setdefault("Permissions-Policy", "camera=(), microphone=(), geolocation=()")
    path = request.url.path
    is_api = (path.startswith("/api/") and not path.startswith("/api/docs")) or path in ("/healthz", "/readyz")
    response.headers.setdefault("Content-Security-Policy", API_CSP if is_api else SITE_CSP)
    if request.url.scheme == "https":
        response.headers.setdefault("Strict-Transport-Security", "max-age=31536000")
    elapsed = round((time.monotonic() - started) * 1000, 3)
    if failure or elapsed >= 250:
        store = getattr(app.state, "store", None)
        release_id = store.manifest.get("release_id") if store else None
        if not isinstance(release_id, str) or not re.fullmatch(r"[a-zA-Z0-9_-]{1,100}", release_id):
            release_id = None
        logging.getLogger("wimp.requests").warning(json.dumps(dict(
            request_id=request_id, release_id=release_id, status=response.status_code, elapsed_ms=elapsed,
            failure_class=failure, route=getattr(request.scope.get("route"), "path", "unmatched"),
        )))
    return response


class Selection(DatasetSelection):
    identifiers: list[str] = Field(min_length=1, max_length=100)
    species: list[str] = Field(default_factory=lambda: list(EVIDENCE_METADATA["species"]), max_length=len(EVIDENCE_METADATA["species"]))
    loci: list[str] | None = Field(default=None, max_length=10000)
    related: bool = True
    release_id: str | None = None


def current():
    store = getattr(app.state, "store", None)
    if store is None:
        raise HTTPException(503, "No ready release")
    return store


def validate_selection(s):
    st = current()
    if any(not x.strip() or len(x) > 200 for x in s.identifiers):
        raise HTTPException(422, "Identifiers must contain 1–200 characters")
    if s.release_id and s.release_id != st.manifest["release_id"]:
        raise HTTPException(409, "Release changed; refresh results")
    if set(s.species) - set(EVIDENCE_METADATA["species"]):
        raise HTTPException(422, "Unknown species")
    if s.replay and s.replay.release_id != st.manifest["release_id"]:
        raise HTTPException(409, "Replay requires the original release")
    known = {d["dataset_id"] for d in st.datasets}
    if s.datasets is not None and set(s.datasets) - known:
        raise HTTPException(422, "Unknown dataset")
    return st


def selection_for(s):
    st = validate_selection(s)
    try:
        return dataset_selection(st.manifest, st.public_dataset_ids, st.default_datasets, s.datasets,
                                 s.selection_revision, s.replay.model_dump(exclude_unset=True) if s.replay else None)
    except ValueError as exc:
        raise HTTPException(422, str(exc)) from exc


def evidence_for(s, *, limit_selection=None, family_bundle=False):
    provenance = selection_for(s)
    st = current()
    try:
        data = st.evidence(
            s.identifiers, s.species, provenance["datasets"], s.loci, s.related, getattr(s, "excluded_loci", []), limit_selection, family_bundle
        )
    except SelectionLimitExceeded as exc:
        raise HTTPException(422, str(exc)) from exc
    data["selection_provenance"] = provenance
    return orient_evidence(data)


@app.get("/healthz")
def health():
    return {"ok": True}


@app.get("/readyz")
def ready():
    st = current()
    st.check_readiness()
    return {"ok": True, "release_id": st.manifest["release_id"]}


@app.get("/api/v1/release")
def release():
    st = current()
    return dict(st.manifest, effect_orientation=EFFECT_ORIENTATION,
                datasets=[display_dataset(d) for d in sorted(st.datasets, key=lambda row: row["dataset_id"])])


@app.get("/api/v1/search")
def search(q: str = Query(min_length=2, max_length=200)):
    st = current()
    key = normalized(q)
    rows = st.search_aliases(key) if key else []
    return {"schema_version": 1, "release_id": st.manifest["release_id"], "matches": [r["alias"] for r in rows if normalized(r['alias']) not in st.manifest.get('curated_name_review', {})]}


@app.post("/api/v1/resolve")
def resolve(s: Selection):
    provenance = selection_for(s)
    return {
        "schema_version": 1,
        "release_id": current().manifest["release_id"],
        "selection_provenance": provenance,
        "results": current().resolve_many(s.identifiers),
    }


@app.get("/api/v1/genes/{gene_id}")
def gene(gene_id: str) -> dict:
    st = current()
    with st.request_connection():
        rows = st.query("SELECT * FROM genes WHERE gene_id=?", [gene_id])
        if not rows:
            raise HTTPException(404, "Unknown gene")
        gene_row = dict(rows[0])
        if st.manifest.get("annotation_index", 0) >= 2:
            from .annotation_catalogue import SOURCES
            for key in (*SOURCES, "symbol_source", "gene_name_source", "comparisons_evaluated"):
                gene_row.pop(key, None)
        aliases = st.query("SELECT alias,method FROM aliases WHERE gene_id=?", [gene_id])
        context = st.relationship_context([gene_id]) if st.manifest.get('relationship_contract') else None
        relations = context['relationships'] if context is not None else []
        aliases = [a for a in aliases if a['method'] != 'curated_symbol' or normalized(a['alias']) not in st.manifest.get('curated_name_review', {})]
        return {
            "schema_version": 1,
            "release_id": st.manifest["release_id"],
            "gene": gene_row,
            "aliases": aliases,
            "relationships": relations,
            "typed_relationships": context['typed_relationships'] if context else [],
        }


@app.post("/api/v1/evidence")
def evidence(s: Selection):
    return evidence_for(s)


@app.post("/api/v1/export")
def export(s: ExportSelectionV2, request: Request, format: str = "csv", columns: str = "compact"):
    if set(request.query_params) - {"format", "columns"}:
        raise HTTPException(422, "Unknown export option")
    v1_selection = s.model_copy(update={"excluded_loci": []})
    data = evidence_for(v1_selection)
    if format == "json":
        return data
    if format != "csv":
        raise HTTPException(422, "Use csv or json")
    return observation_csv(data, current().datasets, columns, input_order=s.identifiers)


@app.post("/api/v2/selection")
def selection(s: Selection):
    return {"selection_provenance": selection_for(s)}


app.include_router(production_router(current, validate_selection, evidence_for))


RETIRED_DOC_ROOTS = json.loads(registry_resource.parent.joinpath("retired-docs.json").read_text(encoding="utf-8"))


class SiteFiles(StaticFiles):
    async def get_response(self, path, scope):
        parts = path.lstrip("/").split("/")
        if parts[0].startswith("release-"):
            parts = parts[1:]
        if parts and parts[0] in RETIRED_DOC_ROOTS:
            raise HTTPException(status_code=404)
        return await super().get_response(path, scope)


static = Path(os.environ.get("WIMP_WEB", "web/dist"))
if static.exists():
    app.mount("/", SiteFiles(directory=static, html=True), name="web")
