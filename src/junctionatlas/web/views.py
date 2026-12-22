"""Transport only. No scientific computations or host imports."""

from functools import lru_cache, wraps
import hashlib
import logging
import csv
from pathlib import Path

from django.conf import settings
from django.http import HttpResponse, JsonResponse, StreamingHttpResponse
from django.shortcuts import render
from django.urls import reverse
from django.utils.module_loading import import_string
from django.views.decorators.http import require_GET, require_POST
from django.views.decorators.cache import never_cache

from .. import JunctionAtlas, Query, QueryError, Unavailable
from ..query import Ambiguous, NoMatch, RegionTooLarge, configuration

log = logging.getLogger(__name__)


@lru_cache(maxsize=4)
def _atlas(path, factory, species, assembly):
    return JunctionAtlas.from_config(
        path,
        species=species,
        assembly=assembly,
        connection_factory=import_string(factory) if factory else None,
    )


def atlas(params):
    return _atlas(
        getattr(settings, "JUNCTIONATLAS_CONFIG", None),
        getattr(settings, "JUNCTIONATLAS_CONNECTION_FACTORY", None),
        params.get("species"),
        params.get("assembly"),
    )


_STATIC_DIR = Path(__file__).resolve().parent / "static" / "junctionatlas"
_ASSET_STATE = (None, "0")


def _asset_version():
    """Short content-based version token so browser ES sub-modules never go stale."""
    global _ASSET_STATE
    try:
        entries = sorted(
            (p.name, p.stat().st_size, p.stat().st_mtime_ns)
            for p in _STATIC_DIR.iterdir()
            if p.is_file()
        )
    except OSError:
        return "0"
    sig = tuple(entries)
    if _ASSET_STATE[0] == sig:
        return _ASSET_STATE[1]
    digest = hashlib.sha256()
    for name, _, _ in entries:
        digest.update(name.encode("utf-8"))
        digest.update(b"\0")
        digest.update((_STATIC_DIR / name).read_bytes())
    token = digest.hexdigest()[:10]
    _ASSET_STATE = (sig, token)
    return token


def _page(request, template):
    namespace = request.resolver_match.namespace
    try:
        config = configuration(getattr(settings, "JUNCTIONATLAS_CONFIG", None))
    except (Unavailable, OSError, ValueError):
        # Keep Help and the search form accessible during configuration changes.
        config = {}
    if config.get("species") == "mouse":
        assemblies = [config.get("assembly", "GRCm38")]
    else:
        assemblies = ["GRCh38"]
        if config.get("mouse_config"):
            assemblies.append("GRCm39")
        if config.get("mm10_config"):
            assemblies.append("GRCm38")
    return render(
        request,
        template,
        {
            "shell": getattr(
                settings, "JUNCTIONATLAS_BASE_TEMPLATE", "junctionatlas/base.html"
            ),
            "assemblies": assemblies,
            "root": reverse(f"{namespace}:index"),
            "browse_url": reverse(f"{namespace}:browse_page"),
            "help_url": reverse(f"{namespace}:help"),
            "isoform_url": reverse(f"{namespace}:isoform"),
            "asset_v": _asset_version(),
        },
    )


@require_GET
def index(request):
    return _page(request, "junctionatlas/index.html")


@require_GET
def browse_page(request):
    return _page(request, "junctionatlas/browse.html")


@require_GET
def help_page(request):
    return _page(request, "junctionatlas/help.html")


@require_GET
def isoform_page(request):
    return _page(request, "junctionatlas/isoform.html")


def endpoint(fn, method=require_GET):
    @method
    @never_cache
    @wraps(fn)
    def handle(request, *args, **kwargs):
        try:
            payload = fn(request, *args, **kwargs)
            if isinstance(payload, (HttpResponse, StreamingHttpResponse)):
                return payload
            return JsonResponse(payload, safe=False)
        except Ambiguous as exc:
            return JsonResponse(dict(error=str(exc), choices=exc.choices), status=409)
        except RegionTooLarge as exc:
            return JsonResponse(
                dict(error=str(exc), code="region_too_large"), status=400
            )
        except NoMatch as exc:
            return JsonResponse(
                dict(error=str(exc), code="no_match", choices=exc.choices), status=400
            )
        except QueryError as exc:
            return JsonResponse(dict(error=str(exc)), status=400)
        except Unavailable as exc:
            return JsonResponse(dict(error=str(exc)), status=503)
        except Exception:
            log.exception("JunctionAtlas request failed")
            return JsonResponse(
                dict(
                    error="Could not load this release. Try a smaller region or retry later."
                ),
                status=503,
            )

    return handle


def track(params):
    value = params.get("track", "0")
    if value not in ("0", "1"):
        raise QueryError("Invalid cohort index.")
    return int(value)


def run_query(params):
    """The runs table has its own sort names, so keep sort out of the search Query."""
    return Query.from_params({k: v for k, v in params.items() if k != "sort"})


@endpoint
def search(request):
    params = request.GET
    return atlas(params).search(
        Query.from_params(params), profile=params.get("profile")
    )


def isoform(request):
    params = request.POST
    upload = request.FILES.get("file")
    if upload is not None:
        if upload.size > 2_000_000:
            raise QueryError("Uploads are limited to 2 MB.")
        text = upload.read()
    else:
        text = params.get("text", "")
    try:
        tolerance = int(params.get("tolerance", 0) or 0)
    except ValueError:
        raise QueryError("Invalid tolerance.") from None
    query = Query.from_params(
        {k: v for k, v in params.items() if k not in ("q", "sort", "text")} | {"q": "isoform"}
    )
    return atlas(params).isoform(
        text, query, fmt=params.get("format", "auto"), tolerance=tolerance
    )


isoform = endpoint(isoform, require_POST)


@endpoint
def suggest(request):
    params = request.GET
    return atlas(params).suggest(params.get("q", ""))


@endpoint
def resolve(request):
    params = request.GET
    return atlas(params).resolve(params.get("q", ""))


@endpoint
def options(request):
    params = request.GET
    query = Query("options", cohort=params.get("cohort", "bulk"), compare="")
    return atlas(params).options(
        query, params.get("field", ""), params.get("prefix", "")
    )


@endpoint
def detail(request):
    params = request.GET
    # The detail page has no ranked table. A run-table sort name must not fail it.
    query = run_query(params)
    try:
        page = int(params.get("compare_page", 1))
    except ValueError:
        raise QueryError("Invalid comparison page.") from None
    if not 1 <= page <= 1000000:
        raise QueryError("Invalid comparison page.")
    return atlas(params).detail(query, compare_page=page)


@endpoint
def runs(request):
    params = request.GET
    return atlas(params).runs(
        run_query(params), track(params), params.get("group"), params.get("sort", "")
    )


@endpoint
def flanks(request):
    params = request.GET
    return atlas(params).flanks(params.get("key", ""), params.get("length", 150))


@endpoint
def highlights(request):
    params = request.GET
    fmt = params.get("format", "json")
    if fmt not in ("json", "tsv"):
        raise QueryError("Choose JSON or TSV format.")
    filters = {
        field: params[field]
        for field in (
            "view",
            "chrom",
            "lo",
            "hi",
            "strand",
            "key",
            "keys",
            "cid",
            "q",
            "kind",
            "badge",
            "order",
            "limit",
            "tier",
            "page",
            "source",
            "method",
            "strategy",
            "with_results",
            "registry_sort",
            "topic",
            "rare",
            "genes",
            "group",
            "min_group",
        )
        if field in params
    }
    engine = atlas(params)
    if fmt == "json":
        return engine.highlights(**filters)
    response = HttpResponse(
        engine.export_highlights(**filters),
        content_type="text/tab-separated-values; charset=utf-8",
    )
    response["Content-Disposition"] = (
        'attachment; filename="junctionatlas-highlights.tsv"'
    )
    return response


def _chunks(header, stream):
    try:
        yield header
        yield from stream
    finally:
        stream.close()


@endpoint
def export(request):
    params = request.GET
    fmt = params.get("format", "tsv")
    kind = params.get("kind", "junctions")
    # A run export orders by the runs table's sort. A junction export uses the search sort.
    if kind == "runs":
        query, sort = run_query(params), params.get("sort", "")
    else:
        query, sort = Query.from_params(params), ""
    stream = atlas(params).export(
        query, kind, fmt, track(params), params.get("group"), sort
    )
    # Validate and begin the query before committing a successful HTTP status.
    header = next(stream)
    response = StreamingHttpResponse(
        _chunks(header, stream),
        content_type=("text/csv" if fmt == "csv" else "text/tab-separated-values")
        + "; charset=utf-8",
    )
    response["Content-Disposition"] = (
        f'attachment; filename="junctionatlas-{kind}.{fmt}"'
    )
    return response


@endpoint
def browse(request):
    from ..discovery import search_options

    params = request.GET
    field = params.get("field", "study")
    entries = atlas(params).filter_catalog(
        Query("options", cohort=params.get("cohort", "bulk"), compare=""), field
    )
    projects = {}
    provider = getattr(settings, "JUNCTIONATLAS_STUDY_PROVIDER", None)
    if field == "study" and provider:
        try:
            projects = import_string(provider)(request, [r["label"] for r in entries])
        except Exception:
            log.exception("BioProject enrichment unavailable")
    try:
        page = int(params.get("page", 1))
        size = int(params.get("size", 12))
    except ValueError:
        raise QueryError("Invalid search page or size.") from None
    if not 1 <= size <= 48:
        raise QueryError("Page size must be between 1 and 48.")
    data = search_options(entries, params.get("text", "").strip(), projects, page, size)
    data["enriched"] = bool(projects)
    return data


@endpoint
def project_samples(request):
    params = request.GET
    try:
        page = int(params.get("page", 1))
        size = int(params.get("size", 25))
    except ValueError:
        raise QueryError("Invalid sample page or size.") from None
    return atlas(params).project_samples(
        params.get("cohort", "bulk"),
        params.get("field", "study"),
        params.get("value"),
        page=page,
        size=size,
        text=params.get("text", ""),
        sort=params.get("sort", ""),
        rail_ids=params.get("rail_ids", ""),
        values=params.get("values"),
    )


@endpoint
def transcripts(request):
    return atlas(request.GET).transcripts(request.GET.get("q", ""))


@endpoint
def figure(request):
    from ..figures import render_figure, render_preview

    params = request.GET
    fmt = params.get("format", "svg")
    model = atlas(params).transcripts(params.get("q", ""))
    items = model["transcripts"]
    if "rows" in params:
        try:
            order = [int(v) for v in params["rows"].split(",")]
        except ValueError:
            raise QueryError("Select one or more transcript rows.") from None
        if len(set(order)) != len(order) or not all(0 <= i < len(items) for i in order):
            raise QueryError("Invalid or repeated transcript selection.")
        model["transcripts"] = [items[i] for i in order]
    if params.get("preview") == "1":
        image, mapping = render_preview(model, params)
        return {"svg": image.decode("utf-8"), "mapping": mapping}
    image = render_figure(model, params, fmt)
    mime = {"svg": "image/svg+xml", "png": "image/png", "pdf": "application/pdf"}[fmt]
    response = HttpResponse(image, content_type=mime)
    response["Content-Disposition"] = (
        f'attachment; filename="{model["gene_id"]}-transcripts.{fmt}"'
    )
    response["Content-Security-Policy"] = (
        "default-src 'none'; style-src 'unsafe-inline'; sandbox"
    )
    return response


@endpoint
def mapping(request, identifier):
    result = atlas({"assembly": "GRCm39"}).mapping(identifier)
    if result is None:
        return JsonResponse({"error": "Unknown srav1m ID."}, status=404)
    return result


@endpoint
def compilation(request, dataset, resource, identifier=None):
    from ..snaptron import query

    params = request.GET.copy()
    if "assembly" not in params:
        params["assembly"] = "mm10" if dataset == "srav1m" else "GRCh38"
    fmt = params.get("format", "tsv")
    if fmt not in ("tsv", "json"):
        raise QueryError("Choose tsv or json.")
    page = query(
        atlas(params),
        dataset,
        resource,
        params,
        int(identifier) if identifier else None,
    )
    if fmt == "json":
        return page
    response = HttpResponse(content_type="text/tab-separated-values; charset=utf-8")
    writer = csv.DictWriter(
        response, fieldnames=page["fields"], delimiter="\t", lineterminator="\n"
    )
    writer.writeheader()
    writer.writerows(page["rows"])
    response["X-JunctionAtlas-Assembly"] = page["assembly"]
    if page["next_offset"] is not None:
        response["X-Next-Offset"] = str(page["next_offset"])
    return response
