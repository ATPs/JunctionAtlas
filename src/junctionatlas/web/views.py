"""Transport only. No scientific computations or host imports."""

from functools import lru_cache, wraps
import logging

from django.conf import settings
from django.http import JsonResponse, StreamingHttpResponse
from django.shortcuts import render
from django.urls import reverse
from django.utils.module_loading import import_string
from django.views.decorators.http import require_GET
from django.views.decorators.cache import never_cache

from .. import JunctionAtlas, Query, QueryError, Unavailable
from ..query import Ambiguous

log = logging.getLogger(__name__)


@lru_cache(maxsize=2)
def _atlas(path, factory):
    return JunctionAtlas.from_config(
        path, connection_factory=import_string(factory) if factory else None
    )


def atlas():
    return _atlas(
        getattr(settings, "JUNCTIONATLAS_CONFIG", None),
        getattr(settings, "JUNCTIONATLAS_CONNECTION_FACTORY", None),
    )


@require_GET
def index(request):
    namespace = request.resolver_match.namespace
    return render(
        request,
        "junctionatlas/index.html",
        {
            "shell": getattr(
                settings, "JUNCTIONATLAS_BASE_TEMPLATE", "junctionatlas/base.html"
            ),
            "root": reverse(f"{namespace}:index"),
        },
    )


def endpoint(fn):
    @require_GET
    @never_cache
    @wraps(fn)
    def handle(request):
        try:
            payload = fn(request.GET)
            if isinstance(payload, StreamingHttpResponse):
                return payload
            return JsonResponse(payload, safe=False)
        except Ambiguous as exc:
            return JsonResponse(dict(error=str(exc), choices=exc.choices), status=409)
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


@endpoint
def search(params):
    return atlas().search(Query.from_params(params))


@endpoint
def suggest(params):
    return atlas().suggest(params.get("q", ""))


@endpoint
def options(params):
    query = Query("options", cohort=params.get("cohort", "bulk"), compare="")
    return atlas().options(query, params.get("field", ""), params.get("prefix", ""))


@endpoint
def detail(params):
    query = Query.from_params(params)
    try:
        page = int(params.get("compare_page", 1))
    except ValueError:
        raise QueryError("Invalid comparison page.") from None
    if not 1 <= page <= 1000000:
        raise QueryError("Invalid comparison page.")
    return atlas().detail(query, compare_page=page)


@endpoint
def runs(params):
    return atlas().runs(Query.from_params(params), track(params), params.get("group"))


def _chunks(header, stream):
    try:
        yield header
        yield from stream
    finally:
        stream.close()


@endpoint
def export(params):
    fmt = params.get("format", "tsv")
    kind = params.get("kind", "junctions")
    stream = atlas().export(
        Query.from_params(params), kind, fmt, track(params), params.get("group")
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
