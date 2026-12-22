from django.urls import path, re_path
from . import views

app_name = "junctionatlas"
urlpatterns = [
    path("", views.index, name="index"),
    path("browse/", views.browse_page, name="browse_page"),
    path("help/", views.help_page, name="help"),
    path("isoform/", views.isoform_page, name="isoform"),
    path("api/v1/isoform/", views.isoform, name="isoform_api"),
    path("api/v1/browse/", views.browse, name="browse"),
    path("api/v1/project-samples/", views.project_samples, name="project_samples"),
    path("api/v1/transcripts/", views.transcripts, name="transcripts"),
    path("api/v1/figure/", views.figure, name="figure"),
    path("api/v1/srav1m/liftover/<int:identifier>/", views.mapping, name="mapping"),
    re_path(
        r"^api/v1/(?P<dataset>srav3h|srav1m|gtexv2|ccle|tcgav2|encode1159)/"
        r"(?P<resource>snaptron|samples)(?:/(?P<identifier>[0-9]{1,10}))?/?$",
        views.compilation,
        name="compilation",
    ),
    path("api/v1/suggest/", views.suggest, name="suggest"),
    path("api/v1/resolve/", views.resolve, name="resolve"),
    path("api/v1/flanks/", views.flanks, name="flanks"),
    path("api/v1/options/", views.options, name="options"),
    path("api/v1/search/", views.search, name="search"),
    path("api/v1/detail/", views.detail, name="detail"),
    path("api/v1/highlights/", views.highlights, name="highlights"),
    path("api/v1/runs/", views.runs, name="runs"),
    path("api/v1/export/", views.export, name="export"),
]
