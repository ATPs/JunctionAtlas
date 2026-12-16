from django.urls import path
from . import views

app_name = "junctionatlas"
urlpatterns = [
    path("", views.index, name="index"),
    path("api/v1/suggest/", views.suggest, name="suggest"),
    path("api/v1/options/", views.options, name="options"),
    path("api/v1/search/", views.search, name="search"),
    path("api/v1/detail/", views.detail, name="detail"),
    path("api/v1/runs/", views.runs, name="runs"),
    path("api/v1/export/", views.export, name="export"),
]
