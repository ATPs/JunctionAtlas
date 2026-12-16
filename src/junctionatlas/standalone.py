"""Django settings and URL configuration for the loopback browser."""

import os
import secrets

from django.urls import include, path


SECRET_KEY = secrets.token_urlsafe(50)
DEBUG = False
ALLOWED_HOSTS = ["127.0.0.1", "localhost"]

ROOT_URLCONF = __name__
INSTALLED_APPS = ["django.contrib.staticfiles", "junctionatlas.web"]
MIDDLEWARE = [
    "django.middleware.security.SecurityMiddleware",
    "django.middleware.common.CommonMiddleware",
]
TEMPLATES = [
    {
        "BACKEND": "django.template.backends.django.DjangoTemplates",
        "APP_DIRS": True,
        "OPTIONS": {
            "context_processors": ["django.template.context_processors.request"]
        },
    },
]
STATIC_URL = "/static/"

JUNCTIONATLAS_CONFIG = os.environ.get("JUNCTIONATLAS_CONFIG")

urlpatterns = [path("", include("junctionatlas.web.urls"))]
