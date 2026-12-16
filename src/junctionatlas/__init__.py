"""JunctionAtlas public API. Importing it requires neither Django nor a live catalog."""

from .api import JunctionAtlas
from .query import Query, QueryError, Unavailable

__all__ = ["JunctionAtlas", "Query", "QueryError", "Unavailable"]
__version__ = "0.1.0"
