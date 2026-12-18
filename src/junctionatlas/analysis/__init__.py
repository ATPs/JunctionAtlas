"""Optional, versioned evidence layers. Importing this package requires no build tools."""

from pathlib import Path


def require_staging(root: Path) -> None:
    """Never mutate a released snapshot, including an inactive rollback target."""
    if (root / "manifest.json").exists() or (
        root.parent / "current"
    ).resolve() == root.resolve():
        raise ValueError("Choose an unpublished analysis directory")
