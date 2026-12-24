"""Single source of truth for package and embedded renderer versions."""

from __future__ import annotations

from importlib.metadata import PackageNotFoundError, version

try:
    __version__ = version("figmol")
except PackageNotFoundError:
    __version__ = "0.2.1"

MOLSTAR_VERSION = "5.14.0"
