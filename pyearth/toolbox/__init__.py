"""PyEarth Toolbox package: geospatial data processing, analysis, conversion, mesh, and math utilities."""

import importlib
from typing import TYPE_CHECKING

if TYPE_CHECKING:
    import pyearth.toolbox.analysis as analysis
    import pyearth.toolbox.conversion as conversion
    import pyearth.toolbox.data as data
    import pyearth.toolbox.date as date
    import pyearth.toolbox.geometry as geometry
    import pyearth.toolbox.management as management
    import pyearth.toolbox.math as math
    import pyearth.toolbox.mesh as mesh
    import pyearth.toolbox.reader as reader

__all__ = [
    "analysis",
    "conversion",
    "data",
    "date",
    "geometry",
    "management",
    "math",
    "mesh",
    "reader",
]

_SUBMODULES = set(__all__)


def __getattr__(name: str):
    if name in _SUBMODULES:
        module = importlib.import_module(f"pyearth.toolbox.{name}")
        globals()[name] = module
        return module
    raise AttributeError(f"module {__name__!r} has no attribute {name!r}")
