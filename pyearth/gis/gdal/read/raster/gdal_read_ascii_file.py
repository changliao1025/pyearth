"""ASCII raster reading utilities using GDAL.

This module provides ASCII/AAIGrid reading functions as convenience wrappers
around the general `gdal_read_raster_file` interface.
"""

import os
from typing import Optional, Union

from pyearth.gis.gdal.read.raster.gdal_read_raster_file import (
    RasterDataset,
    gdal_read_raster_file,
)

PathLike = Union[str, os.PathLike]

__all__ = ["gdal_read_ascii_file", "RasterDataset"]


def gdal_read_ascii_file(
    filename: Optional[PathLike] = None,
    metadata_only: bool = False,
    **kwargs,
) -> RasterDataset:
    """Read an ASCII/AAIGrid raster file and return data and metadata.

    Parameters
    ----------
    filename : str or os.PathLike
        Path to the ASCII raster file.
    metadata_only : bool, default=False
        If True, return only metadata without reading raster data.

    Returns
    -------
    RasterDataset
        Container unpackable as a 9-tuple and accessible via dictionary keys or attributes.
    """
    return gdal_read_raster_file(
        filename=filename,
        metadata_only=metadata_only,
        **kwargs,
    )
