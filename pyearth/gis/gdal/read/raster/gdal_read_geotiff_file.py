"""GeoTIFF raster reading utilities using GDAL.

This module provides GeoTIFF reading functions as convenience wrappers
around the general `gdal_read_raster_file` interface.
"""

import os
from typing import Optional, Union

from pyearth.gis.gdal.read.raster.gdal_read_raster_file import (
    MultiBandRasterDataset,
    RasterDataset,
    gdal_read_raster_file,
    gdal_read_raster_file_multiple_band,
)

PathLike = Union[str, os.PathLike]

__all__ = [
    "RasterDataset",
    "MultiBandRasterDataset",
    "gdal_read_geotiff_file",
    "gdal_read_geotiff_file_multiple_band",
]


def gdal_read_geotiff_file(
    filename: Optional[PathLike] = None,
    metadata_only: bool = False,
    **kwargs,
) -> RasterDataset:
    """Read a single-band GeoTIFF raster and return data with metadata.

    Parameters
    ----------
    filename : str or os.PathLike
        Path to the GeoTIFF raster file.
    metadata_only : bool, default=False
        If True, return only metadata without reading raster data.

    Returns
    -------
    RasterDataset
        Container unpackable as a 9-tuple and accessible via dictionary keys or attributes:
        'pixelWidth', 'pixelHeight', 'originX', 'originY', 'nrow', 'ncolumn',
        'geotransform', 'projection', 'dataOut', 'dataType', 'missingValue'.
    """
    return gdal_read_raster_file(
        filename=filename,
        metadata_only=metadata_only,
        **kwargs,
    )


def gdal_read_geotiff_file_multiple_band(
    filename: Optional[PathLike] = None,
    metadata_only: bool = False,
    **kwargs,
) -> MultiBandRasterDataset:
    """Read a multi-band GeoTIFF raster and return stacked data with metadata.

    Parameters
    ----------
    filename : str or os.PathLike
        Path to the GeoTIFF raster file.
    metadata_only : bool, default=False
        If True, return only metadata without reading raster data.

    Returns
    -------
    MultiBandRasterDataset
        Container unpackable as a 10-tuple and accessible via dictionary keys or attributes.
    """
    return gdal_read_raster_file_multiple_band(
        filename=filename,
        metadata_only=metadata_only,
        **kwargs,
    )
