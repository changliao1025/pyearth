"""GeoTIFF raster writing utilities using GDAL.

This module provides GeoTIFF writing functions as convenience wrappers
around the general `gdal_write_raster_file` interface.
"""

import os
from typing import Any, List, Optional, Tuple, Union

import numpy as np

from pyearth.gis.gdal.write.raster.gdal_write_raster_file import (
    gdal_write_raster_file,
    gdal_write_raster_file_multiple_band,
)

PathLike = Union[str, os.PathLike]

__all__ = [
    "gdal_write_geotiff_file",
    "gdal_write_geotiff_file_multiple_band",
]


def gdal_write_geotiff_file(
    filename: Optional[PathLike] = None,
    data: Optional[np.ndarray] = None,
    pixel_width: Optional[float] = None,
    pixel_height: Optional[float] = None,
    origin_x: Optional[float] = None,
    origin_y: Optional[float] = None,
    missing_value: Optional[float] = None,
    projection: Optional[Any] = None,
    datatype: Optional[int] = None,
    compression: str = "LZW",
    options: Optional[List[str]] = None,
    geotransform: Optional[Union[Tuple[float, ...], List[float]]] = None,
    spatial_reference: Optional[Any] = None,
    overwrite: bool = True,
    **kwargs,
) -> Tuple[str, Tuple[float, ...], str]:
    """Write a single-band GeoTIFF raster file.

    Parameters
    ----------
    filename : str or os.PathLike
        Output GeoTIFF file path.
    data : np.ndarray
        2D array of raster data (nrow, ncolumn).
    pixel_width : float
        Pixel width resolution.
    pixel_height : float
        Pixel height resolution (typically negative for top-to-bottom rasters).
    origin_x : float
        Upper-left X coordinate.
    origin_y : float
        Upper-left Y coordinate.
    missing_value : float
        NoData value to set for the band.
    projection : str, int, or osr.SpatialReference
        Spatial reference system.
    datatype : int, optional
        GDAL data type constant. If None, auto-detected from data.dtype.
    compression : str, default='LZW'
        Compression codec name (e.g. 'LZW', 'DEFLATE', 'NONE').
    options : list of str, optional
        Creation options.
    geotransform : tuple or list of float, optional
        Full 6-element GDAL geotransform tuple.
    spatial_reference : str, int, or osr.SpatialReference, optional
        Alias for projection.
    overwrite : bool, default=True
        Whether to overwrite existing file.

    Returns
    -------
    tuple
        (filename, geotransform, projection_wkt)
    """
    return gdal_write_raster_file(
        filename=filename,
        data=data,
        pixel_width=pixel_width,
        pixel_height=pixel_height,
        origin_x=origin_x,
        origin_y=origin_y,
        missing_value=missing_value,
        projection=projection,
        datatype=datatype,
        compression=compression,
        options=options,
        geotransform=geotransform,
        spatial_reference=spatial_reference,
        overwrite=overwrite,
        format="GTiff",
        **kwargs,
    )


def gdal_write_geotiff_file_multiple_band(
    filename: Optional[PathLike] = None,
    data: Optional[np.ndarray] = None,
    pixel_width: Optional[float] = None,
    pixel_height: Optional[float] = None,
    origin_x: Optional[float] = None,
    origin_y: Optional[float] = None,
    missing_value: Optional[float] = None,
    projection: Optional[Any] = None,
    datatype: Optional[int] = None,
    compression: str = "LZW",
    options: Optional[List[str]] = None,
    geotransform: Optional[Union[Tuple[float, ...], List[float]]] = None,
    spatial_reference: Optional[Any] = None,
    overwrite: bool = True,
    **kwargs,
) -> Tuple[str, Tuple[float, ...], str]:
    """Write a multi-band GeoTIFF raster file.

    Parameters
    ----------
    filename : str or os.PathLike
        Output GeoTIFF file path.
    data : np.ndarray
        3D array of raster data (nband, nrow, ncolumn).
    pixel_width : float
        Pixel width resolution.
    pixel_height : float
        Pixel height resolution (typically negative for top-to-bottom rasters).
    origin_x : float
        Upper-left X coordinate.
    origin_y : float
        Upper-left Y coordinate.
    missing_value : float
        NoData value to set for the bands.
    projection : str, int, or osr.SpatialReference
        Spatial reference system.
    datatype : int, optional
        GDAL data type constant. If None, auto-detected from data.dtype.
    compression : str, default='LZW'
        Compression codec name (e.g. 'LZW', 'DEFLATE', 'NONE').
    options : list of str, optional
        Creation options.
    geotransform : tuple or list of float, optional
        Full 6-element GDAL geotransform tuple.
    spatial_reference : str, int, or osr.SpatialReference, optional
        Alias for projection.
    overwrite : bool, default=True
        Whether to overwrite existing file.

    Returns
    -------
    tuple
        (filename, geotransform, projection_wkt)
    """
    return gdal_write_raster_file_multiple_band(
        filename=filename,
        data=data,
        pixel_width=pixel_width,
        pixel_height=pixel_height,
        origin_x=origin_x,
        origin_y=origin_y,
        missing_value=missing_value,
        projection=projection,
        datatype=datatype,
        compression=compression,
        options=options,
        geotransform=geotransform,
        spatial_reference=spatial_reference,
        overwrite=overwrite,
        format="GTiff",
        **kwargs,
    )
