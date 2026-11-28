"""ENVI raster writing utilities using GDAL.

This module provides ENVI writing functions as convenience wrappers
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
    "gdal_write_envi_file",
    "gdal_write_envi_file_multiple_band",
]


def gdal_write_envi_file(
    filename: Optional[PathLike] = None,
    data: Optional[np.ndarray] = None,
    pixel_width: Optional[float] = None,
    origin_x: Optional[float] = None,
    origin_y: Optional[float] = None,
    missing_value: Optional[float] = None,
    spatial_reference: Optional[Any] = None,
    datatype: Optional[int] = None,
    pixel_height: Optional[float] = None,
    geotransform: Optional[Union[Tuple[float, ...], List[float]]] = None,
    overwrite: bool = True,
    **kwargs,
) -> Tuple[Tuple[float, ...], str]:
    """Write a single-band ENVI format raster file.

    Parameters
    ----------
    filename : str or os.PathLike
        Output file path.
    data : np.ndarray
        2D array of raster data.
    pixel_width : float
        Pixel resolution.
    origin_x : float
        Upper-left X coordinate.
    origin_y : float
        Upper-left Y coordinate.
    missing_value : float
        NoData value.
    spatial_reference : str, int, or osr.SpatialReference
        Spatial reference system.
    datatype : int, optional
        GDAL data type constant. If None, auto-detected from data.dtype.
    pixel_height : float, optional
        Pixel height resolution (defaults to -pixel_width).
    geotransform : tuple or list of float, optional
        Full 6-element GDAL geotransform tuple.
    overwrite : bool, default=True
        Whether to overwrite existing file.

    Returns
    -------
    tuple
        (geotransform, projection_wkt)
    """
    _, out_gt, out_proj = gdal_write_raster_file(
        filename=filename,
        data=data,
        pixel_width=pixel_width,
        pixel_height=pixel_height,
        origin_x=origin_x,
        origin_y=origin_y,
        missing_value=missing_value,
        spatial_reference=spatial_reference,
        datatype=datatype,
        geotransform=geotransform,
        format="ENVI",
        overwrite=overwrite,
        **kwargs,
    )
    return out_gt, out_proj


def gdal_write_envi_file_multiple_band(
    filename: Optional[PathLike] = None,
    data: Optional[np.ndarray] = None,
    pixel_width: Optional[float] = None,
    origin_x: Optional[float] = None,
    origin_y: Optional[float] = None,
    missing_value: Optional[float] = None,
    spatial_reference: Optional[Any] = None,
    datatype: Optional[int] = None,
    pixel_height: Optional[float] = None,
    geotransform: Optional[Union[Tuple[float, ...], List[float]]] = None,
    overwrite: bool = True,
    **kwargs,
) -> Tuple[Tuple[float, ...], str]:
    """Write a multi-band ENVI format raster file.

    Parameters
    ----------
    filename : str or os.PathLike
        Output file path.
    data : np.ndarray
        3D array of raster data (nband, nrow, ncolumn).
    pixel_width : float
        Pixel resolution.
    origin_x : float
        Upper-left X coordinate.
    origin_y : float
        Upper-left Y coordinate.
    missing_value : float
        NoData value.
    spatial_reference : str, int, or osr.SpatialReference
        Spatial reference system.
    datatype : int, optional
        GDAL data type constant. If None, auto-detected from data.dtype.
    pixel_height : float, optional
        Pixel height resolution (defaults to -pixel_width).
    geotransform : tuple or list of float, optional
        Full 6-element GDAL geotransform tuple.
    overwrite : bool, default=True
        Whether to overwrite existing file.

    Returns
    -------
    tuple
        (geotransform, projection_wkt)
    """
    _, out_gt, out_proj = gdal_write_raster_file_multiple_band(
        filename=filename,
        data=data,
        pixel_width=pixel_width,
        pixel_height=pixel_height,
        origin_x=origin_x,
        origin_y=origin_y,
        missing_value=missing_value,
        spatial_reference=spatial_reference,
        datatype=datatype,
        geotransform=geotransform,
        format="ENVI",
        overwrite=overwrite,
        **kwargs,
    )
    return out_gt, out_proj
