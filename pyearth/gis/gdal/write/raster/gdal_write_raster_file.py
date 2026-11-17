"""General raster writing utilities using GDAL."""

import os
from pathlib import Path
from typing import Any, List, Optional, Tuple, Union

import numpy as np
from osgeo import gdal, osr

from pyearth.gis.gdal.gdal_raster_format_support import (
    get_raster_driver_from_filename,
    get_raster_driver_from_format,
)
from pyearth.gis.gdal.gdal_to_numpy_datatype import numpy_dtype_to_gdal

PathLike = Union[str, os.PathLike]

__all__ = [
    "gdal_write_raster_file",
    "gdal_write_raster_file_multiple_band",
]


def _resolve_projection_wkt(projection: Any) -> str:
    """Normalize a spatial reference or projection to a WKT string."""
    if projection is None:
        return ""
    if isinstance(projection, str):
        return projection
    if isinstance(projection, int):
        srs = osr.SpatialReference()
        srs.ImportFromEPSG(projection)
        return srs.ExportToWkt()
    if hasattr(projection, "ExportToWkt"):
        return projection.ExportToWkt()
    return str(projection)


def gdal_write_raster_file(
    filename: Optional[PathLike] = None,
    data: Optional[np.ndarray] = None,
    pixel_width: Optional[float] = None,
    pixel_height: Optional[float] = None,
    origin_x: Optional[float] = None,
    origin_y: Optional[float] = None,
    missing_value: Optional[float] = None,
    projection: Optional[Any] = None,
    datatype: Optional[int] = None,
    format: Optional[str] = None,
    options: Optional[List[str]] = None,
    compression: Optional[str] = None,
    geotransform: Optional[Union[Tuple[float, ...], List[float]]] = None,
    spatial_reference: Optional[Any] = None,
    overwrite: bool = True,
    **kwargs,
) -> Tuple[str, Tuple[float, ...], str]:
    """Write a single-band or multi-band raster file using GDAL.

    Format is determined automatically from filename extension (e.g. .tif -> GTiff,
    .dat -> ENVI, .asc -> AAIGrid, .png -> PNG, .nc -> netCDF) or explicit format parameter.

    Parameters
    ----------
    filename : str or os.PathLike
        Output raster file path.
    data : np.ndarray
        Raster data array: 2D (nrow, ncolumn) for single-band or 3D (nband, nrow, ncolumn).
    pixel_width : float, optional
        Pixel width resolution.
    pixel_height : float, optional
        Pixel height resolution (typically negative for north-up rasters).
    origin_x : float, optional
        Upper-left X coordinate.
    origin_y : float, optional
        Upper-left Y coordinate.
    missing_value : float, optional
        NoData value to set for the raster band(s).
    projection : str, int, or osr.SpatialReference, optional
        Spatial reference system. Can be WKT string, EPSG integer, or SpatialReference.
    datatype : int, optional
        GDAL data type constant. If None, auto-detected from data.dtype.
    format : str, optional
        GDAL driver name (e.g. 'GTiff', 'ENVI', 'AAIGrid', 'PNG').
        If None, inferred from the filename extension.
    options : list of str, optional
        Driver-specific creation options (e.g. ['COMPRESS=LZW']).
    compression : str, optional
        Compression codec (e.g. 'LZW', 'DEFLATE', 'NONE'). Applied if format is GTiff
        and options is not explicitly provided.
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
    if filename is None:
        filename = kwargs.get("sFilename_in") or kwargs.get("sFilename_out")
    if data is None:
        data = kwargs.get("aData_in") or kwargs.get("aData_out")
    if pixel_width is None:
        pixel_width = kwargs.get("dPixelWidth_in") or kwargs.get("dPixel_width_in")
    if pixel_height is None:
        pixel_height = kwargs.get("dPixelHeight_in") or kwargs.get("dPixel_height_in")
    if origin_x is None:
        origin_x = kwargs.get("dOriginX_in") or kwargs.get("dOrigin_x_in")
    if origin_y is None:
        origin_y = kwargs.get("dOriginY_in") or kwargs.get("dOrigin_y_in")
    if missing_value is None:
        missing_value = kwargs.get("dMissing_value_in") or kwargs.get(
            "dMissingValue_in"
        )
    if projection is None:
        projection = kwargs.get("pProjection_in") or kwargs.get("pSpatial_reference_in")
    if spatial_reference is not None and projection is None:
        projection = spatial_reference
    if datatype is None:
        datatype = (
            kwargs.get("eType") or kwargs.get("iData_type") or kwargs.get("datatype")
        )

    if filename is None or data is None:
        raise ValueError("Both filename and data must be provided.")

    data_arr = np.asarray(data)
    if data_arr.ndim not in (2, 3):
        raise ValueError(
            f"Raster data must be 2D (nrow, ncolumn) or 3D (nband, nrow, ncolumn), got {data_arr.ndim}D array."
        )

    filepath = Path(filename).resolve()
    filepath.parent.mkdir(parents=True, exist_ok=True)

    if filepath.exists():
        if not overwrite:
            raise FileExistsError(f"Output file already exists: {filepath}")
        filepath.unlink()

    if format is not None:
        driver = get_raster_driver_from_format(format)
    else:
        driver = get_raster_driver_from_filename(filepath)

    if driver is None:
        raise RuntimeError(f"Could not find GDAL driver for {filepath}.")

    if data_arr.ndim == 2:
        nband = 1
        nrow, ncolumn = data_arr.shape
    else:
        nband, nrow, ncolumn = data_arr.shape

    if datatype is None:
        try:
            datatype = numpy_dtype_to_gdal(data_arr.dtype)
        except Exception:
            datatype = gdal.GDT_Float32

    creation_options = list(options) if options is not None else []
    driver_name = driver.ShortName

    if not creation_options and driver_name == "GTiff":
        comp = compression if compression is not None else "LZW"
        if comp and comp.upper() != "NONE":
            creation_options.extend(
                [f"COMPRESS={comp.upper()}", "PREDICTOR=2", "BIGTIFF=IF_SAFER"]
            )
            creation_options.extend(["TILED=YES", "BLOCKXSIZE=256", "BLOCKYSIZE=256"])

    # Geotransform resolution
    if geotransform is not None:
        gt = tuple(geotransform)
    else:
        pw = float(pixel_width if pixel_width is not None else 1.0)
        ph = float(pixel_height if pixel_height is not None else -pw)
        ox = float(origin_x if origin_x is not None else 0.0)
        oy = float(origin_y if origin_y is not None else 0.0)
        gt = (ox, pw, 0.0, oy, 0.0, ph)

    proj_wkt = _resolve_projection_wkt(projection)

    has_create = driver.GetMetadataItem(gdal.DCAP_CREATE) == "YES"

    dataset = None
    try:
        if has_create:
            dataset = driver.Create(
                str(filepath), ncolumn, nrow, nband, datatype, options=creation_options
            )
            if dataset is None:
                raise RuntimeError(
                    f"Unable to create raster file: {filepath} with driver {driver_name}"
                )

            dataset.SetGeoTransform(gt)
            if proj_wkt:
                dataset.SetProjection(proj_wkt)

            if nband == 1:
                band_obj = dataset.GetRasterBand(1)
                band_arr = data_arr if data_arr.ndim == 2 else data_arr[0]
                band_obj.WriteArray(band_arr)
                if missing_value is not None:
                    band_obj.SetNoDataValue(float(missing_value))
            else:
                for i in range(nband):
                    band_obj = dataset.GetRasterBand(i + 1)
                    band_obj.WriteArray(data_arr[i])
                    if missing_value is not None:
                        band_obj.SetNoDataValue(float(missing_value))
        else:
            # For drivers supporting only CreateCopy (e.g. PNG, JPEG)
            mem_driver = gdal.GetDriverByName("MEM")
            if mem_driver is None:
                raise RuntimeError("GDAL MEM driver is not available.")
            mem_ds = mem_driver.Create("", ncolumn, nrow, nband, datatype)
            mem_ds.SetGeoTransform(gt)
            if proj_wkt:
                mem_ds.SetProjection(proj_wkt)

            if nband == 1:
                band_obj = mem_ds.GetRasterBand(1)
                band_arr = data_arr if data_arr.ndim == 2 else data_arr[0]
                band_obj.WriteArray(band_arr)
                if missing_value is not None:
                    band_obj.SetNoDataValue(float(missing_value))
            else:
                for i in range(nband):
                    band_obj = mem_ds.GetRasterBand(i + 1)
                    band_obj.WriteArray(data_arr[i])
                    if missing_value is not None:
                        band_obj.SetNoDataValue(float(missing_value))

            dataset = driver.CreateCopy(str(filepath), mem_ds, options=creation_options)
            mem_ds = None
            if dataset is None:
                raise RuntimeError(
                    f"Unable to create raster copy: {filepath} with driver {driver_name}"
                )

        dataset.FlushCache()
        out_gt = dataset.GetGeoTransform()
        out_proj = dataset.GetProjection()
        return str(filepath), out_gt, out_proj
    finally:
        dataset = None


def gdal_write_raster_file_multiple_band(
    filename: Optional[PathLike] = None,
    data: Optional[np.ndarray] = None,
    pixel_width: Optional[float] = None,
    pixel_height: Optional[float] = None,
    origin_x: Optional[float] = None,
    origin_y: Optional[float] = None,
    missing_value: Optional[float] = None,
    projection: Optional[Any] = None,
    datatype: Optional[int] = None,
    format: Optional[str] = None,
    options: Optional[List[str]] = None,
    compression: Optional[str] = None,
    geotransform: Optional[Union[Tuple[float, ...], List[float]]] = None,
    spatial_reference: Optional[Any] = None,
    overwrite: bool = True,
    **kwargs,
) -> Tuple[str, Tuple[float, ...], str]:
    """Write a multi-band raster file using GDAL.

    Parameters
    ----------
    filename : str or os.PathLike
        Output raster file path.
    data : np.ndarray
        3D array of raster data (nband, nrow, ncolumn).
    """
    if data is None:
        data = kwargs.get("aData_in") or kwargs.get("aData_out")
    if data is not None:
        arr = np.asarray(data)
        if arr.ndim != 3:
            raise ValueError(
                f"Multi-band raster expects a 3D array (nband, nrow, ncolumn), got {arr.ndim}D."
            )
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
        format=format,
        options=options,
        compression=compression,
        geotransform=geotransform,
        spatial_reference=spatial_reference,
        overwrite=overwrite,
        **kwargs,
    )
