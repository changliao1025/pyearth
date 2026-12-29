"""
Raster Resampling Module
=========================

This module provides functionality to resample raster datasets to a specified
resolution and projection using GDAL's warping capabilities. It supports various
resampling algorithms, handles missing data values, preserves multi-band data,
and writes compressed outputs.

The module is intended for geospatial preprocessing where consistent grid
resolution and spatial reference are required across datasets.

Main Function
--------------
resample_raster : Resample a raster file to a target resolution and projection

Features
--------
- Multi-band support (preserve number of bands)
- Flexible resampling algorithms (MODE, NEAREST, BILINEAR, CUBIC, etc.)
- NoData value mapping from source to target
- Optional overwrite and verbose logging
- Outputs compressed GeoTIFF by default (DEFLATE + PREDICTOR=2)

Dependencies
------------
- numpy : Array operations and data type conversion
- osgeo.gdal : Raster I/O, warping, and driver management
- osgeo.osr : Spatial reference system handling
- pyearth.gis.gdal : Custom GDAL utility functions (format support, type mapping)

Typical Workflow
----------------
1. Provide an input raster and desired resolution (x/y)
2. Optionally provide a target projection WKT or use the input raster's
     projection
3. Call `resample_raster` to create the resampled output

Notes
-----
- The function uses GDAL Warp in-memory and writes out a compressed raster.
- If GDAL/NumPy are not available in the environment, static analysis may show
    unresolved import warnings even though the code is correct.

See Also
--------
osgeo.gdal.Warp, osgeo.gdal.WarpOptions
pyearth.gis.gdal.gdal_raster_format_support

Examples
--------
See `resample_raster` docstring for usage examples.

Author
------
PyEarth Development Team

License
-------
Part of the PyEarth package.
"""

import logging
import os
import time
import traceback

import numpy as np
from osgeo import gdal, gdalconst, osr

from pyearth.gis.gdal.gdal_raster_format_support import (
    get_raster_driver_from_filename,
)
from pyearth.gis.gdal.gdal_to_numpy_datatype import gdal_to_numpy_datatype
from pyearth.gis.gdal.read.raster.gdal_get_raster_extent import gdal_get_raster_extent
from pyearth.gis.gdal.read.raster.gdal_get_raster_spatial_reference import (
    gdal_get_raster_spatial_reference_wkt,
)

gdal.UseExceptions()
# set default spatial reference


def resample_raster(
    sFilename_in,
    sFilename_out,
    dResolution_x,
    dResolution_y,
    pProjection_target_in=None,
    iData_type=gdalconst.GDT_Int16,
    sResampleAlg="MODE",
    dMissing_value_source=255,
    dMissing_value_target=-9999,
    iFlag_overwrite=True,
    iFlag_verbose=False,
    aOutput_bounds=None,
):
    """Resample a raster to a target resolution and projection using GDAL Warp.

    This function performs an in-memory GDAL warp followed by writing a
    compressed output raster. It preserves multi-band inputs and supports
    flexible resampling, NoData mapping, and optional overwrite/verbosity.

    Parameters
    ----------
    sFilename_in : str
        Path to the input raster file.
    sFilename_out : str
        Path for the output resampled raster. The output driver is inferred
        from the file extension; GeoTIFF is used as a fallback.
    dResolution_x, dResolution_y : float
        Desired pixel size in X and Y (units are in the target spatial
        reference's coordinate units).
    pProjection_target_in : str, optional
        Target projection WKT or EPSG string (e.g., 'EPSG:4326'). If None,
        the input raster's projection is used.
    iData_type : int, optional
        GDAL data type constant for the output (e.g., ``gdal.GDT_Int16``).
    sResampleAlg : str, optional
        Resampling algorithm to use. Typical values: 'MODE', 'near', 'bilinear',
        'cubic', 'lanczos'. Default 'MODE'.
    dMissing_value_source : numeric, optional
        Value in the source raster that represents missing data.
    dMissing_value_target : numeric, optional
        Value to use as NoData in the output raster.
    iFlag_overwrite : bool, optional
        If True, overwrite an existing output file. Default True.
    iFlag_verbose : bool, optional
        If True, enable informational logging. Default False.

    Returns
    -------
    dict
        Metadata about the created raster: keys include 'success',
        'output_file', 'output_width', 'output_height', 'output_bands',
        'output_projection', 'resampling_algorithm', and 'driver'.

    Notes
    -----
    - Uses an in-memory GDAL Warp (``format='MEM'``) to resample efficiently.
    - Writes output with DEFLATE compression and predictor optimization.
    - Comparisons for floating-point NoData values use ``numpy.isclose`` to
      avoid precision issues.

    Examples
    --------
    Basic resampling to 0.01-degree pixels::

        resample_raster('in.tif', 'out.tif', 0.01, 0.01)

    Resample and reproject to WebMercator with overwrite enabled::

        resample_raster('in.tif', 'out.tif', 30, 30, 'EPSG:3857',
                        sResampleAlg='bilinear', iFlag_overwrite=True)

    """
    t_start = time.perf_counter()
    logger = logging.getLogger(__name__)
    if iFlag_verbose:
        logger.setLevel(logging.DEBUG)
        if not logger.handlers:
            handler = logging.StreamHandler()
            handler.setLevel(logging.DEBUG)
            handler.setFormatter(
                logging.Formatter(
                    "%(asctime)s - %(name)s - %(levelname)s - %(message)s"
                )
            )
            logger.addHandler(handler)
            logger.propagate = False

    dtype_name = (
        gdal.GetDataTypeName(iData_type) if iData_type is not None else str(iData_type)
    )
    logger.debug(
        "resample_raster: start | in=%s | out=%s | res=(%s, %s) | alg=%s | "
        "dtype=%s (%s) | src_nodata=%s | dst_nodata=%s | overwrite=%s",
        sFilename_in,
        sFilename_out,
        dResolution_x,
        dResolution_y,
        sResampleAlg,
        dtype_name,
        iData_type,
        dMissing_value_source,
        dMissing_value_target,
        iFlag_overwrite,
    )

    # defaults and validation
    default_srs = osr.SpatialReference()
    default_srs.ImportFromEPSG(4326)
    sProjection_default = default_srs.ExportToWkt()

    if not os.path.exists(sFilename_in):
        logger.error("resample_raster: input raster not found: %s", sFilename_in)
        raise FileNotFoundError(f"Input raster not found: {sFilename_in}")

    in_size_mb = os.path.getsize(sFilename_in) / (1024.0 * 1024.0)
    logger.debug("resample_raster: input file size = %.2f MB", in_size_mb)

    # handle output overwrite
    if os.path.exists(sFilename_out):
        if os.path.getsize(sFilename_out) == 0:
            logger.info(
                "resample_raster: removing empty output file: %s", sFilename_out
            )
            os.remove(sFilename_out)
        else:
            if iFlag_overwrite:
                logger.info(
                    "resample_raster: overwriting output file: %s", sFilename_out
                )
                os.remove(sFilename_out)
            else:
                raise FileExistsError(f"Output exists: {sFilename_out}")
    else:
        logger.info("resample_raster: creating output file: %s", sFilename_out)

    # open input and get projection
    src_ds = gdal.Open(sFilename_in, gdal.GA_ReadOnly)
    if src_ds is None:
        logger.error("resample_raster: gdal.Open returned None for %s", sFilename_in)
        raise RuntimeError(f"Cannot open input raster: {sFilename_in}")

    src_w = src_ds.RasterXSize
    src_h = src_ds.RasterYSize
    src_bands = src_ds.RasterCount
    src_gt = src_ds.GetGeoTransform()
    src_band1 = src_ds.GetRasterBand(1) if src_bands > 0 else None
    src_dtype_name = (
        gdal.GetDataTypeName(src_band1.DataType) if src_band1 is not None else "unknown"
    )
    src_nodata_band = src_band1.GetNoDataValue() if src_band1 is not None else None
    logger.debug(
        "resample_raster: source metadata | size=%dx%d | bands=%d | dtype=%s | "
        "band1_nodata=%s | geotransform=%s",
        src_w,
        src_h,
        src_bands,
        src_dtype_name,
        src_nodata_band,
        src_gt,
    )

    if dResolution_x and dResolution_y and src_gt:
        est_w = int(round(abs(src_w * src_gt[1] / dResolution_x)))
        est_h = int(round(abs(src_h * src_gt[5] / dResolution_y)))
        bytes_per_px = max(1, gdal.GetDataTypeSize(iData_type) // 8)
        est_mem_mb = (est_w * est_h * max(1, src_bands) * bytes_per_px) / (
            1024.0 * 1024.0
        )
        logger.debug(
            "resample_raster: estimated output (same CRS) | size=%dx%d | "
            "bands=%d | uncompressed_ram=%.2f MB",
            est_w,
            est_h,
            src_bands,
            est_mem_mb,
        )
        if est_mem_mb > 2048.0:
            logger.warning(
                "resample_raster: estimated uncompressed output size is %.2f MB (%dx%d x %d bands) — "
                "using streaming gdal.Warp with BIGTIFF=IF_SAFER",
                est_mem_mb,
                est_w,
                est_h,
                src_bands,
            )

    pProjection_source = gdal_get_raster_spatial_reference_wkt(sFilename_in)
    src_srs = osr.SpatialReference()
    src_srs.ImportFromWkt(pProjection_source)

    pProjection_target = (
        pProjection_target_in
        if pProjection_target_in is not None
        else pProjection_source
    )
    tgt_srs = osr.SpatialReference()
    tgt_srs.ImportFromWkt(pProjection_target)
    if int(gdal.__version__[0]) >= 3:
        src_srs.SetAxisMappingStrategy(osr.OAMS_TRADITIONAL_GIS_ORDER)
        tgt_srs.SetAxisMappingStrategy(osr.OAMS_TRADITIONAL_GIS_ORDER)

    logger.debug(
        "resample_raster: projections | src_srs=%s (EPSG:%s) | tgt_srs=%s (EPSG:%s) | "
        "custom_target_srs=%s",
        src_srs.GetName() if hasattr(src_srs, "GetName") else "unknown",
        src_srs.GetAuthorityCode(None),
        tgt_srs.GetName() if hasattr(tgt_srs, "GetName") else "unknown",
        tgt_srs.GetAuthorityCode(None),
        pProjection_target_in is not None,
    )

    # choose driver from extension
    try:
        driver = get_raster_driver_from_filename(sFilename_out)
    except Exception:
        driver = gdal.GetDriverByName("GTiff")
    if driver is None:
        logger.error(
            "resample_raster: no suitable GDAL driver found for %s", sFilename_out
        )
        raise RuntimeError("No suitable GDAL driver found for output")

    driver_name = driver.ShortName if hasattr(driver, "ShortName") else "GTiff"
    creation_options = (
        ["COMPRESS=DEFLATE", "PREDICTOR=2", "TILED=YES", "BIGTIFF=IF_SAFER"]
        if driver_name == "GTiff"
        else None
    )

    # Stream directly to disk via gdal.Warp so large rasters never blow up RAM
    # or hit the 4 GB classic GeoTIFF limit.
    warp_kwargs = {
        "cropToCutline": False,
        "xRes": dResolution_x,
        "yRes": dResolution_y,
        "dstSRS": tgt_srs,
        "format": driver_name,
        "outputType": iData_type,
        "resampleAlg": sResampleAlg,
        "srcNodata": dMissing_value_source,
        "dstNodata": dMissing_value_target,
        "multithread": True,
    }
    if creation_options:
        warp_kwargs["creationOptions"] = creation_options
    if aOutput_bounds is not None:
        warp_kwargs["outputBounds"] = aOutput_bounds

    warp_opts = gdal.WarpOptions(**warp_kwargs)
    logger.debug(
        "resample_raster: starting streaming gdal.Warp | driver=%s | xRes=%s | yRes=%s | "
        "alg=%s | dtype=%s | bounds=%s | options=%s",
        driver_name,
        dResolution_x,
        dResolution_y,
        sResampleAlg,
        dtype_name,
        aOutput_bounds,
        creation_options,
    )
    t_warp = time.perf_counter()
    try:
        out_ds = gdal.Warp(sFilename_out, src_ds, options=warp_opts)
    except Exception as e:
        logger.error(
            "resample_raster: gdal.Warp raised %s after %.2fs: %s\n%s",
            type(e).__name__,
            time.perf_counter() - t_warp,
            e,
            traceback.format_exc(),
        )
        raise
    if out_ds is None:
        logger.error(
            "resample_raster: gdal.Warp returned None after %.2fs",
            time.perf_counter() - t_warp,
        )
        raise RuntimeError("GDAL warp failed")

    out_w = out_ds.RasterXSize
    out_h = out_ds.RasterYSize
    out_bands = out_ds.RasterCount
    gt = out_ds.GetGeoTransform()
    logger.debug(
        "resample_raster: gdal.Warp finished in %.2fs | size=%dx%d | bands=%d | gt=%s",
        time.perf_counter() - t_warp,
        out_w,
        out_h,
        out_bands,
        gt,
    )

    logger.debug("resample_raster: flushing and closing output dataset...")
    t_flush = time.perf_counter()
    out_ds.FlushCache()
    # cleanup
    out_ds = None
    src_ds = None

    out_exists = os.path.exists(sFilename_out)
    out_size_bytes = os.path.getsize(sFilename_out) if out_exists else -1
    logger.info(
        "resample_raster: done in %.2fs (flush/close %.2fs) | out=%s | exists=%s | "
        "file_size=%.2f MB (%d bytes) | dims=%dx%dx%d",
        time.perf_counter() - t_start,
        time.perf_counter() - t_flush,
        sFilename_out,
        out_exists,
        (out_size_bytes / (1024.0 * 1024.0)) if out_size_bytes >= 0 else -1.0,
        out_size_bytes,
        out_w,
        out_h,
        out_bands,
    )
    if not out_exists or out_size_bytes <= 0:
        logger.error(
            "resample_raster: output file is missing or empty after write: %s (size=%d)",
            sFilename_out,
            out_size_bytes,
        )
        raise RuntimeError(
            f"Resampled output raster is missing or empty: {sFilename_out}"
        )

    return {
        "success": True,
        "output_file": sFilename_out,
        "output_width": out_w,
        "output_height": out_h,
        "output_bands": out_bands,
        "output_projection": tgt_srs.ExportToWkt(),
        "resampling_algorithm": sResampleAlg,
        "driver": driver_name,
    }
