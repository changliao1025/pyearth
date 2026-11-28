"""Raster reading and inspection utilities using GDAL."""

from pyearth.gis.gdal.read.raster.gdal_get_raster_extent import gdal_get_raster_extent
from pyearth.gis.gdal.read.raster.gdal_get_raster_spatial_reference import (
    gdal_get_raster_spatial_reference,
    gdal_get_raster_spatial_reference_wkt,
)
from pyearth.gis.gdal.read.raster.gdal_read_raster_file import (
    MultiBandRasterDataset,
    RasterDataset,
    gdal_read_raster_file,
    gdal_read_raster_file_multiple_band,
)

__all__ = [
    # Raster readers and containers
    "RasterDataset",
    "MultiBandRasterDataset",
    "gdal_read_raster_file",
    "gdal_read_raster_file_multiple_band",
    # Extent and spatial reference
    "gdal_get_raster_extent",
    "gdal_get_raster_spatial_reference",
    "gdal_get_raster_spatial_reference_wkt",
]
