"""GDAL raster and vector reading utilities."""

from pyearth.gis.gdal.read.raster import (
    MultiBandRasterDataset,
    RasterDataset,
    gdal_get_raster_extent,
    gdal_get_raster_spatial_reference,
    gdal_get_raster_spatial_reference_wkt,
    gdal_read_ascii_file,
    gdal_read_envi_file,
    gdal_read_envi_file_multiple_band,
    gdal_read_geotiff_file,
    gdal_read_geotiff_file_multiple_band,
    gdal_read_raster_file,
    gdal_read_raster_file_multiple_band,
)
from pyearth.gis.gdal.read.vector import (
    VectorDataset,
    gdal_get_vector_boundary,
    gdal_get_vector_extent,
    gdal_get_vector_spatial_reference,
    gdal_get_vector_spatial_reference_wkt,
    gdal_read_vector_file,
)

__all__ = [
    # General raster readers and containers
    "RasterDataset",
    "MultiBandRasterDataset",
    "gdal_read_raster_file",
    "gdal_read_raster_file_multiple_band",
    # Specific raster readers
    "gdal_read_geotiff_file",
    "gdal_read_geotiff_file_multiple_band",
    "gdal_read_envi_file",
    "gdal_read_envi_file_multiple_band",
    "gdal_read_ascii_file",
    "gdal_get_raster_extent",
    "gdal_get_raster_spatial_reference",
    "gdal_get_raster_spatial_reference_wkt",
    # Vector readers and containers
    "VectorDataset",
    "gdal_read_vector_file",
    "gdal_get_vector_extent",
    "gdal_get_vector_boundary",
    "gdal_get_vector_spatial_reference",
    "gdal_get_vector_spatial_reference_wkt",
]
