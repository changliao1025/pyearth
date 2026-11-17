"""Raster dataset reading utilities using GDAL."""

import os
from typing import Any, Dict, List, Optional, Tuple, Union

import numpy as np
from osgeo import gdal, osr

gdal.UseExceptions()

PathLike = Union[str, os.PathLike]

__all__ = [
    "RasterDataset",
    "MultiBandRasterDataset",
    "gdal_read_raster_file",
    "gdal_read_raster_file_multiple_band",
]


class RasterDataset:
    """Container for single-band raster data and spatial metadata.

    Supports indexing and unpacking as a 9-tuple:
    (data, pixel_width, origin_x, origin_y, nrow, ncolumn, missing_value, geotransform, projection_wkt)
    as well as dictionary-style and attribute access.
    """

    def __init__(
        self,
        data: Optional[np.ndarray],
        pixel_width: float,
        origin_x: float,
        origin_y: float,
        nrow: int,
        ncolumn: int,
        missing_value: Optional[float] = None,
        geotransform: Optional[Tuple[float, ...]] = None,
        projection_wkt: str = "",
        pixel_height: Optional[float] = None,
        nband: int = 1,
        spatial_reference: Optional[osr.SpatialReference] = None,
        data_type: Optional[int] = None,
        metadata: Optional[Dict[str, Any]] = None,
    ) -> None:
        self.data = data
        self.dataOut = data
        self.pixel_width = pixel_width
        self.pixelWidth = pixel_width

        if pixel_height is not None:
            self.pixel_height = pixel_height
            self.pixelHeight = pixel_height
        elif geotransform is not None and len(geotransform) >= 6:
            self.pixel_height = geotransform[5]
            self.pixelHeight = geotransform[5]
        else:
            self.pixel_height = -abs(pixel_width)
            self.pixelHeight = -abs(pixel_width)

        self.origin_x = origin_x
        self.originX = origin_x
        self.origin_y = origin_y
        self.originY = origin_y
        self.nrow = nrow
        self.ncolumn = ncolumn
        self.nband = nband
        self.missing_value = missing_value
        self.missingValue = missing_value
        self.nodata_value = missing_value
        self.geotransform = (
            geotransform
            if geotransform is not None
            else (origin_x, pixel_width, 0.0, origin_y, 0.0, self.pixel_height)
        )
        self.projection = projection_wkt
        self.projection_wkt = projection_wkt
        self.spatial_reference = spatial_reference
        self.data_type = data_type
        self.dataType = data_type
        self.metadata = metadata if metadata is not None else {}

    def __iter__(self):
        return iter(
            (
                self.data,
                self.pixel_width,
                self.origin_x,
                self.origin_y,
                self.nrow,
                self.ncolumn,
                self.missing_value,
                self.geotransform,
                self.projection_wkt,
            )
        )

    def __getitem__(self, item: Union[int, str]) -> Any:
        if isinstance(item, int):
            return tuple(self)[item]
        if isinstance(item, str):
            if hasattr(self, item):
                return getattr(self, item)
            if item in self.metadata:
                return self.metadata[item]
        raise KeyError(item)

    def get(self, key: str, default: Any = None) -> Any:
        if hasattr(self, key):
            return getattr(self, key)
        if key in self.metadata:
            return self.metadata[key]
        return default

    def __contains__(self, key: str) -> bool:
        return hasattr(self, key) or (key in self.metadata)

    def keys(self) -> List[str]:
        base_keys = [
            "data",
            "dataOut",
            "pixel_width",
            "pixelWidth",
            "pixel_height",
            "pixelHeight",
            "origin_x",
            "originX",
            "origin_y",
            "originY",
            "nrow",
            "ncolumn",
            "nband",
            "missing_value",
            "missingValue",
            "nodata_value",
            "geotransform",
            "projection",
            "projection_wkt",
            "spatial_reference",
            "data_type",
            "dataType",
        ]
        return base_keys + [k for k in self.metadata if k not in base_keys]

    def values(self) -> List[Any]:
        return [self[k] for k in self.keys()]

    def items(self) -> List[Tuple[str, Any]]:
        return [(k, self[k]) for k in self.keys()]

    def __len__(self) -> int:
        return 9

    def __repr__(self) -> str:
        return (
            f"RasterDataset(shape=({self.nrow}, {self.ncolumn}), "
            f"pixel_size=({self.pixel_width}, {self.pixel_height}), "
            f"origin=({self.origin_x}, {self.origin_y}))"
        )


class MultiBandRasterDataset(RasterDataset):
    """Container for multi-band raster data and spatial metadata.

    Supports indexing and unpacking as a 10-tuple:
    (data, pixel_width, origin_x, origin_y, nband, nrow, ncolumn, missing_value, geotransform, projection_wkt)
    as well as dictionary-style and attribute access.
    """

    def __iter__(self):
        return iter(
            (
                self.data,
                self.pixel_width,
                self.origin_x,
                self.origin_y,
                self.nband,
                self.nrow,
                self.ncolumn,
                self.missing_value,
                self.geotransform,
                self.projection_wkt,
            )
        )

    def __len__(self) -> int:
        return 10

    def __repr__(self) -> str:
        return (
            f"MultiBandRasterDataset(bands={self.nband}, shape=({self.nrow}, {self.ncolumn}), "
            f"pixel_size=({self.pixel_width}, {self.pixel_height}), "
            f"origin=({self.origin_x}, {self.origin_y}))"
        )


def gdal_read_raster_file(
    filename: Optional[PathLike] = None,
    band: Optional[int] = None,
    metadata_only: bool = False,
    **kwargs,
) -> Union[RasterDataset, MultiBandRasterDataset]:
    """Read a raster dataset (GeoTIFF, ENVI, AAIGrid, NetCDF, HDF, PNG, etc.) using GDAL.

    Parameters
    ----------
    filename : str or os.PathLike
        Path to the raster file.
    band : int, optional
        1-based index of the specific band to read. If None and the dataset has 1 band,
        reads the single band. If None and the dataset has multiple bands, reads all bands
        into a 3D array (nband, nrow, ncolumn).
    metadata_only : bool, default=False
        If True, return dataset metadata without reading pixel arrays.

    Returns
    -------
    RasterDataset or MultiBandRasterDataset
        Container with raster data and spatial metadata. Supports dictionary-style access,
        attribute access, and tuple unpacking.

    Raises
    ------
    FileNotFoundError
        If the file does not exist.
    RuntimeError
        If GDAL cannot open the file.
    ValueError
        If metadata is missing or invalid.
    """
    if filename is None:
        filename = kwargs.get("sFilename_in")
    if "iFlag_metadata_only" in kwargs:
        metadata_only = bool(kwargs["iFlag_metadata_only"])
    if "iBand_in" in kwargs and band is None:
        band = kwargs["iBand_in"]

    if filename is None:
        raise ValueError("Filename must be provided.")

    filepath = os.fspath(filename)
    if not os.path.exists(filepath):
        raise FileNotFoundError(f"File {filepath} does not exist.")

    dataset = gdal.Open(filepath, gdal.GA_ReadOnly)
    if dataset is None:
        raise RuntimeError(f"Unable to open raster {filepath}.")

    try:
        try:
            geotransform = dataset.GetGeoTransform(can_return_null=True)
        except TypeError:
            geotransform = dataset.GetGeoTransform()

        if not geotransform:
            raise ValueError(
                f"Raster {filepath} does not provide geotransform metadata."
            )

        origin_x = float(geotransform[0])
        origin_y = float(geotransform[3])
        pixel_width = float(geotransform[1])
        pixel_height = float(geotransform[5])

        ncolumn = dataset.RasterXSize
        nrow = dataset.RasterYSize
        nband = dataset.RasterCount

        if nband < 1:
            raise ValueError(f"Raster {filepath} does not contain any raster bands.")

        projection_wkt = dataset.GetProjectionRef() or dataset.GetProjection() or ""
        spatial_ref = (
            dataset.GetSpatialRef() if hasattr(dataset, "GetSpatialRef") else None
        )
        metadata = dataset.GetMetadata() or {}

        if metadata_only:
            first_band = dataset.GetRasterBand(1)
            data_type = first_band.DataType if first_band is not None else None
            missing_value = (
                first_band.GetNoDataValue() if first_band is not None else None
            )
            if nband > 1 and band is None:
                return MultiBandRasterDataset(
                    data=None,
                    pixel_width=pixel_width,
                    origin_x=origin_x,
                    origin_y=origin_y,
                    nrow=nrow,
                    ncolumn=ncolumn,
                    missing_value=missing_value,
                    geotransform=geotransform,
                    projection_wkt=projection_wkt,
                    pixel_height=pixel_height,
                    nband=nband,
                    spatial_reference=spatial_ref,
                    data_type=data_type,
                    metadata=metadata,
                )
            return RasterDataset(
                data=None,
                pixel_width=pixel_width,
                origin_x=origin_x,
                origin_y=origin_y,
                nrow=nrow,
                ncolumn=ncolumn,
                missing_value=missing_value,
                geotransform=geotransform,
                projection_wkt=projection_wkt,
                pixel_height=pixel_height,
                nband=1 if band is not None else nband,
                spatial_reference=spatial_ref,
                data_type=data_type,
                metadata=metadata,
            )

        if band is not None:
            if band < 1 or band > nband:
                raise ValueError(
                    f"Band index {band} out of range (1 to {nband}) for raster {filepath}."
                )
            b = dataset.GetRasterBand(band)
            if b is None:
                raise ValueError(f"Raster {filepath} is missing band {band}.")
            data = b.ReadAsArray(0, 0, ncolumn, nrow)
            if data is None:
                raise RuntimeError(
                    f"Failed to read raster data from band {band} of {filepath}."
                )
            data_type = b.DataType
            missing_value = b.GetNoDataValue()
            return RasterDataset(
                data=data,
                pixel_width=pixel_width,
                origin_x=origin_x,
                origin_y=origin_y,
                nrow=nrow,
                ncolumn=ncolumn,
                missing_value=missing_value,
                geotransform=geotransform,
                projection_wkt=projection_wkt,
                pixel_height=pixel_height,
                nband=1,
                spatial_reference=spatial_ref,
                data_type=data_type,
                metadata=metadata,
            )

        if nband == 1:
            b = dataset.GetRasterBand(1)
            if b is None:
                raise ValueError(f"Raster {filepath} does not contain a raster band.")
            data = b.ReadAsArray(0, 0, ncolumn, nrow)
            if data is None:
                raise RuntimeError(f"Failed to read raster data from {filepath}.")
            data_type = b.DataType
            missing_value = b.GetNoDataValue()
            return RasterDataset(
                data=data,
                pixel_width=pixel_width,
                origin_x=origin_x,
                origin_y=origin_y,
                nrow=nrow,
                ncolumn=ncolumn,
                missing_value=missing_value,
                geotransform=geotransform,
                projection_wkt=projection_wkt,
                pixel_height=pixel_height,
                nband=1,
                spatial_reference=spatial_ref,
                data_type=data_type,
                metadata=metadata,
            )

        b1 = dataset.GetRasterBand(1)
        if b1 is None:
            raise ValueError(f"Raster {filepath} does not contain raster bands.")
        data_type = b1.DataType
        missing_value = b1.GetNoDataValue()
        first_data = b1.ReadAsArray(0, 0, ncolumn, nrow)
        if first_data is None:
            raise RuntimeError(f"Failed to read raster data from {filepath}.")

        data = np.empty((nband, nrow, ncolumn), dtype=first_data.dtype)
        data[0, :, :] = first_data

        for i_band in range(1, nband):
            bi = dataset.GetRasterBand(i_band + 1)
            if bi is None:
                raise ValueError(f"Raster {filepath} is missing band {i_band + 1}.")
            band_data = bi.ReadAsArray(0, 0, ncolumn, nrow)
            if band_data is None:
                raise RuntimeError(
                    f"Failed to read raster data from band {i_band + 1} of {filepath}."
                )
            data[i_band, :, :] = band_data

        return MultiBandRasterDataset(
            data=data,
            pixel_width=pixel_width,
            origin_x=origin_x,
            origin_y=origin_y,
            nrow=nrow,
            ncolumn=ncolumn,
            missing_value=missing_value,
            geotransform=geotransform,
            projection_wkt=projection_wkt,
            pixel_height=pixel_height,
            nband=nband,
            spatial_reference=spatial_ref,
            data_type=data_type,
            metadata=metadata,
        )
    finally:
        dataset = None


def gdal_read_raster_file_multiple_band(
    filename: Optional[PathLike] = None,
    metadata_only: bool = False,
    **kwargs,
) -> MultiBandRasterDataset:
    """Read a multi-band raster dataset and return stacked data with metadata.

    Parameters
    ----------
    filename : str or os.PathLike
        Path to the raster file.
    metadata_only : bool, default=False
        If True, return only metadata without reading raster data.

    Returns
    -------
    MultiBandRasterDataset
        Container with 3D raster array (nband, nrow, ncolumn) and metadata.
    """
    res = gdal_read_raster_file(
        filename=filename, metadata_only=metadata_only, **kwargs
    )
    if isinstance(res, MultiBandRasterDataset):
        return res

    data_3d = res.data[np.newaxis, :, :] if res.data is not None else None
    return MultiBandRasterDataset(
        data=data_3d,
        pixel_width=res.pixel_width,
        origin_x=res.origin_x,
        origin_y=res.origin_y,
        nrow=res.nrow,
        ncolumn=res.ncolumn,
        missing_value=res.missing_value,
        geotransform=res.geotransform,
        projection_wkt=res.projection_wkt,
        pixel_height=res.pixel_height,
        nband=1,
        spatial_reference=res.spatial_reference,
        data_type=res.data_type,
        metadata=res.metadata,
    )
