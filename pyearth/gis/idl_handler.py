"""Unified International Date Line handler for polygon processing.

This module provides a centralized, strategy-based approach to handling polygons
that cross the International Date Line (IDL). It consolidates all IDL-related
operations into a single class with well-defined strategies.

Usage:
    from pyearth.gis.idl_handler import IdlHandler, IdlStrategy

    handler = IdlHandler(IdlStrategy.SPLIT)

    # Detect crossing
    result = handler.detect(coords_array)

    # Transform OGR geometry
    fixed_geoms = handler.fix(ogr_polygon)

    # Unwrap for area calculations
    unwrapped = handler.unwrap(coords_array)
"""

from __future__ import annotations

from dataclasses import dataclass
from enum import Enum
from typing import List, Optional, Tuple, Union

import numpy as np
from osgeo import ogr, osr

__all__ = [
    "IdlHandler",
    "IdlStrategy",
    "IdlResult",
    "IDL_TOLERANCE",
    "IDL_OFFSET",
    "DEFAULT_CUTOFF",
]


# ---------------------------------------------------------------------------
# Module-level constants (single source of truth)
# ---------------------------------------------------------------------------
IDL_TOLERANCE = 1e-6  # Tolerance for detecting points on the IDL (+/-180 deg)
IDL_OFFSET = 1e-7  # Offset to move points off IDL (< IDL_TOLERANCE)
DEFAULT_CUTOFF = -150  # Western-hemisphere threshold for longitude shifting


# ---------------------------------------------------------------------------
# Enums & Data classes
# ---------------------------------------------------------------------------
class IdlStrategy(Enum):
    """Strategy for handling polygons that cross the International Date Line.

    Attributes
    ----------
    CHECK_ONLY : str
        Only detect whether the polygon crosses the IDL. No transformation.
    DROP : str
        Discard any polygons that cross the IDL entirely.
    SPLIT : str
        Split crossing polygons into two sub-polygons (eastern + western hemispheres).
    WRAP_TO_360 : str
        Shift western-hemisphere longitudes by +360 so the polygon becomes continuous
        in the [0, 360] range.
    UNWRAP : str
        Offset all longitudes relative to the first vertex so there are no jumps > 180.
        Best used before area/orientation calculations.
    REORDER : str
        Rotate vertex list until a valid (non-self-intersecting) polygon is found.
    """

    CHECK_ONLY = "check_only"
    DROP = "drop"
    SPLIT = "split"
    WRAP_TO_360 = "wrap_360"
    UNWRAP = "unwrap"
    REORDER = "reorder"


@dataclass
class IdlResult:
    """Encapsulates the result of an IDL processing operation.

    Attributes
    ----------
    crosses_idl : bool
        Whether the input geometry crosses the International Date Line.
    coords : numpy.ndarray or None
        Transformed coordinates when strategy involves coordinate manipulation.
    ogr_geometry : ogr.Geometry or None
        Transformed OGR geometry when using SPLIT or WRAP_TO_360.
    sub_polygons : list of numpy.ndarray or None
        For SPLIT strategy: [eastern_polygon, western_polygon].
    adjusted_coords : numpy.ndarray or None
        When IDL-touching vertices were nudged into the dominant hemisphere.
    """

    crosses_idl: bool
    coords: np.ndarray | None = None
    ogr_geometry: ogr.Geometry | list[ogr.Geometry] | None = None
    sub_polygons: list[np.ndarray] | None = None
    adjusted_coords: np.ndarray | None = None


# ---------------------------------------------------------------------------
# Helper: Shoelace formula (canonical location)
# ---------------------------------------------------------------------------
def calculate_signed_area_shoelace(coords: np.ndarray) -> float:
    """Calculate the signed area of a polygon using the shoelace formula."""
    if not isinstance(coords, np.ndarray) or coords.ndim != 2 or coords.shape[1] != 2:
        raise ValueError("coords must be a 2D numpy array with shape (n, 2)")
    x, y = coords[:, 0], coords[:, 1]
    x_rolled = np.roll(x, -1)
    y_rolled = np.roll(y, -1)
    return float(0.5 * np.sum(x * y_rolled - x_rolled * y))


def _detect_id_crossing(
    coords: np.ndarray,
    idl_tolerance: float = IDL_TOLERANCE,
    idl_offset: float = IDL_OFFSET,
) -> tuple[bool, np.ndarray | None]:
    """Detect whether polygon coordinates cross the International Date Line.

    Distinguishes between actual IDL edge crossings and vertices that merely
    lie on the ±180° meridian.  Vertices on the IDL without edge crossings are
    nudged slightly into the dominant hemisphere.

    Parameters
    ----------
    coords : np.ndarray
        Polygon coordinates as an (n, 2) array of (longitude, latitude).

    Returns
    -------
    tuple[bool, np.ndarray or None]
        ``(True, None)`` — actual IDL edge crossing (or pole-enclosing polygon).
        ``(False, adjusted_coords)`` — no crossing; IDL-touching vertices nudged.
        ``(False, None)`` — too few vertices to form a polygon.

    Raises
    ------
    ValueError
        If *coords* is not a 2-D array with shape (n, 2).
    """
    from pyearth.gis.polar_handler import polygon_includes_pole

    if not isinstance(coords, np.ndarray) or coords.ndim != 2:
        raise ValueError("coords must be a 2D numpy array")
    if coords.shape[1] != 2:
        raise ValueError("coords must have 2 columns (lon, lat)")
    if len(coords) < 3:
        return False, None

    coords_updated = coords.copy()
    lons = coords_updated[:, 0]
    lats = coords_updated[:, 1]

    is_closed = bool(np.allclose(coords_updated[0], coords_updated[-1]))

    # Vertices on the IDL (±180° within tolerance)
    idl_vertices = np.abs(np.abs(lons) - 180.0) < idl_tolerance

    # Hemisphere support from non-IDL vertices
    non_idl_lons = lons[~idl_vertices]
    has_eastern = np.any((non_idl_lons > 0) & (non_idl_lons < 180.0))
    has_western = np.any((non_idl_lons < 0) & (non_idl_lons > -180.0))
    spans_both_hemispheres = has_eastern and has_western

    idl_touch_positive = np.any(np.abs(lons[idl_vertices] - 180.0) < idl_tolerance)
    idl_touch_negative = np.any(np.abs(lons[idl_vertices] + 180.0) < idl_tolerance)
    touches_both_idl_sides = idl_touch_positive and idl_touch_negative

    # A polygon enclosing either pole necessarily crosses the IDL
    if polygon_includes_pole(coords_updated, pole="north") or polygon_includes_pole(
        coords_updated, pole="south"
    ):
        return True, None

    if np.any(idl_vertices):
        lons_next = np.roll(lons, -1)

        eastward_crossings = (
            (lons > 0)
            & (lons < 180.0)
            & (lons_next < 0)
            & ~idl_vertices
            & ~np.roll(idl_vertices, -1)
        )
        westward_crossings = (
            (lons < 0) & (lons_next > 0) & ~idl_vertices & ~np.roll(idl_vertices, -1)
        )

        def _nudge_idl_vertices_and_return_false() -> tuple[bool, np.ndarray]:
            n_pts = len(coords_updated)
            for idx in np.where(idl_vertices)[0]:
                if is_closed and idx == 0:
                    prev_idx = n_pts - 2
                    next_idx = 1
                elif is_closed and idx == n_pts - 1:
                    prev_idx = idx - 1
                    next_idx = 1
                else:
                    prev_idx = (idx - 1) % n_pts
                    next_idx = (idx + 1) % n_pts
                prev_lon = coords_updated[prev_idx, 0]
                next_lon = coords_updated[next_idx, 0]

                neighbor_lons = []
                if abs(abs(prev_lon) - 180.0) >= idl_tolerance:
                    neighbor_lons.append(prev_lon)
                if abs(abs(next_lon) - 180.0) >= idl_tolerance:
                    neighbor_lons.append(next_lon)

                if neighbor_lons:
                    positive_n = sum(1 for lon in neighbor_lons if lon > 0)
                    if positive_n >= len(neighbor_lons) / 2:
                        coords_updated[idx, 0] = 180.0 - idl_offset
                    else:
                        coords_updated[idx, 0] = -180.0 + idl_offset
                else:
                    if np.sum(lons > 0) >= np.sum(lons < 0):
                        coords_updated[idx, 0] = 180.0 - idl_offset
                    else:
                        coords_updated[idx, 0] = -180.0 + idl_offset
            return False, coords_updated

        if touches_both_idl_sides:
            return True, None

        if idl_touch_negative and np.any(lons > 0):
            return True, None
        elif idl_touch_positive and np.any(lons < 0):
            return True, None
        elif not (np.any(eastward_crossings) or np.any(westward_crossings)):
            return _nudge_idl_vertices_and_return_false()
        else:
            return True, None
    else:
        lon_diffs = np.abs(np.diff(lons))
        max_jump = np.max(lon_diffs)
        wrap_jump = abs(lons[-1] - lons[0])
        crossing = bool(max_jump > 180 or wrap_jump > 180)
        return crossing, None


def _unwrap_longitudes(coords: np.ndarray) -> np.ndarray:
    """Unwrap longitudes relative to the first vertex so they are continuous.

    Adjusts longitude values to ensure they are all within 180 degrees of the
    first coordinate, preventing artificial jumps when calculating polygon areas
    or orientation across the International Date Line.

    Parameters
    ----------
    coords : np.ndarray
        Array of shape (n, 2) representing polygon coordinates in
        (longitude, latitude) format.

    Returns
    -------
    np.ndarray
        Array with unwrapped longitude coordinates, same shape as input.
        Latitudes are unchanged.

    Notes
    -----
    The algorithm uses the first longitude as a reference and shifts any
    subsequent longitude that differs by more than 180°:

    - If ``lon - ref > 180``: subtract 360° (move from eastern to western side)
    - If ``lon - ref < -180``: add 360° (move from western to eastern side)

    This produces a continuous longitude sequence suitable for the shoelace
    formula or other calculations that assume no wrap-around.

    Examples
    --------
    >>> import numpy as np
    >>> # Polygon crossing the IDL: longitudes jump from -170 to 170
    >>> coords = np.array([[-170.0, 10.0],
    ...                    [ 170.0, 20.0],
    ...                    [-160.0, 30.0]])
    >>> unwrapped = _unwrap_longitudes(coords)
    >>> unwrapped[:, 0]
    array([-170., -190., -160.])
    # Now longitudes are continuous: no jump > 180° between consecutive vertices
    """
    if not isinstance(coords, np.ndarray) or coords.ndim != 2 or coords.shape[1] != 2:
        raise ValueError("coords must be a 2D numpy array with shape (n, 2)")
    result = coords.copy()
    lons = result[:, 0]
    ref_lon = lons[0]
    diff = lons - ref_lon
    lons[diff > 180] -= 360
    lons[diff < -180] += 360
    return result


def _shift_western_by_360(
    coords: np.ndarray, cutoff: float = DEFAULT_CUTOFF
) -> np.ndarray:
    """Shift western-hemisphere longitudes by +360° for a continuous [0, 360] range.

    Converts polygons that cross the International Date Line from the standard
    [-180, 180] longitude system to a continuous [0, 360] system by adding 360°
    to all longitudes below a cutoff threshold.

    Parameters
    ----------
    coords : np.ndarray
        Array of shape (n, 2) representing polygon coordinates in
        (longitude, latitude) format.
    cutoff : float, optional
        Longitude threshold below which vertices are shifted. Default is -150°,
        which targets western Pacific longitudes near the IDL.

    Returns
    -------
    np.ndarray
        Array with shifted longitudes, same shape as input.
        Latitudes are unchanged.

    Notes
    -----
    Unlike :func:`_unwrap_longitudes` (which is relative to the first vertex),
    this function uses an absolute cutoff to identify vertices that should be
    shifted. It is designed for the ``WRAP_TO_360`` strategy where you want all
    longitudes in a continuous positive range.

    The cutoff of -150° works for typical IDL-crossing polygons in the Pacific:

    - Longitudes < -150° are shifted to [210°, 360°]
    - Longitudes >= -150° remain unchanged

    Examples
    --------
    >>> import numpy as np
    >>> # Polygon crossing the IDL: some vertices in western hemisphere
    >>> coords = np.array([[ 170.0, -10.0],
    ...                    [-170.0,  10.0],
    ...                    [-160.0,  20.0],
    ...                    [ 160.0,  30.0]])
    >>> shifted = _shift_western_by_360(coords)
    >>> shifted[:, 0]
    array([170., 190., 200., 160.])
    # Western longitudes (-170, -160) shifted to 190, 200
    """
    result = coords.copy()
    mask = result[:, 0] < cutoff
    result[mask, 0] += 360.0
    return result


def _check_ccw(coords: np.ndarray) -> bool:
    """Check if polygon vertices are counter-clockwise."""
    if not isinstance(coords, np.ndarray) or coords.ndim != 2 or coords.shape[1] != 2:
        raise ValueError("coords must be a 2D numpy array with shape (n, 2)")
    if len(coords) < 3:
        return True
    return bool(calculate_signed_area_shoelace(coords) > 0)


def _reverse_if_cw(coords: np.ndarray) -> np.ndarray:
    """Reverse vertex order if clockwise."""
    if not _check_ccw(coords):
        return coords[::-1].copy()
    return coords


def _ensure_valid_range(coords: np.ndarray) -> np.ndarray:
    """Ensure longitudes are in [-180, 180]."""
    result = coords.copy()
    result[result[:, 0] > 180, 0] -= 360
    result[result[:, 0] < -180, 0] += 360
    return result


def _close_ring_if_needed(coords: np.ndarray) -> np.ndarray:
    """Append the first vertex to close a polygon ring when needed."""
    if coords.size == 0:
        return coords
    if not isinstance(coords, np.ndarray):
        coords = np.asarray(coords, dtype=np.float64)
    if coords.ndim != 2 or coords.shape[1] != 2:
        raise ValueError("coords must be a 2D array with shape (n, 2)")
    if coords.shape[0] >= 2 and not np.allclose(coords[0], coords[-1]):
        return np.vstack([coords, coords[0]])
    return coords


def _split_international_date_line_polygon(
    aCoord_gcs: np.ndarray,
    idl_tolerance: float = IDL_TOLERANCE,
    idl_offset: float = IDL_OFFSET,
) -> list[np.ndarray]:
    """Split a polygon crossing the IDL into eastern and western sub-polygons."""
    from pyearth.gis.geometry.calculate_intersect_on_great_circle import (
        find_great_circle_intersection_with_meridian,
    )

    coords = np.array(aCoord_gcs, dtype=np.float64)
    if coords.ndim != 2 or coords.shape[1] != 2:
        raise ValueError("coords must be a 2D array with shape (n, 2)")
    if coords.shape[0] < 3:
        raise ValueError("Polygon must have at least 3 unique vertices plus closure")
    if not np.allclose(coords[0], coords[-1]):
        coords = np.vstack([coords, coords[0]])
    if coords.shape[0] < 4:
        raise ValueError("Polygon must have at least 3 unique vertices plus closure")
    if np.any(coords[:, 0] < -180) or np.any(coords[:, 0] > 180):
        raise ValueError("Longitudes must be in [-180, 180]")
    if np.any(coords[:, 1] < -90) or np.any(coords[:, 1] > 90):
        raise ValueError("Latitudes must be in [-90, 90]")
    coords = _reverse_if_cw(coords)
    n_unique = len(coords) - 1
    unique_coords = coords[:n_unique]
    lons_u = unique_coords[:, 0]
    idl_vtx = np.abs(np.abs(lons_u) - 180.0) < idl_tolerance
    non_idl_lons = lons_u[~idl_vtx]
    eastern_count = int(np.sum((non_idl_lons > 0) & (non_idl_lons < 180.0)))
    western_count = int(np.sum((non_idl_lons < 0) & (non_idl_lons > -180.0)))

    # If all non-IDL vertices lie in a single hemisphere (merely touching ±180°),
    # nudge IDL vertices into that hemisphere without splitting.
    if eastern_count == 0 or western_count == 0:
        coords_norm = coords.copy()
        if eastern_count >= western_count:
            for i in range(n_unique):
                if abs(abs(coords_norm[i, 0]) - 180.0) < idl_tolerance:
                    coords_norm[i, 0] = 180.0 - idl_offset
            eastern = _close_ring_if_needed(
                _ensure_valid_range(coords_norm[:-1].copy())
            )
            western = np.empty((0, 2), dtype=np.float64)
        else:
            for i in range(n_unique):
                if abs(abs(coords_norm[i, 0]) - 180.0) < idl_tolerance:
                    coords_norm[i, 0] = -180.0 + idl_offset
            western = _close_ring_if_needed(
                _ensure_valid_range(coords_norm[:-1].copy())
            )
            eastern = np.empty((0, 2), dtype=np.float64)
        return [eastern, western]

    # Rotate ring so index 0 (and the closure vertex at n_unique) is guaranteed
    # to be a non-IDL vertex. This avoids crossings straddling the ring seam.
    start_idx = int(np.where(~idl_vtx)[0][0])
    if start_idx > 0:
        unique_coords = np.roll(unique_coords, -start_idx, axis=0)
    coords = np.vstack([unique_coords, unique_coords[0]])

    def _is_idl_lon(lon: float) -> bool:
        return abs(abs(lon) - 180.0) < idl_tolerance

    def _crosses_idl_pair(lon_a: float, lon_b: float) -> bool:
        return ((lon_a > 0 and lon_b < 0) or (lon_a < 0 and lon_b > 0)) and (
            abs(lon_a - lon_b) > 180.0
        )

    EASTERN_BOUNDARY = 180.0 - idl_offset
    WESTERN_BOUNDARY = -180.0 + idl_offset

    eastern_pts: list = []
    western_pts: list = []

    if float(coords[0, 0]) >= 0:
        active, inactive = eastern_pts, western_pts
    else:
        active, inactive = western_pts, eastern_pts

    def _boundary_for(coords_list):
        return EASTERN_BOUNDARY if coords_list is eastern_pts else WESTERN_BOUNDARY

    active.append([float(coords[0, 0]), float(coords[0, 1])])

    i = 0
    while i < n_unique:
        j = i + 1
        lon_i, lat_i = float(coords[i, 0]), float(coords[i, 1])
        lon_j, lat_j = float(coords[j, 0]), float(coords[j, 1])

        if not _is_idl_lon(lon_j):
            if _crosses_idl_pair(lon_i, lon_j):
                if (
                    abs(abs(lat_i) - 90.0) < 1e-9
                    and abs(abs(lat_j) - 90.0) < 1e-9
                    and lat_i * lat_j > 0
                ):
                    lat_cross = 90.0 if lat_i > 0 else -90.0
                elif lon_i > 0:
                    _, lat_cross = find_great_circle_intersection_with_meridian(
                        lon_i, lat_i, lon_j, lat_j, 180.0
                    )
                else:
                    _, lat_cross = find_great_circle_intersection_with_meridian(
                        lon_j, lat_j, lon_i, lat_i, 180.0
                    )
                active.append([_boundary_for(active), lat_cross])
                active, inactive = inactive, active
                active.append([_boundary_for(active), lat_cross])

            active.append([lon_j, lat_j])
            i = j
        else:
            # Collect contiguous vertex/vertices sitting directly on ±180°
            k = j
            while k < n_unique and _is_idl_lon(float(coords[k, 0])):
                k += 1
            lon_k, lat_k = float(coords[k, 0]), float(coords[k, 1])

            if _crosses_idl_pair(lon_i, lon_k):
                # Crossing through a vertex or meridian segment on ±180°:
                # only the entry vertex (j) belongs to the outgoing hemisphere
                # and only the exit vertex (k - 1) belongs to the incoming
                # hemisphere, avoiding folded zero-width spikes along ±180°.
                active.append([_boundary_for(active), float(coords[j, 1])])
                active, inactive = inactive, active
                active.append([_boundary_for(active), float(coords[k - 1, 1])])
            else:
                # Merely touching ±180° and returning to the same hemisphere
                for idx_idl in range(j, k):
                    active.append([_boundary_for(active), float(coords[idx_idl, 1])])

            active.append([lon_k, lat_k])
            i = k

    eastern_arr = (
        _close_ring_if_needed(_ensure_valid_range(np.array(eastern_pts)))
        if eastern_pts
        else np.empty((0, 2), dtype=np.float64)
    )
    western_arr = (
        _close_ring_if_needed(_ensure_valid_range(np.array(western_pts)))
        if western_pts
        else np.empty((0, 2), dtype=np.float64)
    )
    if eastern_arr.size:
        eastern_arr = _reverse_if_cw(eastern_arr)
    if western_arr.size:
        western_arr = _reverse_if_cw(western_arr)
    return [eastern_arr, western_arr]


def _convert_to_unwrapped_polygon(geometry_in: ogr.Geometry) -> ogr.Geometry | None:
    """Convert an IDL-crossing OGR polygon by shifting western longitudes +360."""
    if geometry_in is None:
        raise ValueError("Input geometry cannot be None")
    srs = None
    try:
        srs = geometry_in.GetSpatialReference()
    except Exception:
        srs = None
    n_geom = geometry_in.GetGeometryCount()
    if n_geom > 0 and geometry_in.GetGeometryType() == ogr.wkbMultiPolygon:
        parts = []
        for i in range(n_geom):
            part = geometry_in.GetGeometryRef(i)
            if part is not None:
                converted = _convert_single_idl_polygon(part, srs=srs)
                if converted is not None:
                    parts.append(converted)
        if parts:
            multi = ogr.Geometry(ogr.wkbMultiPolygon)
            for p in parts:
                multi.AddGeometry(p)
            return multi if len(parts) > 1 else parts[0]
        return None
    return _convert_single_idl_polygon(geometry_in, srs=srs)


def _convert_single_idl_polygon(
    geometry_in: ogr.Geometry, srs: osr.SpatialReference | None = None
) -> ogr.Geometry | None:
    """Convert a single IDL-crossing polygon by shifting western longitudes +360."""
    if geometry_in.GetGeometryType() != ogr.wkbPolygon:
        return None
    outer = geometry_in.GetGeometryRef(0)
    if outer is None:
        return None
    n_pts = outer.GetPointCount()
    coords = [(outer.GetX(i), outer.GetY(i)) for i in range(n_pts)]
    lons = [c[0] for c in coords]
    span = max(lons) - min(lons)
    if span < 180:
        if geometry_in.IsValid():
            return geometry_in
        return None
    new_coords = []
    for lon, lat in coords:
        if lon < DEFAULT_CUTOFF:
            lon += 360.0
        new_coords.append((lon, lat))
    ring = ogr.Geometry(ogr.wkbLinearRing)
    for lon, lat in new_coords:
        ring.AddPoint(lon, lat)
    ring.CloseRings()
    poly = ogr.Geometry(ogr.wkbPolygon)
    poly.AddGeometry(ring)
    if poly.IsValid():
        if srs is not None:
            poly.AssignSpatialReference(srs)
        return poly
    return None


# ---------------------------------------------------------------------------
# Main Handler Class
# ---------------------------------------------------------------------------
class IdlHandler:
    """Centralized International Date Line processor for polygon geometries.

    Use this class to uniformly handle IDL-crossing polygons across your codebase.
    Choose a strategy at construction time; all subsequent operations follow that
    strategy unless overridden.

    Parameters
    ----------
    strategy : IdlStrategy
        How to handle IDL-crossing polygons. Default is ``CHECK_ONLY``.
    longitude_cutoff : float
        The threshold below which longitudes are considered "western".
        Default is -150.
    idl_tolerance : float
        Numerical tolerance for +/-180 detection. Default is 1e-6.
    idl_offset : float
        Offset applied when nudging vertices off +/-180. Default is 1e-7.

    Examples
    --------
    >>> from pyearth.gis.idl_handler import IdlHandler, IdlStrategy
    >>> handler = IdlHandler(IdlStrategy.SPLIT)
    >>> result = handler.detect(np.array([[170, -10], [170, 10], [-170, 10], [-170, -10], [170, -10]]))
    >>> result.crosses_idl
    True
    """

    def __init__(
        self,
        strategy: IdlStrategy = IdlStrategy.CHECK_ONLY,
        longitude_cutoff: float = DEFAULT_CUTOFF,
        idl_tolerance: float = IDL_TOLERANCE,
        idl_offset: float = IDL_OFFSET,
    ):
        self.strategy = strategy
        self.longitude_cutoff = longitude_cutoff
        self.idl_tolerance = idl_tolerance
        self.idl_offset = idl_offset

    def detect(self, coords: np.ndarray | ogr.Geometry) -> IdlResult:
        """Detect whether a polygon or OGR geometry crosses the IDL."""
        if isinstance(coords, ogr.Geometry):
            coords = self._extract_coords(coords)
        crosses, adjusted = _detect_id_crossing(
            coords,
            idl_tolerance=self.idl_tolerance,
            idl_offset=self.idl_offset,
        )
        result = IdlResult(crosses_idl=crosses, adjusted_coords=adjusted)
        if crosses and self.strategy == IdlStrategy.SPLIT:
            result.sub_polygons = _split_international_date_line_polygon(
                coords,
                idl_tolerance=self.idl_tolerance,
                idl_offset=self.idl_offset,
            )
        return result

    def fix(self, ogr_geom: ogr.Geometry) -> list[ogr.Geometry]:
        """Fix an OGR geometry that may cross the IDL based on configured strategy."""
        if ogr_geom is None:
            return []
        try:
            coords = self._extract_coords(ogr_geom)
        except (ValueError, AttributeError):
            return [ogr_geom]
        crosses, _ = _detect_id_crossing(
            coords,
            idl_tolerance=self.idl_tolerance,
            idl_offset=self.idl_offset,
        )
        if not crosses:
            return [ogr_geom]
        if self.strategy == IdlStrategy.DROP:
            return []
        srs = None
        try:
            srs = ogr_geom.GetSpatialReference()
        except Exception:
            srs = None
        if self.strategy == IdlStrategy.SPLIT:
            sub_polys = _split_international_date_line_polygon(
                coords,
                idl_tolerance=self.idl_tolerance,
                idl_offset=self.idl_offset,
            )
            results = []
            for sp in sub_polys:
                if sp.size > 0 and len(sp) >= 4:
                    results.append(self._coords_to_ogr(sp, srs))
            return results
        if self.strategy == IdlStrategy.WRAP_TO_360:
            unwrapped = _shift_western_by_360(coords, self.longitude_cutoff)
            return [self._coords_to_ogr(unwrapped, srs)]
        return [ogr_geom]

    def unwrap(self, coords: np.ndarray) -> np.ndarray:
        """Unwrap longitudes so they are continuous (for area calculations)."""
        return _unwrap_longitudes(coords)

    @staticmethod
    def check_counter_clockwise(coords: np.ndarray) -> bool:
        """Check if polygon coordinates are in counter-clockwise order.

        Handles IDL crossings by unwrapping longitudes first if needed.
        """
        from pyearth.gis.geometry.check_counter_clockwise import check_counter_clockwise

        return check_counter_clockwise(coords)

    @staticmethod
    def calculate_signed_area(coords: np.ndarray) -> float:
        """Calculate the signed area using the shoelace formula."""
        return calculate_signed_area_shoelace(coords)

    @staticmethod
    def _extract_coords(geom: ogr.Geometry) -> np.ndarray:
        """Extract (lon, lat) numpy array from an OGR geometry."""
        from pyearth.gis.location.get_geometry_coordinates import (
            get_geometry_coordinates,
        )

        raw_coords = get_geometry_coordinates(geom)
        if raw_coords is None:
            raise ValueError("Insufficient coordinates extracted from geometry")
        result_coords: np.ndarray | None = (
            (raw_coords[0] if len(raw_coords) > 0 else None)
            if isinstance(raw_coords, list)
            else raw_coords
        )
        if result_coords is None or len(result_coords) < 3:
            raise ValueError("Insufficient coordinates extracted from geometry")
        return result_coords

    @staticmethod
    def _coords_to_ogr(coords: np.ndarray, srs=None) -> ogr.Geometry:
        """Convert a numpy (lon, lat) array to an OGR Polygon."""
        coords = _close_ring_if_needed(coords)
        ring = ogr.Geometry(ogr.wkbLinearRing)
        for lon, lat in coords[:-1]:
            ring.AddPoint(lon, lat)
        ring.CloseRings()
        poly = ogr.Geometry(ogr.wkbPolygon)
        poly.AddGeometry(ring)
        if srs is not None:
            poly.AssignSpatialReference(srs)
        return poly
