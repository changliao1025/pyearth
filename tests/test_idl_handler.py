import numpy as np
import pytest
from osgeo import ogr, osr

from pyearth.gis.idl_handler import (
    IDL_OFFSET,
    IDL_TOLERANCE,
    IdlHandler,
    IdlResult,
    IdlStrategy,
    _detect_id_crossing,
    _split_international_date_line_polygon,
    calculate_signed_area_shoelace,
)


def _coords_to_ogr_polygon(
    coords: np.ndarray, srs: osr.SpatialReference | None = None
) -> ogr.Geometry:
    ring = ogr.Geometry(ogr.wkbLinearRing)
    for lon, lat in coords:
        ring.AddPoint(float(lon), float(lat))
    ring.CloseRings()
    poly = ogr.Geometry(ogr.wkbPolygon)
    poly.AddGeometry(ring)
    if srs is not None:
        poly.AssignSpatialReference(srs)
    return poly


def _assert_valid_split_halves(
    eastern: np.ndarray,
    western: np.ndarray,
    idl_offset: float = IDL_OFFSET,
) -> tuple[ogr.Geometry, ogr.Geometry]:
    """Assert structural, hemisphere, orientation, and OGR validity for both split halves."""
    assert len(eastern) >= 4
    assert len(western) >= 4
    assert np.allclose(eastern[0], eastern[-1])
    assert np.allclose(western[0], western[-1])
    assert np.all((eastern[:, 0] > 0.0) & (eastern[:, 0] <= 180.0 - idl_offset + 1e-12))
    assert np.all(
        (western[:, 0] < 0.0) & (western[:, 0] >= -180.0 + idl_offset - 1e-12)
    )
    assert calculate_signed_area_shoelace(eastern) > 0
    assert calculate_signed_area_shoelace(western) > 0

    east_poly = _coords_to_ogr_polygon(eastern)
    west_poly = _coords_to_ogr_polygon(western)
    assert east_poly.IsValid(), f"Invalid eastern polygon: {eastern.tolist()}"
    assert west_poly.IsValid(), f"Invalid western polygon: {western.tolist()}"
    assert east_poly.GetArea() > 0
    assert west_poly.GetArea() > 0
    return east_poly, west_poly


# ---------------------------------------------------------------------------
# Basic detection tests
# ---------------------------------------------------------------------------
def test_idl_handler_detect_crossing():
    coords = np.array(
        [
            [170.0, -10.0],
            [170.0, 10.0],
            [-170.0, 10.0],
            [-170.0, -10.0],
            [170.0, -10.0],
        ]
    )
    handler = IdlHandler(strategy=IdlStrategy.CHECK_ONLY)
    result = handler.detect(coords)
    assert isinstance(result, IdlResult)
    assert result.crosses_idl is True
    assert result.sub_polygons is None


@pytest.mark.parametrize(
    "coords",
    [
        # Pure eastern hemisphere
        np.array([[10.0, 0.0], [20.0, 0.0], [20.0, 10.0], [10.0, 10.0], [10.0, 0.0]]),
        # Pure western hemisphere
        np.array(
            [[-20.0, 0.0], [-10.0, 0.0], [-10.0, 10.0], [-20.0, 10.0], [-20.0, 0.0]]
        ),
        # Crossing the Prime Meridian (0°), NOT the IDL
        np.array(
            [[-10.0, -5.0], [10.0, -5.0], [10.0, 5.0], [-10.0, 5.0], [-10.0, -5.0]]
        ),
        # Close to +180° without crossing
        np.array(
            [[175.0, 20.0], [179.9, 20.0], [179.9, 25.0], [175.0, 25.0], [175.0, 20.0]]
        ),
        # Close to -180° without crossing
        np.array(
            [
                [-179.9, -25.0],
                [-175.0, -25.0],
                [-175.0, -20.0],
                [-179.9, -20.0],
                [-179.9, -25.0],
            ]
        ),
    ],
)
def test_idl_handler_detect_non_crossing(coords):
    handler = IdlHandler(strategy=IdlStrategy.CHECK_ONLY)
    result = handler.detect(coords)
    assert result.crosses_idl is False


def test_idl_handler_detect_too_few_vertices():
    handler = IdlHandler(strategy=IdlStrategy.CHECK_ONLY)
    result = handler.detect(np.array([[170.0, 0.0], [-170.0, 0.0]]))
    assert result.crosses_idl is False
    assert result.adjusted_coords is None


# ---------------------------------------------------------------------------
# Single-hemisphere touching ±180° scenarios
# ---------------------------------------------------------------------------
def test_idl_handler_split_touching_idl_single_hemisphere_east():
    """Polygon touching +180° from only the eastern hemisphere should not split."""
    coords = np.array(
        [
            [175.0, 60.0],
            [180.0, 60.0],
            [180.0, 64.0],
            [175.0, 64.0],
            [175.0, 60.0],
        ]
    )
    handler = IdlHandler(strategy=IdlStrategy.SPLIT)
    result = handler.detect(coords)
    assert result.crosses_idl is False
    assert result.adjusted_coords is not None
    assert np.all(
        (result.adjusted_coords[:, 0] > 0.0) & (result.adjusted_coords[:, 0] < 180.0)
    )


def test_idl_handler_split_touching_idl_single_hemisphere_west():
    """Polygon touching -180° from only the western hemisphere should not split."""
    coords = np.array(
        [
            [-180.0, -64.0],
            [-175.0, -64.0],
            [-175.0, -60.0],
            [-180.0, -60.0],
            [-180.0, -64.0],
        ]
    )
    handler = IdlHandler(strategy=IdlStrategy.SPLIT)
    result = handler.detect(coords)
    assert result.crosses_idl is False
    assert result.adjusted_coords is not None
    assert np.all(
        (result.adjusted_coords[:, 0] < 0.0) & (result.adjusted_coords[:, 0] > -180.0)
    )


def test_idl_handler_unclosed_touching_idl_at_last_vertex():
    """Unclosed polygon with an IDL vertex at the last index must nudge all IDL vertices."""
    coords = np.array(
        [
            [175.0, 60.0],
            [175.0, 64.0],
            [180.0, 64.0],
            [180.0, 60.0],
        ]
    )
    crosses, adjusted = _detect_id_crossing(coords)
    assert crosses is False
    assert adjusted is not None
    assert np.all((adjusted[:, 0] > 0.0) & (adjusted[:, 0] < 180.0))


@pytest.mark.parametrize(
    "coords,expected_hemisphere",
    [
        # Eastern vertices with -180° representation
        (
            np.array(
                [
                    [175.0, 60.0],
                    [-180.0, 60.0],
                    [-180.0, 64.0],
                    [175.0, 64.0],
                    [175.0, 60.0],
                ]
            ),
            "east",
        ),
        # Western vertices with +180° representation
        (
            np.array(
                [
                    [-175.0, -60.0],
                    [180.0, -60.0],
                    [180.0, -64.0],
                    [-175.0, -64.0],
                    [-175.0, -60.0],
                ]
            ),
            "west",
        ),
        # Eastern vertices with mixed +180° and -180°
        (
            np.array(
                [
                    [175.0, 60.0],
                    [180.0, 60.0],
                    [-180.0, 64.0],
                    [175.0, 64.0],
                    [175.0, 60.0],
                ]
            ),
            "east",
        ),
    ],
)
def test_idl_handler_single_hemisphere_mixed_idl_sign(coords, expected_hemisphere):
    """Single-hemisphere polygon with opposite-sign ±180° vertices is normalized to one valid polygon."""
    handler = IdlHandler(strategy=IdlStrategy.SPLIT)
    result = handler.detect(coords)
    assert result.crosses_idl is True
    assert result.sub_polygons is not None
    eastern, western = result.sub_polygons

    if expected_hemisphere == "east":
        assert eastern.size > 0 and western.size == 0
        assert np.all((eastern[:, 0] > 0.0) & (eastern[:, 0] < 180.0))
        assert _coords_to_ogr_polygon(eastern).IsValid()
    else:
        assert western.size > 0 and eastern.size == 0
        assert np.all((western[:, 0] < 0.0) & (western[:, 0] > -180.0))
        assert _coords_to_ogr_polygon(western).IsValid()

    # OGR fix() should drop the empty half and return exactly 1 valid polygon
    fixed = handler.fix(_coords_to_ogr_polygon(coords))
    assert len(fixed) == 1
    assert fixed[0].IsValid()


# ---------------------------------------------------------------------------
# Standard & multi-latitude crossing splits
# ---------------------------------------------------------------------------
@pytest.mark.parametrize(
    "coords",
    [
        # Straddling equator, starting eastern
        np.array(
            [
                [170.0, -10.0],
                [170.0, 10.0],
                [-170.0, 10.0],
                [-170.0, -10.0],
                [170.0, -10.0],
            ]
        ),
        # Straddling equator, starting western
        np.array(
            [
                [-170.0, -10.0],
                [170.0, -10.0],
                [170.0, 10.0],
                [-170.0, 10.0],
                [-170.0, -10.0],
            ]
        ),
        # Northern hemisphere
        np.array(
            [
                [172.0, 40.0],
                [-172.0, 40.0],
                [-172.0, 50.0],
                [172.0, 50.0],
                [172.0, 40.0],
            ]
        ),
        # Southern hemisphere
        np.array(
            [
                [172.0, -50.0],
                [-172.0, -50.0],
                [-172.0, -40.0],
                [172.0, -40.0],
                [172.0, -50.0],
            ]
        ),
        # Equatorial edge (lat == 0.0)
        np.array(
            [[175.0, 0.0], [-175.0, 0.0], [-175.0, 5.0], [175.0, 5.0], [175.0, 0.0]]
        ),
        # Complex hexagonal / Voronoi-like cell across IDL
        np.array(
            [
                [176.0, 10.0],
                [179.0, 8.0],
                [-178.0, 10.0],
                [-177.0, 14.0],
                [-179.5, 16.0],
                [177.5, 14.0],
                [176.0, 10.0],
            ]
        ),
        # Complex 10-vertex symmetric polygon straddling equator and IDL
        np.array(
            [
                [175.0, 0.0],
                [178.0, 2.0],
                [179.0, 5.0],
                [-179.0, 5.0],
                [-178.0, 2.0],
                [-175.0, 0.0],
                [-178.0, -2.0],
                [-179.0, -5.0],
                [179.0, -5.0],
                [178.0, -2.0],
                [175.0, 0.0],
            ]
        ),
    ],
)
def test_idl_handler_split_standard_crossings(coords):
    handler = IdlHandler(strategy=IdlStrategy.SPLIT)
    result = handler.detect(coords)
    assert result.crosses_idl is True
    assert result.sub_polygons is not None
    assert len(result.sub_polygons) == 2
    _assert_valid_split_halves(*result.sub_polygons)


# ---------------------------------------------------------------------------
# Crossing with vertices directly on ±180°
# ---------------------------------------------------------------------------
def test_idl_handler_split_with_vertex_on_idl():
    """Polygon crossing the IDL where one crossing passes through a vertex on ±180°."""
    coords = np.array(
        [
            [177.0, 60.0],
            [-177.0, 60.0],
            [-178.0, 64.0],
            [180.0, 64.0],
            [176.0, 64.0],
            [177.0, 60.0],
        ]
    )
    handler = IdlHandler(strategy=IdlStrategy.SPLIT)
    result = handler.detect(coords)
    assert result.crosses_idl is True
    assert result.sub_polygons is not None
    eastern, western = result.sub_polygons
    _assert_valid_split_halves(eastern, western)
    assert np.any(np.isclose(eastern[:, 1], 64.0))
    assert np.any(np.isclose(western[:, 1], 64.0))


@pytest.mark.parametrize(
    "idl_lon_a,idl_lon_b",
    [
        (180.0, -180.0),
        (180.0, 180.0),
        (-180.0, -180.0),
        (-180.0, 180.0),
    ],
)
def test_idl_handler_split_both_crossings_on_idl_starting_on_idl(idl_lon_a, idl_lon_b):
    """Polygon where both crossings pass through vertices on ±180° and vertex 0 is on ±180°."""
    coords = np.array(
        [
            [idl_lon_a, 60.0],
            [-176.0, 60.0],
            [-176.0, 64.0],
            [idl_lon_b, 64.0],
            [176.0, 64.0],
            [176.0, 60.0],
            [idl_lon_a, 60.0],
        ]
    )
    handler = IdlHandler(strategy=IdlStrategy.SPLIT)
    result = handler.detect(coords)
    assert result.crosses_idl is True
    assert result.sub_polygons is not None
    eastern, western = result.sub_polygons
    east_poly, west_poly = _assert_valid_split_halves(eastern, western)
    # Each half is a 4° x 4° rectangle (area = 16)
    assert np.isclose(east_poly.GetArea(), 16.0, atol=1e-4)
    assert np.isclose(west_poly.GetArea(), 16.0, atol=1e-4)


@pytest.mark.parametrize("reverse", [False, True])
def test_idl_handler_split_contiguous_idl_run_east_taller(reverse):
    """Crossing along a 2-vertex meridian segment on ±180° (eastern half taller) must not create a spike."""
    coords = np.array(
        [
            [176.0, 60.0],
            [180.0, 60.0],
            [180.0, 64.0],
            [-176.0, 64.0],
            [-176.0, 66.0],
            [180.0, 66.0],
            [176.0, 66.0],
            [176.0, 60.0],
        ]
    )
    if reverse:
        coords = coords[::-1].copy()
    handler = IdlHandler(strategy=IdlStrategy.SPLIT)
    result = handler.detect(coords)
    assert result.crosses_idl is True
    assert result.sub_polygons is not None
    east_poly, west_poly = _assert_valid_split_halves(*result.sub_polygons)
    # Eastern: [176, 180] x [60, 66] -> area 24; Western: [-180, -176] x [64, 66] -> area 8
    assert np.isclose(east_poly.GetArea(), 24.0, atol=1e-4)
    assert np.isclose(west_poly.GetArea(), 8.0, atol=1e-4)


@pytest.mark.parametrize("reverse", [False, True])
def test_idl_handler_split_contiguous_idl_run_west_taller(reverse):
    """Crossing along a 2-vertex meridian segment on ±180° (western half taller) must not create a spike."""
    coords = np.array(
        [
            [176.0, 64.0],
            [180.0, 64.0],
            [180.0, 60.0],
            [-176.0, 60.0],
            [-176.0, 66.0],
            [180.0, 66.0],
            [176.0, 66.0],
            [176.0, 64.0],
        ]
    )
    if reverse:
        coords = coords[::-1].copy()
    handler = IdlHandler(strategy=IdlStrategy.SPLIT)
    result = handler.detect(coords)
    assert result.crosses_idl is True
    assert result.sub_polygons is not None
    east_poly, west_poly = _assert_valid_split_halves(*result.sub_polygons)
    # Eastern: [176, 180] x [64, 66] -> area 8; Western: [-180, -176] x [60, 66] -> area 24
    assert np.isclose(east_poly.GetArea(), 8.0, atol=1e-4)
    assert np.isclose(west_poly.GetArea(), 24.0, atol=1e-4)


def test_idl_handler_split_crossing_plus_non_crossing_idl_touch():
    """Polygon that crosses the IDL AND has an eastern lobe touching +180° outside the cut segment."""
    coords = np.array(
        [
            [176.0, 60.0],
            [-176.0, 60.0],
            [-176.0, 66.0],
            [176.0, 66.0],
            [174.0, 63.0],
            [174.0, 56.0],
            [180.0, 58.0],  # touches +180° south of the [60, 66] crossing segment
            [176.0, 60.0],
        ]
    )
    handler = IdlHandler(strategy=IdlStrategy.SPLIT)
    result = handler.detect(coords)
    assert result.crosses_idl is True
    assert result.sub_polygons is not None
    eastern, western = result.sub_polygons
    _assert_valid_split_halves(eastern, western)
    assert np.any(np.isclose(eastern[:, 1], 58.0))


# ---------------------------------------------------------------------------
# Triangles (closed & unclosed) and near-tolerance vertices
# ---------------------------------------------------------------------------
@pytest.mark.parametrize("closed", [True, False])
def test_idl_handler_split_triangle_with_idl_vertex(closed):
    """Triangle crossing IDL with one vertex on 180° (both closed and unclosed inputs)."""
    coords = np.array(
        [
            [175.0, 20.0],
            [-175.0, 20.0],
            [180.0, 26.0],
        ]
    )
    if closed:
        coords = np.vstack([coords, coords[0]])
    handler = IdlHandler(strategy=IdlStrategy.SPLIT)
    result = handler.detect(coords)
    assert result.crosses_idl is True
    assert result.sub_polygons is not None
    _assert_valid_split_halves(*result.sub_polygons)


def test_idl_handler_split_vertices_within_idl_tolerance():
    """Vertices within IDL_TOLERANCE of ±180° should behave identically to exact ±180°."""
    eps = IDL_TOLERANCE * 0.1
    coords = np.array(
        [
            [180.0 - eps, 50.0],
            [-176.0, 50.0],
            [-176.0, 54.0],
            [-180.0 + eps, 54.0],
            [176.0, 54.0],
            [176.0, 50.0],
            [180.0 - eps, 50.0],
        ]
    )
    handler = IdlHandler(strategy=IdlStrategy.SPLIT)
    result = handler.detect(coords)
    assert result.crosses_idl is True
    assert result.sub_polygons is not None
    _assert_valid_split_halves(*result.sub_polygons)


@pytest.mark.parametrize(
    "coords",
    [
        # Very narrow high-resolution cell (~0.001° wide, outside IDL_TOLERANCE)
        np.array(
            [
                [179.9995, 35.0],
                [-179.9995, 35.0],
                [-179.9995, 35.001],
                [179.9995, 35.001],
                [179.9995, 35.0],
            ]
        ),
        # Highly asymmetric: wide eastern side, tiny western sliver
        np.array(
            [
                [170.0, 20.0],
                [-179.99, 20.0],
                [-179.99, 25.0],
                [170.0, 25.0],
                [170.0, 20.0],
            ]
        ),
        # Highly asymmetric: tiny eastern sliver, wide western side
        np.array(
            [
                [179.99, -25.0],
                [-170.0, -25.0],
                [-170.0, -20.0],
                [179.99, -20.0],
                [179.99, -25.0],
            ]
        ),
    ],
)
def test_idl_handler_split_high_res_and_asymmetric_slivers(coords):
    """Very narrow high-resolution cells and highly asymmetric sliver splits stay valid."""
    handler = IdlHandler(strategy=IdlStrategy.SPLIT)
    result = handler.detect(coords)
    assert result.crosses_idl is True
    assert result.sub_polygons is not None
    _assert_valid_split_halves(*result.sub_polygons)


@pytest.mark.parametrize(
    "coords,expected_east_len,expected_west_len",
    [
        # 1 vertex in East, 2 in West -> eastern triangle (4), western quad (5)
        (
            np.array([[178.0, 30.0], [-178.0, 28.0], [-178.0, 32.0], [178.0, 30.0]]),
            4,
            5,
        ),
        # 2 vertices in East, 1 in West -> eastern quad (5), western triangle (4)
        (
            np.array([[178.0, 28.0], [-178.0, 30.0], [178.0, 32.0], [178.0, 28.0]]),
            5,
            4,
        ),
    ],
)
def test_idl_handler_split_triangle_no_idl_vertex(
    coords, expected_east_len, expected_west_len
):
    """Triangle crossing IDL with no vertex on ±180° splits into a triangle and a quad."""
    handler = IdlHandler(strategy=IdlStrategy.SPLIT)
    result = handler.detect(coords)
    assert result.crosses_idl is True
    assert result.sub_polygons is not None
    eastern, western = result.sub_polygons
    _assert_valid_split_halves(eastern, western)
    assert len(eastern) == expected_east_len
    assert len(western) == expected_west_len


@pytest.mark.parametrize("reverse", [False, True])
def test_idl_handler_split_contiguous_3_vertex_mixed_sign_idl_run(reverse):
    """3-vertex mixed-sign (+180/-180/+180) meridian run starting in the middle of the run."""
    base = np.array(
        [
            [-180.0, 62.0],  # starts in the middle of the 3-vertex ±180° run
            [180.0, 64.0],
            [-176.0, 64.0],
            [-176.0, 66.0],
            [180.0, 66.0],
            [176.0, 66.0],
            [176.0, 60.0],
            [180.0, 60.0],
        ]
    )
    if reverse:
        base = base[::-1].copy()
    coords = np.vstack([base, base[0]])
    handler = IdlHandler(strategy=IdlStrategy.SPLIT)
    result = handler.detect(coords)
    assert result.crosses_idl is True
    assert result.sub_polygons is not None
    east_poly, west_poly = _assert_valid_split_halves(*result.sub_polygons)
    assert np.isclose(east_poly.GetArea(), 24.0, atol=1e-4)
    assert np.isclose(west_poly.GetArea(), 8.0, atol=1e-4)


# ---------------------------------------------------------------------------
# Boundary touching a pole (NOT enclosing the pole)
# ---------------------------------------------------------------------------
@pytest.mark.parametrize("pole_lat,base_lat", [(90.0, 85.0), (-90.0, -85.0)])
def test_idl_handler_split_edge_along_pole_latitude(pole_lat, base_lat):
    """Lat-lon cell touching ±90° along its top/bottom edge (not enclosing the pole)."""
    coords = np.array(
        [
            [170.0, base_lat],
            [170.0, pole_lat],
            [-170.0, pole_lat],
            [-170.0, base_lat],
            [170.0, base_lat],
        ]
    )
    handler = IdlHandler(strategy=IdlStrategy.SPLIT)
    result = handler.detect(coords)
    assert result.crosses_idl is True
    assert result.sub_polygons is not None
    eastern, western = result.sub_polygons
    _assert_valid_split_halves(eastern, western)
    assert np.any(np.isclose(eastern[:, 1], pole_lat))
    assert np.any(np.isclose(western[:, 1], pole_lat))


# ---------------------------------------------------------------------------
# Exhaustive rotation & winding invariance
# ---------------------------------------------------------------------------
@pytest.mark.parametrize(
    "base_ring",
    [
        # Direct edge crossings
        np.array([[170.0, -10.0], [-170.0, -10.0], [-170.0, 10.0], [170.0, 10.0]]),
        # Single vertex on +180°
        np.array(
            [
                [177.0, 60.0],
                [-177.0, 60.0],
                [-178.0, 64.0],
                [180.0, 64.0],
                [176.0, 64.0],
            ]
        ),
        # Both crossings on ±180°
        np.array(
            [
                [180.0, 60.0],
                [-176.0, 60.0],
                [-176.0, 64.0],
                [-180.0, 64.0],
                [176.0, 64.0],
                [176.0, 60.0],
            ]
        ),
        # Contiguous 2-vertex run on ±180°
        np.array(
            [
                [176.0, 60.0],
                [180.0, 60.0],
                [180.0, 64.0],
                [-176.0, 64.0],
                [-176.0, 66.0],
                [176.0, 66.0],
            ]
        ),
    ],
)
def test_idl_handler_split_rotation_and_winding_invariance(base_ring):
    """Splitting must be invariant to starting vertex and CW/CCW vertex ordering."""
    handler = IdlHandler(strategy=IdlStrategy.SPLIT)
    ref_east_area = None
    ref_west_area = None

    for reverse in (False, True):
        ring = base_ring[::-1] if reverse else base_ring
        for shift in range(len(ring)):
            rotated = np.roll(ring, -shift, axis=0)
            closed = np.vstack([rotated, rotated[0]])
            result = handler.detect(closed)
            assert result.crosses_idl is True
            assert result.sub_polygons is not None
            east_poly, west_poly = _assert_valid_split_halves(*result.sub_polygons)
            if ref_east_area is None:
                ref_east_area = east_poly.GetArea()
                ref_west_area = west_poly.GetArea()
            else:
                assert np.isclose(east_poly.GetArea(), ref_east_area, atol=1e-6)
                assert np.isclose(west_poly.GetArea(), ref_west_area, atol=1e-6)


# ---------------------------------------------------------------------------
# Unwrap, CCW, signed area, and custom tolerance/offset
# ---------------------------------------------------------------------------
def test_idl_handler_unwrap():
    coords = np.array(
        [
            [170.0, 10.0],
            [-170.0, 10.0],
            [-170.0, -10.0],
            [170.0, -10.0],
            [170.0, 10.0],
        ]
    )
    handler = IdlHandler()
    unwrapped = handler.unwrap(coords)
    diffs = np.abs(np.diff(unwrapped[:, 0]))
    assert np.all(diffs < 180.0)


def test_idl_handler_check_ccw():
    coords_ccw = np.array(
        [
            [170.0, -10.0],
            [-170.0, -10.0],
            [-170.0, 10.0],
            [170.0, 10.0],
            [170.0, -10.0],
        ]
    )
    assert IdlHandler.check_counter_clockwise(coords_ccw) is True
    assert IdlHandler.check_counter_clockwise(coords_ccw[::-1]) is False


def test_idl_handler_custom_tolerance_and_offset():
    coords = np.array(
        [
            [175.0, 60.0],
            [179.999, 60.0],
            [179.999, 64.0],
            [175.0, 64.0],
            [175.0, 60.0],
        ]
    )
    # With larger tolerance (1e-2) and offset (1e-3), 179.999 is treated as on IDL and nudged
    handler = IdlHandler(
        strategy=IdlStrategy.SPLIT, idl_tolerance=1e-2, idl_offset=1e-3
    )
    result = handler.detect(coords)
    assert result.crosses_idl is False
    assert result.adjusted_coords is not None
    assert np.isclose(result.adjusted_coords[1, 0], 180.0 - 1e-3)


# ---------------------------------------------------------------------------
# OGR fix() across all strategies and SRS preservation
# ---------------------------------------------------------------------------
def test_idl_handler_fix_ogr_geometry():
    srs = osr.SpatialReference()
    srs.ImportFromEPSG(4326)
    poly = _coords_to_ogr_polygon(
        np.array(
            [
                [170.0, -10.0],
                [170.0, 10.0],
                [-170.0, 10.0],
                [-170.0, -10.0],
                [170.0, -10.0],
            ]
        ),
        srs=srs,
    )

    check_handler = IdlHandler(strategy=IdlStrategy.CHECK_ONLY)
    assert check_handler.detect(poly).crosses_idl is True
    assert len(check_handler.fix(poly)) == 1

    # Test SPLIT + SRS preservation
    split_handler = IdlHandler(strategy=IdlStrategy.SPLIT)
    fixed_geoms = split_handler.fix(poly)
    assert len(fixed_geoms) == 2
    for g in fixed_geoms:
        assert g.IsValid()
        assert g.GetSpatialReference() is not None
        assert g.GetSpatialReference().IsSame(srs)

    # Test DROP
    drop_handler = IdlHandler(strategy=IdlStrategy.DROP)
    assert drop_handler.fix(poly) == []

    # Test WRAP_TO_360 + SRS preservation
    wrap_handler = IdlHandler(strategy=IdlStrategy.WRAP_TO_360)
    wrapped_geoms = wrap_handler.fix(poly)
    assert len(wrapped_geoms) == 1
    assert wrapped_geoms[0].IsValid()
    assert wrapped_geoms[0].GetSpatialReference().IsSame(srs)

    # Test None and non-crossing passthrough
    assert split_handler.fix(None) == []
    non_crossing = _coords_to_ogr_polygon(
        np.array([[0.0, 0.0], [10.0, 0.0], [10.0, 10.0], [0.0, 10.0], [0.0, 0.0]])
    )
    assert len(drop_handler.fix(non_crossing)) == 1
    assert len(split_handler.fix(non_crossing)) == 1


# ---------------------------------------------------------------------------
# Input validation errors
# ---------------------------------------------------------------------------
@pytest.mark.parametrize(
    "bad_coords",
    [
        np.array([170.0, 10.0]),  # 1D
        np.array(
            [
                [170.0, 10.0, 0.0],
                [-170.0, 10.0, 0.0],
                [-170.0, -10.0, 0.0],
                [170.0, 10.0, 0.0],
            ]
        ),  # 3 cols
        np.array([[170.0, 10.0], [-170.0, 10.0]]),  # < 3 unique vertices
        np.array(
            [[170.0, 10.0], [-170.0, 10.0], [170.0, 10.0]]
        ),  # 2 unique vertices closed
        np.array(
            [[190.0, 10.0], [-170.0, 10.0], [-170.0, -10.0], [190.0, 10.0]]
        ),  # lon > 180
        np.array(
            [[170.0, 95.0], [-170.0, 10.0], [-170.0, -10.0], [170.0, 95.0]]
        ),  # lat > 90
    ],
)
def test_split_invalid_inputs_raise_value_error(bad_coords):
    with pytest.raises(ValueError):
        _split_international_date_line_polygon(bad_coords)
