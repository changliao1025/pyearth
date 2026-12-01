# International Date Line (IDL) Polygon Scenarios & Test Matrix

This document catalogs all polygon geometries relative to the International Date Line (`±180°` meridian), **excluding polygons that enclose the North or South Pole**, and maps each scenario to its expected behavior in [`pyearth/gis/idl_handler.py`](../pyearth/gis/idl_handler.py) and test coverage in [`tests/test_idl_handler.py`](./test_idl_handler.py).

---

## 1. Non-Crossing & Boundary-Touching Scenarios

| ID | Scenario | Geometry Description | Expected `detect()` | Expected `SPLIT` / `fix()` | Test Function |
|---|---|---|---|---|---|
| **N1** | Pure Eastern / Western | All vertices strictly inside `(0, 180)` or `(-180, 0)` | `crosses_idl=False` | Original geometry unchanged | `test_idl_handler_detect_non_crossing` |
| **N2** | Prime Meridian Crossing | Crosses `0°` (e.g., `-10°` to `+10°`), jump `<= 180°` | `crosses_idl=False` | Original geometry unchanged | `test_idl_handler_detect_non_crossing` |
| **N3** | Near-IDL Without Touching | Vertices close to `±180°` outside `IDL_TOLERANCE` (e.g., `179.9°`, `-179.9°`) | `crosses_idl=False` | Original geometry unchanged | `test_idl_handler_detect_non_crossing` |
| **N4** | Single-Hemisphere Touching `+180°` | Eastern vertices + vertices on `+180°` (closed) | `crosses_idl=False`, `adjusted_coords` nudged to `180 - IDL_OFFSET` | Not split | `test_idl_handler_split_touching_idl_single_hemisphere_east` |
| **N5** | Single-Hemisphere Touching `-180°` | Western vertices + vertices on `-180°` (closed) | `crosses_idl=False`, `adjusted_coords` nudged to `-180 + IDL_OFFSET` | Not split | `test_idl_handler_split_touching_idl_single_hemisphere_west` |
| **N6** | Unclosed Ring Touching `±180°` at Last Vertex | Unclosed ring where `coords[-1]` sits on `±180°` | `crosses_idl=False`, **all** IDL vertices including last are nudged | Not split | `test_idl_handler_unclosed_touching_idl_at_last_vertex` |
| **N7** | Single-Hemisphere Mixed-Sign `±180°` | All non-IDL vertices in one hemisphere, but IDL vertex(es) encoded with opposite sign (e.g., `+175°` with `-180°`, or `-175°` with `+180°`, or both `+180°` and `-180°`) | `crosses_idl=True` (355° planar jump) | One valid sub-polygon in dominant hemisphere + one empty array; `fix()` returns 1 valid OGR polygon | `test_idl_handler_single_hemisphere_mixed_idl_sign` |

---

## 2. Standard Edge-Crossing Scenarios (No Vertices on `±180°`)

| ID | Scenario | Geometry Description | Expected `SPLIT` / `fix()` | Test Function |
|---|---|---|---|---|
| **E1** | Straddling Equator (East Start) | Standard box crossing IDL spanning `[-10°, +10°]` lat, starting in East | 2 valid CCW OGR polygons, `E ∈ (0, 180)`, `W ∈ (-180, 0)` | `test_idl_handler_split_standard_crossings` |
| **E2** | Straddling Equator (West Start) | Same polygon starting in West | 2 valid CCW OGR polygons | `test_idl_handler_split_standard_crossings` |
| **E3** | Northern / Southern Hemisphere | Crossing entirely in NH (`40°..50°`) or SH (`-50°..-40°`) | 2 valid CCW OGR polygons with great-circle intersection latitudes | `test_idl_handler_split_standard_crossings` |
| **E4** | Equatorial Edge (`lat = 0°`) | Crossing edge lies directly on the equator | 2 valid CCW OGR polygons, `lat_cross = 0.0` | `test_idl_handler_split_standard_crossings` |
| **E5** | Multi-Vertex / Voronoi / Hex Cell | 6+ vertex unstructured mesh cell (e.g., MPAS / ISEA / uraster) | 2 valid CCW OGR polygons | `test_idl_handler_split_standard_crossings` |
| **E6** | Edge Along Pole Latitude (`±90°`) | Lat-lon cell whose top/bottom edge runs `(170°, ±90°) -> (-170°, ±90°)` (touches pole on boundary, does **not** enclose pole) | 2 valid CCW OGR polygons with `lat_cross = ±90.0` (no great-circle singularity error) | `test_idl_handler_split_edge_along_pole_latitude` |
| **E7** | High-Resolution & Asymmetric Slivers | Very narrow cell (`179.9995°` to `-179.9995°`) and highly asymmetric 99%/1% sliver splits on either side | 2 valid CCW OGR polygons with positive area | `test_idl_handler_split_high_res_and_asymmetric_slivers` |
| **E8** | Triangle Crossing IDL (No Vertex on `±180°`) | 1 vertex in one hemisphere, 2 in the other | Splits cleanly into 1 valid triangle (4 rows) and 1 valid quadrilateral (5 rows) | `test_idl_handler_split_triangle_no_idl_vertex` |

---

## 3. Vertex-on-IDL Crossing Scenarios (`±180°` Within `IDL_TOLERANCE`)

| ID | Scenario | Geometry Description | Expected `SPLIT` / `fix()` | Test Function |
|---|---|---|---|---|
| **V1** | One Edge Crossing + One Vertex on `±180°` | One crossing is an edge `(+177 -> -177)`, the other passes directly through a vertex at `180°` | 2 valid CCW OGR polygons preserving the exact vertex latitude on both halves | `test_idl_handler_split_with_vertex_on_idl` |
| **V2** | Both Crossings Through Vertices on `±180°` | Both crossings pass through vertices on `±180°` in all 4 sign combinations (`+180/+180`, `-180/-180`, `+180/-180`, `-180/+180`), with vertex 0 on `±180°` | 2 valid CCW OGR polygons; exact area conservation | `test_idl_handler_split_both_crossings_on_idl_starting_on_idl` |
| **V3** | Contiguous Run of 2+ Vertices Along `±180°` (East Taller) | Boundary travels along `±180°` between hemispheres (L-shaped/stepped polygon, eastern half taller) in both CW and CCW order | 2 valid CCW OGR polygons with **no folded zero-width spike**; exact areas (`24` and `8`) | `test_idl_handler_split_contiguous_idl_run_east_taller` |
| **V4** | Contiguous Run of 2+ Vertices Along `±180°` (West Taller) | Same, with western half taller, in both CW and CCW order | 2 valid CCW OGR polygons with **no folded zero-width spike**; exact areas (`8` and `24`) | `test_idl_handler_split_contiguous_idl_run_west_taller` |
| **V5** | Crossing + Additional Non-Crossing Touch on `±180°` | Polygon crosses IDL and also has an eastern lobe touching `+180°` outside the crossing segment | 2 valid CCW OGR polygons; non-crossing touch stays in eastern half without hemisphere flip | `test_idl_handler_split_crossing_plus_non_crossing_idl_touch` |
| **V6** | Triangle Crossing IDL (Closed & Unclosed) | 3-vertex polygon with one vertex on `180°`, passed both closed (4 rows) and unclosed (3 rows) | 2 valid CCW triangular OGR polygons | `test_idl_handler_split_triangle_with_idl_vertex` |
| **V7** | Vertices Within `IDL_TOLERANCE` of `±180°` | Vertices at `±(180 - 0.1 * IDL_TOLERANCE)` | Treated identically to exact `±180°` vertices | `test_idl_handler_split_vertices_within_idl_tolerance` |
| **V8** | 3-Vertex Mixed-Sign `±180°` Run Starting Mid-Run | 3 consecutive vertices (`+180°`, `-180°`, `+180°`) with ring starting on the middle vertex, both CW and CCW | 2 valid CCW OGR polygons with no spike and exact area conservation | `test_idl_handler_split_contiguous_3_vertex_mixed_sign_idl_run` |

---

## 4. Invariance, Strategies & Validation Scenarios

| ID | Scenario | Verification | Test Function |
|---|---|---|---|
| **I1** | Starting-Vertex Rotation & CW/CCW Winding Invariance | Every crossing archetype (E1, V1, V2, V3) rotated to **every** starting vertex and tested in both CW and CCW order | Identical valid split areas across all rotations and both windings | `test_idl_handler_split_rotation_and_winding_invariance` |
| **I2** | OGR `fix()` Strategies & SRS Preservation | `CHECK_ONLY`, `SPLIT`, `DROP`, `WRAP_TO_360`, `None`, non-crossing passthrough, EPSG:4326 SRS preservation | Valid OGR outputs and preserved SRS | `test_idl_handler_fix_ogr_geometry` |
| **I3** | Custom `idl_tolerance` & `idl_offset` | Non-default tolerance/offset passed to `IdlHandler(...)` | Parameters forwarded to both detection and splitting | `test_idl_handler_custom_tolerance_and_offset` |
| **I4** | `unwrap()` & `check_counter_clockwise()` | Continuous unwrapped longitudes (`max jump < 180°`), CCW vs CW across IDL | Correct unwrapping and orientation | `test_idl_handler_unwrap`, `test_idl_handler_check_ccw` |
| **I5** | Invalid / Degenerate Inputs | 1D array, 3-column array, `< 3` unique vertices, `lon ∉ [-180, 180]`, `lat ∉ [-90, 90]` | Raises `ValueError` | `test_split_invalid_inputs_raise_value_error` |

---

## 5. Known Out-of-Scope Cases

- **Pole-enclosing polygons** (explicitly excluded): polygons whose interior contains `+90°` or `-90°` cross the IDL an odd number of times (once) and require polar cap splitting rather than 2-crossing hemisphere splitting.
- **Multi-crossing (>2 crossings) concave polygons**: e.g., C-shaped or W-shaped polygons that cross `±180°` 4+ times would split into 3+ disconnected components; the current `SPLIT` API returns a 2-element `[eastern, western]` pair designed for simple 2-crossing polygons (such as mesh cells in `uraster`).
