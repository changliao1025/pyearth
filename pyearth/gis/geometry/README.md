# Geodesic Line & Polygon Simplification (`pyearth.gis.geometry`)

This directory contains two geodesic-aware simplification algorithms operating directly on geographic `(lon, lat)` coordinates (in decimal degrees) using physical spherical/ellipsoidal metrics rather than planar degrees:

- **`douglas_peucker_geodetic.py`** — distance-based simplification (perpendicular great-circle distance in **meters**).
- **`visvalingam_whyatt_geodetic.py`** — area-based progressive simplification (geodesic triangle effective area in **m²**).

---

## Algorithm Comparison

| Dimension | `douglas_peucker_geodetic` | `visvalingam_whyatt_geodetic` |
| :--- | :--- | :--- |
| **Simplification metric** | Max perpendicular geodesic distance (`calculate_distance_to_line`, **m**) | Min geodesic triangle effective area (`calculate_polygon_area(..., iFlag_algorithm=2)`, **m²**) |
| **Strategy** | Top-down divide-and-conquer (keeps farthest vertex exceeding `tolerance`) | Bottom-up progressive elimination (removes smallest-area vertex, clamping neighbor areas monotonically) |
| **Current complexity** | Avg $O(N \log N)$, worst $O(N^2)$ (recursive) | $O(N^2)$ pre-computation (`argmin` + array shift), $O(N)$ per threshold query |
| **Multi-scale queries** | Recomputes from scratch per `tolerance` | Pre-computes thresholds once (`VWSimplifier`: `from_threshold`, `from_number`, `from_ratio`) |
| **High-latitude accuracy** | Accurate (geodesic meters) | Accurate (geodesic m²) |
| **Polygon closure** | Restores `out[0] == out[-1]` | Restores `out[0] == out[-1]` |
| **Topology / self-intersection guard** | **None** | **None** (only preserves closure) |
| **Min polygon vertex guard ($\ge 3$ unique)** | **None** (can collapse to 2 points) | **None** (can collapse to 2 points) |

```mermaid
flowchart LR
    In["Input (lon, lat) sequence\npolyline or closed ring"] --> Choice{"Simplification\ncriterion?"}

    Choice -- "Max deviation (m)" --> DP["douglas_peucker_geodetic\n1. Split at max cross-track distance\n2. Recurse while dist > tolerance"]
    Choice -- "Min area (m^2)" --> VW["visvalingam_whyatt_geodetic\n1. Compute triangle geodesic areas\n2. Pop min-area vertex & update neighbors\n3. Filter thresholds >= tolerance"]

    DP --> Out["Simplified (lon, lat) list\n(re-closed if polygon)"]
    VW --> Out
```

---

## Known Limitations & Future Improvement Roadmap

### 1. Shared Improvements (Both Algorithms)

1. **True topology preservation for polygons (high priority)**
   - Neither algorithm currently checks whether dropping a vertex introduces a **self-intersection** (e.g. narrow bays/fjords) or crosses/swallows an **interior hole**.
   - **Planned upgrade:** Add an optional `preserve_topology: bool = False` mode backed by an edge spatial index (R-tree with uniform-grid fallback) checking segment intersection + empty-triangle invariants before accepting a vertex removal (similar to `pyearthmesh.utility.coastline.enforce_min_edge_length_polygon`).
2. **Prevent polygon collapse**
   - For closed rings, enforce a minimum of **3 unique vertices** (4 closed points) so large tolerances never produce invalid 2-point polygons.
3. **Proper circular-ring handling (eliminate seam bias)**
   - Currently both strip `aPoint[-1]` and pin `aPoint[0]` and `aPoint[-2]` as fixed endpoints:
     - In **Douglas–Peucker**, `aPoint[0]` and `aPoint[-2]` are adjacent ring vertices, so the initial chord is a tiny edge rather than splitting the ring at its two farthest (antipodal) vertices.
     - In **Visvalingam–Whyatt**, pinning `pts[0]` and `pts[-2]` to `np.inf` prevents simplifying across the ring seam; using a circular doubly-linked list allows uniform elimination around the entire ring.
4. **Antimeridian ($\pm 180^\circ$) safety**
   - Explicitly handle rings/lines crossing $\pm 180^\circ$ longitude (e.g. via 3D unit-sphere vectors `(x, y, z)` for cross-track distance and spherical excess area).

---

### 2. `douglas_peucker_geodetic.py` Specific Improvements

- **Replace recursion with an explicit stack:** Currently recursive (`simplify()`), which can hit Python's `RecursionError` on high-resolution coastlines ($> 1000$ vertices). Use an iterative stack `[(start, end)]`.
- **Replace `list` membership check with a boolean mask:** `if start not in simplified:` is $O(K)$ per leaf; use `keep = np.zeros(n, dtype=bool)` and return `[aPoint[i] for i in np.flatnonzero(keep)]`.
- **Vectorize `find_furthest_point`:** Compute spherical cross-track distance across `points[start+1:end]` in NumPy instead of a per-vertex Python loop calling `calculate_distance_to_line`.
- **Clean up duplicate guard:** Remove the duplicated `if len(aCoords_gcs) == 2:` block (`L247-L251`).

---

### 3. `visvalingam_whyatt_geodetic.py` Specific Improvements

- **Upgrade from $O(N^2)$ to $O(N \log N)$ with a min-heap + linked list:**
  - Replace `np.argmin(areas)` + `remove(areas, min_vert)` + `i.pop(min_vert)` in `VWSimplifier.build_thresholds()` with `heapq` (lazy version invalidation) and `prev`/`next` index arrays.
  - This makes `10m` Natural Earth continents (100k+ vertices) practical in pure Python.
- **Avoid per-update NumPy array allocations:**
  - Replace `array([pts[...][0], ...])` allocations inside the hot loop with direct scalar spherical triangle area (L'Huilier's / Girard's spherical excess formula in `math` or vectorized NumPy).
- **Add upfront input validation:**
  - Validate `len(aCoords_gcs) >= 3` and `tolerance >= 0` with clear `ValueError` messages (matching `douglas_peucker_geodetic`).
- **Fix docstring accuracy:**
  - Update module docstring to accurately state that ring closure (not full polygon topology) is currently preserved until topology checks are implemented.

---

## Related Algorithms in the Ecosystem

- **OGR/GEOS `SimplifyPreserveTopology`:** Fast C++ Douglas–Peucker with topology rollback, but measures tolerance in planar CRS units (degrees in `EPSG:4326`, distorting high latitudes).
- **`pyearthmesh.utility.coastline.enforce_min_edge_length_polygon`:** $O(N \log N)$ geodesic minimum-edge-length enforcement in meters with R-tree topology guards and V–W triangle-area tie-breaking.
- **`pyearthriver` `enforce_min_edge_length`:** Graph-aware minimum edge length enforcement in meters for directed river networks.
