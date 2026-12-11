# PyEarth

<p align="center">
  <img src="https://raw.githubusercontent.com/changliao1025/pyearth/main/figures/pyearth_logo.svg" alt="PyEarth Logo" width="160">
</p>

[![DOI](https://zenodo.org/badge/DOI/10.5281/zenodo.6109987.svg)](https://doi.org/10.5281/zenodo.6109987)
[![License](https://img.shields.io/badge/license-BSD%203--Clause-blue.svg)](https://github.com/changliao1025/pyearth/blob/main/LICENSE.md)
[![PyPI version](https://badge.fury.io/py/pyearth.svg)](https://badge.fury.io/py/pyearth)
[![PyPI Downloads](https://static.pepy.tech/badge/pyearth)](https://pepy.tech/project/pyearth)
[![Conda Version](https://img.shields.io/conda/v/conda-forge/pyearth.svg)](https://anaconda.org/conda-forge/pyearth)
[![Conda Downloads](https://anaconda.org/conda-forge/pyearth/badges/downloads.svg)](https://anaconda.org/conda-forge/pyearth)
[![Documentation](https://readthedocs.org/projects/pyearth/badge/?version=latest)](https://pyearth.readthedocs.io)

> A lightweight, versatile Python package supporting GIS operations, spatial analysis, and general Earth science tasks.

## Overview

Every hiker or camper appreciates having a Leatherman pocket knife around because it is lightweight, versatile, and reliable. PyEarth is built with that same philosophy for Earth science workflows—designed to be lightweight enough to avoid dependency bottlenecks during installation while providing practical tools for GIS operations, data processing, and spatial analysis. Its design is inspired by the IDL Coyote library and the ArcGIS toolbox.

If you find this package useful, please consider citing it in your work. You can also support development by [buying me a coffee](https://www.buymeacoffee.com/changliao) or sponsoring on [GitHub](https://github.com/sponsors/changliao).

**PyEarthSuite Ecosystem:**
PyEarth is part of the modular **PyEarthSuite** ecosystem, allowing you to install only what you need while using all packages together:

- **[pyearth](https://github.com/changliao1025/pyearth)** (this package) - Core GIS operations, spatial toolbox, and system utilities
- **[pyearthviz](https://github.com/changliao1025/pyearthviz)** - 2D visualization utilities
- **[pyearthviz3d](https://github.com/changliao1025/pyearthviz3d)** - 3D visualization with GeoVista
- **[pyearthriver](https://github.com/changliao1025/pyearthriver)** - River network graph algorithms and data structures
- **[pyearthmesh](https://github.com/changliao1025/pyearthmesh)** - Mesh generation and manipulation tools
- **[pyearthbuffer](https://github.com/changliao1025/pyearthbuffer)** - Spatial buffering utilities
- **[pyearthhelp](https://github.com/changliao1025/pyearthhelp)** - Helper utilities for data access (NWIS, NLDI, GSIM) and HPC operations

## Installation

### Conda / Pip (Recommended)

`PyEarth` depends on geospatial libraries such as `gdal` that are easiest to install via `conda`:

```bash
# Install from conda-forge (recommended)
conda install -c conda-forge pyearth

# Or install from pip (requires GDAL pre-installed)
pip install pyearth
```

### Dependencies

**Required:**
- `numpy` - numerical computing
- `gdal` - geospatial data abstraction library
- `netCDF4` - netCDF file support
- `pandas` - data manipulation and analysis
- `scipy` - scientific computing
- `statsmodels` - statistical modeling
- `rtree` - spatial indexing
- `geographiclib` - geodesic calculations

**Build-time (for Cython extensions):**
- `Cython` (>= 3.0)
- `numpy` (>= 1.20.0)

### Building from Source

PyEarth uses `pyproject.toml` for packaging and builds Cython extensions for performance-critical geometry and location kernels:

```bash
git clone https://github.com/changliao1025/pyearth.git
cd pyearth

# Install dependencies
conda install -c conda-forge numpy gdal netcdf4 pandas scipy statsmodels rtree geographiclib cython

# Editable install
pip install -e .

# Or build a distributable package
pip install build
python -m build
```

For Cython compilation, you will need a C compiler:
- **Linux / macOS:** `gcc` or `clang`
- **Windows:** `conda install -c conda-forge c-compiler`

## Quick Start

```python
import pyearth
from pyearth import gis, toolbox, system
```

See the [documentation](https://pyearth.readthedocs.io) for module-level examples and tutorials.

## Key Features

- **GIS (`pyearth.gis`):**
  - **GDAL wrappers:** Read/write raster (GeoTIFF, ENVI, ASCII) and vector formats
  - **Geometry operations:** Distance calculations, polygon area, convex hull checks, angle calculations
  - **Location utilities:** Coordinate conversions, spatial indexing, lat/lon to 3D sphere
  - **Spatial reference:** Projection handling, coordinate reprojection, UTM utilities
  - **ENVI support:** ENVI header file operations
- **Toolbox (`pyearth.toolbox`):**
  - **Analysis:** Polygon intersection/difference, vector clipping, attribute filtering
  - **Conversion:** Format conversion, rasterization, vectorization
  - **Data processing:** Time series conversion, outlier removal, percentile calculations
  - **Date utilities:** Julian dates, day-of-year, leap year checks, timers
  - **Geometry:** Hexagon calculations, buffer zones
  - **Management:** Raster/vector merging, reprojection, resampling
  - **Math:** Statistical operations, gap filling, KDE, remapping
  - **Mesh:** Generate and manipulate meshes (lat/lon, square, hexagon, circles)
  - **Reader:** Configuration files, XML parsing, text processing
- **System (`pyearth.system`):**
  - Symbolic link creation, global variable definitions, filename utilities, and Python environment detection
- **Cython Extensions:**
  - `pyearth.gis.geometry.kernel` - Fast geometry operations
  - `pyearth.gis.location.kernel` - Efficient location calculations

## Documentation

Full documentation, API reference, and getting-started guides are available at [https://pyearth.readthedocs.io](https://pyearth.readthedocs.io).

## Citation

Several publications describe the algorithms used in `PyEarth`. If you use `PyEarth` in your work, please cite:

- Chang Liao. (2022). PyEarth: A lightweight Python package for Earth science (Software). Zenodo. https://doi.org/10.5281/zenodo.6109987

`PyEarth` also supports several related projects:

- Liao et al., (2023). pyflowline: a mesh-independent river network generator for hydrologic models. *Journal of Open Source Software*, 8(91), 5446. https://doi.org/10.21105/joss.05446
- Liao, C. (2022). HexWatershed: a mesh independent flow direction model for hydrologic models (0.1.1). Zenodo. https://doi.org/10.5281/zenodo.6425881

## Acknowledgments

This research was supported as part of the Next Generation Ecosystem Experiments-Tropics, funded by the U.S. Department of Energy, Office of Science, Office of Biological and Environmental Research at Pacific Northwest National Laboratory. The study was also partly supported by U.S. Department of Energy Office of Science Biological and Environmental Research through the Earth and Environmental System Modeling program as part of the Energy Exascale Earth System Model (E3SM) project.

A portion of this research was performed using `Earth System Numerical Simulation Facility` Research Computing at Institute of Atmospheric Physics, Chinese Academy of Sciences.

## License & Disclaimer

Copyright © 2022, Battelle Memorial Institute.
Copyright © 2026, Institute of Atmospheric Physics, Chinese Academy of Sciences (IAP).
Licensed under the **BSD 3-Clause License** — see [LICENSE.md](https://github.com/changliao1025/pyearth/blob/main/LICENSE.md) for the full terms and conditions. For the 2022 DOE/PNNL-sponsored work, see also [disclaimer.md](https://github.com/changliao1025/pyearth/blob/main/disclaimer.md).

**Disclaimer:**
THIS SOFTWARE IS PROVIDED BY THE COPYRIGHT HOLDERS AND CONTRIBUTORS "AS IS" AND ANY EXPRESS OR IMPLIED WARRANTIES, INCLUDING, BUT NOT LIMITED TO, THE IMPLIED WARRANTIES OF MERCHANTABILITY AND FITNESS FOR A PARTICULAR PURPOSE ARE DISCLAIMED. IN NO EVENT SHALL THE COPYRIGHT HOLDERS OR CONTRIBUTORS BE LIABLE FOR ANY DIRECT, INDIRECT, INCIDENTAL, SPECIAL, EXEMPLARY, OR CONSEQUENTIAL DAMAGES (INCLUDING, BUT NOT LIMITED TO, PROCUREMENT OF SUBSTITUTE GOODS OR SERVICES; LOSS OF USE, DATA, OR PROFITS; OR BUSINESS INTERRUPTION) HOWEVER CAUSED AND ON ANY THEORY OF LIABILITY, WHETHER IN CONTRACT, STRICT LIABILITY, OR TORT (INCLUDING NEGLIGENCE OR OTHERWISE) ARISING IN ANY WAY OUT OF THE USE OF THIS SOFTWARE, EVEN IF ADVISED OF THE POSSIBILITY OF SUCH DAMAGE.
