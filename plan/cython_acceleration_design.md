# Cython Acceleration & Pure-Python Fallback Design

Standard pattern for optional Cython acceleration with automatic pure-Python fallback across `pyearth` and sibling packages (`pyearthriver`, `pyflowline`, `pyhexwatershed`, `pyearthmesh`, `pyearthbuffer`, etc.).

---

## 1. Goals

1. **Single canonical public API**: Callers always import from the canonical pure-Python module (e.g., `from <pkg>.<subpkg>.<module> import <func>`). Never require callers to check for Cython or import from `.kernel` directly.
2. **Automatic runtime dispatch**: Use the compiled Cython extension when available; fall back seamlessly to pure Python when the extension is missing or fails to load.
3. **Zero `cython` compiler check**: Never use `importlib.util.find_spec("cython")`. Having the `cython` compiler installed does not guarantee the compiled `.so`/`.pyd` extension exists or matches the current Python ABI.
4. **Single source of truth for docs, types, and validation**: Keep docstrings, type annotations, and input validation in the Python wrapper; keep Cython `.pyx` focused on the hot numerical/spatial kernel.
5. **Simple, deterministic testing**: Test both Cython and pure-Python paths by toggling `_HAS_CYTHON` without `sys.modules` reload hacks.

---

## 2. Standard Pattern

### 2.1 Canonical Pure-Python Module (`<pkg>/<subpkg>/<module>.py`)

Import the compiled kernel function under a private `_kernel_*` alias and set `_HAS_CYTHON`:

```python
try:
    from <pkg>.<subpkg>.kernel import (
        <func> as _kernel_<func>,
    )

    _HAS_CYTHON = True
except ImportError:
    _kernel_<func> = None
    _HAS_CYTHON = False


def <func>(...):
    """Canonical docstring and type contract."""
    if _HAS_CYTHON:
        return _kernel_<func>(...)

    # Pure-Python fallback implementation
    ...
```

Notes:
- Catch `ImportError` (which already includes `ModuleNotFoundError` and shared-library ABI load failures).
- If input normalization or lightweight validation is needed before entering Cython, perform it above `if _HAS_CYTHON:` so both paths share the exact same contract.
- Do not expose `_kernel_*` in `__all__`.

### 2.2 Cython Kernel Module (`<pkg>/<subpkg>/kernel.pyx`)

- Keep `kernel.pyx` focused on typed, performance-critical routines.
- Match the return types and edge-case semantics of the pure-Python fallback.
- Build as `<pkg>.<subpkg>.kernel` in `setup.py` / `pyproject.toml`.

### 2.3 Cross-Package Callers (e.g., `pyearthriver` calling `pyearth`)

External packages must import only the canonical public function:

```python
from pyearth.gis.geometry.calculate_angle_between_point import calculate_angle_between_point
```

Never branch on `find_spec("cython")` or import `pyearth.*.kernel` in downstream packages.

### 2.4 Re-Export / Dispatcher Modules (Optional)

If a package exposes a convenience re-export module (e.g., `pyearthriver/algorithms/spatial/indexing.py`), re-export the canonical Python functions and derive any status flag from their `_HAS_CYTHON` flags rather than duplicating `try/except ImportError` blocks:

```python
from <pkg>.<subpkg>.<module> import _HAS_CYTHON, <func>

CYTHON_ACCELERATED = _HAS_CYTHON
```

---

## 3. Testing Pattern

1. **Pure-Python fallback test**: Patch `_HAS_CYTHON` to `False` and verify the function produces the expected result:

```python
with patch.object(mod, "_HAS_CYTHON", False):
    result = mod.<func>(...)
```

2. **Cython vs. pure-Python consistency test**: When the compiled `kernel` is importable, compare the pure-Python path (`_HAS_CYTHON = False`) against the Cython kernel directly:

```python
try:
    from <pkg>.<subpkg>.kernel import <func> as cy_func
except ImportError:
    self.skipTest("Cython kernel extension not available")

with patch.object(mod, "_HAS_CYTHON", False):
    py_res = mod.<func>(...)
cy_res = cy_func(...)
assert py_res == cy_res
```

---

## 4. Migration Checklist for Other Packages

1. Search for `find_spec("cython")`, `iFlag_cython`, and direct imports from `*.kernel` across the package and tests.
2. Move `try ... except ImportError:` into each canonical pure-Python module using `_kernel_<func>` and `_HAS_CYTHON`.
3. Update callers (both internal and downstream) to import only the canonical public function.
4. Update any convenience `__init__.py` / dispatcher modules to re-export from the canonical modules.
5. Update unit tests to patch `_HAS_CYTHON = False` for fallback and consistency checks.
