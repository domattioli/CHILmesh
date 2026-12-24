# Downstream Project Integration Guide

**Version:** 2.1 (adds v1.4.0 #187 breaking-rename migration)
**CHILmesh Version:** 1.4.0+
**Target Projects:** an earlier internal prototype, ADMESH, Valence

---

## Overview

Most existing code keeps working with CHILmesh v1.0.0+; `CHILmesh` is still importable. There are two exceptions. v1.4.0 renamed several symbols without aliases, and v2.0.0 changes some behavior. Read [v1.4.0 Breaking Renames](#-v140-breaking-renames-187) and the v2.0.0 sections under [What's New](#whats-new-in-v100) before you widen a `chilmesh` pin.

- The `Mesh` alias is the preferred idiom since v1.0.0. Adopt it when convenient.
- The optional C++ backend produces output bit-identical to the Python backend.
- This guide is for developers of downstream research projects.

> **⚠️ v1.4.0 breaks existing code.** The #187 lexicon
> ratification renamed several public and semi-public symbols **without compatibility
> aliases**. If your pin allows `chilmesh` 1.4.x and you still call an old name, the code breaks
> on upgrade (silently at install, `AttributeError` at runtime).

---

## ⚠️ v1.4.0 Breaking Renames (#187)

v1.4.0 (2026-07-11) ratified the CHILmesh skeleton/layer lexicon (#187). It renamed the symbols below with no compatibility aliases.

The release was a *minor* bump, so a `chilmesh>=1.x,<2` or caret pin does not exclude it. A consumer breaks on upgrade when both conditions hold:

1. The pin admits 1.4.x.
2. The code still calls a renamed symbol.

The `smooth_mesh` signature change (#251) shipped in the same release. It is a second break vector.

### Rename map

| Old (≤1.3.x) | New (≥1.4.0) | Surface |
|---|---|---|
| `mesh.skeletonize()` | `mesh.peel_layers()` | `CHILmesh` public |
| `mesh._skeletonize()` | `mesh._peel()` | `CHILmesh` private (**removed**; no alias) |
| `_layerize` | `_peel` | `CHILmesh` private |
| `MutableMesh.reskeletonize_local(...)` | `MutableMesh.repeel_local(...)` | `chilmesh.mutations` |
| `MutableMesh.skeletonize_diff(...)` | `MutableMesh.layers_diff(...)` | `chilmesh.mutations` |
| `smooth_mesh(...)` positional splat | `smooth_mesh(method, acknowledge_change=False, *, sdf=None, size_fn=None, **kwargs)` | `CHILmesh` public (#251) |

The names `skeletonize`, `_skeletonize`, `_layerize`, `reskeletonize_local`, and `skeletonize_diff` no longer exist. Grep your tree for those five groups.

### `smooth_mesh` signature (#251)

`method` and `acknowledge_change` stay positional-or-keyword. These calls are safe:

- `mesh.smooth_mesh("fem", True)`
- `mesh.smooth_mesh(method="angle-based", acknowledge_change=True)`

The methods are `"fem"`, `"angle-based"` and `"sdf"`. Any other name raises `ValueError`. `"sdf"` needs `sdf=` and a triangle-only mesh.

`sdf` and `size_fn` are now **keyword-only**. Switch any call that passed them positionally to keyword form.

```python
# Wrong: positional sdf raises TypeError (≥1.4.0)
mesh.smooth_mesh("sdf", True, my_sdf)

# Right: sdf/size_fn are keyword-only
mesh.smooth_mesh("sdf", True, sdf=my_sdf)
```

### Migrating a call site

```python
# Before (≤1.3.x)
layers = mesh.skeletonize()

# After (≥1.4.0)
layers = mesh.peel_layers()
```

To support both `chilmesh<1.4` and `>=1.4`, use this shim:

```python
peel = getattr(mesh, "peel_layers", None) or mesh.skeletonize
layers = peel()
```

### Pin guidance

- Pin `chilmesh<1.4`: safe for now. Plan the rename before you widen the pin.
- Admit 1.4.x and call any renamed symbol: broken on upgrade. Rename the call sites first, or add the `getattr` shim above.

---

## Do I Need to Change My Code?

**No**, apart from the v1.4.0 renames above and the v2.0.0 changes below. Other existing code works without modification.

You should update eventually. The benefits are clearer code (bridge adapters), better error messages, and new quality metrics.

Migration timeline:

- **Now**: Update and test. The update should be a drop-in replacement.
- **Later**: Optionally adopt bridge adapters for clearer code.
- **No rush**: Confirm that your tests pass first.

---

## What's New in v1.0.0?

### Preferred Idiom (recommended for new code)
```python
from chilmesh import Mesh

mesh = Mesh.read_from_fort14("ocean.14")
```

`Mesh` is an alias for `CHILmesh` with no behaviour change. Existing `CHILmesh` imports still work in v2.0.0, with no warning.

### Optional C++ Backend
Initialization can opt into the bundled C++ half-edge extension. Output is bit-identical to Python (verified by `tests/test_backend_equivalence.py`, 76 parametrized cases).

```python
import chilmesh
chilmesh.backend_info()
# With the C++ extension installed:
# {'available': ['cpp', 'python'], 'selected': 'cpp', 'versions': {...}}
```

Set the `CHILMESH_BACKEND` environment variable to force a backend (`python`, `cpp`, or `rust`). When it is unset, CHILmesh selects the first available backend (order: C++ → Rust → Python).

> **Downstream note:** the **Rust** backend is **frozen**. It stays output-equivalent but gets no further development. Use **C++** as the compiled backend.
> See [`RUST_EVALUATION.md`](RUST_EVALUATION.md).

### New Public Surface (cumulative since v0.4.1)
- the legacy research adapter, `MeshAdapterForADMESH`, `MeshAdapterForADMESHDomains` re-exported at package root.
- `CHILmesh.submesh(elem_ids)`: public sub-mesh factory (#138).
- `CHILmesh.rebuild_adjacencies()` / `invalidate_adjacencies()`: for mid-sweep mutation flows (#143).
- `CHILmesh.ccw_edges_around_vert(vert_id)`: counter-clockwise edge walk (#133).
- `compute_adjacencies` kwarg on the constructor and `read_from_fort14` / `read_from_2dm` / `from_admesh_domain` (#134).
- `chilmesh.backend_info()`: runtime backend introspection.

### v2.0.0: strict fort.14 and 2dm element rows (#364)
Applies to ADMESH, QuADMESH, SegmentAnyMesh and Valence.
- `CHILmesh.read_from_fort14`, `CHILmesh.read_from_2dm`, `fort14_io.read_fort14_raw` and `CHILmesh.load` now reject a short element row (fewer node ids than declared) and a node id that is not an integer (`1.9`). Before, the row was padded or the id truncated and the mesh loaded with wrong geometry.
- The new errors are `fort14_io.Fort14ParseError` (fort.14) and `ValueError` (2dm). `Fort14ParseError` subclasses `ValueError`, so `except ValueError` keeps working. The message names the line and the element.
- A file that ends before all its declared boundary nodes is refused too. Repair the file, or pass `strict=False` to load it with the nodes present.
- `3.0`, `1e0` and tokens after the declared node count are still accepted. Calls with a path plus keywords need no change.
- To read an old bad file as before, pass `strict=False`. It warns once with `fort14_io.LenientParseWarning`. A clean file read with `strict=False` warns nothing.

### v2.0.0: other behavior changes
- `element_quality` scores a quad on all four corners. Scores of quads differ from 1.x.
- `elem2edge` and `adjacencies["Elem2Edge"]` hold -1, not 0, in the fourth slot of a triangle in a mixed mesh. Skip -1 before you use the value as an index.
- `element_quality`, `elem_quality` and `score_mesh` give 0 to an element that crosses itself, is clockwise, has no area or repeats a corner. Pass counter-clockwise rows to `chilmesh.element_quality`. The metric `equiangle_skewness`, where 0 is best, gives 1.
- `MutableMesh.swap_edge` raises `RuntimeError` for a swap that would overlap elements (a concave pair) and `ValueError` for a boundary edge or a quad. `collapse_edge` raises `ValueError` for an edit that would change the domain and `RuntimeError` for one that would invert an element. It can keep the other endpoint, so use the id it returns.
- `MutableMesh.insert_vertex` keeps every vertex and the area of the domain, and removes only triangles whose circumcircle holds the point. It makes other elements than 1.x did. A point on an existing vertex raises `ValueError`. Deleted rows hold -1, not 0.
- Edits, smoothing, `score_mesh` and `draw_sheet` raise `ValueError` for a mesh with elements that cross the date line or lie at a pole. Loading a mesh with elements at a pole gives one `UserWarning`.
- The constructor does not change your arrays. `mesh.connectivity_list` is a new array when a row had to be turned or padded, so read the rows from the mesh, not from your input.
- Every triangle in a four-column table is stored as `[a, b, c, a]`, also when you passed `[a, b, c, -1]`. A row with -1 among its first three entries raises `ValueError`.
- A file written after a delete leaves deleted elements out. Later elements get new ids in the file.

### Guarantees
- The public API follows semver. Breaking changes require a major version bump.
- `from chilmesh import CHILmesh` still works in v2.0.0.
- The C++ and Rust backends produce bit-identical output to Python on the official fixture set.
- Python `>=3.11` is required (3.8, 3.9 and 3.10 are dropped).

---

## Quick Start by Project

Each project below follows the same three steps:

1. Run your old (v0.1.1) code. It still works.
2. Optionally switch to a bridge adapter.
3. Run your tests.

### Legacy research adapter Quick Start

#### Before (v0.1.1)
```python
from chilmesh import CHILmesh

mesh = CHILmesh.read_from_fort14("domain.fort.14")

# Finding neighbors manually (verbose)
def get_neighbors(mesh, elem_id):
    neighbors = set()
    edges = mesh.elem2edge(elem_id)
    for edge_id in edges[edges >= 0]:  # -1 = padded slot in mixed meshes
        e1, e2 = mesh.edge2elem(edge_id)[0]
        if e1 == elem_id and e2 >= 0:
            neighbors.add(e2)
        elif e2 == elem_id and e1 >= 0:
            neighbors.add(e1)
    return neighbors

neighbors = get_neighbors(mesh, 0)
```

#### After (v0.2.0+) - Still Works
```python
from chilmesh import CHILmesh

mesh = CHILmesh.read_from_fort14("domain.fort.14")

# Old code still works - no changes needed
def get_neighbors(mesh, elem_id):
    neighbors = set()
    edges = mesh.elem2edge(elem_id)
    for edge_id in edges[edges >= 0]:  # -1 = padded slot in mixed meshes
        e1, e2 = mesh.edge2elem(edge_id)[0]
        if e1 == elem_id and e2 >= 0:
            neighbors.add(e2)
        elif e2 == elem_id and e1 >= 0:
            neighbors.add(e1)
    return neighbors

neighbors = get_neighbors(mesh, 0)
```

#### Recommended Update (Optional)
`MeshAdapterForADMESH` and `MeshAdapterForADMESHDomains` have no neighbor method. Use the public API directly:
```python
from chilmesh import CHILmesh

mesh = CHILmesh.read_from_fort14("domain.fort.14")

def get_neighbors(mesh, elem_id):
    neighbors = set()
    edges = mesh.elem2edge(elem_id)
    for edge_id in edges[edges >= 0]:  # -1 = padded slot in mixed meshes
        e1, e2 = mesh.edge2elem(edge_id)[0]
        neighbors.update({e1, e2} - {elem_id, -1})
    return neighbors

neighbors = get_neighbors(mesh, 0)
```

### ADMESH Quick Start

#### Before (v0.1.1)
```python
from chilmesh import CHILmesh
import numpy as np

mesh = CHILmesh.read_from_fort14("domain.fort.14")

# Manual quality assessment
quality, angles, stats = mesh.elem_quality()
poor_count = np.sum(quality < 0.3)
print(f"Mean quality: {stats['mean']:.3f}")
print(f"Poor elements: {poor_count}")
```

#### After (v0.2.0+) - Still Works
```python
from chilmesh import CHILmesh
import numpy as np

mesh = CHILmesh.read_from_fort14("domain.fort.14")

# Same code works exactly as before
quality, angles, stats = mesh.elem_quality()
poor_count = np.sum(quality < 0.3)
print(f"Mean quality: {stats['mean']:.3f}")
print(f"Poor elements: {poor_count}")
```

#### Recommended Update (Optional)
```python
from chilmesh import CHILmesh
from chilmesh.bridge import MeshAdapterForADMESH

mesh = CHILmesh.read_from_fort14("domain.fort.14")
adapter = MeshAdapterForADMESH(mesh)

# Clearer intent - dedicated quality report method
report = adapter.get_mesh_quality_report()
print(f"Mean quality: {report['mean']:.3f}")
print(f"Poor elements: {report['poor_count']}")
```

### Valence Quick Start

#### Before (v0.1.1)
```python
from chilmesh import CHILmesh

mesh = CHILmesh.read_from_fort14("domain.fort.14")

# Manual boundary extraction
boundary_edges = mesh.boundary_edges()
boundary_verts = set()
for edge_id in boundary_edges:
    v1, v2 = mesh.edge2vert(edge_id)[0]
    boundary_verts.add(v1)
    boundary_verts.add(v2)

print(f"Boundary vertices: {len(boundary_verts)}")
```

#### After (v0.2.0+) - Still Works
```python
from chilmesh import CHILmesh

mesh = CHILmesh.read_from_fort14("domain.fort.14")

# Same code works exactly as before
boundary_edges = mesh.boundary_edges()
boundary_verts = set()
for edge_id in boundary_edges:
    v1, v2 = mesh.edge2vert(edge_id)[0]
    boundary_verts.add(v1)
    boundary_verts.add(v2)

print(f"Boundary vertices: {len(boundary_verts)}")
```

#### Recommended Update (Optional)
```python
from chilmesh import CHILmesh
from chilmesh.bridge import MeshAdapterForADMESHDomains

mesh = CHILmesh.read_from_fort14("domain.fort.14")
adapter = MeshAdapterForADMESHDomains(mesh)

# Clearer intent - dedicated domain boundary method
boundaries = adapter.get_domain_boundaries()
boundary_verts = boundaries[0]
print(f"Boundary vertices: {len(boundary_verts)}")
```

---

## Migration Strategy (Recommended)

### Phase 1: Update CHILmesh (1 hour)
```bash
pip install --upgrade 'chilmesh>=1.0.0'
```

### Phase 2: Test Compatibility (30 minutes)
Run your existing test suite. Everything should pass without code changes.

If tests fail:

1. Check the error messages.
2. Report the issue at: https://github.com/domattioli/CHILmesh/issues
3. Include the CHILmesh version, a code snippet, and the error traceback.

### Phase 3: Adopt Bridge Adapters (Optional, 2-4 hours)
Replace verbose patterns with adapter methods, one at a time:
1. Find mesh interactions in your code.
2. Check whether the adapter has a convenience method for your use case.
3. Refactor to use the adapter.
4. Run tests to verify that behavior is unchanged.

### Phase 4: Performance Profiling (Optional, 1-2 hours)
```bash
python -m cProfile -s cumtime your_script.py > profile.txt
```
Compare the profile before and after the upgrade.

---

## Common Patterns & Bridge Adapters

### Pattern 1: Finding Element Neighbors

**Old (v0.1.1):**
```python
def get_neighbors(mesh, elem_id):
    neighbors = set()
    edges = mesh.elem2edge(elem_id)
    for edge_id in edges[edges >= 0]:  # -1 = padded slot in mixed meshes
        e1, e2 = mesh.edge2elem(edge_id)[0]
        if e1 == elem_id and e2 >= 0:
            neighbors.add(e2)
        elif e2 == elem_id and e1 >= 0:
            neighbors.add(e1)
    return neighbors
```

**New (shorter, same public API):**
```python
def get_neighbors(mesh, elem_id):
    neighbors = set()
    edges = mesh.elem2edge(elem_id)
    for edge_id in edges[edges >= 0]:  # -1 = padded slot in mixed meshes
        e1, e2 = mesh.edge2elem(edge_id)[0]
        neighbors.update({e1, e2} - {elem_id, -1})
    return neighbors
```

### Pattern 2: Quality Assessment

**Old (v0.1.1):**
```python
quality, angles, stats = mesh.elem_quality()
poor_count = np.sum(quality < 0.3)
mean_qual = stats['mean']
```

**New (v0.2.0+ with adapter):**
```python
from chilmesh.bridge import MeshAdapterForADMESH
adapter = MeshAdapterForADMESH(mesh)
report = adapter.get_mesh_quality_report()
poor_count = report['poor_count']
mean_qual = report['mean']
```

### Pattern 3: Boundary Extraction

**Old (v0.1.1):**
```python
boundary_edges = mesh.boundary_edges()
boundary_verts = set()
for edge_id in boundary_edges:
    v1, v2 = mesh.edge2vert(edge_id)[0]
    boundary_verts.add(v1)
    boundary_verts.add(v2)
```

**New (v0.2.0+ with adapter):**
```python
from chilmesh.bridge import MeshAdapterForADMESHDomains
adapter = MeshAdapterForADMESHDomains(mesh)
boundaries = adapter.get_domain_boundaries()
boundary_verts = boundaries[0]
```

---

## API Reference by Project

### Legacy research adapter: Mesh Adaptation Research

**Relevant CAI Methods:**
```python
# Direct methods
elem_edges = mesh.elem2edge(elem_id)
quality, angles, stats = mesh.elem_quality(elem_ids)
elements_at_edges = mesh.edge2elem(edge_id)

# Methods of the legacy research adapter in chilmesh.bridge (v0.2.0+);
# the other two adapters do not have them
neighbors = adapter.get_element_neighbors(elem_id)
quality_neighborhood = adapter.get_element_quality_neighborhood(elem_id)
refinement_region = adapter.get_refinement_region(seed_elems)
```

### ADMESH: Adaptive Mesh Refinement

**Relevant CAI Methods:**
```python
# Direct methods
quality, angles, stats = mesh.elem_quality()
interior_angles = mesh.interior_angles()

# MeshAdapterForADMESH methods (v0.2.0+)
report = adapter.get_mesh_quality_report()
angle_summary = adapter.get_element_angles_summary()
```

### Valence: Domain Decomposition

**Relevant CAI Methods:**
```python
# Direct methods
boundary_edges = mesh.boundary_edges()
vertices = mesh.points
connectivity = mesh.connectivity_list

# MeshAdapterForADMESHDomains methods (v0.2.0+)
boundaries = adapter.get_domain_boundaries()
connectivity_info = adapter.get_mesh_connectivity_info()
```

---

## Troubleshooting

### Error: "AttributeError: CHILmesh has no attribute 'get_vertex_edges'"

**Cause:** You use CHILmesh < 1.0.0.

**Fix:**
```bash
pip install --upgrade 'chilmesh>=1.0.0'
```

### Error: "ModuleNotFoundError: No module named 'chilmesh.bridge'"

**Cause:** You use CHILmesh < 1.0.0, or Python cannot find the bridge module.

**Fix:**
```bash
pip install --upgrade 'chilmesh>=1.0.0'
python -c "from chilmesh.bridge import MeshAdapterForADMESH; print('OK')"
```

### Error: "KeyError: 'Vert2Edge'"

**Cause:** The mesh has no adjacency tables. This happens after `compute_layers=False` without `compute_adjacencies=True`, or after `invalidate_adjacencies()`. `get_vertex_edges`, `get_vertex_elements`, `edge2vert`, `elem2edge` and `edge2elem` raise a `KeyError` in this state. `boundary_edges` works without the tables.

**Fix:** build the tables, then query.
```python
mesh.rebuild_adjacencies()
edges = mesh.get_vertex_edges(v)
```

`mesh.adjacencies['Vert2Edge'][v]` still works, but `get_vertex_edges(v)` is the public API and returns a new set.

### Performance Issues

**Problem:** Code runs slower after the upgrade.

1. Check which version you run:
   ```python
   import chilmesh
   print(chilmesh.__version__)
   ```

2. Profile:
   ```bash
   python -m cProfile -s cumtime your_script.py > profile.txt
   ```

3. Report the CHILmesh version, a minimal code sample, timing before and after, and the mesh size.

---

## Version Compatibility

| CHILmesh | an earlier internal prototype | ADMESH | Valence | Notes |
|----------|----------|--------|----------------|-------|
| 0.1.1    | ✅ Legacy | ✅ Legacy | ✅ Legacy | Old version, still works |
| 0.2.0    | ✅ | ✅ | ✅ | Old version |
| 0.2.x    | ✅ | ✅ | ✅ | Bug fixes |
| 1.0.0    | ✅ | ✅ | ✅ | `Mesh` alias, C++ backend |
| 1.4.0+   | ⚠️ | ⚠️ | ⚠️ | **#187 breaking renames; see [above](#-v140-breaking-renames-187)** |
| 2.0.0    | ⚠️ | ⚠️ | ⚠️ | Strict file reads and other behavior changes; see [above](#v200-other-behavior-changes) |

---

## FAQ

**Q: Will my code break when upgrading?**
Not from 0.2.0 alone; CHILmesh 0.2.0 is backward compatible and all existing APIs work unchanged. The exceptions are 1.4.0 ([breaking renames](#-v140-breaking-renames-187)) and 2.0.0 ([behavior changes](#v200-other-behavior-changes)).

**Q: Should I use the bridge adapters?**
Optional but recommended. Code becomes clearer. Adopt them at your own pace.

**Q: What if I need old behavior?**
Pin the version you need, for example `chilmesh<2`. Only the latest published release gets security fixes.

**Q: Can I mix old and new code?**
Yes. Old patterns and bridge adapters work in the same codebase during migration.

**Q: Is the bridge adapter API stable?**
Yes. Adapter methods are part of CAI and stay stable through v1.0.

**Q: How much code do I need to change?**
None, unless you call a name renamed in 1.4.0 or rely on behavior that changed in 2.0.0. Bridge adapters are optional.

---

## Getting Help

### Questions About Migration
1. Check this guide.
2. Review `docs/CHILmesh_Access_Interface.md`.
3. Look at `tests/test_bridge_adapters.py`.

### Bug Reports
Include:
- CHILmesh version: `python -c "import chilmesh; print(chilmesh.__version__)"`
- Python version: `python --version`
- A minimal reproducible example
- The full error traceback
- The downstream project name (ADMESH/Valence)

Report at: https://github.com/domattioli/CHILmesh/issues

---

## Example Integration Projects

The `examples/` directory holds small scripts that run on the bundled meshes:
- `01_quickstart.py` - load a mesh, print statistics, save a plot
- `02_fort14_roundtrip.py` - write and read `.fort.14`
- `03_smoothing.py` - angle-based smoother
- `04_spatial_queries.py` - point location, radius search and nearest vertices

---

## Support Timeline

The latest published release is supported. See [`SECURITY.md`](../SECURITY.md).

**Migration Support:**
- Expect 1-4 hours to update your project.
- Most of that time goes to testing, not code changes.

---

**Last Updated:** 2026-07-21
**Guide Version:** 2.1

For latest information, visit: https://github.com/domattioli/CHILmesh
