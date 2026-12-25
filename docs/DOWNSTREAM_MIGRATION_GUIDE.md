# Downstream Project Integration Guide

For developers of projects that use CHILmesh, such as ADMESH and Valence. Two releases break existing code: v2.0.0 changes some behavior, and v1.4.0 renamed several symbols without aliases. Read both sections before you widen a `chilmesh` pin.

To keep old behavior, pin the version you need, for example `chilmesh<2`. Only the latest published release gets security fixes; see [`SECURITY.md`](../SECURITY.md).

| CHILmesh | ADMESH and Valence code | Notes |
|----------|-------------------------|-------|
| 0.1.1    | works (legacy) | Old version |
| 0.2.x    | works | Old version, bug fixes |
| 1.0.0    | works | `Mesh` alias, C++ backend |
| 1.4.0+   | may need changes | Breaking renames; see [below](#v140-breaking-renames-187) |
| 2.0.0    | may need changes | Strict file reads and other behavior changes; see [below](#v200) |

## v2.0.0

**No notice was given for this release, and we are sorry.** Our policy promises a two-week notice before a breaking change, and an older API that stays for two more releases. Version 2.0.0 has neither, because its changes stop wrong meshes and wrong scores that 1.9.0 gave without a warning. The policy holds for later releases.

### Upgrade from 1.x

1. Not ready? Stay on the old version: `pip install "chilmesh<2"`. It gets no more fixes.
2. Upgrade in a separate environment: `pip install "chilmesh>=2,<3"`. For the C++ backend, use `"chilmesh[cpp]>=2,<3"`.
3. Load your mesh files with warnings on. This script lists the files that 2.0.0 refuses, with the line to repair, and the files that lose data:

   ```python
   import sys
   import warnings
   from chilmesh import CHILmesh

   warnings.simplefilter("always")
   for path in sys.argv[1:]:
       try:
           CHILmesh.load(path)
           print("ok     ", path)
       except ValueError as error:
           print("refused", path, error)
   ```

4. Repair the refused files. Until then, `strict=False` loads most damaged fort.14 and `.2dm` files as 1.x did, with a warning.
5. Run your own tests, and compare your code with the lists below. Look first at quad quality thresholds, at `elem2edge` values used as an index, and at calls to `swap_edge`, `collapse_edge` and `insert_vertex`.
6. Something else broke? Open an [issue](https://github.com/domattioli/CHILmesh/issues) with the mesh or a small example.

### Strict fort.14 and 2dm element rows (#364)

Applies to ADMESH, QuADMESH, SegmentAnyMesh and Valence.

- `CHILmesh.read_from_fort14`, `CHILmesh.read_from_2dm`, `fort14_io.read_fort14_raw` and `CHILmesh.load` now reject a short element row (fewer node ids than declared) and a node id that is not an integer (`1.9`). Before, many such rows were padded or the id truncated, and the mesh loaded with wrong geometry (`read_fort14_raw` already refused short rows).
- The new errors are `fort14_io.Fort14ParseError` (fort.14) and `ValueError` (2dm). `Fort14ParseError` subclasses `ValueError`, so `except ValueError` keeps working. The message names the line and the element.
- A file that ends before all its declared boundary nodes is refused too. Repair the file, or pass `strict=False`: `read_from_fort14` and `load` then keep the complete segments, `read_fort14_raw` also the nodes of the cut one.
- `3.0`, `1e0` and tokens after the declared node count are still accepted. Calls with a path plus keywords need no change.
- To read an old bad file as before, pass `strict=False`. It warns once with `fort14_io.LenientParseWarning`. A clean file read with `strict=False` warns nothing. A row with fewer than three node ids still fails, as in 1.x, and `read_fort14_raw` refuses every short row in both modes, as in 1.x.

### Other behavior changes

- `element_quality` scores a quad on all four corners. Scores of quads differ from 1.x.
- `elem2edge` and `adjacencies["Elem2Edge"]` hold -1, not 0, in the fourth slot of a triangle in a mixed mesh. Skip -1 before you use the value as an index.
- `element_quality`, `elem_quality` and `score_mesh` give 0 to an element that crosses itself, is clockwise, has no area or repeats a corner. Pass counter-clockwise rows to `chilmesh.element_quality`. The metric `equiangle_skewness`, where 0 is best, gives 1.
- `MutableMesh.swap_edge` raises `RuntimeError` for a swap that would overlap elements (a concave pair) and `ValueError` for a boundary edge or a quad. `collapse_edge` raises `ValueError` for an edit that would change the domain and `RuntimeError` for one that would invert an element. It can keep the other endpoint, so use the id it returns.
- `MutableMesh.insert_vertex` keeps every vertex and the area of the domain, and removes only triangles whose circumcircle holds the point. It makes other elements than 1.x did. A point on an existing vertex raises `ValueError`. Deleted rows hold -1, not 0.
- Edits, smoothing, `score_mesh` and `draw_sheet` raise `ValueError` for a mesh with elements that cross the date line or lie at a pole. Loading a mesh with elements at a pole gives one `UserWarning`.
- The constructor does not change your arrays. `mesh.connectivity_list` is a new array when a row had to be turned or padded, so read the rows from the mesh, not from your input.
- Every triangle in a four-column table is stored as `[a, b, c, a]`, also when you passed `[a, b, c, -1]`. A row with -1 among its first three entries raises `ValueError`.
- A file written after a delete leaves deleted elements out. Later elements get new ids in the file.

## v1.4.0 breaking renames (#187)

v1.4.0 (2026-07-11) renamed the symbols below with no compatibility aliases. The release was a *minor* bump, so a `chilmesh>=1.x,<2` or caret pin does not exclude it. Code that still calls an old name installs without an error and raises `AttributeError` at runtime.

The `smooth_mesh` signature change (#251) shipped in the same release.

### Rename map

| Old (≤1.3.x) | New (≥1.4.0) | Surface |
|---|---|---|
| `mesh.skeletonize()` | `mesh.peel_layers()` | `CHILmesh` public |
| `mesh._skeletonize()` | `mesh._peel()` | `CHILmesh` private (**removed**; no alias) |
| `_layerize` | `_peel` | `CHILmesh` private |
| `MutableMesh.reskeletonize_local(...)` | `MutableMesh.repeel_local(...)` | `chilmesh.mutations` |
| `MutableMesh.skeletonize_diff(...)` | `MutableMesh.layers_diff(...)` | `chilmesh.mutations` |
| `smooth_mesh(...)` positional splat | `smooth_mesh(method, acknowledge_change=False, *, sdf=None, size_fn=None, **kwargs)` | `CHILmesh` public (#251) |

Grep your tree for `skeletonize`, `_skeletonize`, `_layerize`, `reskeletonize_local` and `skeletonize_diff`. None of them exists any more.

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

## New in v1.0.0

### The `Mesh` alias
```python
from chilmesh import Mesh

mesh = Mesh.read_from_fort14("ocean.14")
```

`Mesh` is an alias for `CHILmesh` with no behaviour change, and is preferred for new code. Existing `CHILmesh` imports still work in v2.0.0, with no warning.

### Optional C++ backend

Initialization can use the C++ extension, a separate package: `pip install "chilmesh[cpp]"`. Output is bit-identical to Python (verified by `tests/test_backend_equivalence.py`).

```python
import chilmesh
chilmesh.backend_info()
# With the C++ extension installed:
# {'available': ['cpp', 'python'], 'selected': 'cpp', 'versions': {...}}
```

Set the `CHILMESH_BACKEND` environment variable to force a backend (`python` or `cpp`). When it is unset, CHILmesh uses C++ when it is installed, else Python. Mesh construction never uses the Rust extension.

The Rust backend is frozen: it stays output-equivalent but gets no further development. Use C++ as the compiled backend. See [`RUST_EVALUATION.md`](RUST_EVALUATION.md).

### New public names since v0.4.1

- The legacy research adapter, `MeshAdapterForADMESH`, `MeshAdapterForADMESHDomains` re-exported at package root.
- `CHILmesh.submesh(elem_ids)`: public sub-mesh factory (#138).
- `CHILmesh.rebuild_adjacencies()` / `invalidate_adjacencies()`: for mid-sweep mutation flows (#143).
- `CHILmesh.ccw_edges_around_vert(vert_id)`: counter-clockwise edge walk (#133).
- `compute_adjacencies` kwarg on the constructor and `read_from_fort14` / `read_from_2dm` / `from_admesh_domain` (#134).
- `chilmesh.backend_info()`: runtime backend introspection.

## Guarantees

- The public API follows semver. Breaking changes require a major version bump.
- The C++ and Rust backends produce bit-identical output to Python on the official fixture set.
- Python `>=3.11` is required (3.8, 3.9 and 3.10 are dropped).

## Common patterns and bridge adapters

The bridge adapters are optional. The old patterns still work, also next to the adapters.

### Element neighbors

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

### Quality report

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

### Boundary vertices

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

## Methods by project

### Legacy research adapter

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

### ADMESH

```python
# Direct methods
quality, angles, stats = mesh.elem_quality()
interior_angles = mesh.interior_angles()

# MeshAdapterForADMESH methods (v0.2.0+)
report = adapter.get_mesh_quality_report()
angle_summary = adapter.get_element_angles_summary()
```

### Valence

```python
# Direct methods
boundary_edges = mesh.boundary_edges()
vertices = mesh.points
connectivity = mesh.connectivity_list

# MeshAdapterForADMESHDomains methods (v0.2.0+)
boundaries = adapter.get_domain_boundaries()
connectivity_info = adapter.get_mesh_connectivity_info()
```

## Troubleshooting

### Error: "AttributeError: CHILmesh has no attribute 'get_vertex_edges'"

**Cause:** You use an old CHILmesh version.

**Fix:**
```bash
pip install --upgrade 'chilmesh>=1.0.0'
```

### Error: "ModuleNotFoundError: No module named 'chilmesh.bridge'"

**Cause:** You use an old CHILmesh version, or Python cannot find the bridge module.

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

## Reporting a bug

Report at https://github.com/domattioli/CHILmesh/issues with:

- CHILmesh version: `python -c "import chilmesh; print(chilmesh.__version__)"`
- Python version: `python --version`
- A minimal reproducible example
- The full error traceback
- The downstream project name (ADMESH/Valence)
- For slower code: timing before and after, and the mesh size
