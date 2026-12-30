# CHILmesh Public API Reference

CHILmesh processes, smooths, and analyzes 2D triangular, quadrilateral, and mixed-element meshes.

The stable subset for downstream projects is in the [CHILmesh Access Interface](CHILmesh_Access_Interface.md).

## Contents

1. [Import](#import)
2. [Core class: CHILmesh](#core-class-chilmesh)
3. [Bridge adapters](#bridge-adapters-v020)
4. [Module functions](#module-functions)
   - [`.chil` container (experimental)](#chil-container-experimental)
5. [Stability, deprecations, and errors](#stability-guarantees)
6. [Performance notes](#performance-notes)
7. [Examples](#examples)
8. [Capabilities overview](#capabilities-overview)
9. [Fetching meshes](#fetching-meshes-with-chilmeshregistry)
10. [Examples and CLI](#examples-and-cli)
11. [Roadmap](#roadmap)

---

## Import

```python
from chilmesh import CHILmesh, write_fort14
from chilmesh.bridge import (
    MeshAdapterForADMESH,
    MeshAdapterForADMESHDomains,
)
```

---

## Core class: CHILmesh

### File I/O methods

#### `read_from_fort14(filename: Path, compute_layers: bool = True, compute_adjacencies=None, *, report: bool = False, strict: bool = True) -> CHILmesh`
**Stability:** Stable | **Complexity:** O(n log n)

Loads a mesh from an ADCIRC `.fort.14` file.

**Parameters:**

- `filename`: the fort.14 file path.
- `compute_layers`: if False, the method skips the layer peel (bulk loading).
- `compute_adjacencies`: None (default) follows `compute_layers`. With `compute_layers=False`, pass True if you need topology queries such as `edge2vert` or `get_vertex_edges`; without it they raise `KeyError`. `boundary_edges` works without the tables.
- `strict`: if True (default), an element row that lists fewer node ids than it declares, or a node id that is not an integer (`1.9`, `nan`, `x`), raises `Fort14ParseError` naming the line, the element and the counts or token. Integer-valued forms (`3.0`, `1e0`) are accepted, tokens after the declared node count are ignored, and the plain reader does not limit the row to 3 or 4 nodes. If False, the old lossy read is kept (a short row is padded, `1.9` reads 1) and one `chilmesh.fort14_io.LenientParseWarning` names the first defect; a clean file warns nothing. (#364)
- `report`: if True, sets `mesh.last_fort14_report`, a list of fields that were missing, defaulted or dropped.

**Raises:** `Fort14ParseError` (a `ValueError`) for the cases above; `ValueError` for a duplicate or unknown node id.

```python
mesh = CHILmesh.read_from_fort14(Path("mesh.fort.14"))
mesh_fast = CHILmesh.read_from_fort14(Path("mesh.fort.14"), compute_layers=False)
```

---

#### `read_from_2dm(filename: Path, compute_layers: bool = True, compute_adjacencies=None, *, strict: bool = True) -> CHILmesh`
**Stability:** Stable | **Complexity:** O(n log n)

Loads a mesh from an SMS `.2dm` file. With `strict=True` (default) an `E3T` or `E4Q` card with too few node ids, a non-integer node id, or a numeric non-integer token on an `NS` card raises `ValueError` naming the line. `strict=False` keeps the old lossy read and emits one `LenientParseWarning`. (#364)

---

#### `read_from_netcdf(filename: Path, compute_layers: bool = True, compute_adjacencies=None, *, mesh: str | None = None) -> CHILmesh`

Reads a mesh from a NetCDF file. Read only; needs the optional extra `netcdf`. `CHILmesh.load` calls it for the suffix `.nc`. The file content decides the layout:

- **UGRID 1.0:** the variable with `cf_role = "mesh_topology"` and `topology_dimension = 2`. `node_coordinates`, `face_node_connectivity`, `face_dimension` (transposed table), `start_index` (default 0) and `_FillValue` (padded triangles) are used.
- **ADCIRC output** (fort.63.nc, maxele.63.nc and others): `x`, `y`, `element`, `depth`, and the open and flow boundary segments. An open segment without an IBTYPEE in fort.14 can have `ibtype` 0 here (seen in files of ADCIRC v56).

Depth goes to `points[:, 2]`, positive down as in fort.14. In a UGRID file it comes from the one constant node variable with the `standard_name` of a depth or an altitude, or with the attribute `positive` and no `standard_name`; an altitude changes sign. If the choice is ambiguous, no depth is read and a `UserWarning` names the variables.

`mesh` names the topology variable when the file has several 2D meshes. `ValueError` is raised for a file without a mesh, several meshes without `mesh`, 1D or 3D topologies, faces with more than 4 nodes, node ids out of range, missing or non-finite coordinates, and a file that is damaged or cut short. Meshes inside NetCDF groups are not searched.

---

#### `write_to_fort14(filename: str, grid_name: str = None, *, strict: bool = False, report: bool = False) -> bool`
**Stability:** Stable | **Complexity:** O(n)

Writes the mesh in ADCIRC `.fort.14` format. Returns True on success. `strict=True` raises `ValueError`, before a file is made, when boundary data would be lost; the default warns. `report=True` sets `mesh.last_fort14_write_report`, a list of fields that were missing, defaulted or dropped.

```python
success = mesh.write_to_fort14("output.fort.14", grid_name="My Mesh")
```

---

#### `from_admesh_domain(record, compute_layers: bool = True, compute_adjacencies=None) -> CHILmesh`
**Stability:** Stable | **Complexity:** O(n log n)

Loads a mesh from a Valence catalog record (duck-typed).

---

#### `copy() -> CHILmesh`
**Stability:** Stable | **Complexity:** O(n)

Returns a deep copy of the mesh.

---

### Adjacency and topology methods

#### `boundary_edges() -> np.ndarray`
**Stability:** Stable | **Complexity:** O(n_edges)

Returns an array of boundary edge IDs.

```python
boundary = mesh.boundary_edges()
for edge_id in boundary:
    v1, v2 = mesh.edge2vert(edge_id)[0]
```

---

#### `get_vertex_edges(vert_id: int) -> Set[int]`
**Stability:** Stable | **Complexity:** O(k) where k = vertex degree

Returns the set of edge IDs incident to a vertex. Raises `ValueError` if vert_id is out of range.

---

#### `get_vertex_elements(vert_id: int) -> Set[int]`
**Stability:** Stable | **Complexity:** O(k)

Returns the set of element IDs incident to a vertex. Raises `ValueError` if vert_id is out of range.

---

#### `edge2vert(edge_ids: Optional[int|List[int]]) -> np.ndarray`
**Stability:** Stable | **Complexity:** O(m)

Returns an array of shape (m, 2) with the vertex indices of the specified edges (None = all).

```python
v1, v2 = mesh.edge2vert(5)[0]
all_verts = mesh.edge2vert()
```

---

#### `elem2edge(elem_ids: Optional[int|List[int]]) -> np.ndarray`
**Stability:** Stable | **Complexity:** O(m)

Returns an array of shape (m, 3|4) with the edge IDs of the specified elements (None = all). In a mixed mesh the padded fourth slot of a triangle holds -1; skip negative ids.

---

#### `edge2elem(edge_ids: Optional[int|List[int]]) -> np.ndarray`
**Stability:** Stable | **Complexity:** O(m)

Returns an array of shape (m, 2). Column 0 holds the first adjacent element. Column 1 holds the second element (-1 for a boundary edge).

---

### Analysis and quality methods

#### `elem_quality(elem_ids: Optional[List[int]] = None, quality_type: str = 'skew') -> Tuple[np.ndarray, np.ndarray, Dict]`
**Stability:** Stable | **Complexity:** O(m)

Returns `(quality_array, angles_array, stats_dict)`. The stats_dict has the keys 'mean', 'median', 'min', 'max', 'std'. An element that crosses itself, is clockwise, has no area or repeats a corner scores 0.

```python
quality, angles, stats = mesh.elem_quality()
poor_count = np.sum(quality < 0.3)
```

---

#### `interior_angles(elem_ids: Optional[List[int]] = None, reflex: bool = False) -> np.ndarray`
**Stability:** Stable | **Complexity:** O(m)

Returns an array of shape (m, 3|4) with angles in degrees for the specified elements. In a mixed mesh the fourth value of a triangle is 0.

---

#### `get_layer(layer_idx: int) -> Dict[str, np.ndarray]`
**Stability:** Stable | **Complexity:** O(1)

Returns a dict for the layer at `layer_idx`, with the keys 'OE' (outer element ids), 'IE' (inner element ids), 'OV' (outer vertex ids, sorted), 'IV' (inner vertex ids, sorted), and 'bEdgeIDs' (boundary edge ids).

```python
layer = mesh.get_layer(0)
outer_verts = layer['OV']
```

---

#### `admesh_metadata() -> Dict[str, Any]`
**Stability:** Stable | **Complexity:** O(n)

Returns a dict with `node_count`, `element_count`, `element_type` ('Triangular'/'Quadrilateral'/'Mixed-Element'), and `bounding_box` (a dict with the keys 'min_x', 'min_y', 'max_x', 'max_y').

---

### Mesh modification methods (v0.2.0+)

#### `add_advancing_front_element(vertices: List[int], elem_type: str = "tri") -> int`
**Stability:** Stable | **Complexity:** O(n log n), because the adjacency tables are rebuilt

Adds an element during advancing-front generation. Returns the new element ID. All vertices must exist already. The call clears `layers`.

**Parameters:**

- `vertices`: [v0, v1, v2] for a tri or [v0, v1, v2, v3] for a quad.
- `elem_type`: 'tri' or 'quad'. A quad needs a mesh with 4-column connectivity.

```python
new_elem_id = mesh.add_advancing_front_element([v1, v2, v3], 'tri')
```

---

#### `remove_boundary_loop(edge_ids: List[int]) -> None`
**Stability:** Stable | **Complexity:** O(m + n)

Removes the elements of a boundary loop (residual closure).

```python
boundary = mesh.advancing_front_boundary_edges()[:4]
mesh.remove_boundary_loop(boundary)
```

---

#### `advancing_front_boundary_edges() -> List[int]`
**Stability:** Stable | **Complexity:** O(n_edges)

Returns a sorted list of boundary edge IDs for advancing-front placement.

```python
boundary = mesh.advancing_front_boundary_edges()
for edge_id in boundary[:10]:
    v1, v2 = mesh.edge2vert(edge_id)[0]
```

---

#### `pinch_points(width_threshold: float = 0.5) -> List[int]`
**Stability:** Stable | **Complexity:** O(n_verts * k)

Returns a sorted list of bottleneck vertex IDs for domain splitting.

**Parameters:**

- `width_threshold`: the ratio threshold, in [0, 1].

```python
pinches = mesh.pinch_points(width_threshold=0.3)
```

---

### Smoothing and optimization methods

#### `smooth_mesh(method: str, acknowledge_change: bool = False, *, sdf=None, size_fn=None, **kwargs) -> np.ndarray`
**Stability:** Stable | **Complexity:** O(iterations * n)

Smooths the mesh in place and returns the new points. `acknowledge_change` must be True. Any other method name raises `ValueError`.

**Methods:**

- `'fem'`: runs `direct_smoother`.
- `'angle-based'`: runs `angle_based_smoother`.
- `'sdf'`: runs the ADMESH spring-based truss. It needs `sdf=<callable>` and a triangle-only mesh, and it can change the triangulation.

`size_fn` is an optional target size function. `kwargs` go to the smoother, or to the truss optimizer for `'sdf'`. The truss returns the input mesh with a `RuntimeWarning` when it does not improve the quality; pass `enforce_non_degradation=False` to keep its result.

```python
mesh.smooth_mesh("fem", acknowledge_change=True)
mesh.smooth_mesh("angle-based", acknowledge_change=True, n_iter=10)
```

---

#### `angle_based_smoother(n_iter: int = 100, omega: float = 0.5, tol: float = 1e-8, size_fn=None) -> np.ndarray`
**Stability:** Stable | **Complexity:** O(n_iter * n)

Moves interior vertices toward equal angles (Zhou and Shimada). Returns the new point coordinates and does not change the mesh.

**Parameters:**

- `n_iter`: maximum number of passes.
- `omega`: initial relaxation factor.
- `tol`: stops when the largest move is below this value.
- `size_fn`: optional target size function.

---

#### `direct_smoother(kinf=1e12, freeze_quad_nodes: bool = False, solver: str = 'direct', tol: float = 1e-8, maxiter: int | None = None, size_fn=None) -> np.ndarray`
**Stability:** Stable | **Complexity:** one sparse linear solve

Applies the direct FEM smoothing method (Balendran). Returns the new point coordinates and does not change the mesh. `solver='iterative'` uses less memory on large meshes.

---

### Properties and data access

| Property | Type | Description |
|----------|------|-------------|
| `n_verts` | int (read-only) | Number of vertices |
| `n_elems` | int (read-only) | Number of elements |
| `n_edges` | int (read-only) | Number of edges; 0 while the adjacency tables are not built (`compute_layers=False` without `compute_adjacencies=True`) |
| `points` | ndarray (n_verts, 3) (read-only) | Vertex coordinates (x, y, z) |
| `connectivity_list` | ndarray (n_elems, 3\|4) (read-only) | Element connectivity |
| `layers` | Dict (read-only) | Layers from the layer peel |
| `grid_name` | str (read/write) | Grid name for fort.14 output |
| `adjacencies` | Dict (read-only) | Low-level structures (internal use) |

---

## Bridge adapters (v0.2.0+)

### Legacy research adapter

The other two adapters do not have these methods.

| Method | Description |
|--------|-------------|
| `get_element_neighbors(elem_id: int) -> Set[int]` | All elements adjacent to specified element |
| `get_element_quality_neighborhood(elem_id: int) -> Dict` | Quality metrics for element + neighbors |
| `get_refinement_region(elem_ids: List[int], include_neighbors: bool = True) -> Set[int]` | Refinement region from seed elements |

### MeshAdapterForADMESH

| Method | Description |
|--------|-------------|
| `get_mesh_quality_report(quality_type: str = "skew") -> Dict` | Mesh quality report |
| `get_element_angles_summary(elem_ids: Optional[List[int]] = None) -> Dict` | Angle-based quality summary |

### MeshAdapterForADMESHDomains

| Method | Description |
|--------|-------------|
| `get_domain_boundaries() -> Dict[int, Set[int]]` | Mesh boundaries as domain boundaries |
| `get_mesh_connectivity_info() -> Dict` | Connectivity statistics |

---

## Module functions

#### `write_fort14(mesh, filename: str, *, strict: bool = False, report: bool = False) -> bool`

Writes a CHILmesh instance to fort.14, as `mesh.write_to_fort14(filename)` does. Complexity: O(n).

---

## `.chil` container (experimental)

The `.chil` container and `chilmesh.chil_io` are experimental. The stability guarantee of this file does not cover them. Format details: [`CHIL_FORMAT.md`](CHIL_FORMAT.md).

### `CHILmesh.save` and `CHILmesh.load` with a `.chil` path

```python
CHILmesh.save(self, filename, *, crs: str | None = None, limits: ChilLimits | None = None, strict: bool = False) -> None
CHILmesh.load(filename, compute_layers: bool = True, compute_adjacencies: bool | None = None, *, limits: ChilLimits | None = None, strict: bool = True) -> CHILmesh
```

The `.chil` suffix is matched case-insensitively. For a `.chil` target, `crs=None` records `"unknown"`; `crs` is a label and is never used to transform coordinates. A non-`None` `crs` with another suffix raises `ValueError`. `limits` is used only for `.chil`. In `load`, `strict` is forwarded to `read_from_fort14` for `.14` and `.fort14` and to `read_from_2dm` for `.2dm`; it is ignored for `.chil`, `.gr3` and `.nc`, which are always strict.

### `chilmesh.chil_io`

Import from `chilmesh.chil_io`; none of these names is reachable as `chilmesh.<name>`.

| Name | Description |
|------|-------------|
| `pack(dst, fort14, *, fort13=None, fort15=None, domain_boundary=None, crs="unknown", limits=None) -> ChilReport` | Copies existing files into an archive byte for byte |
| `rewrite_chil(src, dst, *, ext=None, set_parts=None, remove_parts=(), crs=None, limits=None) -> ChilReport` | Writes a new archive from an old one, keeping extension tables and untouched members; never replaces or removes the `fort.14` |
| `validate_chil(path, *, limits=None) -> ChilReport` | Checks the whole archive; raises `ChilFormatError` |
| `read_member(path, name_or_kind, *, limits=None) -> bytes` | Validates the archive and returns the bytes of one part |
| `summary_chil(path, *, deep=False, limits=None) -> dict` | Summary; plain mode reports declared values (`verified` is `False`), `deep=True` recomputes them (`verified` is `True`) |
| `save_chil(mesh, dst, *, crs=None, limits=None) -> ChilReport` | Module-level form of `CHILmesh.save` for `.chil` |
| `load_chil(path, *, compute_layers=True, compute_adjacencies=None, limits=None) -> CHILmesh` | Module-level form of `CHILmesh.load` for `.chil` |
| `ChilFormatError` | `ValueError` subclass; `.check` holds a stable slug |
| `ChilLimits` | Frozen dataclass of four size and count limits |
| `ChilReport` | Result of `validate_chil`, `pack`, `save_chil` and `rewrite_chil` |
| `PartInfo` | One manifest part: `name`, `role`, `kind`, `size`, `sha256` |
| `MemberSpec` | One member input for `rewrite_chil`: `source` (path or bytes) and optional `name` |

### Command line

- `chilmesh validate FILE` validates a `.chil` archive; exit 0 when valid, 1 when refused, 2 when the file is missing.
- `chilmesh summary FILE.chil [--deep]` prints the summary; `--deep` validates and recomputes from the payload and prints a `Mismatch:` line.

The verbs `info`, `convert`, `smooth` and `plot` do not accept `.chil`.

---

## Stability guarantees

A breaking change to a method marked Stable needs a major version bump, a 2-week notice, and migration guidance. Version 2.0.0 has such changes and came without the notice: see the [migration guide](DOWNSTREAM_MIGRATION_GUIDE.md#v200).

### Deprecations (v0.1.1 to v0.2.0)

| Deprecated | Use instead |
|------------|-------------|
| `adjacencies['Vert2Edge']` as list-of-lists | `get_vertex_edges(v)` |
| `adjacencies['Vert2Elem']` as list-of-lists | `get_vertex_elements(v)` |

### Error handling

| Exception | Cause | Resolution |
|-----------|-------|-----------|
| `ValueError` | Vertex id or layer index out of range in `get_vertex_edges`, `get_vertex_elements` or `get_layer` | Verify index in valid range |
| `IndexError` | Edge or element id too large in `edge2vert`, `elem2edge`, `edge2elem` or `elem_quality`. A negative id counts from the end, as in NumPy, and does not raise | Verify index; skip -1 first |
| `ValueError` | Invalid parameter | Check enum/type constraints |
| `fort14_io.Fort14ParseError` (a `ValueError`) | A fort.14 element row lists fewer node ids than it declares, or a count or node id is not an integer (#364) | Fix the file, or read with `strict=False` |
| `fort14_io.LenientParseWarning` (a `UserWarning`) | A `strict=False` read of fort.14 or 2dm accepted malformed values (#364) | Fix the file; the mesh may not match it |
| `fort14_io.TruncatedBoundaryWarning` (a `UserWarning`) | `strict=False` read a fort.14 file whose boundary block ends before the rows its header declares; the mesh loads with the rows present. By default such a file raises `Fort14ParseError` (`Gr3ParseError` for gr3). A missing total line after a count of 0 warns in both modes | Fix the file |
| `UserWarning` from `read_from_netcdf` | A part of the mesh is not kept: the depth is ambiguous or missing, ADCIRC barrier data or UGRID boundary edges are in the file, or a 1D or 3D topology stands beside the 2D one. The message names the variables | Read the named variables with netCDF4 if you need them |
| `UserWarning` "Malformed boundary section" | `strict=False` read a fort.14 file with a boundary row that holds no integer; the message names the line and the segments kept (#346). By default such a file raises `Fort14ParseError` | Fix the row |
| `UserWarning` "... of N barrier or periodic segment(s) ... are not kept" | The fort.14 (or `.chil`) file has weir, barrier or periodic data; the mesh keeps only the front nodes | Read the data with `read_fort14_raw` |
| `UserWarning` "NVEL is ..." or "NETA is ..." | A boundary total differs from the node rows of the segments. NVEL may count the back nodes or not | Check the segments; they are read as they stand |
| `UserWarning` "the node rows have no depth" | No node row of a fort.14 or gr3 file has a depth; 0.0 is used. If only some rows lack it, the read raises | Add the depths |
| `Fort14ParseError`, `Gr3ParseError` "expected the header of ..." | A boundary segment declares the wrong number of nodes, so a node row stands where a header must stand (#346) | Correct the count of the segment before that line |
| `ValueError` "node N has a coordinate or depth that is NaN or infinite" | A fort.14, `.2dm`, `.gr3` or `.chil` write; ADCIRC and SCHISM cannot use the file. No file is written | Set the value in `mesh.points` |
| `RuntimeError` | Mesh state violation | Ensure mesh valid after modification |
| `FileNotFoundError` | File not found | Verify file path exists |

---

## Performance notes

Complexity classes:

- **O(k), k = vertex degree:** `get_vertex_edges(v)`, `get_vertex_elements(v)`.
- **O(1):** individual `elem2edge()` and `edge2vert()` calls.
- **O(n):** `boundary_edges()`, `elem_quality()`, `pinch_points()`.
- **O(n log n):** `read_from_fort14()`, `read_from_2dm()`, without the layer peel.

---

## Examples

### Load and analyze

```python
from chilmesh import CHILmesh
from pathlib import Path

mesh = CHILmesh.read_from_fort14(Path("mesh.fort.14"))
print(f"Vertices: {mesh.n_verts}, Elements: {mesh.n_elems}")

quality, angles, stats = mesh.elem_quality()
print(f"Mean quality: {stats['mean']:.3f}")
```

### Use a bridge adapter

```python
from chilmesh.bridge import MeshAdapterForADMESH

adapter = MeshAdapterForADMESH(mesh)
report = adapter.get_mesh_quality_report()
print(f"Poor elements: {report['poor_count']}")
```

### Advancing-front generation

```python
import numpy as np
from chilmesh import CHILmesh

# One triangle, plus vertex 3, which no element uses yet
points = np.array([[0, 0, 0], [1, 0, 0], [0, 1, 0], [1, 1, 0]], dtype=float)
mesh = CHILmesh(np.array([[0, 1, 2]]), points)

new_elem = mesh.add_advancing_front_element([1, 3, 2], 'tri')  # all vertices must exist
print(new_elem, mesh.advancing_front_boundary_edges())
```

---

## Capabilities overview

| Area | What ships | Entry points |
|---|---|---|
| File formats | ADCIRC fort.14 (open and flow boundary node lists kept; barrier back nodes, heights and coefficients are not written, so `write_to_fort14` warns and `fort14_io.read_fort14_raw` / `write_fort14_raw` keep them), fort.13 nodal attributes, fort.15 control file; SMS Aquaveo .2dm (reader and writer keep `NS` nodestrings); ADCIRC output fort.61/62/63/64, maxele.63, maxvel.63 (ASCII and NetCDF); ADCIRC hot start fort.67/68, binary and NetCDF, read only, 2D runs only (`read_hotstart` returns a `HotStart`; the binary wave radiation stress block, the means and variances block and the IMHS 10 `ch1` array are experimental, read from the ADCIRC source with no real file to check against); boundary forcing fort.19, fort.20, fort.24; fort.22 best-track (NWS 8, 20), wind at mesh nodes (NWS 1, 2, 5), Fleet Numeric grid (NWS 3) and OWI control file (NWS 12); OWI wind and pressure; Gmsh .msh 2.2 and 4.1; SCHISM hgrid.gr3 (`Mesh.read_from_gr3`, `Mesh.write_to_gr3`, see `docs/GR3_FORMAT.md`); NetCDF meshes, read only: UGRID 2D topologies and the mesh in ADCIRC output files (`Mesh.read_from_netcdf`); header-only `summary()` for fort.14, .2dm, fort.13, fort.15, .msh, .npy and .npz without loading the mesh | `Mesh.read_from_fort14`, `read_fort13`, `read_fort15`, `Mesh.read_from_2dm`, `Mesh.read_from_msh`, `chilmesh.summary`, `read_adcirc_output`, `read_adcirc_output_nc`, `read_hotstart`, `read_fort19`, `read_fort20`, `read_fort24`, `edit_fort15`, `read_fort22_besttrack`, `read_fort22_nodal`, `read_fort22_fleet`, `read_fort22_owi`, `read_owi`, `Mesh.write_to_2dm` |
| Topology | Triangular, quadrilateral and mixed meshes on one API; seven adjacency tables; concentric layer peel with per-layer `OE`, `IE`, `OV`, `IV` and boundary-edge IDs | `Mesh.peel_layers`, `mesh.layers` |
| Quality | Skew quality and interior angles per element; per-edge Courant number and a CFL gate from depths and a time step | `Mesh.elem_quality`, `courant_number`, `cfl_gate` |
| Smoothing | Balendran direct FEM; Zhou-Shimada angle-based; ADMESH spring-based truss against a signed distance function; plain Laplacian. FEM, angle-based and truss accept an optional target size function. Boundary nodes stay fixed. FEM, angle-based and Laplacian keep the topology and accept mixed meshes; the truss is triangle-only and can change the triangulation | `Mesh.smooth_mesh(method=...)`, `Mesh.smooth` |
| Mutation | 13 topology operations: split triangle, split edge, split boundary edge, swap edge, merge elements, remove vertex, collapse edge, insert vertex, move boundary node, split triangles, topological smoothing, local re-peel, layer diff | `chilmesh.mutations` |
| Boundary editing | Advancing-front element addition, boundary-loop removal, pinch-point detection in narrow channels | `Mesh.add_advancing_front_element`, `Mesh.remove_boundary_loop`, `Mesh.pinch_points` |
| Spatial queries | Point-in-element, radius search and k-nearest vertices by KD-tree candidate search. The index is built once, on the first query, and is refreshed after mesh edits | `Mesh.find_element`, `Mesh.find_elements_in_radius`, `Mesh.nearest_vertices` |
| Geometry | Haversine distance, convex hull, Hausdorff distance, antimeridian-aware bounding boxes | `chilmesh.geometry` |
| Longitude and latitude | Areas, angles, quality, centroids, spatial queries and mesh plots are right for elements that cross the date line. Edits, smoothing, the truss, `score_mesh` and `draw_sheet` raise `ValueError` for such a mesh or one with elements at a pole. Elements at a pole have wrong areas and angles; loading them gives a `UserWarning` | all mesh readers, `Mesh.find_element`, `Mesh.plot` |
| Interop | ADMESH domain adapter and truss warm start; renumbering-tolerant node matching between two meshes with nodal-field deltas | `Mesh.from_admesh_domain`, `chilmesh.admesh_warmstart`, `match_nodes` |
| Plotting | Mesh, per-element quality map, matched-colormap quality histogram, layer paths; opt-in wireframe drawn as a few compound paths (`fast=True`, wireframe only: one colour, no per-edge segments or picking, pixels can differ slightly); experimental GPU rendering through the `[gpu]` extra | `Mesh.plot`, `Mesh.plot(fast=True)`, `Mesh.plot_quality`, `Mesh.plot_quality_histogram`, `chilplotting.render_image(backend="gpu")` |

---

## Fetching meshes with `chilmesh.registry`

Meshes come through Valence. Set the environment variable `VALENCE_TOKEN` first; the [README](../README.md) says how to get a token. Without it, every call raises `RegistryAuthError`.

1. The module uses only the standard library.
2. It checks each download against the SHA-256 hash that the service reports.
3. The client talks to https://valence-api.iqh766c2.workers.dev by default. Set `VALENCE_API_URL` only to override it.
4. The service allows 500 downloads per token per day.

```python
from chilmesh import registry

names = registry.list_meshes()                       # filenames, e.g. "Block_O.14"
mesh = registry.fetch_mesh("Block_O.14")            # verified download, returns a CHILmesh
registry.download_mesh("Block_O.14", "mesh.14")      # or save the verified bytes to a file
```

Errors derive from `registry.RegistryError`:

- `RegistryAuthError`: the token is missing, invalid, or expired.
- `RegistryNotFoundError` (also a `ValueError`): the mesh name is unknown or invalid.
- `RegistryUnavailableError`: the network failed, or the API is rate limited or down.
- `RegistryError` itself: `VALENCE_API_URL` is not an https URL, or the API refused the request method.
- `RegistryIntegrityError`: the downloaded bytes do not match the reported hash, or a response is malformed.

---

## Examples and CLI

Run the example scripts:

```bash
python ../examples/01_quickstart.py        # load, stats, plot
python ../examples/02_fort14_roundtrip.py  # fort.14 read and write
python ../examples/03_smoothing.py         # angle-based smoother
python ../examples/04_spatial_queries.py   # find_element, radius search, k-nearest
```

Use the command-line tool:

```bash
chilmesh info mesh.fort.14                                   # vertex, element and layer counts
chilmesh summary mesh.fort.14                                # header-only metadata, no full parse
chilmesh convert mesh.2dm mesh.fort.14                       # format conversion
chilmesh smooth mesh.fort.14 -o out.fort.14 --method fem     # smooth and write
chilmesh plot mesh.fort.14 -o mesh.png --quality             # render
```

`python -m chilmesh` is equivalent, and every subcommand takes `--help`.

Five fixtures ship with the package: `chilmesh.examples.{annulus, donut, block_o, structured, quad_2x2}()`. `chilmesh.CHILmesh` remains an alias of `Mesh`.

---

## Roadmap

See [Status & Roadmap](../README.md#1-status--roadmap) in the README.
