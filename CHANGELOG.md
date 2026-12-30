# Changelog

All notable changes to this project will be documented in this file.
The format follows [Keep a Changelog](https://keepachangelog.com/en/1.1.0/)
and the project adheres to [Semantic Versioning](https://semver.org/).

## [Unreleased]

### Added
- `color_nodes` and `color_edges`: node and edge coloring for graph algorithms. Each color is an independent set of nodes, or a matching of edges. `color_edges(mesh, graph="elements")` gives matchings of the elements, with at most 4 colors on a triangle mesh. A planar mesh needs at most 6 node colors.
- `groups()` on a coloring, including the one from `color_elements`: the item ids of each color.
- `read_fort22_nodal` and `write_fort22_nodal`: fort.22 with wind or wind stress and pressure at every mesh node (NWS 1, 2 and 5) (#289). The layout follows the ADCIRC source; the ADCIRC test suite has no such file to check against.
- `read_fort22_fleet` and `write_fort22_fleet`: fort.22 with Fleet Numeric wind on a regular grid (NWS 3) (#289).
- `read_fort22_owi` and `write_fort22_owi`: the fort.22 control file of an OWI run (NWS 12), next to `read_owi` for its grids (#289).
- `edit_fort15` also changes `nfover`, `nabout`, `nscreen`, `ihot`, `wtiminc`, `rnday`, `dramp`, `a00`, `b00`, `c00`, `h0`, `velmin`, `slam0`, `sfea0`, `tau`, `cf`, `eslm` and `cori`, and can be imported from `chilmesh` (#289). `read_fort15(..., deep=True)` returns these values. Parsing and editing were checked on the 71 fort.15 files of the ADCIRC test suite.
- `scripts/check_adcirc_testsuite.py --stage B5` checks the new readers against real files.

### Changed
- `edit_fort15` raises `NotImplementedError` for an `nws`, `nramp`, `nolifa` or `nolibf` that makes ADCIRC read other values from the lines after REFTIM. It used to write a file that ADCIRC misreads.
- `read_fort15(..., deep=True)` and `edit_fort15` accept the Fortran exponent letter D, such as `1.0d-3`.

### Fixed
- `write_msh` and `write_to_msh` write 17 significant digits, so coordinates read back unchanged. They used to write 9, which moved points by up to about 5 mm in projected coordinates of millions of metres.
- `read_fort15(..., deep=True)` and `edit_fort15` skip the IDEN line of 3D baroclinic runs with a six-digit IM, such as 711111. They used to read every later value one line too early.

## [2.0.0] - 2026-12-25

Code that ran on 1.9.0 can behave differently. Read the Breaking list before you upgrade, and follow the steps in the [migration guide](docs/DOWNSTREAM_MIGRATION_GUIDE.md#v200). To stay on the old behavior, use `pip install "chilmesh<2"`.

We are sorry that this release comes without the two-week notice that our policy promises. Its changes stop wrong meshes and wrong scores that 1.9.0 gave without a warning.

### Breaking

Reading files:

- `read_from_fort14`, `read_fort14_raw`, `read_from_2dm` and `load` raise for an element row with too few node ids, and for an id or count that is not an integer (#364). They used to pad many short rows (`read_fort14_raw` already raised) or cut `1.9` to 1. fort.14 errors are `fort14_io.Fort14ParseError`, a `ValueError`; `.2dm` errors are `ValueError`. `strict=False` restores the old read of a fort.14 or `.2dm` file, with one warning. `3.0`, `1e0` and tokens after the declared node count are still accepted. A `.chil` archive with such a node id is refused as `fort14-parse`. A fractional IBTYPE or IBTYPEE reads as `None` with a `UserWarning`.
- Boundary lists of fort.14, `.gr3` and `.chil` files raise for a negative count, a node row where a segment header must stand, a blank row or one that is not a number, and a list that ends before all the nodes it declares (#346, #364). With `strict=False`, `read_from_fort14` and `load` keep the complete segments before a bad row or an early end of a fort.14 file and warn; `read_fort14_raw` allows only the early end. A file without boundary lists loads without a warning, as before.
- A fort.14 or `.gr3` node row without a depth raises when other rows have one. If no row has a depth, 0.0 is used as before, now with a warning.
- `read_fort14_raw` raises for a duplicate node or element id, and for a blank line before the boundary lists. It used to drop data without a warning.
- `read_fort13` and `read_adcirc_output` raise `Fort13ParseError` and `ValueError` for a node id or iteration number that is not an integer (#364).
- `read_fort24` raises `ValueError` for a gap in the node numbers or a constituent without nodes, `read_owi` when snapshots have different numbers of value blocks, and `read_adcirc_output_nc` for a classic NetCDF file that is cut short. The missing data used to be wrong or zero.

Meshes and scores:

- `CHILmesh.element_quality` scores a quad on all four vertices, so quad scores change (#344). It used to score the triangle (v0, v1, v2). It now agrees with `chilmesh.element_quality`.
- `chilmesh.element_quality`, `CHILmesh.element_quality`, `elem_quality` and `score_mesh` give 0 to an element that crosses itself, is clockwise, has no area or repeats a corner; `equiangle_skewness`, where 0 is best, gives 1. Pass counter-clockwise rows. Valid concave quads keep their value. `score_mesh` lists these elements under `inverted`.
- `elem2edge` and `adjacencies["Elem2Edge"]` hold -1, not 0, in the fourth slot of a triangle in a mixed mesh (#343). Skip negative values before you use them as an index.
- Every triangle in a four-column table is stored as `[a, b, c, a]`, also when you pass `[a, b, c, -1]`, `[a, b, c, c]` or another repeated vertex. Some of these were read as quads or lost a vertex. A row with -1 among its first three entries raises `ValueError`.
- `CHILmesh(connectivity, points)` and `change_points` no longer change your arrays. `mesh.connectivity_list` is a new array when a row had to be turned or padded, so read the rows from the mesh.

Editing:

- `MutableMesh.swap_edge` raises `RuntimeError` when the two triangles form a concave quad, and `ValueError` when one element is a quad. It used to make overlapping triangles or cut the quad.
- `MutableMesh.collapse_edge` raises `ValueError` when both endpoints are on the boundary or one element is a quad. If one endpoint is on the boundary, that one survives, so use the id it returns.
- `MutableMesh.insert_vertex` keeps every vertex and the area of the domain, so it makes other elements than before. A point on an existing vertex raises `ValueError`; a point for which no valid triangulation is found, for example in a concave quad, raises `RuntimeError`. Deleted rows hold -1, not 0.
- Edits, smoothing, the truss optimizer, `score_mesh` and `draw_sheet` raise `ValueError` for a mesh in longitude and latitude with elements that cross the date line or lie at a pole. So does `plot_edges` for bare edges that could cross the line; use `plot_mesh`.

Writing files:

- The fort.14, `.2dm`, `.gr3`, `.msh` and `.chil` writers leave deleted elements out and give one `UserWarning`. They used to write them with node id 0, and the file did not load again. Later elements get new ids in the file.
- The same writers raise `ValueError` for an element with more than four nodes; they used to cut it. For a NaN or infinite coordinate or depth, `write_fort14_raw` and all of these writers except `.msh` raise too; they used to write `nan`.
- `write_to_gr3` does not repeat the first node of a closed island, as the SCHISM manual asks. `read_from_gr3` closes each island of three or more nodes again.
- `write_owi` raises `ValueError` for a value wider than ten columns, such as pressure in Pa.

Installing:

- `scipy>=1.11` is required (was 1.10), and `chilmesh[cpp]` requires `chilmesh-cpp` 0.6.3.
- `backend_info()["selected"]` is `"cpp"` or `"python"`, never `"rust"`: mesh construction does not use the Rust extension.

### Changed
- **Licence: Apache License 2.0.** It replaces the PolyForm Noncommercial License 1.0.0 and the separate no-AI-training terms, so commercial use is allowed. `chilmesh-cpp` 0.6.3 has the same licence. The original MATLAB code and the sources of the vendored ADMESH truss loop stay MIT; `NOTICE` and `LICENSES/` name them. Releases up to 1.9.0 keep the terms they came with.
- `read_from_fort14` and `load`, also of a `.chil` file, warn when the file has barrier heights, coefficients or back nodes, or periodic pairs, which the mesh does not keep. `read_fort14_raw` reads them.
- The fort.14 and `.gr3` readers warn when a NETA or NVEL total differs from the node rows, when the total line after a count of 0 is missing, and when rows of numbers follow the boundary lists, such as ADCIRC's generic boundaries. No reader keeps those rows.
- Loading a mesh with elements that enclose a pole, or wide ones that touch it, gives one `UserWarning` with their ids. Their area, angles, quality and centroid in longitude and latitude are wrong, as before.
- `adjacencies["Vert2Edge"]`, `["Vert2Elem"]` and `["EdgeMap"]` keep their data in compact arrays (#380). The two vertex tables are still `dict` instances with `set` values, and in-place edits still last. Pass `dict(table)` to C code that reads a dict directly. A table pickled by 2.0.0 does not load in 1.9.0.
- The KD-trees for spatial queries are built on first use (#345), from the coordinates at that moment. Non-finite coordinates still raise when the mesh is made, unless `build_spatial_indices=False`.
- Reading fort.14 files, building adjacency and layers, `hausdorff_distance`, `score_mesh`, `paths_on_outer_vertices` and `MutableMesh.split_triangles` need less time or memory on large input. Results are the same.
- With `chilmesh-cpp` 0.6.3 the C++ backend builds the adjacency tables and layers of any element table, also when an edge has more than two elements. With an older one, Python does the work.
- `chilmesh-cpp` 0.6.3 (0.6.2 was not published) has the new functions `edge_tables` and `peel_tables`. `fast_init` and `full_init` raise `IndexError` or `ValueError` for a vertex id outside the mesh or a repeated id in an element; they used to write out of bounds. A closed surface has no layers, as in Python. Wheels and sdist carry `LICENSE` and `NOTICE` (#367).
- Package metadata names both authors, Dominik O. Mattioli and Ethan J. Kubatko, and the `Development Status` classifier is `4 - Beta` (was `5 - Production/Stable`) (#367). The citation title is "CHILmesh: a 2D mesh library for triangular, quadrilateral, and mixed-element grids" (#368).
- The docs, package metadata and this changelog no longer give timings, speed-up factors or memory figures (#368). `docs/BENCHMARK.md` says how to measure.

### Added
- `strict: bool = True` (keyword-only) on `read_from_fort14`, `read_from_2dm`, `read_fort14_raw` and `load` (#364). `load` ignores it for `.chil`, `.gr3` and `.nc`, which are always strict. `fort14_io` has two new `UserWarning` classes: `LenientParseWarning` names the first malformed value, `TruncatedBoundaryWarning` the line where the boundary lists end early.
- `CHILmesh.read_from_netcdf`, and `load` for `.nc`: read a UGRID 1.0 2D mesh of triangles and quads, or the mesh in an ADCIRC output file such as fort.63.nc, with depth and ADCIRC boundary segments. Read only; needs the `netcdf` extra. Parts that are not kept give a `UserWarning`; a file without one readable 2D mesh raises `ValueError`.
- `read_hotstart(path, mesh=None) -> HotStart` (module `chilmesh.hotstart_io`): read ADCIRC hot start files, binary fort.67/fort.68 and NetCDF fort.67.nc/fort.68.nc, the latter with the `netcdf` extra (#328). Read only. A file of the wrong size, an unknown format version, or node or element counts that differ from `mesh` raise `ValueError`; 3D files raise `NotImplementedError`. Checked against files of the ADCIRC test suite. Experimental, with no real file to check against: the binary wave radiation stress block, the means and variances in both forms, `ch1` (IMHS 10) and big-endian files.
- `report=True` on `write_fort14` and `CHILmesh.write_to_fort14` sets `mesh.last_fort14_write_report`, a list of fields that were missing, defaulted or dropped (#311).
- `fast=True` on `CHILmesh.plot` and `chilplotting.plot` draws the wireframe (`elem_color='none'`) as a few `PathPatch` artists (#342). There is no `LineCollection`, so no per-edge colour or picking, and pixels can differ slightly. With a filled plot it raises `ValueError`.

### Fixed

Reading and writing:

- fort.14 and `.gr3` boundary rows with a comment that touches the number (`75!c`) are read (#346). A `.gr3` land header without a flag reads as flag 0.
- A fort.14 file with bad counts in line 2, or one that ends inside the node or element table, raises `Fort14ParseError` with the line number. `read_from_fort14` used to raise a bare `IndexError` or `ValueError`.
- `read_from_fort14` and `read_from_2dm` keep element ids that are 1..N in another order in `source_element_ids`. The rows keep the file order, as before.
- `read_from_2dm` ignores tokens after the negative id that ends an `NS` nodestring (#373). `read_from_2dm` and `write_to_2dm` keep an `NS` string with one node.
- `write_to_msh` in the default version 4.1 writes files that Gmsh opens with their elements.
- `write_fort14_raw` writes `back_nodes`, `heights` and `coeffs` of a `FlowBoundary` built in code; it used to write only the nodes. Fields that do not fit the nodes raise `ValueError`.
- `write_fort22_besttrack` writes a `StormRecord` built in code; it used to write a blank line. A record without all untyped columns raises `ValueError`.
- `CHILmesh.from_admesh_domain` reads current Valence records, which have `path` and `format`. `filename` and `type` still work.

Spatial queries:

- `find_element` finds a point in a large element next to many small ones (#365), in elements with small coordinates such as metre-scale elements in degrees (#365), and in non-convex quads, where it could also report a point outside as inside (#374). A sliver triangle contains no point, at any size.
- Spatial queries and `centroids` use the current mesh after an edit, a smoothing or `change_points` (#366). With `build_spatial_indices=False` the first query builds the trees; it used to raise `AttributeError` (#366).
- `nearest_elements` and `find_elements_in_radius` no longer return deleted elements.

Date line:

- Elements that cross the date line in a mesh in longitude and latitude get right areas, angles, quality and centroids, spatial queries work across the line, and plots no longer draw them across the whole map. `chilmesh.element_quality`, `quad_from_tri_pair`, `quads_from_tri_pairs`, `submesh` and `paths_on_outer_vertices` are right there too. An element counts as crossing when its corners look like degrees, span more than 315 in x, and would overlap its neighbours in the plane. A mesh with only such wide elements is read as a plane mesh, with a `UserWarning`.
- With the C++ backend, an edge that two elements share in the same direction is listed once, as in Python. It was listed twice, which gave false boundary edges and wrong layers along the date line.

Edits, smoothing and helpers:

- `MutableMesh.swap_edge` and `smooth_topology` on a mixed mesh no longer turn a swapped triangle into a quad (#378). `smooth_topology` scans all edges in each pass; it used to stop a pass after one swap.
- `split_triangle`, `split_triangles`, `swap_edge`, `collapse_edge`, `move_boundary_node` and `remove_vertex` judge zero area and length relative to the element size, so valid edits on meshes with small coordinates are no longer refused (#365). At unit scale the limit is slightly looser than before.
- New vertices from `insert_vertex` and the split methods get an interpolated depth, not the depth of vertex 0.
- `smooth_mesh('sdf')` and `optimize_with_admesh_truss` interpolate the depths and keep the boundary segments; they set every depth to 0 and dropped the segments. `smooth_mesh('sdf')` passes extra keywords to the optimizer.
- `direct_smoother`, `color_elements` and `check_coloring` work on a mesh with deleted elements; they used to raise.
- `MeshAdapterForADMESH.get_element_angles_summary` ignores the padding of triangles in a mixed mesh and counts elements, not angles, as documented.
- On a mixed mesh, `CHILmesh.plot(elem_ids=...)` no longer draws edge 0 when it is not an edge of the chosen elements, `merge_elements` no longer accepts two triangles that share no edge, and `MeshAdapterForMADMESHR.get_element_neighbors` returns the neighbours across every edge (#343).
- `copy.copy` of an `EdgeMap` is independent of the original.

### Removed
- `LICENSE-AI.md` and `docs/AI-USAGE.md`, with the no-AI-training terms.
- The `UserWarning` about a slow pure-Python layer peel.
- `conda/`, a 0.4.0 recipe that was never submitted to conda-forge (#367), `docs/benchmarks/gpu_render.md` and `docs/gallery/benchmark.json`.

## [1.9.0] - 2026-12-12

### Performance
- `CHILmesh._peel` (#337): boolean lookup tables replace the four `np.isin` calls; layers are identical (dtype included). The Python peel takes less time. `backend_info()` now reports the chilmesh-cpp version from package metadata instead of a hardcoded "0.6.0".
- `read_from_fort14` (#340): element rows of a pure-tri or pure-quad file with ids 1..N are parsed in one bulk pass (checked per line: same token count, size column matches, ids and node refs in range); any other file takes the old per-line loop, so results and error text are unchanged. Spatial trees are built once instead of twice. A full read takes less time.
- `CHILmesh.element_quality` is vectorised (#335): all three metrics take much less time on large meshes. Results match the previous loop to rtol 1e-12 (exact on the 0.0 branches); quads are still scored as the triangle (v0, v1, v2) (#344).
- `write_fort14` / `write_to_fort14` format each 20,000-row chunk with one bulk `%` call instead of one `f.write` per row; output is byte-identical (float-dtype connectivity keeps the per-row path). Writing takes less time ([#338](https://github.com/domattioli/CHILmesh/issues/338)).
- `CHILmesh.plot()` with `elem_color='none'` draws each shared edge once instead of once per adjacent element (#339). Same edge set, one `LineCollection`; plotting takes less time. Pixels are not identical: shared edges were double-drawn and now render lighter, and segments come in ascending edge id. `plot_edge` and its relatives are unchanged.
- `_build_adjacencies`: 1-D integer edge key for `np.unique`, bulk dict and set construction; `_validate_adjacencies` indexes a list (#336). Output bit-identical.

### Fixed
- `CHILmesh.element_quality`: batched 2-vector dots now go through `np.matmul` (same BLAS `ddot` as the legacy per-element `np.dot`/`np.linalg.norm`), so results are bit-identical to the frozen legacy reference on x86 (#335, #353).

## [1.8.0] - 2026-12-10

### Added
- `chilmesh.fort15_io.edit_fort15(path, out, **fields)` (#289, [#331](https://github.com/domattioli/CHILmesh/pull/331)): replaces the value token of named leading scalars (`dtdp`, `g`, `nramp`, ... as found by the `deep=True` parse); every other byte is unchanged. Fields that change the line count raise `NotImplementedError`.
- Opt-in fort.14 field report (#311, [#330](https://github.com/domattioli/CHILmesh/pull/330)): `read_fort14_raw(..., report=True)` fills `Fort14Raw.report` and `CHILmesh.read_from_fort14(..., report=True)` sets `mesh.last_fort14_report`, listing missing, defaulted and dropped fields per block, `IBTYPEE` first. Default output is unchanged.
- Public names `score_mesh`, `ScoreSheet`, `draw_sheet` (score sheet), `check_quad_against_front`, `check_front_invariants` (front checker), `ProposalSource`, `AuditReport` and `audit` (audit), added in commits 8aa78c0 and b7d9de7. The top-level names golden list in `tests/_golden/top_level_names.json` now includes them, and `test_top_level_names_unchanged` compares against it exactly.
- SCHISM `hgrid.gr3` writer and reader (#326): `CHILmesh.write_to_gr3(filename, title=None, boundaries=True)` returns a loss report (also stored as `last_gr3_report`) covering renumbered ids, the IBTYPE to gr3 land and island mapping, and dropped weir, barrier and pipe columns. `CHILmesh.read_from_gr3`, `save` and `load` accept `.gr3`. Depth is written unchanged (positive below datum, as in fort.14). The boundary block was checked only by CHILmesh's own reader round trip, not by SCHISM. See `docs/GR3_FORMAT.md`.
- Experimental `.chil` container (`format_version = 0`, #201): a zip archive with a first-entry `manifest.json` and a `fort.14`, with a SHA-256 and size for every member. `CHILmesh.save` and `CHILmesh.load` take a `.chil` path (new keyword-only `crs` and `limits`), `chilmesh.summary` and the `summary` command read it (`--deep` recomputes from the payload), and `chilmesh validate FILE` checks an archive. The module `chilmesh.chil_io` holds `pack`, `rewrite_chil`, `validate_chil`, `read_member`, `summary_chil`, `save_chil`, `load_chil`, `ChilFormatError`, `ChilLimits`, `ChilReport`, `PartInfo` and `MemberSpec`; none is exported from `chilmesh`. The format is described in `docs/CHIL_FORMAT.md`. CHILmesh 1.8.x reads `format_version = 0` archives written by 1.8.x; later minor releases may require migration.

### Fixed
- `CHILmesh.read_from_fort14` keeps boundary segments when a NOPE or NBOU segment header carries free text after the node count (`75 ! Number of nodes`, `292 = Number ...`). Text after the count is treated as a comment; when no integer IBTYPEE/IBTYPE precedes it, the field reads as `None`. `read_from_fort14` and `read_fort14_raw` now share one parser for that field and agree, including on float forms (`75 0.0`). A numeric-looking token that does not parse (`0!c`) warns and reads as `None`. Before, `int('!')` raised and every boundary segment was dropped ([#334](https://github.com/domattioli/CHILmesh/issues/334), [#341](https://github.com/domattioli/CHILmesh/pull/341)).
- `write_to_fort14` and `write_fort14` no longer claim a lossless round trip. They warn (`UserWarning`) when a flow segment has a barrier ibtype (3, 13, 23, 4, 24, 64, 5, 25), because the back nodes, heights and coefficients are not written, and when a `nodestring` segment is dropped; each write emits one summary warning (counts, segment indices and ibtypes) that points at the caller's line and names `fort14_io.read_fort14_raw` / `write_fort14_raw`; a `.chil` save names itself in the message. The new keyword `strict=True` (on `write_fort14`, `write_to_fort14`, `save` and `chil_io.save_chil`) raises `ValueError` instead, before any file is opened or created. The "lossless" wording in the `write_fort14` docstring, the class docstring and `docs/API.md` is corrected. Reported by the Valence spec 361 build. ([#333](https://github.com/domattioli/CHILmesh/pull/333))
- `CHILmesh.read_from_fort14` and `read_from_2dm` accept node ids that do not run 1..N (for example nodes 10..60, elements 5, 7, 9). Elements and boundary or nodestring lists are remapped through the node ids, `read_from_2dm` no longer pads to max id + 1, and a duplicate node id or a reference to an unknown id raises a clear `ValueError`. Ids that are a permutation of 1..N place each node at index id-1 and set no attribute, as before. Sparse ids are read in sorted-id order and the sorted file ids are kept in `source_node_ids` / `source_element_ids`, as `read_from_gr3` does; contiguous files are unchanged. `write_to_fort14` and `write_to_2dm` still renumber to 1..N (only `write_to_gr3` reports the map); use `fort14_io.read_fort14_raw` / `write_fort14_raw` to keep ids. Reported by the Valence spec 361 build ([#332](https://github.com/domattioli/CHILmesh/pull/332)).
- `CHILmesh.interior_angles` uses `atan2` instead of `arccos`, so corners near 180 degrees keep full precision (an element with a corner 3e-9 degrees from straight was off by 7e-3 degrees). The new keyword `reflex=True` reports reflex corners of non-convex quads above 180 degrees, in [0, 360), per element orientation. The default output stays in [0, 180] ([#322](https://github.com/domattioli/CHILmesh/issues/322)).

### Changed
- `read_from_fort14` and `read_from_2dm` now raise `ValueError` (one internal subclass for both formats) for a boundary or nodestring node id that is not in the file (before, the fort.14 reader stored it as a wrong index) and for a duplicate 2dm `ND` id (before, the last row won).
- Corner angles of zero-length edges now read 0 degrees where they used to read 90 (the old epsilon guard is gone). Quality metrics follow: `min_angle` of a quad with a repeated vertex drops from 45 to 0 degrees, and `max_angle` of a collapsed quad drops from 90 to 0 degrees.
- `chilmesh-cpp` 0.6.1: ships the 1.7.0 licence text and the Python 3.11 floor. macOS arm64 wheels now build on `macos-15`, since the `macos-14` runner no longer starts.

## [1.7.0] - 2026-11-14

### Fixed
- fort.14 open-boundary `IBTYPEE` is kept on read and written back, so a read, write, re-read round trip compares equal. A missing `IBTYPEE` stays missing ([#309](https://github.com/domattioli/CHILmesh/issues/309)).
- `angle_based_smoother` rejects any quad move that folds a corner: every quad corner needs a positive scaled Jacobian (`SJ_MIN = 1e-6`), not just the two diagonal triangles. Quad smoothing output may differ from 1.6.x; triangle smoothing is unchanged ([#306](https://github.com/domattioli/CHILmesh/issues/306)).
- `partition_mesh` and `partition_report` build mesh adjacencies on demand, so a mesh loaded with `compute_layers=False` no longer raises `KeyError: 'Edge2Elem'` ([#293](https://github.com/domattioli/CHILmesh/issues/293)).
- Docstring examples for `partition_mesh`, `partition_report`, `color_elements`, `check_coloring`, `read_adcirc_output_nc`, the fort.19/20/24, fort.22 and OWI readers and writers, and `write_to_2dm` now run on bundled meshes or temporary files instead of `+SKIP`, and CI runs them with `pytest --doctest-modules` ([#290](https://github.com/domattioli/CHILmesh/issues/290)).

### Changed
- Licence text replaced by the official PolyForm text, with separate no-AI terms ([#308](https://github.com/domattioli/CHILmesh/pull/308)).
- Benchmark documentation corrects the degree-of-freedom figures and the speedup range ([#304](https://github.com/domattioli/CHILmesh/pull/304)).
- CI tests Python 3.11 and 3.13 on Linux and 3.13 on macOS and Windows, on both pushes and PRs to `main`.

### Removed
- Python 3.10 support. `requires-python` is now `>=3.11` for `chilmesh` and the C++ backend; C++ wheels are no longer built for CPython 3.10. Python 3.10 reaches end of life in October 2026; 1.6.x remains installable on 3.10.

## [1.6.0] - 2026-10-12

ADCIRC file I/O, element coloring and mesh partitioning ([#289](https://github.com/domattioli/CHILmesh/issues/289)). This release also carries every 1.5.5 change below.

### Added
- `CHILmesh.write_to_2dm(filename, *, nodestrings=True)`: public SMS `.2dm` writer that emits `NS` nodestring cards for `boundary_segments` (node order kept, last node negative). `_write_2dm` remains as an alias.
- `chilmesh.partition_mesh(mesh, k, method="spectral")`: element partitioner using recursive spectral bisection of the element dual graph (scipy only); `method="metis"` uses the optional `partition` extra (pymetis).
- `read_from_2dm` parses `NS` cards (multi-line, negative terminator) into `boundary_segments`; unknown SMS cards are ignored.
- `chilmesh.color_elements` / `check_coloring`: deterministic greedy element coloring over node-sharing adjacency.
- `chilmesh.partition_report`: sizes, imbalance, cut edges and connected pieces per part for a partition labeling.
- `scripts/check_adcirc_testsuite.py`: a local check that parses real ADCIRC files, pinned by SHA-256 and fetched at run time. Optional `netcdf` extra (netCDF4).
- `chilmesh.read_adcirc_output` / `OutputSeries`: ASCII fort.61/62/63/64, maxele.63, maxvel.63 (full and sparse forms, single-step seek, -99999 to NaN, node-count check, truncation warning with dropped count).
- `chilmesh.read_adcirc_output_nc`: the same for fort.61/62/63/64.nc, maxele.63.nc, maxvel.63.nc (optional `netcdf` extra; `import chilmesh` does not need netCDF4).
- `chilmesh.chilplotting.plot_field(mesh, values)`: node-aligned field on the mesh with color bar and blank NaN elements.
- `chilmesh.read_fort19` / `write_fort19`, `read_fort20` / `write_fort20`, `read_fort24` / `write_fort24`: ADCIRC boundary forcing and tidal potential files, with `BoundaryForcingSeries` and `TidalConstituent`. fort.20 nodes follow the IBTYPE set 2, 12, 22.
- `chilmesh.read_fort22_besttrack` / `write_fort22_besttrack`: NOAA best-track (ATCF) files, with `StormTrack` and `StormRecord`.
- `chilmesh.read_owi` / `write_owi`: OWI wind and pressure files, with `OWISnapshot`.
- Optional `partition` extra (pymetis) for `partition_mesh(method="metis")`; `ElementColoring` and `PartitionReport` result types.
- Every new public function docstring names the test that exercises it.

## [1.5.5] - 2026-10-11

### Added
- `chilmesh.registry`: a standard-library client for a token-gated mesh registry API. It provides `list_meshes`, `fetch_hash`, `fetch_mesh_bytes`, `fetch_mesh`, `download_mesh`, and five `Registry*Error` classes. Every download is verified against its SHA-256 hash. Configure with `VALENCE_TOKEN` and `VALENCE_API_URL`.

### Changed
- `chilmesh.registry` now defaults to the public Valence API (https://valence-api.iqh766c2.workers.dev). `VALENCE_API_URL` is an optional override; only `VALENCE_TOKEN` is required.
- `chilmesh.registry` sends an explicit `User-Agent: chilmesh-registry/1` header. Cloudflare blocks the default `Python-urllib` agent with error 1010.
- Bundled mesh data bytes changed: `Block_O.14`, `structuredMesh1.14`, `annulus_200pts.fort.14` and `donut_domain.fort.14` now carry header-only boundary fixes and a neutral title line (the file's own name, with no origin text), so their SHA-256 values match the bytes the Valence registry serves. Node and element data are unchanged.

### Fixed
- `read_from_fort14` now raises `ValueError` when encountering a node id of 0 or above the node count instead of silently wrapping to the last vertex ([#282](https://github.com/domattioli/CHILmesh/issues/282)).

## [1.5.0] - 2026-10-02

**Minor release.** No breaking changes. Existing calls behave as before.

### Added
- **Prebuilt C++ wheels: `pip install "chilmesh[cpp]"`** ([#256](https://github.com/domattioli/CHILmesh/issues/256)). The new `cpp` extra installs `chilmesh-cpp` 0.6.0, a binary wheel for Linux x86_64, macOS x86_64 and arm64, and Windows x86_64 on CPython 3.10 to 3.14. No compiler is needed. `chilmesh` 1.5.x pairs with `chilmesh-cpp>=0.6,<0.7`. A post-publish CI job installs the wheel from PyPI on all three operating systems and runs the backend-equivalence suite against it.
- **Experimental GPU renderer: `pip install "chilmesh[gpu]"`** ([#167](https://github.com/domattioli/CHILmesh/issues/167), Phase A). `chilplotting.render_image(..., backend="gpu")` and `GPUMeshView` draw a mesh and a per-element scalar through pygfx and wgpu. `chilplotting.plot_backend_info()` reports the choice, and `CHILMESH_PLOT_BACKEND=mpl|gpu` overrides it. matplotlib stays the default, and `import chilmesh` never imports the GPU stack. `scripts/benchmark_gpu_render.py` times it against matplotlib.
- **Optional size function for the FEM and angle-based smoothers** ([#197](https://github.com/domattioli/CHILmesh/issues/197)). `smooth_mesh(method="fem" | "angle-based", size_fn=...)`, `direct_smoother(size_fn=...)` and `angle_based_smoother(size_fn=...)` accept a target element size, `size_fn(points (K, 2)) -> h (K,)`, the same convention as the truss smoother. With `size_fn=None` both smoothers return the same nodes as 1.4.1. In the benchmark ([`docs/benchmarks/size_smoothing.md`](docs/benchmarks/size_smoothing.md)) the size term lowers the mean size error on every mesh that moves, for example donut FEM 0.145 → 0.130 and Test_Case_2 angle-based 0.059 → 0.048, with no inverted elements. The quality cost is mixed: Test_Case_2 FEM minimum aspect ratio falls from 0.614 to 0.453, and Lake_Erie FEM minimum angle rises from 19.8° to 23.9°. FEM with a size function takes longer than without one.
- **`boundaries_present` flag on `Fort14Raw` and on `Mesh`** ([#259](https://github.com/domattioli/CHILmesh/issues/259)). It is `True` only when the `fort.14` boundary section is in the file. An empty boundary section and a missing one are now different states.

### Fixed
- **Quad `min_angle` and `max_angle` now use the four interior angles of the quad** ([#260](https://github.com/domattioli/CHILmesh/issues/260)). Before, both metrics came from a split into two triangles. A 128.66° corner read as 90°, and a unit square reported a 45° minimum.
- **`fort.14` files are byte-stable on every platform.** The writers emit UTF-8 with LF line endings, and the readers decode UTF-8 explicitly. Before, Windows wrote CRLF and cp1252.


### Changed
- **Lower cyclomatic complexity in nine I/O and mutation functions** ([#264](https://github.com/domattioli/CHILmesh/issues/264)). The fort.14, fort.13, gmsh and summary readers, `write_fort14`, `collapse_edge` and `repeel_local` now delegate to private helpers. Each function is rated C or better by radon (was D or E). Output, error types and error messages are unchanged on 2,431 recorded cases, including about 1,300 malformed inputs.
- **Gmsh reader validation uses one helper** ([#266](https://github.com/domattioli/CHILmesh/issues/266)). Error types and messages are unchanged.
- **Benchmark and scene scripts no longer write to hard-coded `/tmp` paths** ([#263](https://github.com/domattioli/CHILmesh/issues/263)). Set `CHILMESH_OUT_DIR` and `VALENCE_DATA_DIR` instead.
- **Static analysis in CI** ([#262](https://github.com/domattioli/CHILmesh/issues/262), [#265](https://github.com/domattioli/CHILmesh/issues/265), [#267](https://github.com/domattioli/CHILmesh/issues/267)). A ruff configuration, and a code-smell lane that gates on ruff `F` and bandit MEDIUM findings.

### Docs
- **Concave-quad skewness rule documented** ([#275](https://github.com/domattioli/CHILmesh/issues/275)). A concave or degenerate quad reports `equiangle_skewness` 1.0 and `skew` 0.0, the worst values, by design. For nodes (0, 0), (2, 0), (0.8, 0.5), (0, 2) a plain max/min-angle formula would give 0.749. A test locks the rule.
- **Concept DOI.** The README and `CITATION.cff` cite 10.5281/zenodo.20263853. It always resolves to the latest version. `CITATION.cff` now declares `cff-version: 1.2.0`.
- **README Status & Roadmap refreshed** for 1.5.0 ([#261](https://github.com/domattioli/CHILmesh/issues/261)).
- **Releases that shipped without a changelog entry.** The lazy `import chilmesh` ([#255](https://github.com/domattioli/CHILmesh/issues/255)), the `summary()` readers for `.msh`, `fort.13`, `fort.15`, `.npy`, `.npz` and generic `fort.NNN` files ([#201](https://github.com/domattioli/CHILmesh/issues/201)), and `read_fort15(deep=True)` ([#249](https://github.com/domattioli/CHILmesh/issues/249)) shipped in 1.4.1.

## [1.4.1] - 2026-07-14

### Fixed
- **Rust backend `get_vertex_edges` was O(_n_) per call**: it rebuilt the full canonical edge list on every call (slower than C++/Python, growing with mesh size). `build_adjacencies` now caches the vertex→edge index once (built from the same `to_edge2vert` source, so output is bit-identical); queries are O(1). All 76 `test_backend_equivalence.py` cases still pass.

### Changed
- **Rust backend (`chilmesh_core`) is now FROZEN**: kept and output-equivalent to Python (layer-peel parity reached; `n_layers`, layer members, edge ordering; #163 closed), but **not developed further** and not the recommended accelerator. A measured cross-backend evaluation found it slower than C++ on full init with no performance niche over it; C++ remains the acceleration path. Supersedes the earlier "Rust skeletonization is incomplete" limitation. Status banner: `src/chilmesh_core/STATUS.md`.

### Docs
- **`docs/RUST_EVALUATION.md`**: first like-for-like measured comparison of the Python / C++ / Rust backends, the "could Rust replace Python as the default?" analysis, and the freeze recommendation.
- **`docs/dev/PREBUILT_WHEELS_PLAN.md`**: phased plan to publish prebuilt C++ binary wheels to PyPI (`pip install chilmesh[cpp]`) so the C++ speedup needs no user toolchain (#229). README "Backends" now documents the selection order (C++ → Rust → Python) and opt-in reality (both compiled backends are source builds; neither is lighter).

## [1.4.0] - 2026-07-11

**Minor release.** The #187 lexicon ratification renames public API symbols with no compatibility aliases. These renames occur during the pre-adoption window with **no known downstream consumers**, so the release is versioned as a minor bump (1.3.0 → 1.4.0) rather than a major one; anyone pinning the old names should pin `chilmesh<1.4` and migrate at their convenience. Also consolidates the Valence→CHILmesh upstreaming (geometry + CFL gate) and fort.14 robustness fixes, and ships the reworked README hero animation.

### Changed: #187 layer-lexicon ratification (API renames, no compat aliases)

Operator-ratified naming (math frame: a stored ring is a discrete *level set*; the construction is *onion peeling*; the front-collision locus is the *medial axis*; distinct constructs, distinct names):

| Removed / renamed | Replacement |
|---|---|
| `MutableMesh.reskeletonize_local()` | `MutableMesh.repeel_local()` |
| `MutableMesh.skeletonize_diff()` | `MutableMesh.layers_diff()` |
| `CHILmesh._skeletonize` (alias) | removed; use `_peel()` / `peel_layers()` |
| `CHILmesh._layerize()` (private) | `CHILmesh._peel()` |

- **New public `CHILmesh.peel_layers()`**: canonical public entry for the onion-peel layer decomposition; returns `self.layers`.
- `skeletonize` is now **reserved** for the future medial-axis operation (#223). It survives only as the compiled cpp/rust backend extension-API method name (cross-language rename deferred to a backend release cycle).
- The terms are explained in `docs/CONCEPTS.md`.

### Fixed: `smooth_mesh` signature (#251)

- `smooth_mesh(method, acknowledge_change, *kwargs, sdf=None, size_fn=None)` → `smooth_mesh(method, acknowledge_change=False, *, sdf=None, size_fn=None, **kwargs)`. The single-star `*kwargs` collected extra **positional** args and forwarded them positionally, so keyword smoother options (`n_iter`, `omega`, `freeze_quad_nodes`) raised `TypeError`. Keyword options now pass through to `direct_smoother` / `angle_based_smoother`; the undocumented positional-splat call shape is removed.

### Added

- **`chilmesh.geometry` module** (Valence→CHILmesh consolidation, #240 + #241): `haversine_m` (vectorized great-circle metres), `edge_lengths(p1, p2, crs="cartesian"|"spherical")` (CRS-aware, resolvable from fort.15 ICS), `convex_hull` (Andrew's monotone chain), `is_antimeridian_wrapping` / `split_antimeridian_bbox`, `bbox_iou` (antimeridian-aware), `hausdorff_distance` (discrete symmetric, cartesian or spherical). Pure numpy, package-level exports.
- **CFL / Courant quality gate** (#238): `quality.courant_number(points, edges, depths, dt, crs)`; per-edge shallow-water Courant `C = sqrt(g·h)·dt/dx`; and `quality.cfl_gate(...)` (pass/fail vs `courant_max`, max/median/p95 stats, worst-offender list). Raw-array, numpy-only, mirrors `element_quality`.
- **`read_fort14_raw(parse_boundaries=False)`**: table-only read mode; returns after the node/element table for identity consumers that keep their own boundary parser.

### Fixed

- **fort.14 boundary parsing robustness** (#253): default-mode `read_fort14_raw` no longer raises on prose-annotated NOPE/NBOU headers (`24 = Number of nodes …`); `_lead_int()` extracts the leading integer and ignores trailing prose; and over-declared boundary counts no longer hit `IndexError` (EOF guards). Rescues 10/41 Valence registry corpus meshes.
- **Float-formatted fort.14 tokens**: node/element/header ids and element vertex indices written as floats (`1.000000`) now parse via `int(float(v))`.

### Documentation

- **README hero animation reworked** (#179, spec 002): the ADMESH-truss stage now plays back **actual per-iteration solver snapshots** (via an additive, default-off `distmesh2d_warmstart(snapshot_retriangulate=...)` capture hook) instead of interpolated positions, with equal-motion pacing so the relaxation reads at a uniform speed. The peel stage reveals `peel_layers()` layers one at a time from the boundary inward, recoloring each layer while the quality histogram converts to a matching stacked composition; the histogram carries color-keyed Median (green) and Mean (red) reference lines. Regenerated at 2.2 MB (256-colour re-encode).

## [1.3.0] - 2026-07-04

_Unblocked Valence #214 + #216 + #217 (CHILmesh-adoption umbrella Valence#212). Tagged v1.3.0; published to PyPI. (This section was staged under [Unreleased] at release time and retitled retroactively.)_

### Added

- **`fort14_io`: byte-faithful ADCIRC fort.14 reader/writer** (`read_fort14_raw` / `write_fort14_raw` → `Fort14Raw`). Preserves the node/element **id columns**, original file **winding** (no CCW reorientation), true per-element **arity** (mixed tri/quad, no padding), and the full NOPE/NBOU **boundary block including barrier/weir columns** (`back_nodes`/`heights`/`coeffs`); the gaps in `CHILmesh.read_from_fort14` that break byte-parity for identity/registry consumers. Additive; the existing lossy `read_from_fort14` and the CCW-normalizing constructor are untouched. (Valence #214)

- **`equiangle_skewness` element-quality metric**: `quality.element_quality(..., metric="equiangle_skewness")` (aliases `"equiangle skewness"`, `"eas"`). Returns the raw ANSYS/Fluent equiangle skewness Qeas ∈ [0, 1] (0 = ideal equilateral/rectangular, 1 = degenerate); the exact complement of the existing `skew` metric (which is 1 = ideal). Lets downstream quality gates use the standard skewness convention without an inverting shim. Purely additive; the existing `skew`/`skewness`/`angular_skewness` metrics are unchanged. (Valence #217)

### Changed

- **`write_fort14` now always emits the trailing NOPE/NBOU boundary block.** A canonical ADCIRC fort.14 carries the boundary block even when the mesh has zero open/flow segments (written as `0`/`0`/`0`/`0`). Previously the block was omitted entirely when `boundary_segments` was empty. The module-level `write_fort14` now **returns `True`** on success (was `-> None`); `CHILmesh.write_to_fort14` continues to return `True`. Round-trips are unaffected; a `0/0/0/0` trailer reads back as an empty `boundary_segments` list. (Valence #216)

### Documentation

- **`signed_area` numeric contract documented.** The method is a float64 shoelace computation: signed (positive = CCW winding), includes the ½ factor (true geometric area), and for a *near*-degenerate (nearly collinear) element returns a tiny non-zero float from floating-point rounding; **not** exactly `0.0`. Callers using an exact `== 0.0` zero-area test must account for this (prefer a tolerance). Documents the boundary that Valence's HARD connectivity gate depends on. (Valence #217)

### Documentation: SemVer record correction

- **`write_fort14` signature change (retroactive note).** The public
  `write_fort14` was changed from `write_fort14(path, points, elements, name)`
  (free function over raw arrays) to `write_fort14(mesh, filename)` (CHILmesh
  object form; also writes ADCIRC NOPE/NBOU boundary sections) in
  [#184](https://github.com/domattioli/CHILmesh/issues/184) (2026-06-08). This was a
  **breaking public-API change that shipped in a patch/minor release rather than a
  major bump**: a SemVer violation, recorded here for the record. Callers passing
  raw arrays must construct a `CHILmesh(connectivity=..., points=..., grid_name=...)`
  first, then call `write_fort14(mesh, filename)`. The new `api-semver-gate` CI job
  (this branch) prevents a recurrence going forward.

## [1.2.2] - 2026-06-15

### Changed
- Renamed registry references `the former registry package` → `Valence` / `its former name` (registry was renamed). Public API names (`from_admesh_domain`, `admesh_metadata`) unchanged.
- Removed internal design proposals from the published source tree.

## [1.2.0] - 2026-05-24

### Added

- **`MutableMesh.remove_vertex(vert_id)`**: remove an interior vertex and fan
  re-triangulate the resulting cavity. Rejects boundary vertices; deleted
  elements use the negative-vertex sentinel and the removed vertex is left
  orphaned (IDs stay stable). ([#158](https://github.com/domattioli/CHILmesh/issues/158))
- **`MutableMesh.collapse_edge(edge_id) -> survivor`**: collapse an interior
  edge into its first endpoint, deleting the two incident triangles. Rejects
  boundary edges and any collapse that would invert an incident element (no
  mutation on rejection). ([#159](https://github.com/domattioli/CHILmesh/issues/159))
- **`MutableMesh.move_boundary_node(vert_id, new_xy)`**: move a boundary vertex
  to new coordinates while preserving topology. Rejects non-boundary vertices;
  aborts (no mutation) if any incident element would become non-positive-area.
  ([#160](https://github.com/domattioli/CHILmesh/issues/160))
- **`MutableMesh.split_triangles(elem_ids)`**: atomic bulk triangle split;
  rebuilds adjacencies once at the end. Full rollback on any per-element
  precondition failure.
  ([#161](https://github.com/domattioli/CHILmesh/issues/161))
- **`MutableMesh.smooth_topology(metric_threshold, max_passes) -> int`**:
  iteratively swap interior edges that raise the minimum angle of adjacent
  triangles; monotone, terminates at fixpoint.
  ([#161](https://github.com/domattioli/CHILmesh/issues/161))
- **`MutableMesh.reskeletonize_local(elem_ids, radius=2)`**: partial
  re-skeletonization starting from the first affected layer minus `radius`.
  Falls back to full `_skeletonize()` when affected elements are in the
  outermost layers. Local update is O(start_layer × n_edges + tail_layers ×
  n_edges) vs O(n_layers × n_edges) for a full rebuild.
  ([#93](https://github.com/domattioli/CHILmesh/issues/93))
- **`MutableMesh.skeletonize_diff(prev_layers) -> dict`**: run full
  re-skeletonization and return per-element layer changes (old/new kind+index).
  ([#93](https://github.com/domattioli/CHILmesh/issues/93))
- **`MutableMesh._snapshot_layers()`**: capture layer arrays for diff.
  ([#93](https://github.com/domattioli/CHILmesh/issues/93))
- **Incremental adjacency patch for `swap_edge`**: `_patch_swap_adjacency`
  updates the 5 adjacency structures in O(1) instead of O(n\_elems) per swap.
  KD-trees rebuilt once at the end of `smooth_topology` instead of per swap.
  `smooth_topology` no longer slows down with the size of the mesh for each swap.
  ([#162](https://github.com/domattioli/CHILmesh/issues/162))

## [1.1.0] - 2026-05-23

### Added

- **`MutableMesh.merge_elements`** now fuses two adjacent triangles into a real
  CCW quad (was a stub that only deleted one element). Element IDs stay stable;
  the deleted row uses the negative-vertex sentinel. ([#132](https://github.com/domattioli/CHILmesh/issues/132))
- **`direct_smoother(freeze_quad_nodes=True)`** pins quad-corner nodes so quads
  keep their exact shape in mixed meshes. ([#105](https://github.com/domattioli/CHILmesh/issues/105))
- **Public mesh-query helpers**: `ccw_edges_around_vert`, `rebuild_adjacencies`,
  `invalidate_adjacencies`, `submesh`. ([#133](https://github.com/domattioli/CHILmesh/issues/133), [#143](https://github.com/domattioli/CHILmesh/issues/143), [#138](https://github.com/domattioli/CHILmesh/issues/138))
- **`scripts/benchmark.py`**: reproducible cross-language (Python / C++ / MATLAB
  via Octave) timing + `n_layers` parity harness behind the Performance and
  Validation tables.

### Changed

- **Quad FEM stiffness** is now the Q4 bilinear Laplacian (translation-invariant,
  square-preserving) instead of a triangle-rotation decomposition that biased
  quads toward 60°. ([#105](https://github.com/domattioli/CHILmesh/issues/105))
- **README**: added a Validation section (Python↔MATLAB↔C++ `n_layers` parity,
  11 meshes) and an Implementations section; Performance table gains a measured
  `v0.1.0 MATLAB` (Octave) column and refreshed Python figures.

### Fixed

- **C++ wheel was empty**: `chilmesh_cpp` shipped no compiled module because
  CMake had no `install()` rule, so `import chilmesh_cpp` resolved to an empty
  namespace stub and `CPP_AVAILABLE` was a false positive. The extension now
  packages correctly and `CPP_AVAILABLE` asserts the real API. ([#163](https://github.com/domattioli/CHILmesh/issues/163))
- Captured the seven missing MATLAB reference layer counts for skeletonization
  parity. ([#128](https://github.com/domattioli/CHILmesh/issues/128))

### Known issues

- Rust backend (`chilmesh_core`) skeletonization is incomplete (returns 2 layers
  regardless of mesh); excluded from validation until fixed. ([#163](https://github.com/domattioli/CHILmesh/issues/163))
- Python `_build_adjacencies` is the remaining perf bottleneck; vectorization
  tracked separately.

## [1.0.0] - 2026-05-22

First stable release. ADMESH, an earlier internal prototype and Valence use it.

### Backends

- **C++ half-edge backend bit-equivalent to Python.** A pybind11-based extension
  (`chilmesh_cpp`) ships alongside the Python implementation and is faster on
  full init and on skeletonization. Both backends produce identical layer membership across all 4 built-in
  fixtures and WNAT_Hagen: verified by `tests/test_backend_equivalence.py`
  (36 parametrized cases across OE / IE / OV / IV / bEdgeIDs / signed_area /
  Vert2Edge).
- **Rust quad-edge backend (`chilmesh_core`)** also ships. Available through direct import; per-call Vert2Edge FFI
  overhead under investigation (#145).

### v1.0.0 Added

- **`from chilmesh import Mesh`**: preferred class name (alias of `CHILmesh`).
- **`chilmesh.backend_info()`**: returns `{available, selected, versions}` dict
  describing the active backend trio. Honors `CHILMESH_BACKEND` env override.
- **the legacy research adapter**, **`MeshAdapterForADMESH`**,
  **`MeshAdapterForADMESHDomains`** re-exported at the package root.
- **`tests/test_backend_equivalence.py`**: cross-backend correctness gate
  (36 cases).
- **`scripts/benchmark_all_backends.py`**: multi-backend WNAT_Hagen benchmark
  with JSON archival.

### v1.0.0 Fixed

- **C++ skeletonization algorithm parity** with Python: each iteration now
  consumes both `OE` and `IE` rings (was: `OE` only, producing 2× too many
  layers); `IE` is now computed against `OV` only (was: every OE vertex,
  overinclusive); `IV` is computed after `IE` so inner-ring vertices are
  included (was: missing IE vertices).
- **C++ `bEdgeIDs`**: boundary edge IDs now exposed alongside OE/IE/OV/IV
  in the per-layer dict (was: absent, breaking `paths_on_outer_vertices` and
  bridge adapters).

### v1.0.0 Changed

- **Version bump** 0.4.1 → 1.0.0. Public API now under semver, breaking
  changes require a 2.x bump.
- **Python requirement** `>=3.8` → `>=3.10` to match the active CI matrix and
  shed end-of-life interpreters.
- **`Development Status`** classifier: Alpha → Production/Stable.
- **`Programming Language :: C++`** classifier added.
- **`[tool.setuptools] packages`** list now includes `chilmesh.backends`:
  the backend wrappers ship in the installed wheel (previously dropped silently).
- **MANIFEST.in** ships C++ source (`*.cpp`, `*.hpp`, `CMakeLists.txt`,
  `pyproject.toml`) and Rust source (`*.rs`, `Cargo.toml`, `Cargo.lock`)
  so users on platforms without a pre-built wheel can compile locally.

### v1.0.0 Removed

- **`src/@CHILmesh/`**: legacy MATLAB class definition (no longer maintained;
  Python is the active successor).
- **`specs/`**: 10 historical phase spec directories (preserved in git
  history; `.planning/` is the canonical location for ongoing planning).
- **`scripts/cloud-setup.sh`**: pinned to a deprecated branch.

### v1.0.0 Docs

- README overhauled: new **Why CHILmesh** and **Backends** sections;
  Performance table refreshed with v1.0.0 measured numbers; API Overview
  updated to use `Mesh` instead of `CHILmesh.CHILmesh`.

### Deferred to v1.1.0

- Pre-built binary wheels (`cibuildwheel` for manylinux / macOS / Windows).
- `Mesh.read_from_fort14(..., backend='cpp')` keyword: for now backends are
  used via direct `chilmesh_cpp` / `chilmesh_core` imports.

### Public API additions since v0.4.1

- **`CHILmesh.submesh(elem_ids) -> CHILmesh`** (#138): a public sub-mesh
  factory that returns a new `CHILmesh` restricted to the given element
  indices, with vertex indices remapped to a compact `[0, k)` numbering
  and `points` sliced to the referenced vertices only. Forwards
  `compute_layers` / `compute_adjacencies` to the constructor.
  Deduplicates input and sorts by element id for deterministic output.
  Padded-triangle rows are preserved bit-for-bit through the remap.
  Boundary detection runs fresh on the sub-mesh topology, so edges that
  were interior in the parent become boundary edges in the sub-mesh
  when their partner falls outside the selection, the contract
  downstream `two_part_smoother`-style routines need to apply
  region-differential smoothing without calling private APIs. Covered
  by `tests/test_submesh.py` (91 tests across all five built-in
  fixtures: input validation, vertex remap correctness, geometry
  preservation, signed-area parity, boundary-flag propagation, and
  outer-layer extraction round-trip).
- **`CHILmesh(compute_adjacencies=...)`** keyword on the constructor and on
  `read_from_fort14` / `read_from_2dm` / `from_admesh_domain` (#134).
  Defaults to `None`, in which case it tracks `compute_layers` so existing
  callers see byte-identical behaviour. Passing
  `compute_layers=False, compute_adjacencies=True` builds the full
  adjacency dict bundle (`Vert2Edge`, `Vert2Elem`, `Edge2Vert`,
  `Edge2Elem`, `Elem2Edge`, `EdgeMap`) without paying the layer-sweep
  cost: needed by downstream consumers (quadmesh-matlab, an earlier internal prototype) that
  previously had to call the private `_build_adjacencies()` method to
  exercise the public adjacency API. Layer-sweep still implicitly forces
  adjacency construction (it depends on it), so
  `compute_layers=True, compute_adjacencies=False` is silently coerced
  to `True/True`. Covered by `tests/test_compute_adjacencies_flag.py`.
- **`CHILmesh.ccw_edges_around_vert(vert_id) -> list[int]`** (#133): the
  edges incident to a vertex returned in counterclockwise order
  (`atan2(dy, dx)` from the vertex to its other endpoint, ascending; ties
  broken by edge id for determinism). Lets downstream packages delete the
  private CCW walks they currently maintain (see e.g. quadmesh-matlab's
  `python/quadmesh/_topology.py:ccw_edges_around_vert`). Raises
  `ValueError` for out-of-range vertices and `RuntimeError` when
  adjacencies were not built. Covered across all four built-in fixtures
  plus a hand-checkable synthetic case in
  `tests/test_ccw_edges_around_vert.py`.

### Fixed

- **Windows portability of fort.14 / 2dm I/O** (#121, partial). The three
  `open()` sites in `chilmesh.CHILmesh` now pass explicit
  `encoding='utf-8'` and `newline=` arguments. Reads use
  `newline=''` (universal-newline translation) so CRLF-terminated files
  authored on Windows roundtrip identically to LF-terminated files
  authored on POSIX; writes force `newline='\n'` so the produced bytes
  are byte-identical across all platforms. Adds
  `tests/test_io_portability.py` to lock the invariant.
- **OS-portable `build-and-smoke` venv path** (#121, partial). The smoke
  install step in `.github/workflows/python-package.yml` now uses
  `$RUNNER_TEMP/smoke` (GitHub-provided absolute tmp path) and resolves
  the venv interpreter via `sys.platform` so the step works unchanged on
  Linux, macOS, and Windows runners. `shell: bash` pinned (Git Bash on
  Windows). The `windows-latest` matrix add remains open under #121.

### Build & CI

- `tests/conftest.py`: documented xdist safety of session-scope
  `_MESH_CACHE` (#122). pytest-xdist's process-per-worker model gives
  each worker an independent dict, no shared-state race. Empirically
  confirmed via `pytest -n auto -k "not block_o"` (649 passed,
  deterministic across runs).
- **Coverage gate** (#122, TEST-AUDIT F13). Push-to-`main` /
  `release/**` pytest invocation now runs with
  `--cov=src/chilmesh --cov-report=term --cov-fail-under=80`. PR runs
  intentionally skip coverage to keep cycle time low. Floor set after
  F1 raised `CHILmesh.py` line coverage 73 % → 89 % and overall to
  83 % on the fast subset. TESTING.md "CI & Release Gates" documents
  the policy.

## [0.4.1] - 2026-05-18 (Consumer-Readiness + Zenodo Patch)

Patch release for the first Zenodo archive and for the documentation. No breaking
changes to the public API.

### Added

- `plot_quality_histogram(bins, cmap, auto_norm, ax)`: 1-D companion to
  `plot_quality`. Bars are coloured by colormap midpoint so the
  distribution reads as a horizontal slice of the 2-D quality plot.
  `auto_norm=True` compresses the colormap to the observed quality range
  for narrow distributions; default `False` keeps the [0, 1] norm to
  match `plot_quality` colours pixel-for-pixel.
- `scripts/generate_wnat_showcase.py`: stacks `plot_quality` over
  `plot_quality_histogram` to regenerate `output/wnat_hagen_showcase.png`.
  Falls back to the largest bundled fixture if WNAT_Hagen.14 is not on
  disk; honours `--mesh` / `WNAT_HAGEN_PATH` env var.
- `CITATION.cff` at repo root, GitHub renders the "Cite this repository"
  button. Includes author / affiliation / version metadata; identifiers
  block ready to fill once Zenodo mints DOIs.
- `conda/meta.yaml` + `conda/README.md`: conda-forge recipe scaffold +
  submission workflow.
- `.planning/ZENODO-SETUP.md`: one-time auth runbook plus
  per-release maintenance steps.
- README Gallery: figures wrapped in centred `<p>` blocks with
  `<sub><em>` caption styling, figure numbers, and tighter
  functionality-oriented captions.
- README Performance: compact v0.2.0 → v0.4.0 comparison table back at
  the top; full breakdown stays in `docs/BENCHMARK.md`.
- README badges: Zenodo DOI badge added (repo id 693749657).
- README "Citation": 1-2 line context paragraph above the bibtex block
  explaining the QuADMESH+ → CHILmesh development path.
- README Installation: snippets for pip, [uv](https://docs.astral.sh/uv/),
  conda-forge (pending acceptance), and from-source.

### Build & CI

- `pyproject.toml`: `pytest-xdist` added to `[dev]` extras.
- `.github/workflows/python-package.yml`: PR-only fast matrix
  (`ubuntu-latest × py3.11`, `pytest -n auto -m "not slow"`); push-to-main
  runs full matrix (Ubuntu+macOS × py3.10/3.11/3.12). Pip cache via
  `actions/setup-python cache: pip`. Wheel build + twine + smoke install
  split into `build-and-smoke` job gated on
  `github.event_name != 'pull_request'`.
- `scripts/generate_3row_admesh.py`: layer colorbar uses
  `BoundaryNorm` + integer ticks (was continuous 0–1).

### Internal

- Repo-root cleanup: 5 audit/plan docs + `docs/introspections/`
  relocated to `.planning/`.
- README trimmed 288 → 224 lines; install command above the fold; deep
  content lives under `docs/`.
- `DomI/specs/consumers/CHILmesh/memory/constitution.md` consolidated as canonical
  governance; `.planning/constitution.md` retained as redirect stub.

### Documentation

- "Mesh generation" wording removed from README tagline and
  `docs/API.md` overview: replaced with "processing, smoothing, and
  analysis" to accurately scope the library. Advancing-front-related
  API references retain the "generation" terminology where it applies.
- Smoothing section rewritten to enumerate the three algorithms
  (Balendran direct FEM, Zhou-Shimada angle-based, ADMESH Spring-Based
  Truss Smoother)
  in a comparison table with selection guidance.
- `CITATION.cff` keyword `mesh-generation` → `mesh-processing` /
  `mesh-smoothing`.

### Issue label hygiene

- Issues #101, #105 normalised onto the `priority:*` convention
  (was `low-priority` / `high-priority` legacy form).
- Issues #94, #93, #110, #111 received explicit `priority:*` labels.
- Issue #92 (Phase 5 spatial indexing) closed as completed, shipped
  in v0.4.0.

---

## [0.4.0] - 2026-05-18 (Spatial Indexing + Layer-Paths + CLI + Audit Polish)

Adds spatial queries, a CLI and an outer-vertex traversal port.

### Added

#### Command-line interface (issue #117)
- `chilmesh` CLI with four subcommands wrapping the existing public API
  - `chilmesh info <mesh>`: vert/elem/edge/layer counts + skew-quality stats
  - `chilmesh convert <in> <out>`: format conversion (.14/.fort.14/.2dm in, .14/.fort.14 out)
  - `chilmesh smooth <in> -o <out> --method {angle-based,fem,laplacian} --iter N`: in-place relaxation; reports median/min quality delta
  - `chilmesh plot <in> -o <fig> [--layers|--quality]`: static PNG/PDF/SVG by suffix
- New module `src/chilmesh/cli.py` + `__main__.py` so `python -m chilmesh ...` also works
- `[project.scripts] chilmesh = "chilmesh.cli:main"` entry point in `pyproject.toml`
- `tests/test_cli.py` exercises each subcommand via `subprocess.run([sys.executable, "-m", "chilmesh", ...])` on the bundled `annulus` fixture
- No new runtime dependencies; stdlib `argparse` over the existing public API

#### Layer-paths feature (PR #118)
- `chilmesh.layer_paths` module: port of MATLAB `PathsOnOV` vertex-ordering heuristic for outer-vertex traversal
- `tests/test_layer_paths.py`: regression suite (207 LOC)
- Scoped subgraph build: `O(L*m)` → `O(m)` per layer
- Demo visualization: `output/annulus_layer1_paths.png`

#### Phase 5: Spatial query API (PR #115)
- `find_element(point)`: locate the element containing a 2D point via centroid kd-tree narrowing + barycentric check; returns `-1` outside the mesh
- `find_elements_in_radius(point, radius)`: ball-tree query returning all elements within `radius` of a point
- `nearest_vertices(point, k)`: k-nearest-neighbour vertex lookup
- `insert_vertex(point)`: vertex insertion primitive (initial mesh-mutation surface; see #94 for the full Phase 5 mutation API)
- Lazy-built kd-tree on element centroids

#### Examples directory
- `examples/01_quickstart.py`, `02_fort14_roundtrip.py`, `03_smoothing.py`, `04_spatial_queries.py`: runnable consumer scripts against the bundled fixtures; no external mesh files required

### Testing

#### Test-suite holistic audit (#110, see `.planning/TEST-AUDIT.md`)
- **F1**: `tests/test_angle_based_smoother.py` (21 tests) covering the Zhou-Shimada angle-based smoother; `CHILmesh.py` line coverage 73% → 89%
- **F2**: `tests/test_plot_utils.py` (104 tests) promoted from smoke tests to real assertions (artist counts, axis limits, titles, colormaps)
- **F4**: `TRI_FIXTURE_NAMES` centralised in `conftest.py`
- **F5**: `tests/test_copy.py` (65 tests) locks the deep-copy contract the fixture cache relies on
- **F6**: assertion messages added to numerical comparisons in 5 test files
- **F7**: `tests/test_2dm_reader.py` migrated to pytest's `tmp_path` fixture
- **F9**: `slow` marker registered in `pyproject.toml`
- **F11**: README test badge points at the correct workflow
- **F14**: defensive-branch `# pragma: no cover` annotations on unreachable guards in `_skeletonize` and `pinch_points`; behavioural lock-in tests added for `pinch_points` semantics
- Total: 582 tests passing / 13 skipped (was 439 / 9 in the original audit); `CHILmesh.py` line coverage 89% → 90%, total 88% → 89%

### Documentation

- README trimmed 288 → 224 lines; install command moved up; deep content (BENCHMARK, API) lives under `docs/`. All three showcase images preserved in a dedicated Gallery section
- README ToC added (#106); `Contributing` section resolves previously-stale ToC link
- `examples/README.md` indexes the runnable scripts
- `docs/API.md`: Visualization section added; `plot_boundary` / `plot_interior_edges` documented
- `TESTING.md` added: pytest invocation patterns, fixture table, debugging tips
- Constitution consolidated into `DomI/specs/consumers/CHILmesh/memory/constitution.md` (#107); `.planning/constitution.md` and `DomI/specs/consumers/CHILmesh/speckit-constitution.md` retained as redirect stubs

### Governance

- CHILmesh Constitution v1.0 → v1.1: Decision Authority table, Breaking Changes policy, Release Process, Feature-Specific Principles (I/O, Mesh Smoothing with DOMsmooth fallback, Skeletonization), External Upstream DomI section

### Internal

- `matplotlib >= 3.10` compat: `axis_chilmesh` aspect-ratio assertions accept both `'equal'` and numeric `1.0`
- Repo-root cleanup: 5 audit/plan docs and `docs/introspections/` relocated into `.planning/`; no packaging change (sdist already pruned `.planning/`)
- DomI sync contract: `.domi-pin` and `scripts/instructions_on_start.sh` enforce upstream-skill drift detection at session start (#81, #112, #113)
- HOOKS-AUDIT.md inventoried hook surface and identified upstream-relevant gaps (#112)

---

## [0.3.0] - 2026-05-10 (Vectorization & Benchmark Validation)

Tag `v0.3.0` (commit `cf8f399`, PR #91) shipped the core-operation vectorisation pass and the reproducible benchmark harness.

### Added

#### New public methods
- `boundary_node_indices()`: returns unique boundary vertex indices (PR #86, closes README API gap)
- `plot_boundary()`: convenience plot for boundary edges only
- `plot_interior_edges()`: convenience plot for interior edges only

#### Reproducible benchmarking
- `scripts/benchmark_wnat_hagen.py`: measures init/quality/query performance on WNAT_Hagen reference mesh; markdown report + optional `--json` for CI archival (issue #55)

### Performance

#### Core operation vectorization (issue #75)
- `signed_area`: O(n²) loop → fully vectorised shoelace formula on `(n,3,2)` / `(n,4,2)` arrays
- `interior_angles`: outer loop replaced with numpy gather `self.points[verts, :2]`
- `elem_quality`: O(n²) `[elem_id in tri_elems for elem_id in elem_ids]` → boolean mask from connectivity shape
- `_plot_polys`: per-element Python loop → numpy fancy indexing fed to `PolyCollection`
- `plot_point` centroid path: loop → vectorised `points[conn,:2].mean(axis=1)`

### Packaging

- `MANIFEST.in` added: PyPI sdist excludes `.claude/`, `.planning/`, `DomI/specs/consumers/CHILmesh/`, `specs/`, `tests/`, `scripts/`, `.github/`, `.domi-pin`. Wheel layout unchanged.

### Documentation

- `docs/BENCHMARK.md`: appended May 2026 re-run section preserving original April 2026 baselines

## [0.2.1] - TBD (Bug Fix Release)

### Fixed

#### Skeletonization Layer Separation Invariant (#74)
- Fixed layer separation invariant violations in `_skeletonize()` method
- Replaced iterative-peel algorithm with MATLAB-equivalent BFS distance-based skeletonization
- Layer counts now match original MATLAB `meshLayers` function output
- Layer assignment is now correct: no elements from layer k share vertices with elements from layer m where |k-m| ≥ 2
- Regression tests added: `test_skeletonization_invariant.py`, `test_skeletonization_matlab_parity.py`
- **Impact**: Layer counts may change for existing meshes (this is correct behavior; previous counts were wrong)
- **Backward Compatibility**: API remains unchanged; layer data structure format unchanged

### Added

#### Test coverage
- `test_skeletonization_invariant.py`: Layer separation invariant validation across all fixtures
- `test_skeletonization_matlab_parity.py`: MATLAB reference layer count validation
- `test_skeletonization_matlab_parity_external.py`: External Valence catalog parity validation
- `test_smoothing.py`: FEM smoother tests for triangles, quads, and mixed-element meshes

## [0.2.0] - 2026-04-27 (Modernization Release)

The internal data structures change; the public API does not, so v0.1.1 code needs no changes.

### Breaking Changes (Internal Only)

If you accessed private structures:
- `adjacencies['Vert2Edge']`: Changed from `List[List[int]]` to `Dict[int, Set[int]]`
- `adjacencies['Vert2Elem']`: Changed from `List[List[int]]` to `Dict[int, Set[int]]`
- Use public methods instead: `mesh.get_vertex_edges(v)`, `mesh.get_vertex_elements(v)`

See [DOWNSTREAM_MIGRATION_GUIDE.md](docs/DOWNSTREAM_MIGRATION_GUIDE.md) for migration details.

### Added

#### Phase 1: EdgeMap O(1) Lookup
- Hash-based edge discovery: O(n log n) vs previous O(n²)
- O(1) edge lookups throughout adjacency building
- Canonical edge form prevents duplicates

#### Phase 2: Adjacency Modernization
- `Dict[int, Set[int]]` adjacency structures
- Automatic validation and invariant checking
- Public API: `get_vertex_edges()`, `get_vertex_elements()`
- Type hints for static analysis support

#### Phase 3: Bridge Infrastructure (Domain-Specific APIs)

**the legacy research adapter** (mesh adaptation research)
- `get_element_neighbors(elem_id)` - Find adjacent elements
- `get_element_quality_neighborhood(elem_id)` - Local quality assessment  
- `get_refinement_region(elem_ids)` - Identify refinement zones

**MeshAdapterForADMESH** (adaptive mesh refinement)
- `get_mesh_quality_report()` - Quality metrics
- `get_element_angles_summary()` - Angle-based analysis

**MeshAdapterForADMESHDomains** (domain decomposition)
- `get_domain_boundaries()` - Extract boundary vertices
- `get_mesh_connectivity_info()` - Connectivity statistics

#### Phase 4: Advancing-Front API (an earlier internal prototype)

```python
# Get boundary for element placement
boundary = mesh.advancing_front_boundary_edges()

# Add elements incrementally during mesh generation
new_elem_id = mesh.add_advancing_front_element([v1, v2, v3], 'tri')

# Remove residual closure when boundary shrinks
mesh.remove_boundary_loop([edge1, edge2, edge3, edge4])

# Identify bottlenecks for domain splitting
pinches = mesh.pinch_points(width_threshold=0.3)
```

#### Documentation & Release Infrastructure
- `API.md` - Reference of 25+ methods with stability guarantees
- `BENCHMARK.md` - Performance comparison v0.1.1 vs v0.2.0
- `DOWNSTREAM_MIGRATION_GUIDE.md` - Integration guide for an earlier internal prototype, ADMESH, Valence
- `docs/CHILmesh_Access_Interface.md` - Stability guarantees and usage patterns
- Stable API contract (CAI) through v1.0

### Performance

- Building a mesh, quality analysis and adjacency queries take much less time on large meshes: edge discovery is O(n log n) instead of O(n²), and lookups are O(1).

### Test Coverage

- 239 existing tests, all passing
- 26 new advancing-front tests
- 265 tests in total
- Coverage: adjacencies, performance regression, bridge adapters, advancing-front, fort.14 roundtrip

### Stability Guarantees

All methods in `API.md` guaranteed stable through v1.0:
- Method signatures, return types and behavior won't change
- Deprecation policy: major version + 2-week notice

### Technical Implementation

**Phase 1 (Issues #11–16):** EdgeMap O(1) lookup, 18 regression tests  
**Phase 2 (Issues #17–23):** Adjacency modernization with validation  
**Phase 3 (Issues #24–31):** Bridge adapters + 44 integration tests  
**Phase 4 (Issues #32+):** Advancing-front API, documentation, release  

### Dependencies

No changes from v0.1.1:
- Python 3.10+
- numpy, scipy, matplotlib

### Version Support

| Version | Status | Support |
|---------|--------|---------|
| 0.2.0 | **Current** | Active |
| 0.1.1 | Legacy | Bug fixes until 0.3.0 |

[0.2.0]: https://github.com/domattioli/CHILmesh/releases/tag/v0.2.0

## [0.1.1] - 2026-04-07

Hotfix release. 0.1.0 shipped with three latent
data-corruption bugs and a README quickstart that no pip user could run.
0.1.1 fixes the bugs, adds regression tests, and ships the example
fixtures inside the wheel so the quickstart works.

### Added
- `chilmesh.examples` module with `annulus()`, `donut()`, `block_o()`,
  `structured()` factories that return ready-to-use `CHILmesh` instances
  loaded from bundled `.fort.14` fixtures.
- `chilmesh/data/` package shipping all four fixtures via
  `[tool.setuptools.package-data]`, accessible from any install.
- `chilmesh/utils/__init__.py` so `chilmesh.utils` is a real package
  and `plot_utils.py` always lands in the wheel (B6).
- Regression tests for every B1-B6 bug, parametrized over the four
  fixtures where applicable; layer-disjoint-cover invariants replacing
  the old value-pinned annulus assertions.
- `pyproject.toml` keywords, classifiers, `[project.urls]`, and a
  `[project.optional-dependencies] dev` group.
- GitHub Actions CI workflow (`.github/workflows/ci.yml`) running on
  Python 3.10/3.11/3.12 × ubuntu/macos.
- This `CHANGELOG.md`.

### Fixed
- **B1**: `CHILmesh.write_to_fort14` recursed into itself with the wrong
  arity. Now delegates to the module-level `write_fort14`. Roundtrip
  identity test catches any future regression.
- **B3**: `_elem_type` no longer treats vertex id `0` as a sentinel for
  "missing 4th vertex". Padded triangles are detected by row-pattern.
- **B4**: `_ensure_ccw_orientation` no longer applies the quad
  permutation `[0,3,2,1]` to padded-triangle rows in mixed-element
  meshes. Each CW row is classified before being flipped.
- **B5**: `interior_angles` quad branch guards against zero-length edges
  with the same `+1e-12` epsilon already used by the triangle branch and
  takes the real part of the result, mirroring MATLAB's `real(acosd(...))`.
- `read_from_fort14` accepts node indices written in float form
  (e.g. `1.000000`) so legacy fixtures load.

### Changed
- Bumped `requires-python` to `>=3.10` (drops EOL 3.8/3.9).
- `requirements.txt` reduced from a 60-line an earlier internal prototype ML environment
  freeze to the three actual runtime dependencies (`numpy`, `scipy`,
  `matplotlib`).
- README quickstart rewritten around `chilmesh.examples.annulus()`;
  the broken `/kaggle/working/...` path is gone, the install command
  now includes `-r`, the stale "pip installation" TODO is removed,
  an alpha-status banner has been added, and the an earlier internal prototype "Future Work"
  badge has been reframed as a "See also / Downstream projects"
  section that explicitly notes CHILmesh is agnostic to an earlier internal prototype.

### Investigated, no fix needed
- **B2** (`signed_area` quad shoelace): the audit reported the formula
  used 4 cross terms instead of 8. On inspection the existing 4-row
  formula expands to the correct 8 terms, and the new random-quad
  cross-check test against an independent shoelace passes. Tests
  retained as a hardening guard.

### Known issues / deferred to 0.1.2
- The O(n²) Python loops in `_build_elem2edge` / `_build_edge2elem`
  make Block_O (~5,200 elements) slow to load. Vectorisation lands
  in 0.1.2.
- Coverage gating, Hypothesis property tests, mixed-element smoothing
  characterisation, Windows + Python 3.13 CI matrix.

[0.1.1]: https://github.com/domattioli/CHILmesh/compare/v0.1.0...v0.3.0
