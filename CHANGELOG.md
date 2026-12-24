# Changelog

All notable changes to this project will be documented in this file.
The format follows [Keep a Changelog](https://keepachangelog.com/en/1.1.0/)
and the project adheres to [Semantic Versioning](https://semver.org/).

## [Unreleased]

### Changed
- `mesh.adjacencies["Vert2Edge"]`, `["Vert2Elem"]` and `["EdgeMap"]` keep their data in compact arrays, so building adjacency and layers needs less memory on large meshes (#380). The two vertex tables are still `dict` instances with `set` values, and in-place edits still last; the set of a vertex is built when it is first read. `values()`, `items()` or a loop over `table[v]` builds every set. `get_vertex_edges` and `get_vertex_elements` do not store sets. Pass `dict(table)` to C code that reads a dict directly. A table pickled by this version does not load in 1.9.0.
- The C++ backend builds every adjacency table and the layer peel for any element table. It used to leave a mesh to Python when neighbours ran the same way along an edge, which happens at the date line, or when an edge had more than two elements. Results are the same as in Python, order and dtypes included. This needs `chilmesh-cpp` 0.6.3, and `chilmesh[cpp]` requires it; with an older one, Python does the work.
- `chilmesh-cpp` 0.6.3: new functions `edge_tables` and `peel_tables`. `fast_init` and `full_init` raise `IndexError` or `ValueError` for a vertex id outside the mesh or a repeated id in an element; they used to write out of bounds. A closed surface has no layers, as in Python. The cost no longer grows with the square of the number of elements at one vertex.
- The Python adjacency build and layer peel need less time and memory, with the same results.
- `backend_info()["selected"]` is `"cpp"` or `"python"`, never `"rust"`: mesh construction does not use the Rust extension.
- `read_from_fort14` and `CHILmesh.load` parse a regular fort.14 file as whole tables and need less time and memory. Values, errors and warnings are unchanged; a file with another layout is read row by row as before.
- The KD-trees for spatial queries are built on first use, not when a mesh is made or read. Non-finite coordinates still raise at once. The first spatial query takes longer, and it uses the coordinates at that moment: an in-place edit of `mesh.points` made before it now counts. `build_spatial_indices=False` still skips the check as well.
- The layer peel, in Python and in C++, reads only the rows next to the current layer. It used to scan the whole mesh for each layer. Building and validating the adjacency tables needs less time and memory. Layers and tables are unchanged. The `UserWarning` about a slow pure-Python layer peel is gone.
- A triangle in a four-column table always repeats its first vertex, `[a, b, c, a]`. A table with only triangles kept `[a, b, c, c]`, and the edits of `MutableMesh` wrote that form.
- `scipy>=1.11` is required (was 1.10). Older versions accept NaN coordinates in the spatial index.
- `hausdorff_distance`, `score_mesh`, `paths_on_outer_vertices` and `MutableMesh.split_triangles` need less time or memory on large input. Results are unchanged.
- `read_from_fort14` and `CHILmesh.load`, also of a `.chil` file, warn once when the file has barrier heights, coefficients or back nodes (ibtype 3, 4, 5, 13, 23, 24, 25, 64) or periodic pairs (94), which the mesh does not keep. `read_fort14_raw` reads them.
- The fort.14 and `.gr3` readers warn when rows of numbers follow the boundary lists, such as ADCIRC's generic boundaries. No reader keeps them.
- Boundary lists follow the same rules in `read_from_fort14`, `read_fort14_raw` and `read_from_gr3` (#346). A negative count, and a node row where a segment header must stand, raise. A list that ends before all the segments and nodes it declares raises too; `strict=False` loads a fort.14 file with the rows present and warns. A NETA or NVEL total that differs from the node rows warns; NVEL may count the back nodes or not. A missing total line after a count of 0 warns. Text after the lists is allowed, and a file without lists loads without a warning.
- A fort.14 or `.gr3` node row without a depth raises when other rows have one: ADCIRC and SCHISM would take the next node id as the depth. If no row has a depth, 0.0 is used as before, now with a warning.
- The fort.14, `.2dm`, `.gr3` and `.chil` writers raise `ValueError` with the node number for a NaN or infinite coordinate or depth. They used to write `nan`.
- `write_to_gr3` no longer repeats the first node of a closed island, as the SCHISM manual asks, and `read_from_gr3` gives back a closed ring for each island of three or more nodes.

### Added
- `CHILmesh.read_from_netcdf(filename, compute_layers=True, compute_adjacencies=None, *, mesh=None)` and `CHILmesh.load` for `.nc` read a mesh from a NetCDF file: a UGRID 1.0 2D topology with triangles and quads, or the mesh in an ADCIRC output file such as fort.63.nc, with its depth and boundary segments. Read only; needs the `netcdf` extra. Parts that are not kept give a `UserWarning`, and a file without one readable 2D mesh, or a file cut short, raises `ValueError`. ADCIRC variable names are from `src/netcdfio.F90` of `adcirc/adcirc` at commit `452678a`.
- Opt-in field report for fort.14 writes (#311): `write_fort14(..., report=True)` and `CHILmesh.write_to_fort14(..., report=True)` set `mesh.last_fort14_write_report` to a `fort14_io.Fort14Report`. It lists a missing IBTYPEE or IBTYPE, a defaulted grid name or boundary block, and dropped file ids, barrier columns and nodestring segments. Default output and return values are unchanged. This completes #311; the read side shipped in 1.8.0.
- `fast: bool = False` (keyword-only, last) on `CHILmesh.plot` and `chilplotting.plot` (#342). With `elem_color='none'`, `fast=True` draws the wireframe as a few compound paths (`PathPatch` artists in `ax.patches`) instead of one `LineCollection`; the same unique edges are drawn. Trade-offs: no `LineCollection.get_segments()` with one item per edge, one colour for all edges, no per-edge picking, and rasterised pixels can differ slightly from the default. The paths are split into chunks so Agg does not raise "Exceeded cell block limit"; rcParams are not touched. `fast=True` with a filled plot (`elem_color` other than `'none'`) raises `ValueError`. The default output is unchanged.
- `read_hotstart(path, mesh=None) -> HotStart` in the new `chilmesh.hotstart_io` reads ADCIRC hot start files: binary `fort.67` / `fort.68` (IHOT 67/68) and NetCDF `fort.67.nc` / `fort.68.nc` (IHOT 367/368/567/568, needs the `netcdf` extra). Read only; there is no writer (#328).
  - The binary layout is taken from `src/hstart.F` and `writeHotstart` in `src/write_output.F` of `adcirc/adcirc` at commit `452678a`: FileFmtVersion, IMHS, time, ITHS, NP_G, NE_G, NP_A, NE_A; then ETA1, ETA2, ETADisc, UU2, VV2, CH1 (IMHS 10 only), NODECODE, NOFF; then the wave radiation stress block where present, the output counters and the harmonic analysis block.
  - A binary file must have exactly the size its header implies, or `ValueError`. An unknown FileFmtVersion or IMHS raises `ValueError`; a 3D IMHS raises `NotImplementedError`. With `mesh`, a node or element count that differs raises `ValueError` naming both counts.
  - Checked against real files from `adcirc/adcirc-testsuite` by `scripts/check_adcirc_testsuite.py --stage B4` (new stage; five binary and three NetCDF files pinned by SHA-256, with NP, NE, time and iteration compared with each case): the binary form without the radiation stress block, the binary harmonic analysis block, and the NetCDF form including radiation stress and harmonic analysis variables.
  - Experimental, read from the ADCIRC source with no real file to check against: the binary wave radiation stress block (none of the test suite's binary files has it), the binary means and variances block, the `ch1` array for IMHS 10, the NetCDF means and variances variables, and big-endian binary files.
  - A classic-format NetCDF file shorter than its variables need raises `ValueError`; the netCDF library reads the missing part as zeros. `read_adcirc_output_nc` has the same check now. The check counts the file header, so a cut of a few bytes at the end is found too.
  - `HotStart` and `read_hotstart` are new top-level names.

### Fixed
- `read_fort14_raw` raises `Fort14ParseError` for a duplicate node or element id, and for a blank line between the elements and the boundary block. It used to drop the repeated element or the whole boundary block without a warning.
- Triangles padded as `[a, b, c, c]` are written to fort.14 as triangles. They were written as quads with a repeated node, and `split_triangle` refused them.
- The fort.14, `.2dm`, `.gr3`, `.msh` and `.chil` writers raise `ValueError` for an element with more than four nodes. They used to cut it to four.
- The fort.14 read report says where the file ids are kept and whether the mesh rows keep the file order. Elements with ids 1..N in another order keep the file order, as before; `read_from_fort14` and `read_from_2dm` now keep their ids in `source_element_ids`. They used to drop them without a word.
- `read_owi` raises `ValueError` when snapshots differ in the number of value blocks, for example in a wind file cut after a U block; the last U block was read as pressure. `write_owi` raises for a value wider than ten columns, such as pressure in Pa.
- `read_fort24` raises `ValueError` for a gap in the node numbers or a constituent without nodes. A gap used to cut the constituent and add a false one.
- `write_fort22_besttrack` writes a `StormRecord` that was built in code. It used to write a blank line. A record without all untyped columns raises `ValueError`.
- `MeshAdapterForADMESH.get_element_angles_summary` ignores the padding slot of triangles in a mixed mesh and counts elements, not angles, as documented.
- `smooth_mesh('sdf')` and `optimize_with_admesh_truss` interpolate the depths and keep the boundary segments. They set every depth to 0 and dropped the segments. Extra keywords of `smooth_mesh('sdf')` now reach the optimizer; they were ignored.
- A mesh in longitude and latitude that crosses the date line gets right areas, angles, quality and centroids for the elements there, and point, radius and nearest queries work across it. Those elements were measured the long way round the globe, turned to the wrong orientation at load, and found for points far outside them. Smoothing such a mesh now raises `ValueError`; it moved vertices to wrong places. An element counts as crossing when its corners look like degrees and span more than 315 in x, and when it would overlap its neighbours in the plane; a very wide plane element does not. A mesh that has only such wide elements is read as plane. Mesh edits (`MutableMesh`), `score_mesh`, `draw_sheet` and the truss optimizer raise `ValueError`; `chilmesh.element_quality`, `quads_from_tri_pairs`, `quad_from_tri_pair`, `submesh` and `paths_on_outer_vertices` give the right result. Plots draw no element across the whole map; an element at the line runs on past the last longitude. `plot_edges` with bare edges raises `ValueError`, because only elements show where the line is.
- Elements that enclose a pole, and wide ones that touch it, give one `UserWarning` when the mesh is made, with their ids. Their area, angles, quality and centroid in longitude and latitude were wrong without a word, and still are; the mesh loads, peels and can be searched. Edits, smoothing and `score_mesh` raise `ValueError`.
- A four-column row `[a, b, c, -1]` is a triangle, as documented. It was a quad with area 0. `[a, a, b, c]` and every other row with one repeated vertex is a triangle too, and is stored as `[a, b, c, a]`; some of these lost a vertex. Deleted elements (all -1 or all 0) stay as they are. A row with -1 among its first three entries raises `ValueError`.
- `CHILmesh(connectivity, points)` does not change the arrays it gets. It turned clockwise rows in the caller's own array, and a read-only array raised `ValueError`. `change_points` with two columns no longer writes into the caller's points.
- `chilmesh.element_quality`, `CHILmesh.element_quality`, `CHILmesh.elem_quality` and `score_mesh` give 0 to an element that crosses itself, is inverted (clockwise), has no area or repeats a corner. A self-crossing quad had the aspect ratio of a square. `equiangle_skewness`, where 0 is best, gives 1. Valid concave quads keep their value. `score_mesh` lists every broken element under `inverted`.
- `CHILmesh.from_admesh_domain` reads current Valence records, which have `path` and `format`. The old `filename` and `type` still work.
- `NOTICE` and `REUSE.toml` name the source and the terms of the vendored truss loop.
- With the C++ backend, an edge that two elements share in the same direction is listed once, as in Python. It was listed twice, so a global mesh got false boundary edges, and wrong layers, along the date line.
- `copy.copy` of an `EdgeMap` is independent of the original.
- `MutableMesh.swap_edge` raises `RuntimeError` when the two triangles form a concave quad, as documented. It used to swap them into two overlapping triangles without an error. `smooth_topology` skips such edges now; it could fold a valid mesh over itself. `swap_edge` also raises `ValueError` when one of the two elements is a quad; it used to cut the quad down to a triangle.
- `MutableMesh.collapse_edge` no longer changes the shape of the domain. When one endpoint is on the boundary, that endpoint survives; before, the lower id always survived and part of the domain could disappear. It raises `ValueError` when both endpoints are on the boundary, or when one of the two elements is a quad.
- `MutableMesh.insert_vertex` keeps every vertex and the area of the domain. It used to remove all elements around the point, which could drop up to three vertices or change the area. It removes only triangles whose circumcircle holds the point now, so a Delaunay mesh stays Delaunay. A point on an existing vertex raises `ValueError`.
- New vertices from `insert_vertex`, `split_triangle`, `split_triangles`, `split_edge` and `split_boundary_edge` get an interpolated depth. They used to get the depth of vertex 0.
- `MutableMesh.smooth_topology` scans all edges in each pass. It used to stop each pass after one swap, so `max_passes` limited the number of swaps.
- Files written after `merge_elements`, `remove_vertex`, `collapse_edge` or `insert_vertex` load again. The fort.14, `.2dm`, `.gr3`, `.msh` and `.chil` writers wrote each deleted element with node id 0. They leave deleted elements out now and give one `UserWarning`; later elements get new ids in the file. `insert_vertex` marks a deleted element with `-1`, like the other edits; it used `0`.
- `nearest_elements` and `find_elements_in_radius` no longer return deleted elements. `direct_smoother` works on a mesh with deleted elements and keeps vertices without an element in place; it used to raise.
- `color_elements` and `check_coloring` work on a mesh with deleted rows, for example after `merge_elements`. They used to raise `KeyError(-1)`.
- `MutableMesh.swap_edge` on a mixed tri/quad mesh no longer turns a swapped triangle into a quad (#378). It rewrote the first three entries of each 4-column row and left the old padding entry, which could name a vertex that had left the triangle. `smooth_topology` uses `swap_edge` and was affected too. Triangle-only meshes were not affected.
- `read_from_gr3` builds the spatial indices once instead of twice (#345). The `.2dm` and `.msh` readers were checked and already build them once.
- `write_to_msh` in the default version 4.1 writes the `$Entities` and `$EndNodes` lines. Gmsh opened the file without any element. Version 2.2 is unchanged. The docs say that z is the depth, positive down.
- `write_fort14_raw` writes `back_nodes`, `heights` and `coeffs` of a `FlowBoundary` that was built in code. It used to write only the nodes. Fields that do not fit the nodes raise `ValueError`.
- A fort.14 file that ends inside the node or element table raises `Fort14ParseError` with the line number. `read_from_fort14` used to raise a bare `IndexError`.
- `read_from_2dm` and `write_to_2dm` keep an `NS` string with one node. They used to drop it.

## [2.0.0] - 2026-12-21

Correctness release. It was prepared as 1.10.0, which was never published. The number is 2.0.0 because code that ran on 1.9.0 can behave differently.

**What can break**
- Some malformed fort.14 and `.2dm` files that used to load now raise. `strict=False` restores the old read.
- A fort.14 or `.gr3` file that ends before all its declared boundary nodes raises. For fort.14, `strict=False` loads it with a warning.
- Quad scores from `element_quality` change.
- `elem2edge` and `adjacencies["Elem2Edge"]` hold -1, not 0, in the fourth slot of a triangle in a mixed mesh.
- `MutableMesh.swap_edge` and `collapse_edge` refuse edits that would overlap elements or change the domain, and `collapse_edge` can keep the other endpoint.
- `MutableMesh.insert_vertex` makes other elements than before: it keeps every vertex and the area of the domain, and a point on an existing vertex raises `ValueError`.
- Broken elements, clockwise rows in `chilmesh.element_quality` included, score 0.
- Edits, smoothing and `score_mesh` raise `ValueError` for a mesh with elements that cross the date line or lie at a pole.
- `mesh.connectivity_list` is a new array when the constructor had to turn or pad a row; the input array keeps its rows.
- Files written after a delete leave deleted elements out, so later elements get new ids in the file.
- `read_fort14_raw`, `read_fort24` and `read_owi` refuse some damaged files that used to load with missing or wrong data.
- `scipy>=1.11` is required.

### Added
- `strict: bool = True` (keyword-only, last) on `CHILmesh.read_from_fort14`, `CHILmesh.read_from_2dm`, `fort14_io.read_fort14_raw` and `CHILmesh.load` (forwarded for `.14`, `.fort14` and `.2dm`; `.chil` and `.gr3` are always strict). `strict=False` restores the old lossy read and emits one `fort14_io.LenientParseWarning` (new, a `UserWarning`; not exported from `chilmesh`) naming the first malformed value. A clean file read with `strict=False` warns nothing (#364).
- `fort14_io.TruncatedBoundaryWarning` (new, a `UserWarning`). `read_from_fort14`, `load` and `read_fort14_raw` emit it with `strict=False` when the file ends inside the NOPE/NBOU block: fewer segments or node rows than a header declares. By default such a file raises. A missing total line after a count of 0 warns in both modes. The message names the file and the line where the file ends, and the mesh still loads with the rows present. A file with no NBOU block at all is unchanged (#364).
- Fair benchmark harness runs unattended on a Codespace (#310, related). `run_fair_codespace.sh` runs `cgroups setup` (idempotent) before preflight and run, and gains a `--prepare` mode that does setup, then `prepare_fair_campaign`; `prepare_fair_campaign` refuses to run until the harness cgroup layout is ready, because `host_id` hashes the cgroup path. When `VALENCE_TOKEN` is unset (`gh codespace ssh` shells), prepare reads that one key from the Codespaces secrets file; it is never printed or written. New opt-in `--skip-netcdf` drops the `parse-netcdf` cells and the NetCDF conversion, and the selected operations are recorded in `evidence/prepared.json`. The wrapper appends the cgroup setup, preflight and `fair-run` exit codes to `<out>/run.log`. The workflow reads cores with `nproc --all`.

### Changed
- `CHILmesh.element_quality` scores a quad on all four vertices (#344). It used to score the triangle (v0, v1, v2) and ignore the fourth vertex, so **quad scores change** for `aspect_ratio`, `min_angle` and `max_angle`. The method now agrees with the standalone `chilmesh.element_quality`: `aspect_ratio` is the lower value of triangles (v0, v1, v2) and (v0, v2, v3), and the angle metrics use the four corner angles. Triangle scores are unchanged.
- `CHILmesh.elem2edge` and `adjacencies["Elem2Edge"]` hold -1, not 0, in the padded fourth slot of a triangle in a mixed mesh (#343). Code that indexes with these ids must skip negative values.
- Files that loaded before now raise (#364). `read_from_fort14` and `load` raise `Fort14ParseError` (a `ValueError`) for an element row with fewer node ids than declared and for a node id that is not an integer. `read_fort14_raw` raises `Fort14ParseError` for a non-integer count or id. `read_from_2dm` raises `ValueError` for a short `E3T`/`E4Q` card, a non-integer node id, or a numeric non-integer token on an `NS` card. A `.chil` archive whose fort.14 has a non-integer element node id is refused as `fort14-parse`. Integer-valued forms (`3.0`, `1e0`) and tokens after the declared node count are still accepted, and the plain reader still accepts any node count per row (a uniform 5-node file loads). A fractional IBTYPE or IBTYPEE token reads as `None` with the existing `UserWarning`. `strict=False` is the way back.
- Package metadata (#367): the `Development Status` classifier is `4 - Beta` (was `5 - Production/Stable`), because this release still lands correctness fixes. `pyproject.toml` names both authors, Dominik O. Mattioli and Ethan J. Kubatko, as `CITATION.cff`, `.zenodo.json` and `NOTICE` already do.
- `chilmesh-cpp` 0.6.3 (0.6.2 was not published) (#367): wheels and sdist now carry `LICENSE`, `LICENSE-AI.md` and `NOTICE` and name both authors.
- Documentation and package metadata no longer make speed claims (#368). The citation title in `CITATION.cff`, `.zenodo.json` and the README BibTeX entry is now "CHILmesh: a 2D mesh library for triangular, quadrilateral, and mixed-element grids". The PyPI summary, the README, `docs/ARCHITECTURE.md`, `docs/DOWNSTREAM_MIGRATION_GUIDE.md`, the `CHILmesh` class docstring and the pure-Python layerization warning no longer carry timings or backend speed ratios. Behaviour is unchanged.

### Fixed
- `CHILmesh.plot(elem_ids=...)` on a mixed mesh no longer draws edge 0 when it is not an edge of the chosen elements (#343). Merging two triangles that share no edge is no longer mistaken for a merge across edge 0, and `MeshAdapterForMADMESHR.get_element_neighbors` returns the neighbours across every edge instead of the first edge only.
- fort.14 and gr3 boundary rows with a comment that touches the number (`75!c`, `2 0!land`) are read (#346). `read_from_fort14`, `read_fort14_raw`, `read_from_gr3` and the `.chil` scan all drop the text from `!` on before splitting the row; `read_fort14_raw` keeps it in `node_extra`. Before, the segment and all later ones were dropped, or the reader raised. A gr3 land header without a flag (`285 ! land`) reads as flag 0.
- The "Malformed boundary section" warning of `read_from_fort14` names the file, the line, the parse error and the segments it kept (#346). A blank or comment-only row inside the boundary section now warns too; it used to end the section silently. A gr3 boundary block that ends early emits `TruncatedBoundaryWarning`, and gr3 boundary errors name the line. A file with no boundary section stays silent.
- `CHILmesh.read_from_2dm` ignores tokens after the negative id that ends an `NS` nodestring (#373). They used to be prepended to the next nodestring, or to fail the read as an unknown node id.
- `CHILmesh.find_element` no longer reports a point as inside a non-convex quad when it lies outside, next to a reflex corner at the second or fourth vertex (#374). Results for convex quads are unchanged.
- Silent corruption on malformed element rows (#364). `read_from_fort14` padded a short row (`2 4 1 3 4` became a triangle) and truncated a fractional node id (`1.9` read as 1); `read_fort14_raw` and `read_from_2dm` truncated fractional counts and ids the same way, and the `.chil` fort.14 scanner truncated element node ids, so `validate_chil` could pass an archive that `load` then refused. Errors name the line, the element and the counts or token.
- `read_fort13` and `read_adcirc_output` truncated ids with `int(float(tok))`, so a node id `1.9` read as node 1 (#364). They now raise (`Fort13ParseError`, `ValueError`) naming the file and line, for a fort.13 data-row node id, an ASCII output record node id and a data-set iteration number that is not an integer. Integer-valued forms (`3.0`, `1e0`) are accepted and valid files read as before. Neither reader takes `strict`.
- `CITATION.cff` links the additional no-AI-training terms through `license-url` (#367). CFF 1.2.0 cannot express `PolyForm-Noncommercial-1.0.0 AND LicenseRef-Mattioli-NoAI-Training-1.0`, so `license` keeps the SPDX id. Both terms apply as before; no licence text changed.
- Removed `conda/meta.yaml` and `conda/README.md` (#367). The recipe was a stale 0.4.0 scaffold that was never submitted to conda-forge and declared `license: MIT`, which contradicts the PolyForm-Noncommercial and no-AI-training terms in `pyproject.toml`.
- `CHILmesh.element_quality`: batched 2-vector dots now go through `np.matmul` (same BLAS `ddot` as the legacy per-element `np.dot`/`np.linalg.norm`), so results are bit-identical to the frozen legacy reference on x86 (#335, #353).
- `CHILmesh.find_element` (#365): a point inside a large element is no longer missed when more than 20 much smaller elements have nearer centroids. After the 20 nearest centroids it now searches exactly, using each element's reach (largest centroid-to-vertex distance), and returns -1 only when no live element contains the point. Tombstoned rows no longer crowd out live ones. Whenever 1.9.0 returned an element, the same element is returned.
- `CHILmesh._point_in_triangle` (#365): the degenerate-triangle test is relative to the longest edge (`|2*area| <= 1e-12 * edge^2`) instead of an absolute `1e-10` on twice the area, so elements with legs below about 1e-5 (lon/lat metre-scale meshes) are located. Slivers are rejected at any size.
- Spatial indices refresh after edits (#366): `change_points`, `smooth_mesh` (including `'sdf'`), `add_advancing_front_element`, `remove_boundary_loop` and `MutableMesh.swap_edge` mark the KD-trees and the cached `centroids` stale, and every spatial query (`find_element`, `find_elements_in_radius`, `nearest_vertices`, `nearest_elements`) rebuilds them first. The rebuild also drops the cached centroids after `smooth`, the `MutableMesh` operations and `rebuild_adjacencies`, which kept stale values. `find_element` after `remove_boundary_loop` no longer raises `IndexError`.
- `CHILmesh(build_spatial_indices=False)` (#366): the first spatial query builds the trees instead of raising `AttributeError`. No tree exists before that query.
- `MutableMesh.split_triangle` and `split_triangles` (#365): the degenerate-triangle guard is relative to the longest edge, so triangles with legs below about 1e-3 can be split. A collinear triangle and an outside point still raise `RuntimeError`.
- `MutableMesh.swap_edge`, `collapse_edge`, `move_boundary_node` and `remove_vertex` (#365): the zero-area and zero-length guards (`1e-10` in the swap check, `1e-12` in the other three) are relative to the size of the element or quad (longest pairwise distance squared, `1e-12` on twice the area; `1e-10` on the swap's new diagonal length), so meshes with small coordinates (about 1e-3 and below) are no longer refused for valid edits. Degenerate edits (zero-length diagonal, collinear or coincident vertices) are still refused at every scale. At unit scale the area cutoff is slightly looser than before (an area above about `5e-13` instead of `1e-10` or `1e-12` passes).

## [1.9.0] - 2026-12-12

### Performance
- `CHILmesh._peel` (#337): boolean lookup tables replace the four `np.isin` calls; layers are identical (dtype included). ENPAC2003 Python peel median 3.24 s to 1.94 s. `backend_info()` now reports the chilmesh-cpp version from package metadata instead of a hardcoded "0.6.0".
- `read_from_fort14` (#340): element rows of a pure-tri or pure-quad file with ids 1..N are parsed in one bulk pass (checked per line: same token count, size column matches, ids and node refs in range); any other file takes the old per-line loop, so results and error text are unchanged. Spatial trees are built once instead of twice. ENPAC2003 full read about 2x faster on a loaded machine.
- `CHILmesh.element_quality` is vectorised (#335): all three metrics on ENPAC2003 drop from 5.7 to 12.6 s to under 0.12 s. Results match the previous loop to rtol 1e-12 (exact on the 0.0 branches); quads are still scored as the triangle (v0, v1, v2) (#344).
- `write_fort14` / `write_to_fort14` format each 20,000-row chunk with one bulk `%` call instead of one `f.write` per row; output is byte-identical (float-dtype connectivity keeps the per-row path). ENPAC2003 write 1.76 s to 0.55 s ([#338](https://github.com/domattioli/CHILmesh/issues/338)).
- `CHILmesh.plot()` with `elem_color='none'` draws each shared edge once instead of once per adjacent element (#339). Same edge set, one `LineCollection`; ENPAC2003 plot plus `savefig` drops from about 10.0 s to about 5.8 s (median of 5). Pixels are not identical: shared edges were double-drawn and now render lighter, and segments come in ascending edge id. `plot_edge` and its relatives are unchanged.

- `_build_adjacencies`: 1-D integer edge key for `np.unique`, bulk dict and set construction; `_validate_adjacencies` indexes a list (#336). Output bit-identical.

## [1.8.0] — 2026-12-10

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

## [1.7.0] — 2026-11-14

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
- **Experimental GPU renderer: `pip install "chilmesh[gpu]"`** ([#167](https://github.com/domattioli/CHILmesh/issues/167), Phase A). `chilplotting.render_image(..., backend="gpu")` and `GPUMeshView` draw a mesh and a per-element scalar through pygfx and wgpu. `chilplotting.plot_backend_info()` reports the choice, and `CHILMESH_PLOT_BACKEND=mpl|gpu` overrides it. matplotlib stays the default, and `import chilmesh` never imports the GPU stack. On an Apple M4, a steady redraw of the 531,680-element ENPAC2003 mesh takes 12 ms against 1.9 s in matplotlib ([`docs/benchmarks/gpu_render.md`](docs/benchmarks/gpu_render.md)).
- **Optional size function for the FEM and angle-based smoothers** ([#197](https://github.com/domattioli/CHILmesh/issues/197)). `smooth_mesh(method="fem" | "angle-based", size_fn=...)`, `direct_smoother(size_fn=...)` and `angle_based_smoother(size_fn=...)` accept a target element size, `size_fn(points (K, 2)) -> h (K,)`, the same convention as the truss smoother. With `size_fn=None` both smoothers return the same nodes as 1.4.1. In the benchmark ([`docs/benchmarks/size_smoothing.md`](docs/benchmarks/size_smoothing.md)) the size term lowers the mean size error on every mesh that moves, for example donut FEM 0.145 → 0.130 and Test_Case_2 angle-based 0.059 → 0.048, with no inverted elements. The quality cost is mixed: Test_Case_2 FEM minimum aspect ratio falls from 0.614 to 0.453, and Lake_Erie FEM minimum angle rises from 19.8° to 23.9°. FEM with a size function takes about 1.5 to 2 times as long as without one.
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
- **Rust backend `get_vertex_edges` was O(_n_) per call**: it rebuilt the full canonical edge list on every call (100–1800× slower than C++/Python, growing with mesh size). `build_adjacencies` now caches the vertex→edge index once (built from the same `to_edge2vert` source, so output is bit-identical); queries are O(1) (Block_O 954 μs → 0.32 μs). All 76 `test_backend_equivalence.py` cases still pass.

### Changed
- **Rust backend (`chilmesh_core`) is now FROZEN**: kept and output-equivalent to Python (layer-peel parity reached; `n_layers`, layer members, edge ordering; #163 closed), but **not developed further** and not the recommended accelerator. A measured cross-backend evaluation found it ~2–5× slower than C++ on full init with no performance niche over it; C++ remains the acceleration path. Supersedes the earlier "Rust skeletonization is incomplete" limitation. Status banner: `src/chilmesh_core/STATUS.md`.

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
- Decision record: `docs/LEXICON_PROPOSAL.md`; concept taxonomy: `docs/CONCEPTS.md`.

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

### ✨ Added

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
  Benchmark: `smooth_topology` now completes in < 10s (was hours on large meshes).
  ([#162](https://github.com/domattioli/CHILmesh/issues/162))

## [1.1.0] - 2026-05-23

### ✨ Added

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

### 🛠 Changed

- **Quad FEM stiffness** is now the Q4 bilinear Laplacian (translation-invariant,
  square-preserving) instead of a triangle-rotation decomposition that biased
  quads toward 60°. ([#105](https://github.com/domattioli/CHILmesh/issues/105))
- **README**: added a Validation section (Python↔MATLAB↔C++ `n_layers` parity,
  11 meshes) and an Implementations section; Performance table gains a measured
  `v0.1.0 MATLAB` (Octave) column and refreshed Python figures.

### 🐛 Fixed

- **C++ wheel was empty**: `chilmesh_cpp` shipped no compiled module because
  CMake had no `install()` rule, so `import chilmesh_cpp` resolved to an empty
  namespace stub and `CPP_AVAILABLE` was a false positive. The extension now
  packages correctly and `CPP_AVAILABLE` asserts the real API. ([#163](https://github.com/domattioli/CHILmesh/issues/163))
- Captured the seven missing MATLAB reference layer counts for skeletonization
  parity. ([#128](https://github.com/domattioli/CHILmesh/issues/128))

### 📋 Known issues

- Rust backend (`chilmesh_core`) skeletonization is incomplete (returns 2 layers
  regardless of mesh); excluded from validation until fixed. ([#163](https://github.com/domattioli/CHILmesh/issues/163))
- Python `_build_adjacencies` is the remaining perf bottleneck (~4× behind
  vectorized MATLAB); vectorization tracked separately.

## [1.0.0] - 2026-05-22

First **stable** release. CHILmesh is now the production backbone for ADMESH,
an earlier internal prototype, and Valence.

### 🚀 Headline

- **C++ half-edge backend bit-equivalent to Python.** A pybind11-based extension
  (`chilmesh_cpp`) ships alongside the Python implementation. Full init on
  WNAT_Hagen (52,774 verts · 98,365 elements): Python 3.21 s → **C++ 0.069 s**
  (46× speedup). Skeletonization in isolation: **C++ 0.033 s vs Python 2.20 s
  (66×)**. Both backends produce identical layer membership across all 4 built-in
  fixtures and WNAT_Hagen: verified by `tests/test_backend_equivalence.py`
  (36 parametrized cases across OE / IE / OV / IV / bEdgeIDs / signed_area /
  Vert2Edge).
- **Rust quad-edge backend (`chilmesh_core`)** also ships; fast init 0.029 s
  (35× vs Python). Available through direct import; per-call Vert2Edge FFI
  overhead under investigation (#145).

### ✨ v1.0.0 Added

- **`from chilmesh import Mesh`**: preferred class name (alias of `CHILmesh`).
- **`chilmesh.backend_info()`**: returns `{available, selected, versions}` dict
  describing the active backend trio. Honors `CHILMESH_BACKEND` env override.
- **the legacy research adapter**, **`MeshAdapterForADMESH`**,
  **`MeshAdapterForADMESHDomains`** re-exported at the package root.
- **`tests/test_backend_equivalence.py`**: cross-backend correctness gate
  (36 cases).
- **`scripts/benchmark_all_backends.py`**: multi-backend WNAT_Hagen benchmark
  with JSON archival.

### 🔧 v1.0.0 Fixed

- **C++ skeletonization algorithm parity** with Python: each iteration now
  consumes both `OE` and `IE` rings (was: `OE` only, producing 2× too many
  layers); `IE` is now computed against `OV` only (was: every OE vertex,
  overinclusive); `IV` is computed after `IE` so inner-ring vertices are
  included (was: missing IE vertices).
- **C++ `bEdgeIDs`**: boundary edge IDs now exposed alongside OE/IE/OV/IV
  in the per-layer dict (was: absent, breaking `paths_on_outer_vertices` and
  bridge adapters).

### 🔨 v1.0.0 Changed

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

### 🗑 v1.0.0 Removed

- **`src/@CHILmesh/`**: legacy MATLAB class definition (no longer maintained;
  Python is the active successor).
- **`specs/`**: 10 historical phase spec directories (preserved in git
  history; `.planning/` is the canonical location for ongoing planning).
- **`scripts/cloud-setup.sh`**: pinned to a deprecated branch.

### 📚 v1.0.0 Docs

- README overhauled: new **Why CHILmesh** and **Backends** sections;
  Performance table refreshed with v1.0.0 measured numbers; API Overview
  updated to use `Mesh` instead of `CHILmesh.CHILmesh`.

### ⏳ Deferred to v1.1.0

- Pre-built binary wheels (`cibuildwheel` for manylinux / macOS / Windows).
- `Mesh.read_from_fort14(..., backend='cpp')` keyword: for now backends are
  used via direct `chilmesh_cpp` / `chilmesh_core` imports.

### ✨ Public API additions since v0.4.1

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

### 🔧 Fixed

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

### 🛠 Build & CI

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

Patch release primarily for Zenodo first-archive and consumer-facing
documentation polish. No public-API breaking changes.

### ✨ Added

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
- `.planning/ZENODO-SETUP.md`: five-minute one-time auth runbook plus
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

### 🛠 Build & CI

- `pyproject.toml`: `pytest-xdist` added to `[dev]` extras.
- `.github/workflows/python-package.yml`: PR-only fast matrix
  (`ubuntu-latest × py3.11`, `pytest -n auto -m "not slow"`); push-to-main
  runs full matrix (Ubuntu+macOS × py3.10/3.11/3.12). Pip cache via
  `actions/setup-python cache: pip`. Wheel build + twine + smoke install
  split into `build-and-smoke` job gated on
  `github.event_name != 'pull_request'`. Expected PR cycle 10 min → 2 min.
- `scripts/generate_3row_admesh.py`: layer colorbar uses
  `BoundaryNorm` + integer ticks (was continuous 0–1).

### 🧹 Internal

- Repo-root cleanup: 5 audit/plan docs + `docs/introspections/`
  relocated to `.planning/`.
- README trimmed 288 → 224 lines; install command above the fold; deep
  content lives under `docs/`.
- `DomI/specs/consumers/CHILmesh/memory/constitution.md` consolidated as canonical
  governance; `.planning/constitution.md` retained as redirect stub.

### 📚 Documentation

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

### 🏷 Issue label hygiene

- Issues #101, #105 normalised onto the `priority:*` convention
  (was `low-priority` / `high-priority` legacy form).
- Issues #94, #93, #110, #111 received explicit `priority:*` labels.
- Issue #92 (Phase 5 spatial indexing) closed as completed, shipped
  in v0.4.0.

---

## [0.4.0] - 2026-05-18 (Spatial Indexing + Layer-Paths + CLI + Audit Polish)

Builds on the v0.3.0 vectorisation foundation with first-class spatial
queries, a shell-friendly CLI, an outer-vertex traversal port, and
broad consumer-readiness polish.

### ✨ Added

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
- Lazy-built kd-tree on element centroids; bounded `< 0.5s` build on WNAT_Hagen, `< 50μs` per `find_element` call

#### Examples directory
- `examples/01_quickstart.py`, `02_fort14_roundtrip.py`, `03_smoothing.py`, `04_spatial_queries.py`: runnable consumer scripts against the bundled fixtures; no external mesh files required

### 🧪 Testing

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

### 📚 Documentation

- README trimmed 288 → 224 lines: install command now visible on first laptop screen; deep content (BENCHMARK, API) lives under `docs/`. All three showcase images preserved in a dedicated Gallery section
- README ToC added (#106); `Contributing` section resolves previously-stale ToC link
- `examples/README.md` indexes the runnable scripts
- `docs/API.md`: Visualization section added; `plot_boundary` / `plot_interior_edges` documented
- `TESTING.md` added: pytest invocation patterns, fixture table, debugging tips
- Constitution consolidated into `DomI/specs/consumers/CHILmesh/memory/constitution.md` (#107); `.planning/constitution.md` and `DomI/specs/consumers/CHILmesh/speckit-constitution.md` retained as redirect stubs

### 🏛 Governance

- CHILmesh Constitution v1.0 → v1.1: Decision Authority table, Breaking Changes policy, Release Process, Feature-Specific Principles (I/O, Mesh Smoothing with DOMsmooth fallback, Skeletonization), External Upstream DomI section

### 🧹 Internal

- `matplotlib >= 3.10` compat: `axis_chilmesh` aspect-ratio assertions accept both `'equal'` and numeric `1.0`
- Repo-root cleanup: 5 audit/plan docs and `docs/introspections/` relocated into `.planning/` for a cleaner GitHub landing-page impression; no packaging change (sdist already pruned `.planning/`)
- DomI sync contract: `.domi-pin` and `scripts/instructions_on_start.sh` enforce upstream-skill drift detection at session start (#81, #112, #113)
- HOOKS-AUDIT.md inventoried hook surface and identified upstream-relevant gaps (#112)

---

## [0.3.0] - 2026-05-10 (Vectorization & Benchmark Validation)

Tag `v0.3.0` (commit `cf8f399`, PR #91) shipped the core-operation vectorisation pass and the reproducible benchmark harness.

### ✨ Added

#### New public methods
- `boundary_node_indices()`: returns unique boundary vertex indices (PR #86, closes README API gap)
- `plot_boundary()`: convenience plot for boundary edges only
- `plot_interior_edges()`: convenience plot for interior edges only

#### Reproducible benchmarking
- `scripts/benchmark_wnat_hagen.py`: measures init/quality/query performance on WNAT_Hagen reference mesh; markdown report + optional `--json` for CI archival (issue #55)

### ⚡ Performance

#### Core operation vectorization (issue #75)
- `signed_area`: O(n²) loop → fully vectorised shoelace formula on `(n,3,2)` / `(n,4,2)` arrays
- `interior_angles`: outer loop replaced with numpy gather `self.points[verts, :2]`
- `elem_quality`: O(n²) `[elem_id in tri_elems for elem_id in elem_ids]` → boolean mask from connectivity shape
- `_plot_polys`: per-element Python loop → numpy fancy indexing fed to `PolyCollection`
- `plot_point` centroid path: loop → vectorised `points[conn,:2].mean(axis=1)`

#### Measured impact (WNAT_Hagen, 52,774 verts · 98,365 elems)
- Total workflow: 14.3 s → **3.33 s** (4.3× faster than v0.2.0; ~4,000× vs the v0.1.1 baseline)
- Quality analysis: 6.6 s → **0.07 s** (94× faster than v0.2.0)
- `Vert2Edge` lookup: 0.7 μs → **0.17 μs** per call

These numbers carry forward unchanged into v0.4.0; Phase 5 spatial queries and layer-paths are additive features, not workflow-level speedups.

### 🛠 Packaging

- `MANIFEST.in` added: PyPI sdist excludes `.claude/`, `.planning/`, `DomI/specs/consumers/CHILmesh/`, `specs/`, `tests/`, `scripts/`, `.github/`, `.domi-pin`. Wheel layout unchanged.

### 📚 Documentation

- `docs/BENCHMARK.md`: appended May 2026 re-run section preserving original April 2026 baselines

## [0.2.1] - TBD (Bug Fix Release)

### 🐛 Fixed

#### Skeletonization Layer Separation Invariant (#74)
- Fixed layer separation invariant violations in `_skeletonize()` method
- Replaced iterative-peel algorithm with MATLAB-equivalent BFS distance-based skeletonization
- Layer counts now match original MATLAB `meshLayers` function output
- Layer assignment is now correct: no elements from layer k share vertices with elements from layer m where |k-m| ≥ 2
- Comprehensive regression tests added: `test_skeletonization_invariant.py`, `test_skeletonization_matlab_parity.py`
- **Impact**: Layer counts may change for existing meshes (this is correct behavior; previous counts were wrong)
- **Backward Compatibility**: API remains unchanged; layer data structure format unchanged

### ✨ Added

#### Enhanced Test Coverage
- `test_skeletonization_invariant.py`: Layer separation invariant validation across all fixtures
- `test_skeletonization_matlab_parity.py`: MATLAB reference layer count validation
- `test_skeletonization_matlab_parity_external.py`: External Valence catalog parity validation
- `test_smoothing.py`: Comprehensive FEM smoother tests for triangles, quads, and mixed-element meshes

## [0.2.0] - 2026-04-27 (Modernization Release)

This is a major performance and architecture modernization release. **All existing APIs remain backward compatible** (no code changes needed) while internal data structures are redesigned for 150x+ performance improvement on large meshes.

### 🎯 Breaking Changes (Internal Only)

**User-facing API: 100% backward compatible**
- All v0.1.1 code works without modification
- Public method signatures unchanged
- Existing test suite passes as-is

**Internal changes (if you accessed private structures):**
- `adjacencies['Vert2Edge']`: Changed from `List[List[int]]` to `Dict[int, Set[int]]`
- `adjacencies['Vert2Elem']`: Changed from `List[List[int]]` to `Dict[int, Set[int]]`
- ✅ Use public methods instead: `mesh.get_vertex_edges(v)`, `mesh.get_vertex_elements(v)`

See [DOWNSTREAM_MIGRATION_GUIDE.md](docs/DOWNSTREAM_MIGRATION_GUIDE.md) for migration details.

### ✨ Added

#### Phase 1: EdgeMap O(1) Lookup (150x speedup)
- Hash-based edge discovery: O(n log n) vs previous O(n²)
- O(1) edge lookups throughout adjacency building
- Canonical edge form prevents duplicates
- Zero performance regression on small meshes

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
- `get_mesh_quality_report()` - Comprehensive quality metrics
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
- `API.md` - Complete 25+ method reference with stability guarantees
- `BENCHMARK.md` - Performance comparison v0.1.1 vs v0.2.0 with real-world impact
- `DOWNSTREAM_MIGRATION_GUIDE.md` - Integration guide for an earlier internal prototype, ADMESH, Valence
- `docs/CHILmesh_Access_Interface.md` - Stability guarantees and usage patterns
- Stable API contract (CAI) through v1.0

### 🚀 Performance

#### Initialization (WNAT_Hagen: 52,774 verts, 98,365 elems)

| Operation | v0.1.1 | v0.2.0 | Speedup |
|-----------|--------|--------|---------|
| Fast init (no layers) | ~3,200s | **3.9s** | **822x** |
| Full init (30 layers) | ~5,400s | **7.7s** | **701x** |
| Quality analysis | ~4,800s | **6.6s** | **727x** |
| **Total** | ~13,400s | **14.3s** | **937x** |

#### Query Performance

| Operation | v0.1.1 | v0.2.0 | Speedup |
|-----------|--------|--------|---------|
| Adjacency lookup | ~2,000μs | **4.0μs** | **500x** |
| Vertex neighbors | ~3,500μs | **0.7μs** | **5,000x** |
| Element neighbors | ~4,500μs | **4.4μs** | **1,022x** |

#### Real-World Impact (an earlier internal prototype)
- Mesh adaptation workflow: 3,800s → 14.7s (**259x speedup**)
- Interactive development instead of hourly batch operations

### 🧪 Test Coverage

- **239 existing tests** (all passing, zero regressions)
- **26 new advancing-front tests** (comprehensive workflow validation)
- **265 total tests**
- Coverage: adjacencies, performance regression, bridge adapters, advancing-front, fort.14 roundtrip

### 📚 Stability Guarantees

All methods in `API.md` guaranteed stable through v1.0:
- ✅ Method signatures won't change
- ✅ Return types won't change
- ✅ Behavior won't change
- ✅ Clear deprecation policy (major version + 2-week notice)

### 🔧 Technical Implementation

**Phase 1 (Issues #11–16):** EdgeMap O(1) lookup, 18 regression tests  
**Phase 2 (Issues #17–23):** Adjacency modernization with validation  
**Phase 3 (Issues #24–31):** Bridge adapters + 44 integration tests  
**Phase 4 (Issues #32+):** Advancing-front API, documentation, release  

### 🔄 Backward Compatibility

✅ Drop-in replacement for v0.1.1  
✅ No code changes needed for downstream projects  
✅ All public APIs identical  
⚠️ Internal structures changed (use public APIs)  
🚀 150x+ performance improvement  

### 📦 Dependencies

No changes from v0.1.1:
- Python 3.10+
- numpy, scipy, matplotlib

### 🏷️ Version Support

| Version | Status | Support |
|---------|--------|---------|
| 0.2.0 | **Current** | Active |
| 0.1.1 | Legacy | Bug fixes until 0.3.0 |

[0.2.0]: https://github.com/domattioli/CHILmesh/releases/tag/v0.2.0

## [0.1.1] - 2026-04-07

This is an honest hotfix release. 0.1.0 shipped with three latent
data-corruption bugs and a README quickstart that no pip user could run.
0.1.1 fixes the bugs, adds regression tests, and ships the example
fixtures inside the wheel so the quickstart actually works.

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
