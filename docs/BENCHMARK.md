# CHILmesh Benchmarks

This page says how to time CHILmesh and what the backends must agree on. It gives no timings. A timing holds only for the machine, the version and the mesh it was taken with, so measure on your own.

## Contents

1. Time the backends on your machine
2. Compare with other mesh tools
3. Large meshes
4. Backend parity
5. ENPAC2003 quality
6. Smoothing benchmarks

## 1. Time the backends on your machine

1. Run `CHILMESH_RUN_BENCH=1 python scripts/benchmark.py`.
2. For the C++ column, run `pip install "chilmesh[cpp]"` (prebuilt wheel) or `pip install ./src/chilmesh_cpp` (source build).
3. For the Octave column, put `octave` on PATH and add `--matlab`.

`python -c "import chilmesh; print(chilmesh.backend_info())"` shows which backend is in use.

The harness gives each backend the same in-memory `(connectivity, points)` arrays. Compare the backends only on **Full init** and **Quality**: in the C++ column, "Fast init" builds the half-edge mesh without the adjacency tables, and "Peel only" is the rest of the full init. The C++ column times `chilmesh_cpp.full_init`, not the `edge_tables` and `peel_tables` functions that CHILmesh itself calls.

| Stage | What runs |
|---|---|
| Fast init | adjacency tables (Python); half-edge mesh only (C++) |
| Peel only | concentric layers |
| Full init | both |
| Quality | `signed_area` |

It does not time reading the fort.14 file or drawing, and it checks that `n_layers` is the same everywhere. Add `--mesh <file>` for your own mesh.

To time a whole read, meshes come through Valence:

```bash
# Set VALENCE_TOKEN first: export VALENCE_TOKEN=<your token>
python3 << 'PYTHON'
import time
from chilmesh import CHILmesh, registry

registry.download_mesh("EasternPacific_ENPAC2003.14", "enpac.14")
for layers in (False, True):
    start = time.perf_counter()
    CHILmesh.read_from_fort14("enpac.14", compute_layers=layers, compute_adjacencies=True)
    print(f"layers={layers}: {time.perf_counter() - start:.2f} s")
PYTHON
```

## 2. Compare with other mesh tools

`benchmarks/competitors/` holds the harness that runs CHILmesh and other mesh tools on the same files. Its [README](../benchmarks/competitors/README.md) lists the rules: one operation per comparison, fresh processes, checked output, and the conditions a result must meet before anyone may cite it.

## 3. Large meshes

On meshes of several million nodes the direct FEM smoother and the ADMESH truss stage run out of memory or time.

* `--max-elements N` skips both stages when a mesh has more than `N` elements. It also skips the backend comparison and the layer peel; adjacency build, quality and the angle-based smoother still report. `N=0` (default) runs every stage.
* `--fem-solver iterative` keeps the FEM stage above that limit. It uses a Jacobi-preconditioned MINRES solver (`direct_smoother(solver="iterative")`), which avoids the fill-in of the direct solver (#168).

The iterative path fixes the boundary by Dirichlet elimination: it removes the pinned degrees of freedom and solves the reduced system `K_ff x_f = -K_fp x_p`. The direct path uses a `kinf=1e12` penalty. With that penalty, the MINRES stopping rule would accept a visibly different mesh. With elimination, the result on WNAT_Hagen differs from the direct one by at most 1.9e-4 in x or y, or 3.8e-6 of the domain size.

## 4. Backend parity

The Python and C++ backends give the same adjacency tables and layers, bit for bit. `tests/test_backend_equivalence.py` and `tests/test_cpp_peel_wiring.py` check it, and a CI job repeats it on Linux, macOS and Windows.

The original MATLAB class (under GNU Octave) gives the same number of layers on these meshes:

| Mesh | Vertices | Elements | Layers in MATLAB, Python and C++ |
|---|--:|--:|--:|
| Baranja Hill (ADMESH v2) | 557 | 1,011 | 10 |
| Baranja Hill | 645 | 1,193 | 12 |
| Wetting/Drying test | 2,716 | 4,978 | 15 |
| Lake Erie (refined) | 5,095 | 9,688 | 20 |
| Lake Erie (5k) | 13,266 | 24,910 | 17 |
| Delaware Bay | 14,449 | 26,698 | 17 |
| Delaware Bay (h 100–20000) | 14,449 | 26,697 | 17 |
| Lake Michigan | 21,981 | 41,887 | 25 |
| WNAT_Hagen | 52,774 | 98,365 | 30 |
| Chesapeake Bay | 83,388 | 160,734 | 55 |
| Great Lakes | 132,162 | 250,905 | 46 |
| EasternPacific_ENPAC2003 | 272,913 | 531,680 | 75 |

<p align="center">
  <img src="gallery/mesh_concepts.png" alt="distance field vs medial axis vs skeleton vs layers" width="900">
  <br>
  <sub><em><strong>Figure 1.</strong> Distance is a scalar field; its ridge is the medial axis; the skeleton is a thinned discrete curve; layers are the concentric element bands CHILmesh peels. Definitions and algorithms: <a href="CONCEPTS.md">CONCEPTS.md</a>. Reproduce with <code>python scripts/illustrate_mesh_concepts.py</code>.</em></sub>
</p>

## 5. ENPAC2003 quality

Element and connectivity quality of the 531,680 mostly triangular elements:

| Metric | Value | Call |
|---|---:|---|
| Angular skew, mean / min | 0.875 / 0.15 | `elem_quality()` |
| Min interior angle, worst / per-element mean | 8.98° / 52.5° | `interior_angles()` |
| Aspect ratio, mean / min | 0.972 / 0.081 | `element_quality(metric='aspect_ratio')` |
| Irregular interior vertices (valence ≠ 6) | 3.9% | `adjacencies['Vert2Elem']` degree |
| Mean interior valence | 6.0 | - |

Skew and aspect ratio apply to triangles and quads. Valence regularity compares each interior vertex with its ideal degree (6 for triangles, 4 for quads), so it flags topological defects independent of geometry.

<p align="center">
  <img src="gallery/enpac2003_showcase.png?v=1" alt="EasternPacific_ENPAC2003 quality plot and distribution">
  <br>
  <sub><em><strong>Figure 2.</strong> EasternPacific_ENPAC2003. <code>plot_quality()</code> renders per-element skew quality; <code>plot_quality_histogram()</code> draws the matched-colormap distribution beneath. Reproduce with <code>python scripts/generate_enpac_showcase.py</code>.</em></sub>
</p>

## 6. Smoothing benchmarks

[`benchmarks/size_smoothing.md`](benchmarks/size_smoothing.md) compares `direct_smoother(size_fn=...)` and `angle_based_smoother(size_fn=...)` with their size-blind base on size error and element quality. Regenerate it with `python scripts/benchmark_size_smoothing.py`.
