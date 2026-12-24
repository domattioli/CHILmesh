# Distance, medial axis, skeleton, layers: four related, distinct constructs

These four terms are routinely conflated (CHILmesh named its layerization
routine `_peel` in #187 and #221; `skeletonize()` is reserved for the real skeleton). They form a chain in which each derives
from the one before, but they are **not** interchangeable. This note fixes the
vocabulary used throughout CHILmesh and explains the differences at a high,
algorithmic, and mathematical level.

> See also: the four-panel figure `docs/gallery/mesh_concepts.png`
> (`scripts/illustrate_mesh_concepts.py`) and the ownership decision in
> [#221](https://github.com/domattioli/CHILmesh/issues/221).

## Quick reference

| Construct | What it is | Output type | Common synonyms | CHILmesh |
|---|---|---|---|---|
| **Distance field** | scalar: distance from each interior point to the boundary | continuous field over the domain | distance transform, EDT, wall distance, `d(x)`; *signed* variant = SDF | not yet (roadmap; lives in ADMESH for generation) |
| **Medial axis** | the ridge of the distance field: centers of maximal inscribed disks | continuous 1-D curve/graph (the domain's "spine") | MAT (medial axis transform), symmetric axis, grassfire locus | not directly |
| **Skeleton** | a 1-wide, connectivity-preserving thinning of the shape | discrete 1-px / 1-element curve | thinning, morphological skeleton, centerline | `skeletonize()`; reserved, medial-axis only (#223, unimplemented) |
| **Layers** | the mesh's elements grouped into concentric bands peeled boundary-inward | partition of elements (integer layer index) | onion peeling, concentric layering, advancing-front layers | `peel_layers()` / `_peel()` → `.layers`, `.n_layers` |

The chain: **distance is a field → its ridge is the medial axis → the skeleton
is a thinned discrete approximation of that ridge → layers are concentric bands
of which the innermost approximate the medial region.**

## Distance field

- **High level.** A scalar `d(x)` defined everywhere inside the domain: how far
  is `x` from the nearest boundary point. Signed variant (SDF) is negative
  outside, positive inside (or vice versa).
- **Math.** `d(x) = min_{b ∈ ∂Ω} ‖x − b‖`. The SDF additionally carries the sign
  of inside/outside.
- **Algorithm.** Exact Euclidean distance transform (EDT), or the Fast Marching
  / Eikonal solution of `‖∇d‖ = 1`. `O(n)`–`O(n log n)` on a grid.
- **Note.** In this ecosystem a *domain* distance/SDF (pre-mesh, drives element
  size during generation) belongs to **ADMESH**, not CHILmesh (#221).

## Medial axis

- **High level.** The shape's central spine: the set of points that are
  equidistant from two or more nearest boundary points. Equivalently, the
  centers of all maximal inscribed disks.
- **Math.** `MA(Ω) = { x ∈ Ω : |argmin_{b ∈ ∂Ω} ‖x − b‖| ≥ 2 }`. It coincides
  with the **ridge set of the distance field** (where `∇d` is discontinuous).
  The *medial axis transform* (MAT) pairs each axis point with its inscribed
  radius `d(x)`: enough to reconstruct the shape exactly.
- **Algorithm.** Distance-ridge detection, Voronoi-diagram of the boundary
  sampling, or the grassfire (wavefront-collision) model.
- **Why it differs from the skeleton.** The medial axis is a *geometric* object
  defined by the continuous shape; it can be sensitive to tiny boundary
  perturbations (spurious branches) and need not be a clean 1-pixel curve.

## Skeleton

- **High level.** A *thinned* version of the shape: repeatedly shave the
  boundary inward, but never remove anything whose removal would break the
  shape's connectivity, until nothing more can be shaved. What remains is a
  1-wide connected curve.
- **Math.** A subset `S ⊆ Ω` that is **homotopy-equivalent** to `Ω` (same
  connectivity / holes) and is locally thin (width 1). Produced by removing
  *simple points*: points whose deletion preserves topology, until the result
  is idempotent.
- **Algorithm.** Iterative morphological thinning (e.g. Zhang–Suen): each pass
  deletes simple boundary points; repeat until a pass changes nothing.
- **Skeleton vs. medial axis.** Both are 1-D "central" descriptors and are often
  used interchangeably, but they are produced by different procedures and can
  differ: the medial axis is the exact distance ridge (may branch to every
  corner); the skeleton is whatever a topology-preserving thinning leaves
  behind (cleaner, connected by construction). See panels 2 vs 3 of the figure.

## Layers (layerization)

- **High level.** Take the actual mesh and peel it like an onion: the outermost
  ring of boundary-touching elements is layer 0, the next ring in is layer 1,
  and so on until no elements remain. Every element gets a layer index.
- **Math.** Define the layer index `ℓ(e)` of element `e` as the iteration at
  which it is peeled, where each iteration removes **all** elements currently
  adjacent to the (receding) boundary. `n_layers = max_e ℓ(e) + 1`. This is a
  *quantized, mesh-discrete analogue of the distance field*, `ℓ(e)` tracks
  graph-distance-to-boundary in elements, not Euclidean distance.
- **Algorithm.** CHILmesh `_peel()`:
  vectorized boundary-ring removal. Each layer reads only the rows next to its
  frontier, so the cost follows the mesh size, not the layer count. It stores
  `OE`/`IE`/`OV`/`IV` (outer/inner elements and vertices) per layer. `OV` and `IV` are sorted by id; `paths_on_outer_vertices` gives the ring in order.
- **Why it is not skeletonization.** Layerization removes **every** boundary
  element each pass with no topology test, so the active set shrinks to empty
  and the output is a full *partition into bands*. Skeletonization removes
  **only** elements whose deletion preserves connectivity, so the active set
  shrinks to a thin *spine* and stops there.

## The two mesh operations: `_peel` vs `skeletonize`

Both are iterative inward peels on the same mesh; the **peel rule** is the only
difference.

| | `_peel()` | `skeletonize()` |
|---|---|---|
| Peel rule | remove **all** current boundary elements each pass | remove only **removable** (connectivity-preserving) boundary elements |
| Topology | not preserved (peels through to nothing) | preserved (homotopy-equivalent thinning) |
| Terminates when | no elements remain (empty) | no element can be removed without disconnecting → the medial spine remains |
| Output | layer index per element; concentric bands | skeleton elements + the peel order that produced them |
| Discrete analogue of | the distance field (banded) | the medial axis (thinned) |

So `skeletonize()` *mimics* the peel machinery (peel, record, repeat until
you cannot peel), but with the **skeletonization peel** (drop only simple,
topology-safe elements) rather than the **peel** (drop the whole ring).

## Synonyms seen in the wild

- Distance field ≈ distance transform ≈ EDT ≈ wall distance ≈ `d(x)`; signed → SDF.
- Medial axis ≈ MAT ≈ symmetric axis ≈ (loosely) "topological skeleton".
- Skeleton ≈ thinning ≈ morphological skeleton ≈ centerline.
- Layers ≈ onion peeling ≈ concentric layering ≈ advancing-front layers ≈
  (the historical CHILmesh misnomer) "skeletonization".

When in doubt: **what is the input and what is the output?** A *domain* in,
a *field* out → distance. A field's ridge → medial axis. A topology-preserving
1-wide thinning → skeleton. A *mesh* in, an *integer band per element* out →
layers.


---

## Limitations moved from the README

- **Longitudes are plane coordinates, except at the date line.** Areas are in square degrees. An element whose corners look like degrees and span more than 315 in x, and that would overlap its neighbours in the plane, is taken to cross the date line (a mesh with only such wide elements is read as plane): areas, angles, quality, centroids, spatial queries, plots, coloring and partitions handle it. Smoothing, `MutableMesh` edits, `score_mesh` and `plot_edges` with bare edges raise `ValueError`. Plots draw such an element past the last longitude, not across the map. An element that encloses a pole, or a wide one that touches it, has no right shape in longitude and latitude: the mesh loads and peels with one `UserWarning` that names these elements, their area, angles, quality and centroid are wrong, edits and smoothing raise, and a filled plot leaves out the ones around the pole. Bounding boxes, `match_nodes` and the functions with `crs="cartesian"` use the stored numbers.
- **The layer peel is not a medial axis, skeleton or distance transform.** See the definitions above.
- **The size function can trade worst-element quality for size accuracy.** On the 1.5.0 benchmark it lowers the mean size error by 4% to 20% but can lower the minimum aspect ratio, for example 0.614 → 0.453 on Test_Case_2 with FEM. Its two strength constants were tuned on the same meshes ([`benchmarks/size_smoothing.md`](benchmarks/size_smoothing.md)).
- **The .2dm format keeps only part of the boundary records.** `save('mesh.2dm')` then `read_from_2dm` keeps topology and the boundary node lists, as `NS` nodestrings. The segment kind (open or flow) and the IBTYPE are lost, and coordinates are written with 10 decimals ([#228](https://github.com/domattioli/CHILmesh/issues/228)).
- **FEM, angle-based and Laplacian smoothing do not change topology.** Their quality gains come from vertex moves only. The ADMESH truss smoother is triangle-only and can change the triangulation. Topological repair is the separate mutation API.
