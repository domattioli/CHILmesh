# Rust Backend Evaluation

> Evaluated on 2026-07-14 with Python 3.11.15 on Linux. This page gives the outcome, not the timings; run the harness in section 6 to measure on your own machine.

Rust does not beat C++ on any measured operation, and no Python functionality should move to Rust for speed. Full init in Rust takes less time than in Python and more than in C++. The Rust backend is frozen (2026-07-14): it stays output-equivalent and gets no further development (see `src/chilmesh_core/STATUS.md`).

## 1. What already exists

- **Crate:** `src/chilmesh_core/` (PyO3 + `ndarray` + `numpy`). It exposes a `RustMesh` class with I/O (`fort.14`/`.2dm`), `build_adjacencies`, `skeletonize`, `compute_quality`, adjacency getters, vertex/element queries, and `add_element`/`remove_element`.
- **Python wrapper:** `src/chilmesh/backends/rust_backend.py` (`RUST_AVAILABLE`, `full_init`).
- **Selection:** `chilmesh.backend_info()` reports `rust` when the extension is importable and exposes `RustMesh`.
- **CI:** the `rust-equivalence` job (`.github/workflows/python-package.yml`) builds the crate with `maturin`, asserts the backend is active, and runs the cross-backend equivalence suite.

---

## 2. Methodology

All three backends were built from source. Every backend runs the same operation on the same in-memory `(connectivity, points)` arrays. No fort.14 parse happens inside the timed region. The harness is the committed `scripts/benchmark.py`.

**Terminology.** The layer decomposition is the **layer peel** (*onion peeling*). The backend extension method is still named `skeletonize()` (#187, #223).

- **Build:** Rust uses `maturin build --release` (crate profile: `opt-level=3`, `lto=true`, `codegen-units=1`). C++ uses `pip wheel ./src/chilmesh_cpp` (scikit-build-core + pybind11, `Release`).
- **Correctness gate:** `tests/test_backend_equivalence.py`, **76/76 pass**. The Rust build under test is output-correct: layer counts, layer-member sets, `bEdgeIDs`, edge ordering, and signed areas all match Python.
- **Meshes:** the repo's bundled fixtures (`donut`, `annulus`, `Block_O`).

---

## 3. Measured results

Each comparison used the median of 5–7 runs on every fixture.

- **Full init** (adjacency build plus layer peel): C++ is the fastest, then Rust, then Python. The distance between Rust and C++ grows with mesh size. `n_layers` is the same in all three on every mesh.
- **Vertex-edge lookup** (one `get_vertex_edges` call): before the fix (§4.1) Rust was far slower than C++ and Python, and its cost grew with mesh size, so the cause was a scaling defect and not a constant overhead. After the fix the query is O(1) and on par with both. Equivalence still holds (76/76 tests pass).

---

## 4. Findings

### 4.1 Queries were slow because of an algorithmic defect, now fixed

The cause was in the shipped crate:

1. `RustMesh.get_vertex_edges` (`src/chilmesh_core/lib.rs`) called `adjacency::to_edge2vert(&self.connectivity)` on **every call**.
2. That call rebuilt the entire canonical edge list (O(n_elems), with allocation).
3. The method then scanned **all** edges linearly (O(n_edges)).
4. Each lookup therefore cost O(n_elems + n_edges).
5. C++ and Python cache a `Vert2Edge` adjacency and answer in O(1). This is why the Rust query time tracked mesh size.

The fix has two parts:

1. `build_adjacencies` now precomputes the vertex→edge index once, from the same `to_edge2vert` source, so output stays bit-identical.
2. `get_vertex_edges` returns the cached row in O(1), and `set_connectivity` invalidates the cache.

### 4.2 The backends differ in internal topology, not in output

- **Python** is the reference. It uses flat numpy arrays (`Edge2Vert`, `Elem2Edge`, `Edge2Elem`), dict adjacencies (`Vert2Edge`, `Vert2Elem`), and an `EdgeMap` hash.
- **C++** uses a **half-edge (DCEL)** structure (`src/chilmesh_cpp/src/halfedge.*`).
- **Rust** uses a **quad-edge** structure (Guibas–Stolfi 1985; four directed edges per undirected edge).

All three produce **bit-identical** layers, adjacency tables, and signed areas. `tests/test_backend_equivalence.py` guards that equivalence.

The quad-edge choice was an explicit experiment (`.planning/008-DECISION.md`). It tested whether a different topology structure would scale better than the flat and half-edge representations. The measurements show that it does not beat the C++ half-edge backend.

That result, and the cost of maintaining a second compiled backend, are why the backend is frozen.

---

## 5. Could Rust replace Python anywhere to improve performance?

No. A functionality is a candidate only if it meets three conditions:

1. It is currently pure Python with **no** C++ acceleration.
2. It is perf-critical.
3. Rust would plausibly win at it.

| Functionality | Today | Perf-critical? | Would Rust replacing Python win? | Verdict |
|---|---|---|---|---|
| adjacency / layer-peel / signed-area / vertex queries | Python **+ C++** (+ Rust) | yes | C++ already replaces Python and beats Rust; Rust adds nothing | **No; C++ owns this** |
| FEM smoother (`method='fem'`, direct + iterative) | Python → `scipy.sparse` `spsolve` / MINRES | yes at scale | the solve is already in compiled SuiteSparse/LAPACK; Rust would reimplement a sparse solver; huge effort, unlikely to beat, high risk | **No** |
| angle-based smoother | Python, numpy-vectorized | moderate | numpy batch ops are already near-C; Rust gain marginal | **No** |
| ADMESH warm-start truss | Python, numpy-vectorized | at scale | force loop is vectorized; any win is marginal and better placed in the existing C++ backend | **Marginal; prefer C++** |
| fort.14/.13/.15 + gmsh I/O | Python | no (I/O-bound) | parse time is rarely the bottleneck; Rust I/O exists in the crate but shows no measured win | **No** |
| spatial indexing (point-location / NN; planned Phase 5) | not implemented | would be | greenfield, so no incumbent to beat; a *fair* Rust candidate on merit | **Only open niche, but see below** |
| topology mutations (split/swap/merge/collapse, #94) | Python | moderate | quad-edge `splice` gives O(1) local edits (the feasibility doc's strongest argument); the crate has `add_element`/`remove_element` stubs | **Compiled backend could help; but C++ half-edge is the vehicle** |

The only open niches are spatial indexing and topology-mutation `splice`. Even there, the sensible vehicle is the existing C++ half-edge backend, which is ahead on the shared core, bit-identical, and in CI.

### 5.1 Default backend and opt-in: can Rust replace Python as the default?

No. Points for and against:

- Both compiled backends are opt-in. A plain `pip install chilmesh` from PyPI ships pure Python only ([#229](https://github.com/domattioli/CHILmesh/issues/229)). C++ has prebuilt wheels (`pip install "chilmesh[cpp]"`). Rust needs a Rust toolchain (`maturin build …`).
- Auto-selection already prefers Rust over Python when Rust is built. `backend_info()` (`src/chilmesh/__init__.py`) picks the fastest *available* backend in the order C++ → Rust → Python, and it honors `CHILMESH_BACKEND`. A user who has not opted into C++ already gets Rust *if the Rust extension is present*. That user gets pure Python only because the wheel ships nothing compiled.
- A compiled default needs prebuilt wheels, and those should carry the faster backend, which is C++.
- Rust has one distribution advantage: maturin builds an `abi3` wheel, so a *single* wheel per platform works across Python 3.8+. The pybind11 C++ extension needs a wheel per Python version. That does not outweigh a slower hot path.

Pure Python stays the default and fallback: it needs no compiler, runs everywhere, and is the reference every backend is validated against.

The crate, its `rust-equivalence` CI job, the equivalence tests, and the benchmark harness all stay. The backend is not kept in lockstep as the Python API grows.

---

## 6. Reproduce

```bash
python -m venv .venv && source .venv/bin/activate
pip install -e ".[dev]" maturin

# C++ backend
pip wheel ./src/chilmesh_cpp -w wheelhouse --no-deps
pip install --force-reinstall --no-deps wheelhouse/chilmesh_cpp-*.whl

# Rust backend
maturin build --release --manifest-path src/chilmesh_core/Cargo.toml --out wheelhouse
pip install --force-reinstall --no-deps wheelhouse/chilmesh_core-*.whl

# confirm all three, then measure
python -c "import chilmesh; print(chilmesh.backend_info())"   # -> ['cpp','rust','python']
python -m pytest tests/test_backend_equivalence.py -q         # 76 passed
CHILMESH_RUN_BENCH=1 python scripts/benchmark.py --mesh src/chilmesh/data/Block_O.14 --repeats 5
```

Run backend imports from a directory **outside** the repo, or install non-editable wheels. Then `chilmesh_cpp` and `chilmesh_core` resolve to the built extensions and not to the `src/` source dirs on `sys.path` (the namespace-stub shadowing noted in #163).
