# CHILmesh

Python library for 2D mesh I/O, layer peeling, smoothing and quality analysis. Layout, install and test commands, and related repositories are in [CONTRIBUTING.md](CONTRIBUTING.md); architecture is in [docs/ARCHITECTURE.md](docs/ARCHITECTURE.md).

## Hard rules

1. The pure-Python path must work without a C++ toolchain. The C++ backend is optional and falls back to Python.
2. Python 3.11 or newer.
3. Downstream repos (ADMESH, QuADMESH, SegmentAnyMesh, Valence clients) use the public API. Treat public API changes as breaking for them.
4. Meshes come through Valence machinery. Do not keep imported mesh copies (.grd, .14, entries .toml) in .scratch; fetch them via Valence.
