<p align="center">
  <img src="docs/gallery/readme_pipeline_annulus.gif" alt="CHILmesh pipeline: peel layers, quality, truss, FEM smooth, peel layers" width="720">
</p>

<h1 align="center">CHILmesh</h1>

<p align="center">
  <strong>2D mesh I/O, layer peel, smoothing, and quality analysis for triangular, quadrilateral, and mixed-element hydrodynamic meshes.</strong>
</p>

<p align="center">
  <strong><a href="https://scholar.google.com/citations?user=IBFSkOcAAAAJ&hl=en">Dominik Mattioli</a><sup>1†</sup>, <a href="https://scholar.google.com/citations?user=mYPzjIwAAAAJ&hl=en">Ethan Kubatko</a><sup>2</sup></strong><br>
  <sup>†</sup>Corresponding author | <sup>1</sup>Unaffiliated | <sup>2</sup>Ohio State University (<a href="https://ceg.osu.edu/computational-hydrodynamics-and-informatics-laboratory"><img src="https://img.shields.io/badge/The%20CHIL-a7b1b7?labelColor=ba0c2f&logo=data:image/svg+xml;base64,PHN2ZyB4bWxucz0iaHR0cDovL3d3dy53My5vcmcvMjAwMC9zdmciIHZpZXdCb3g9IjAgMCAyNCAyNCI+PHJlY3QgeD0iNCIgeT0iMiIgd2lkdGg9IjE2IiBoZWlnaHQ9IjIwIiByeD0iNyIgZmlsbD0iI2ZmZmZmZiIvPjxyZWN0IHg9IjguNSIgeT0iNyIgd2lkdGg9IjciIGhlaWdodD0iMTAiIHJ4PSIzIiBmaWxsPSIjYmEwYzJmIi8+PC9zdmc+" alt="The CHIL"></a>)
</p>

<p align="center">
    <a href="https://pypi.org/project/chilmesh/"><img src="https://img.shields.io/pypi/v/chilmesh?logo=pypi&logoColor=white" alt="PyPI"></a>
    <a href="https://www.python.org/downloads/"><img src="https://img.shields.io/badge/python-3.11%2B-306998?logo=python&logoColor=FFD43B" alt="Python 3.11+"></a>
    <a href="https://github.com/domattioli/CHILmesh/actions/workflows/python-package.yml"><img src="https://img.shields.io/github/actions/workflow/status/domattioli/CHILmesh/python-package.yml?label=Tests&logo=github" alt="Tests"></a>
    <a href="https://github.com/domattioli/CHILmesh/issues"><img src="https://img.shields.io/github/issues/domattioli/CHILmesh.svg?color=orange" alt="Open issues"></a>
  <a href="https://doi.org/10.5281/zenodo.20263853"><img src="https://zenodo.org/badge/DOI/10.5281/zenodo.20263853.svg" alt="DOI"></a>
    <a href="https://github.com/domattioli/CHILmesh/blob/main/LICENSE"><img src="https://img.shields.io/badge/License-Apache%202.0-blue.svg?style=flat-square" alt="License"></a>
</p>

> **MATLAB users.** The Python library succeeds the original MATLAB code, which is no longer maintained ([`src/@CHILmesh/CHILmesh.m`](src/@CHILmesh/CHILmesh.m)). Run `pip install chilmesh` and call it through the `py.` bridge, for example `py.chilmesh.Mesh.read_from_fort14('ocean.14')`.

> **Python 3.10 is no longer supported.** CHILmesh 1.7.0 requires Python 3.11 or newer; 1.6.x stays installable on 3.10.

## Table of Contents

1. [Status & Roadmap](#1-status--roadmap)
2. [Installation](#2-installation)
3. [Quick start](#3-quick-start)
   - [The `.chil` container (experimental)](#3a-the-chil-container-experimental)
4. [Fetching meshes from Valence](#4-fetching-meshes-from-valence)
5. [Examples and CLI](#5-examples-and-cli)
6. [Limitations](#6-limitations)
7. [Documentation](#7-documentation)
8. [Citation](#8-citation)
9. [Contributing](#9-contributing)
10. [License](#10-license)

## 1. Status & Roadmap

**Current release: 2.0.0 (2026-12-25); see [CHANGELOG](CHANGELOG.md).** Version 2.0 changes some behavior of 1.x: follow the [upgrade steps](docs/DOWNSTREAM_MIGRATION_GUIDE.md#v200), or stay on `chilmesh<2`.

- **Now:** cover more of the files around an ADCIRC run, such as more edits in fort.15 and more wind formats ([#289](https://github.com/domattioli/CHILmesh/issues/289)).
- **Next:** tools that let AI assistants open, check, smooth and convert meshes ([#286](https://github.com/domattioli/CHILmesh/issues/286)); a GPU view for meshes with millions of elements ([#167](https://github.com/domattioli/CHILmesh/issues/167)).
- **Later:** the rest of the `.chil` format, with Valence links, UGRID export and binary storage ([#201](https://github.com/domattioli/CHILmesh/issues/201)); one ecosystem with <a href="https://github.com/domattioli/ADMESH"><img src="https://img.shields.io/pypi/v/admesh2D?label=ADMESH&color=9ae6b4&labelColor=2f855a" alt="ADMESH PyPI version"></a> and <a href="https://github.com/domattioli/QuADMESH"><img src="https://img.shields.io/pypi/v/quadmesh?label=QuADMESH&color=f5d0fe&labelColor=c026d3" alt="QuADMESH PyPI version"></a>.

<div align="right"><a href="#chilmesh"><sub>^ Back to top</sub></a></div>

## 2. Installation

```bash
pip install chilmesh             # PyPI, pure Python
pip install "chilmesh[cpp]"      # adds the prebuilt C++ backend
pip install "chilmesh[gpu]"      # adds the experimental GPU renderer
pip install "chilmesh[netcdf]"   # adds netCDF4 for NetCDF meshes, read_adcirc_output_nc and NetCDF hot start files
pip install "chilmesh[partition]" # adds pymetis for partition_mesh(method="metis")
```

Python 3.11 or newer. Prebuilt C++ wheels cover Linux x86_64, macOS (x86_64, arm64) and Windows x86_64; other platforms build from source (`pip install ./src/chilmesh_cpp`, needs a C++ toolchain and CMake). Check with `chilmesh.backend_info()`. Backend details: [`docs/ARCHITECTURE.md`](docs/ARCHITECTURE.md).

**File formats**

| Format | Read | Write |
|---|---|---|
| ADCIRC fort.14 mesh | `Mesh.read_from_fort14`, `read_fort14_raw` | `Mesh.write_to_fort14`, `write_fort14_raw` |
| ADCIRC fort.13 / fort.15 | `read_fort13`, `read_fort15` | `write_fort13`, `write_fort15`, `edit_fort15` (changes named values such as run length, time step, hot start flag and wind interval; the rest stays byte-identical) |
| ADCIRC output fort.61/62/63/64, maxele.63, maxvel.63 | `read_adcirc_output` | none |
| ADCIRC NetCDF output (`.nc`) | `read_adcirc_output_nc` (needs `[netcdf]`) | none |
| ADCIRC hot start fort.67 / fort.68 (binary) and fort.67.nc / fort.68.nc | `read_hotstart` (2D runs only; `.nc` needs `[netcdf]`; experimental parts are listed in the `chilmesh.hotstart_io` docstring) | none |
| ADCIRC fort.19 / fort.20 boundary forcing | `read_fort19`, `read_fort20` | `write_fort19`, `write_fort20` |
| ADCIRC fort.24 tidal potential | `read_fort24` | `write_fort24` |
| fort.22 best-track (ATCF) | `read_fort22_besttrack` | `write_fort22_besttrack` |
| fort.22 wind at mesh nodes (NWS 1, 2, 5) | `read_fort22_nodal` | `write_fort22_nodal` |
| fort.22 Fleet Numeric wind grid (NWS 3) | `read_fort22_fleet` | `write_fort22_fleet` |
| fort.22 control file for OWI wind (NWS 12) | `read_fort22_owi` | `write_fort22_owi` |
| OWI wind and pressure | `read_owi` | `write_owi` |
| SMS .2dm (with `NS` nodestrings) | `Mesh.read_from_2dm` | `Mesh.write_to_2dm` |
| Gmsh .msh | `Mesh.read_from_msh` | `write_msh` |
| SCHISM hgrid.gr3 | `Mesh.read_from_gr3` | `Mesh.write_to_gr3` |
| NetCDF mesh (`.nc`): UGRID 2D, or the mesh in ADCIRC output such as fort.63.nc | `Mesh.read_from_netcdf` (needs `[netcdf]`) | none |

Also: `color_nodes`, `color_edges` and `color_elements` (independent sets and matchings for graph algorithms and parallel loops), `partition_mesh` / `partition_report` (element partitioning), and `chilplotting.plot_field` (nodal results on the mesh).

<div align="right"><a href="#chilmesh"><sub>^ Back to top</sub></a></div>

## 3. Quick start

```python
import numpy as np
from chilmesh import Mesh

mesh = Mesh.read_from_fort14("ocean.14")          # ADCIRC grid, boundaries preserved
mesh.smooth_mesh(method="fem", acknowledge_change=True)
quality, angles, stats = mesh.elem_quality()      # per-element skew quality
elem = mesh.find_element(np.array([-75.2, 35.1]))  # KD-tree candidate search, then exact containment test
mesh.write_to_fort14("ocean_smoothed.14")
```

<div align="right"><a href="#chilmesh"><sub>^ Back to top</sub></a></div>

## 3a. The `.chil` container (experimental)

A `.chil` file is a zip archive that holds a `fort.14` and a JSON manifest with a SHA-256 for every member. The format is experimental (`format_version = 0`); see [`docs/CHIL_FORMAT.md`](docs/CHIL_FORMAT.md).

<!-- chil-example -->
```python
from chilmesh import CHILmesh, summary
from chilmesh.chil_io import validate_chil

mesh = CHILmesh.read_from_fort14("ocean.14")
mesh.save("ocean.chil", crs="EPSG:4326")      # crs is a label; coordinates are not changed
mesh2 = CHILmesh.load("ocean.chil")
report = validate_chil("ocean.chil")          # raises ChilFormatError if the archive is refused
print(report.crs, [p.name for p in report.parts])
print(summary("ocean.chil", deep=True)["verified"])
```

From the shell: `chilmesh validate ocean.chil` and `chilmesh summary ocean.chil --deep`.

<div align="right"><a href="#chilmesh"><sub>^ Back to top</sub></a></div>

## 4. Fetching meshes from Valence

Meshes come through Valence, a token-gated mesh service. Sign in with GitHub at https://valence-api.iqh766c2.workers.dev. A GitHub account at least 30 days old gets a token at once; it is shown once. A token allows 500 downloads per day (the count resets at midnight UTC) and expires after one year.

```bash
export VALENCE_TOKEN=<your token>
python - <<'EOF'
from chilmesh import registry
names = registry.list_meshes()
mesh = registry.fetch_mesh("Block_O.14")
EOF
```

Error classes and options: [`docs/API.md`](docs/API.md).

<div align="right"><a href="#chilmesh"><sub>^ Back to top</sub></a></div>

## 5. Examples and CLI

Run `python examples/01_quickstart.py` (four scripts in [`examples/`](examples/)), or use the CLI: `chilmesh info|summary|validate|convert|smooth|plot` (`python -m chilmesh` is equivalent; every subcommand takes `--help`). `info` and `convert` read fort.14 and `.2dm` files, and `convert` writes fort.14; use the Python API for the other formats.

<div align="right"><a href="#chilmesh"><sub>^ Back to top</sub></a></div>

## 6. Limitations

- Two-dimensional only. Vertices carry a z value, but topology, quality and smoothing operate in the plane.
- The default install is pure Python. The `[cpp]` extra adds the C++ backend for the adjacency tables and the layer peel; adjacency validation and the spatial index stay in Python.
- The GPU renderer is experimental, and Rust is frozen ([`docs/RUST_EVALUATION.md`](docs/RUST_EVALUATION.md)).
- FEM, angle-based and Laplacian smoothing do not change topology (the truss smoother can), and the size function can trade worst-element quality for size accuracy; further caveats are in [`docs/CONCEPTS.md`](docs/CONCEPTS.md).

<div align="right"><a href="#chilmesh"><sub>^ Back to top</sub></a></div>

## 7. Documentation

- [`docs/API.md`](docs/API.md): API reference, capabilities table, registry errors
- [`docs/ARCHITECTURE.md`](docs/ARCHITECTURE.md): adjacency tables, backends
- [`docs/BENCHMARK.md`](docs/BENCHMARK.md): how to time CHILmesh, and backend parity
- [`docs/CONCEPTS.md`](docs/CONCEPTS.md): layers, medial axis, skeleton; extra limitations
- [`tests/TESTING.md`](tests/TESTING.md): pytest markers and parity tests

<div align="right"><a href="#chilmesh"><sub>^ Back to top</sub></a></div>

## 8. Citation

[![Cite via Zenodo DOI](https://zenodo.org/badge/DOI/10.5281/zenodo.20263853.svg)](https://doi.org/10.5281/zenodo.20263853) [![QuADMESH Thesis](https://img.shields.io/badge/Thesis-QuADMESH-ba0c2f?style=flat-square&logo=book&logoColor=white&labelColor=cfd4d8)](https://github.com/user-attachments/files/19727573/QuADMESH__Thesis_Doc.pdf)

```bibtex
@software{mattioli_chilmesh,
  author = {Mattioli, Dominik O. and Kubatko, Ethan J.},
  title = {{CHILmesh}: a 2D mesh library for triangular, quadrilateral, and mixed-element grids},
  year = {2026}, publisher = {Zenodo}, version = {2.0.0},
  doi = {10.5281/zenodo.20263853}, url = {https://github.com/domattioli/CHILmesh}
}
@mastersthesis{mattioli2017quadmesh,
  author = {Mattioli, Dominik O.},
  title = {{QuADMESH+}: A Quadrangular ADvanced Mesh Generator for Hydrodynamic Models},
  school = {The Ohio State University}, year = {2017},
  url = {http://rave.ohiolink.edu/etdc/view?acc_num=osu1500627779532088}
}
```

The concept DOI above always resolves to the latest release. To cite version 1.5.0 exactly, use [10.5281/zenodo.23096013](https://doi.org/10.5281/zenodo.23096013). CHILmesh is a by-product of a project funded by Aquaveo at The Ohio State University in 2015-2017.

<div align="right"><a href="#chilmesh"><sub>^ Back to top</sub></a></div>

## 9. Contributing

Issues and pull requests at [github.com/domattioli/CHILmesh](https://github.com/domattioli/CHILmesh). Run `pytest -v` before opening a PR; markers and backend setup are in [`tests/TESTING.md`](tests/TESTING.md).

<div align="right"><a href="#chilmesh"><sub>^ Back to top</sub></a></div>

## 10. License

Licensed under the Apache License 2.0 (`LICENSE`). The original MATLAB code in `src/@CHILmesh/` and parts of `src/chilmesh/_vendor_admesh_truss.py` are MIT; see `NOTICE`. CHILmesh 1.9.0 and older keep the terms they were released with.
