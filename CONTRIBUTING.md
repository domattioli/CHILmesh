# Contributing to CHILmesh

Architecture and adjacency invariants are in
[docs/ARCHITECTURE.md](docs/ARCHITECTURE.md) and
[docs/ADJACENCY_STRUCTURES.md](docs/ADJACENCY_STRUCTURES.md).

## Repo shape

```
src/chilmesh/                Python package (import name chilmesh)
  ├── *.py                   Pure Python modules
  └── backends/              Python wrappers for the optional compiled backends
src/chilmesh_cpp/             C++ extension (optional, separate package chilmesh-cpp)
tests/                        pytest suite, parametrized over fixtures
  └── benchmarks/            Benchmark tests
benchmarks/competitors/       Competitor benchmark harness
docs/                         Reference documentation
```

## Set up a dev environment

Python 3.11 or newer:

```bash
git clone https://github.com/domattioli/CHILmesh.git
cd CHILmesh
python -m venv .venv
source .venv/bin/activate      # (Windows: .venv\Scripts\activate)
pip install -e ".[dev]"
```

The `[dev]` extra installs pytest, pytest-cov, pytest-xdist, build, twine and
netCDF4, as declared in `pyproject.toml`.

This setup gives the pure-Python backend only. The C++ backend is a separate,
optional package. Install the prebuilt wheel or build it from source (needs a
C++ toolchain and CMake):

```bash
pip install "chilmesh[cpp]"      # prebuilt wheel
pip install ./src/chilmesh_cpp   # source build
```

`chilmesh.backend_info()` shows which backends are available.

## Run the tests

Full suite:

```bash
pytest -v
```

Fast subset (excludes the largest fixture, `block_o`):

```bash
pytest -k 'not block_o' -v
```

Coverage:

```bash
pytest --cov=src/chilmesh tests/
```

Most tests are parametrized over five bundled fixtures: `annulus`, `donut`,
`structured` and `block_o` (triangles; `block_o` is the largest) and `quad_2x2`
(quads).

## Branch policy (STRICT)

**All development must happen on the `development` branch.**

- **Do not create ephemeral branches.** Check out `development`
  (`git checkout development`) before you start.
- **Never push directly to `main`.** All changes flow through a PR:
  `development → main` (rolling PR #194).
- Open a PR on `development`, pass CI, merge to `main` only via PR squash-merge
  or rebase-merge. Delete the branch after merge.

## Commit discipline

- Format: `<type>: <imperative summary>`, where type ∈
  {`fix`, `feat`, `docs`, `chore`, `refactor`, `test`}.
- Each commit should be a single logical change.
- Example: `fix: correct edge orientation in skeletonization` or
  `feat: add Hausdorff distance metric`.
- No `wip`, `fixup!`, `squash!`, or `tmp` prefixes on commits that will land
  on `main`.

## Issue → fix workflow

1. Open an issue with reproduction steps (pytest output, file references, Python
   version). Use the [issue templates](.github/ISSUE_TEMPLATE/).
2. Land the fix on `development`, referencing the issue number.
3. Close the issue with one-line evidence (test run, commit SHA, or link to PR).

## Type hints and code quality

- Public API functions must have type hints.
- Internal helpers should have type hints where they clarify intent.
- To check types, run `pip install mypy` and then `mypy src/chilmesh`. The `[dev]` extra does not install mypy, and CI does not run it.
- Comments explain *why*, not *what*.

## Testing before push

- Run `pytest -v`, or at least the fast subset `pytest -k 'not block_o'`.
- Check that no secrets are in your diff (`git diff --cached | grep -E 'token|secret|key'`).
- Ensure no `.pyc`, `.egg-info`, or `.venv` files are staged.

## When in doubt

- [docs/ARCHITECTURE.md](docs/ARCHITECTURE.md) has the architecture and the layerization boundary.
- [tests/TESTING.md](tests/TESTING.md) has test markers, backend setup, and parity tests.

## Related repositories

ADMESH (generator; owns `fort.14` reference and `admesh.Mesh`, see ADMESH ADR-001), QuADMESH (quad preparation and tri-to-quad), Valence (mesh registry; `chilmesh.registry` client), SegmentAnyMesh (selection on top of CHILmesh).
