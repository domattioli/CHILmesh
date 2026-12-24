# Testing CHILmesh

Guide for running, writing, and maintaining tests.

## Quick Start

```bash
# Install development dependencies
pip install -e ".[dev]"

# Run full test suite
pytest -v

# Run fast tests only (exclude slow fixtures)
pytest -m "not slow" -v

# Run specific test
pytest tests/test_smoothing.py::TestTriangleSmoother::test_fem_smoother_triangle_preserves_boundary -v
```

## Test Suite Overview

Run `pytest --collect-only -q` for the current test count.

- Full suite: `pytest -n auto`. CI runs this on every pull request and push.
- Quick local run: `pytest -n auto -m "not slow"` leaves out the `slow`-marked tests.

### Fixtures (Parametrized)

Most tests run against the built-in meshes through the `mesh` fixture in `conftest.py`.
`_fixture_names.py` lists the 5 meshes (`FIXTURE_NAMES`); the 4 triangle fixtures form
`TRI_FIXTURE_NAMES` for triangle-only parametrizations:

| Fixture | Type | Elements | Use Case |
|---------|------|---------:|----------|
| **annulus** | Triangle | 580 | Quick smoke tests |
| **donut** | Triangle | 276 | Geometry validation |
| **block_o** | Triangle | 5,214 | Largest bundled mesh |
| **structured** | Triangle | 660 | Regular grid |
| **quad_2x2** | Quad | 4 | Quad unit cases |

### Test Categories

- **Unit tests**: Core geometry, adjacency, skeletonization, smoothing
- **Integration tests**: Mesh I/O, ADMESH warmstart, layer validation, backend equivalence
- **Regression tests**: MATLAB parity, fixed-bug reproducers
- **Performance tests**: Determinism, edge-building speed

## Running Tests

### All tests
```bash
pytest -v
```

### Exclude slow tests
```bash
pytest -m "not slow" -v        # Skip slow-marked tests
pytest -k "not block_o" -v     # Skip tests on the block_o fixture
```

### Specific test class/function
```bash
pytest tests/test_smoothing.py::TestTriangleSmoother -v
pytest tests/test_smoothing.py::TestTriangleSmoother::test_fem_smoother_triangle_preserves_boundary -v
```

### With coverage
```bash
pytest --cov=src/chilmesh --cov-report=html tests/
# Open htmlcov/index.html
```

## Writing Tests

### TDD Workflow

1. **Write test first** — describe desired behavior
2. **Run test** — verify it fails (Red)
3. **Implement code** — make test pass (Green)
4. **Refactor** — improve clarity while tests pass

### Test Template

```python
import pytest
from chilmesh import examples

@pytest.mark.parametrize("name", ["annulus", "donut"])
def test_my_feature(name):
    """Describe what is being tested."""
    # Arrange. Tests share cached meshes: copy before you change one.
    m = getattr(examples, name)().copy()

    # Act
    areas = m.signed_area()

    # Assert
    assert len(areas) == m.n_elems, f"{len(areas)} areas for {m.n_elems} elements"

@pytest.mark.slow  # Mark slow tests
def test_expensive_operation():
    m = examples.block_o()
    assert m.n_layers > 0
```

### Assertions

- **Always include failure messages:**
  ```python
  assert quality > 0.3, f"quality {quality} below threshold"
  ```

- **Use parametrize for fixture variants:**
  ```python
  @pytest.mark.parametrize("name", ["annulus", "donut", "block_o"])
  def test_layers_consistent(name):
      m = getattr(examples, name)()
      assert m.n_layers > 0
  ```

- **Test MATLAB parity explicitly:**
  ```python
  def test_layer_count_matches_reference():
      m = examples.block_o()
      assert m.n_layers == 9, "layer count differs from the reference"
  ```

## Debugging Tests

### Print debug info
```bash
pytest -v -s tests/test_smoothing.py  # -s = do not capture stdout
```

### Drop into debugger on failure
```bash
pytest --pdb tests/test_smoothing.py  # Drops to (Pdb) on failure
```

### Run single test with verbose output
```bash
pytest -vv -s tests/test_smoothing.py::TestTriangleSmoother::test_fem_smoother_triangle_preserves_boundary
```

## Known Issues & Skipped Tests

Skips are environment- or geometry-conditional, not failures:
- **External MATLAB parity** (`test_peel_matlab_parity_external.py`): needs the `valence-domains` package and meshes that are not bundled. Run manually: `pip install valence-domains && CHILMESH_RUN_EXTERNAL_PARITY=1 pytest tests/test_peel_matlab_parity_external.py -v`
- **C++ backend equivalence** (`test_backend_equivalence.py`): skipped when `chilmesh_cpp` extension is not installed. Run `pip install "chilmesh[cpp]"` (prebuilt wheel) or `pip install ./src/chilmesh_cpp` (source build) to exercise these.
- **Geometry-conditional** (e.g. `test_spatial_indexing.py`): point-location cases that don't apply to holed fixtures (annulus/donut/block_o).

## CI & Release Gates

- **Test gate:** All tests must pass before PR merge
- **Coverage gate:** `--cov-fail-under=80` on pull requests and pushes
- **Timing tests:** a few tests assert wall-clock limits; `tests/perf_budget.py` widens them when `CI` is set

### CI Matrix Policy

Pull requests to `main` or `development` and pushes to `main` or `release/**` run the same matrix (issue #121): `ubuntu-latest × py{3.11, 3.13}` plus `{macos, windows}-latest × py3.13`, with `pytest -n auto -v` and coverage. The matrix runs the full suite, `slow` tests included. The `cpp-equivalence` and `rust-equivalence` jobs build each extension and run the parity tests. The `ci-gate` job passes only when every job passes.

The `build-and-smoke` job runs ubuntu-only and uses a `$RUNNER_TEMP`-based venv path that is OS-portable (works under any shell).

#### xdist worker semantics

`pytest -n auto` spawns one worker process per CPU. Each worker reimports `tests/conftest.py`, so the session-scope mesh cache (`_MESH_CACHE`) is per-worker — no cross-worker race, but each worker pays the `block_o` load once.

#### Runner cache hygiene

- `actions/setup-python` uses `check-latest: true` so a cached interpreter is replaced when GitHub publishes a newer patch release for the requested minor — `pip cache` still hits because `cache-dependency-path: pyproject.toml`.
- `MPLCONFIGDIR` is set to a per-run `$RUNNER_TEMP` subdir on every job. matplotlib's first-run font-cache build dominates macOS wall-clock; routing it to tmp keeps the cost predictable and prevents `$HOME` writes on shared runners.

Platform support claim: "All tests pass on Python 3.11 / 3.13 × Ubuntu / macOS / Windows."

## Troubleshooting

### "ModuleNotFoundError: No module named 'chilmesh'"
```bash
pip install -e .
```

### "RuntimeWarning: warm-start truss did not improve quality"
Expected behavior. ADMESH warmstart may return input unchanged if optimization fails. Not a test failure.

### Slow test execution
- Skip slow-marked tests: `pytest -m "not slow" -v`
- Skip block_o: `pytest -k "not block_o" -v`
- Run in parallel: `pytest -n auto`
- Meshes are cached in memory for one session, not between runs

### Flaky tests
Report with: **mesh name**, **fixture type**, **error message**, **reproduction steps**

Example:
```
Flaky: test_determinism on block_o
Error: median quality difference > tolerance
Reproducible: Run 10 times with seed=42
```

## Related

- Issue #110: Test suite holistic audit
- Issue #111: Test surface audit + upstream report
