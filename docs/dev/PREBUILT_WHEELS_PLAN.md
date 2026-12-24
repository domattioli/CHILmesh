# Prebuilt C++ Binary Wheels on PyPI

`chilmesh-cpp` is its own binary-wheel package on PyPI. The `chilmesh[cpp]` extra depends on it, so users need no compiler. The build and publish jobs are `.github/workflows/build-cpp-wheels.yml` and `.github/workflows/publish-cpp-wheels.yml`. Rust wheels are not planned; see [`docs/RUST_EVALUATION.md`](../RUST_EVALUATION.md).

Issues: [#229](https://github.com/domattioli/CHILmesh/issues/229), [#225](https://github.com/domattioli/CHILmesh/issues/225) (macOS/Windows runner billing), [#234](https://github.com/domattioli/CHILmesh/issues/234), #256.

## Distribution model

**Model A (chosen):** publish `chilmesh-cpp` as its own binary-wheel package, and add a `chilmesh[cpp]` extra that depends on it.

- `chilmesh` stays pure-Python. It is the default and fallback, so the sdist and uncovered platforms still work.
- `chilmesh[cpp]` pulls the prebuilt `chilmesh-cpp` binary. The backend is auto-selected at import.

**Model B (rejected):** bundle the C++ extension into the main `chilmesh` wheel.

- `chilmesh` itself would become a per-platform binary package.
- Its build backend would change to scikit-build-core, with a pure-Python sdist fallback.
- It couples the release cadence of the pure-Python reference to the compiled build matrix.
- Revisit it only if the two-package version sync of Model A proves painful.

## Phase 0: version contract (2026-10-02, #256)

- `chilmesh-cpp` graduated `0.6.0.dev0` to `0.6.0`; its `requires-python` raised to `>=3.10` to match `chilmesh`.
- **Compat pin:** `chilmesh` 2.0.x pairs with `chilmesh-cpp>=0.6.3,<0.7`, enforced by the `cpp` extra in the root `pyproject.toml`. Bump the pin and both versions together on any extension-API change. Release target: `chilmesh` 1.5.0 and `chilmesh-cpp` 0.6.0 on one GitHub release.
- Platforms: Linux x86_64, macOS x86_64 + arm64, Windows AMD64; CPython 3.10 to 3.14 (cibuildwheel 3.3.0; 3.1.0 made cp314 a default build target).
- The Intel macOS leg uses `macos-15-intel` because `macos-13` was retired by GitHub.

## Constraints

- pybind11 needs one wheel per platform and Python version.
- musllinux and Linux `aarch64` are deferred (emulated builds are slow) unless a consumer needs them.
- Validate against the installed wheel, from outside the repo tree. The `src/` source dir on `sys.path` gives a false-positive `CPP_AVAILABLE` (#163).
