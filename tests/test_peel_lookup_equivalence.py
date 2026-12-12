"""#337: lookup-table _peel matches the frozen legacy peel exactly, dtype included."""
from __future__ import annotations

import types

import numpy as np
import pytest

import _legacy_reference as legacy
import chilmesh
from _fixture_names import FIXTURE_NAMES, _load


def _force_python(mesh):
    mesh._peel_cpp = lambda: False


@pytest.mark.parametrize("name", FIXTURE_NAMES)
def test_peel_matches_legacy(name, monkeypatch):
    monkeypatch.setenv("CHILMESH_BACKEND", "python")
    mesh = _load(name)
    mesh._peel_cpp = lambda: False
    mesh._peel()
    new = mesh.layers
    n_new = mesh.n_layers
    legacy.peel(mesh)
    assert mesh.n_layers == n_new
    assert set(new) == set(mesh.layers)
    for key in new:
        assert len(new[key]) == len(mesh.layers[key])
        for a, b in zip(new[key], mesh.layers[key]):
            assert a.dtype == b.dtype
            np.testing.assert_array_equal(a, b)


def test_cpp_version_uses_metadata(monkeypatch):
    import importlib.metadata as md

    monkeypatch.setattr(md, "distribution", lambda n: types.SimpleNamespace(version="9.9.9"))
    assert chilmesh._cpp_version(types.SimpleNamespace()) == "9.9.9"
    assert chilmesh._cpp_version(types.SimpleNamespace(__version__="1.2.3")) == "1.2.3"


def test_cpp_version_fallback(monkeypatch):
    import importlib.metadata as md

    def boom(n):
        raise md.PackageNotFoundError(n)

    monkeypatch.setattr(md, "distribution", boom)
    assert chilmesh._cpp_version(types.SimpleNamespace()) == "unknown"
