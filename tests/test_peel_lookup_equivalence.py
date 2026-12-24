"""#337: lookup-table _peel matches the frozen legacy peel exactly, dtype included."""
from __future__ import annotations

import types

import numpy as np
import pytest

import _legacy_reference as legacy
import chilmesh
from _fixture_names import FIXTURE_NAMES, _load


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


def _edit_nothing(tables):
    pass


def _edit_no_elem2edge(tables):
    del tables["Elem2Edge"]


def _edit_stale_elem2edge(tables):
    tables["Elem2Edge"][tables["Elem2Edge"] % 3 == 0] = 0


def _edit_deleted_edges(tables):
    tables["Edge2Vert"][::9] = -1


def _edit_opened_edges(tables):
    tables["Edge2Elem"][::7, 1] = -1


@pytest.mark.parametrize("edit", [_edit_nothing, _edit_no_elem2edge, _edit_stale_elem2edge,
                                  _edit_deleted_edges, _edit_opened_edges])
def test_peel_of_replaced_tables_matches_legacy(edit):
    """Callers can replace the tables; the peel must not depend on more of them than before."""
    mesh = _load("annulus").copy()  # the bundled mesh is shared between tests
    edit(mesh.adjacencies)
    mesh._peel()
    new = mesh.layers
    legacy.peel(mesh)
    for key in mesh.layers:
        assert [a.tolist() for a in new[key]] == [b.tolist() for b in mesh.layers[key]], key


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
