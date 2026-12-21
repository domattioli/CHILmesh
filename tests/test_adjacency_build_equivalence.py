"""#336: _build_adjacencies / _validate_adjacencies match the frozen reference."""
from __future__ import annotations

import numpy as np
import pytest

from chilmesh import CHILmesh
import _legacy_reference as ref
import _reference_1_10 as ref110


def _bare(conn, pts):
    m = CHILmesh(np.array(conn, copy=True), np.array(pts, copy=True),
                 compute_layers=False, compute_adjacencies=False,
                 build_spatial_indices=False)
    m._cpp_init = None
    return m


def _pts(n):
    rng = np.random.default_rng(0)
    return np.column_stack([rng.random(n), rng.random(n), np.zeros(n)])


CASES = {
    "tri": (np.array([[0, 1, 2], [0, 2, 3], [3, 2, 4]]), 5),
    "quad": (np.array([[0, 1, 2, 3], [1, 4, 5, 2]]), 6),
    "mixed": (np.array([[0, 1, 2, 0], [0, 2, 3, 4], [4, 3, 5, 4]]), 6),
    # edge (1,2) shared by three triangles
    "nonmanifold": (np.array([[0, 1, 2], [1, 2, 3], [1, 2, 4]]), 5),
    # vertex 5 unused
    "isolated": (np.array([[0, 1, 2], [0, 2, 3]]), 6),
}


def _assert_same(a, b):
    assert a.type == b.type
    assert a.n_edges == b.n_edges
    assert a._adjacency_backend == b._adjacency_backend
    assert list(a.adjacencies) == list(b.adjacencies)
    A, B = a.adjacencies, b.adjacencies
    assert A["Elem2Vert"] is a.connectivity_list
    for k in ("Edge2Vert", "Elem2Edge", "Edge2Elem"):
        assert A[k].dtype == B[k].dtype, k
        assert A[k].shape == B[k].shape, k
        assert np.array_equal(A[k], B[k]), k
    assert np.array_equal(A["Elem2Vert"], B["Elem2Vert"])
    assert A["EdgeMap"]._next_id == B["EdgeMap"]._next_id
    assert list(A["EdgeMap"]._map.items()) == list(B["EdgeMap"]._map.items())
    for key in A["EdgeMap"]._map:
        assert all(type(x) is int for x in key)
    for k in ("Vert2Edge", "Vert2Elem"):
        assert list(A[k]) == list(B[k]), k
        for v in A[k]:
            assert A[k][v] == B[k][v]
            assert type(v) is int
            assert all(type(x) is int for x in A[k][v])


def _compare(conn, pts, validate=True):
    new = _bare(conn, pts)
    old = _bare(conn, pts)
    new._build_adjacencies(validate=validate)
    ref110.build_adjacencies(old, validate=validate)
    _assert_same(new, old)
    return new


@pytest.mark.parametrize("name", list(CASES))
def test_small_cases_match_reference(name):
    conn, n = CASES[name]
    _compare(conn, _pts(n))


def test_validate_false_builds():
    conn, n = CASES["tri"]
    m = _compare(conn, _pts(n), validate=False)
    assert "Edge2Vert" in m.adjacencies


def test_bundled_meshes_match_reference(mesh):
    _compare(mesh.connectivity_list, mesh.points)


def test_big_meshes_match_reference(big_mesh):
    _compare(big_mesh.connectivity_list, big_mesh.points)


def test_axis0_fallback_matches_reference(monkeypatch):
    """Force the overflow fallback (n_verts**2 > int64) and compare."""
    import sys
    mod = sys.modules["chilmesh.CHILmesh"]
    conn, n = CASES["mixed"]
    monkeypatch.setattr(mod, "_ADJ_KEY_LIMIT", 1)
    _compare(conn, _pts(n))


def _corrupt_cases(m):
    A = m.adjacencies
    yield "Vert2Edge has", lambda: A["Vert2Edge"].pop(0)
    yield "Invalid edge ID", lambda: A["Vert2Edge"][0].add(10**6)
    yield "not endpoint of edge", lambda: A["Vert2Edge"][0].add(
        next(e for e in range(m.n_edges) if 0 not in A["Edge2Vert"][e]))
    yield "is not a set", lambda: A["Vert2Elem"].__setitem__(0, [0])
    yield "Invalid element ID", lambda: A["Vert2Elem"][0].add(10**6)


@pytest.mark.parametrize("idx", range(5))
def test_corruption_same_assertion_text(idx):
    conn, n = CASES["tri"]
    new = _compare(conn, _pts(n))
    old = _compare(conn, _pts(n))
    fn_new = list(_corrupt_cases(new))[idx][1]
    fn_old = list(_corrupt_cases(old))[idx][1]
    fn_new(); fn_old()
    with pytest.raises(AssertionError) as e_old:
        ref.validate_adjacencies(old)
    with pytest.raises(AssertionError) as e_new:
        new._validate_adjacencies()
    assert str(e_new.value) == str(e_old.value)
