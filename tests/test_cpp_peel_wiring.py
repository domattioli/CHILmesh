"""CHILmesh routes the layer peel through the C++ backend when it is selected.

The C++ path must give the same ``layers`` (bit-identical, sorted int64
arrays) and ``n_layers`` as the pure-Python peel. ``CHILMESH_BACKEND=python``
forces the Python peel; boundary-type seeding always uses Python.
"""
from __future__ import annotations

import types

import numpy as np
import pytest

from chilmesh import CHILmesh, examples
from chilmesh.backends import cpp_backend
from chilmesh.backends.cpp_backend import CPP_AVAILABLE

from _fixture_names import FIXTURE_NAMES

pytestmark = pytest.mark.skipif(
    not (CPP_AVAILABLE and hasattr(cpp_backend._cpp, "edge_tables")),
    reason="chilmesh_cpp 0.6.3 or newer not built")

KEYS = ("OE", "IE", "OV", "IV", "bEdgeIDs")


def _mixed():
    # 3x2 vertex grid: one quad plus two triangles (padded with first vertex).
    pts = np.array([[0, 0], [1, 0], [2, 0], [0, 1], [1, 1], [2, 1]], dtype=float)
    conn = np.array([[0, 1, 4, 3], [1, 2, 5, 1], [1, 5, 4, 1]])
    return pts, conn


def _source(name):
    if name == "mixed":
        return _mixed()
    mesh = getattr(examples, name)()
    return mesh.points.copy(), mesh.connectivity_list.copy()


def _build(monkeypatch, backend, pts, conn):
    monkeypatch.setenv("CHILMESH_BACKEND", backend)
    return CHILmesh(connectivity=conn.copy(), points=pts.copy())


@pytest.mark.parametrize("name", FIXTURE_NAMES + ["mixed"])
def test_cpp_peel_matches_python(monkeypatch, name):
    pts, conn = _source(name)
    _assert_backends_agree(monkeypatch, pts, conn, name)
    assert _build(monkeypatch, "cpp", pts, conn).n_layers > 0


def _assert_backends_agree(monkeypatch, pts, conn, name):
    py = _build(monkeypatch, "python", pts, conn)
    cpp = _build(monkeypatch, "cpp", pts, conn)
    assert py._peel_backend == py._adjacency_backend == "python"
    assert cpp._peel_backend == cpp._adjacency_backend == "cpp"
    for key in ("Elem2Vert", "Edge2Vert", "Elem2Edge", "Edge2Elem"):
        a, b = np.asarray(py.adjacencies[key]), np.asarray(cpp.adjacencies[key])
        assert a.dtype == b.dtype, key
        np.testing.assert_array_equal(a, b, err_msg=f"{name} {key}")
    for key in ("Vert2Edge", "Vert2Elem"):
        assert py.adjacencies[key] == cpp.adjacencies[key], key
    assert py.adjacencies["EdgeMap"]._map == cpp.adjacencies["EdgeMap"]._map
    assert cpp.n_layers == py.n_layers
    for key in KEYS:
        assert len(cpp.layers[key]) == py.n_layers
        for i in range(py.n_layers):
            a, b = py.layers[key][i], cpp.layers[key][i]
            assert a.dtype == b.dtype, (key, i)
            np.testing.assert_array_equal(a, b, err_msg=f"{name} {key}[{i}]")


def _date_line_strip():
    """Rows of vertices around the globe, closed across the date line, in tenths of a degree.

    CHILmesh does not take these for degrees. The last triangles of a row look
    clockwise in plane coordinates, so the constructor turns them, and they then
    run the same way as their neighbours along shared edges.
    """
    nx, ny = 24, 7
    lon, lat = np.meshgrid(-180 + 15.0 * np.arange(nx), 10.0 * np.arange(ny))
    ids = np.arange(nx * ny).reshape(ny, nx)
    a, b = ids[:-1], np.roll(ids, -1, axis=1)[:-1]
    c, d = np.roll(ids, -1, axis=1)[1:], ids[1:]
    conn = np.concatenate([np.stack([a, b, c], -1).reshape(-1, 3), np.stack([a, c, d], -1).reshape(-1, 3)])
    return 10 * np.c_[lon.ravel(), lat.ravel()], np.random.default_rng(5).permutation(conn)


def _loose_and_deleted():
    pts, conn = _date_line_strip()
    conn[[3, 40]] = -1
    return np.r_[pts, [[5.0, 90.0]]], conn


def _fan():
    n = 300  # one vertex on every element: more edges than a short scan covers
    t = np.linspace(0, 2 * np.pi, n, endpoint=False)
    i = np.arange(n)
    return np.r_[[[0.0, 0.0]], np.c_[np.cos(t), np.sin(t)]], np.c_[np.zeros(n, int), i + 1, (i + 1) % n + 1]


ANY_TABLE = {
    "date line": _date_line_strip,
    "deleted rows": _loose_and_deleted,
    "fan": _fan,
    # three triangles share edge (0, 1)
    "non-manifold": lambda: (np.array([[0, 0], [1, 0], [0.5, 1], [0.5, -1], [0.5, 2]], dtype=float),
                             np.array([[0, 1, 2], [1, 0, 3], [0, 1, 4]])),
    # both elements lie on the same side of edge (0, 1)
    "overlap": lambda: (np.array([[0, 0], [1, 0], [0.5, 1], [0.5, 2]], dtype=float),
                        np.array([[0, 1, 2], [0, 1, 3]])),
    # a closed surface has no boundary edge, so no layer
    "closed": lambda: (np.array([[0, 0], [2, 0], [1, 2], [1, 1]], dtype=float),
                       np.array([[0, 1, 2], [0, 1, 3], [1, 2, 3], [2, 0, 3]])),
}


@pytest.mark.parametrize("dtype", [np.int32, np.int64])
@pytest.mark.parametrize("name", list(ANY_TABLE))
def test_cpp_takes_any_element_table(monkeypatch, name, dtype):
    pts, conn = ANY_TABLE[name]()
    _assert_backends_agree(monkeypatch, pts, conn.astype(dtype), name)


def test_date_line_strip_has_edges_in_one_direction():
    pts, conn = _date_line_strip()
    conn = CHILmesh(connectivity=conn, points=pts, compute_layers=False).connectivity_list
    sides = np.stack([conn, np.roll(conn, -1, axis=1)], -1).reshape(-1, 2)
    assert len(np.unique(sides, axis=0)) < len(sides)


def test_id_outside_the_mesh_goes_to_python():
    conn = np.array([[0, 1, 2], [1, 3, 2]])
    assert cpp_backend.edge_tables(conn, 4) is not None
    assert cpp_backend.edge_tables(conn, 3) is None


def test_old_extension_goes_to_python(monkeypatch):
    pts, conn = _mixed()
    monkeypatch.setattr(cpp_backend, "_cpp", types.SimpleNamespace(__version__="0.6.1"))
    mesh = _build(monkeypatch, "cpp", pts, conn)
    assert mesh._adjacency_backend == mesh._peel_backend == "python" and mesh.n_layers == 1


@pytest.mark.parametrize("build", ["fast_init", "full_init"])
@pytest.mark.parametrize("bad, error", [([-1, -1, -1], IndexError), ([0, 1, 4], IndexError),
                                        ([0, 1, 1], ValueError)])
def test_direct_call_rejects_bad_ids(build, bad, error):
    pts = np.array([[0, 0], [1, 0], [1, 1], [0, 1]], dtype=float)
    with pytest.raises(error):
        getattr(cpp_backend, build)(pts, np.array([[0, 1, 2], bad], dtype=np.int32))


def test_full_init_visits_each_side_of_a_hub_once():
    # Matching sides by a scan over all edges of the hub took minutes at this size.
    n = 200_000
    t = np.linspace(0, 2 * np.pi, n, endpoint=False)
    i = np.arange(n)
    mesh = cpp_backend.full_init(np.r_[np.c_[np.cos(t), np.sin(t)], [[0.0, 0.0]]],
                                 np.c_[i, (i + 1) % n, np.full(n, n)])
    assert mesh.n_edges == 2 * n and mesh.n_layers == 1


def test_seeded_peel_stays_python(monkeypatch):
    pts, conn = _source("annulus")
    mesh = _build(monkeypatch, "cpp", pts, conn)
    mesh.boundary_segments = [{"kind": "flow", "ibtype": 0,
                               "nodes": np.unique(mesh.adjacencies["Edge2Vert"][
                                   mesh.adjacencies["Edge2Elem"][:, 1] == -1])}]
    mesh.peel_layers(seed_ibtypes=[0])
    assert mesh._peel_backend == "python"
    assert mesh.n_layers > 0
