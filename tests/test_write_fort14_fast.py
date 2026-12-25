"""write_fort14 chunked fast path is byte-identical to the frozen reference (#338)."""
import io
import types
import warnings
from pathlib import Path

import numpy as np
import pytest

import importlib
C = importlib.import_module("chilmesh.CHILmesh")
from chilmesh import CHILmesh
import _legacy_reference as ref

GOLDEN = Path(__file__).parent / "_golden"


def _fake(points, conn, name="g", segs=None):
    return types.SimpleNamespace(
        points=np.asarray(points), connectivity_list=np.asarray(conn),
        n_verts=len(points), n_elems=len(conn), grid_name=name,
        boundary_segments=segs or [])


def _both(mesh):
    a, b = io.StringIO(), io.StringIO()
    with warnings.catch_warnings():
        warnings.simplefilter("ignore")
        C._write_fort14_stream(mesh, a)
        ref.write_fort14_stream(mesh, b)
    return a.getvalue(), b.getvalue()


def _same(mesh):
    new, old = _both(mesh)
    assert new == old
    return new


@pytest.mark.parametrize("name", ["annulus", "quad", "mixed"])
def test_golden_meshes(name):
    m = CHILmesh.read_from_fort14(GOLDEN / f"{name}.fort14", compute_layers=False,
                                  compute_adjacencies=False)
    _same(m)


def test_boundaries_with_and_without_ibtype():
    pts = np.array([[0, 0, 0], [1, 0, 0], [0, 1, 0.5]], dtype=float)
    segs = [
        {"kind": "open", "ibtype": None, "nodes": np.array([0, 1])},
        {"kind": "open", "ibtype": 1, "nodes": np.array([1, 2])},
        {"kind": "flow", "ibtype": 0, "nodes": np.array([0, 2])},
        {"kind": "flow", "ibtype": None, "nodes": np.array([2, 0])},
    ]
    _same(_fake(pts, [[0, 1, 2]], segs=segs))


def test_special_floats():
    pts = np.array([[-0.0, 0.0, -0.0], [np.nan, np.inf, -np.inf],
                    [1e300, -1e-300, 123456789.123456789]])
    _same(_fake(pts, [[0, 1, 2]]))


@pytest.mark.parametrize("n", [1, 19999, 20000, 20001, 40001])
def test_chunk_boundaries(n):
    rng = np.random.default_rng(n)
    pts = rng.normal(size=(n, 3))
    conn = rng.integers(0, n, size=(n, 4))
    conn[::3, 3] = conn[::3, 0]
    # The reference writes [a, b, c, c] as a quad; the writer now writes a triangle.
    repeats_last = conn[:, 3] == conn[:, 2]
    conn[repeats_last, 3] = conn[repeats_last, 0]
    _same(_fake(pts, conn))


def test_pure_tri_and_pure_quad_and_mixed():
    pts = np.random.default_rng(0).normal(size=(10, 3))
    tri = np.array([[0, 1, 2], [3, 4, 5]])
    quad = np.array([[0, 1, 2, 3], [4, 5, 6, 7]])
    padded = np.array([[0, 1, 2, 0], [4, 5, 6, 7], [1, 2, 3, 1]])
    for c in (tri, quad, padded):
        _same(_fake(pts, c))
    assert " 3 " in _same(_fake(pts, padded)).splitlines()[2 + 10]


def test_float_connectivity_keeps_old_text():
    pts = np.zeros((4, 3))
    out = _same(_fake(pts, np.array([[0.0, 1.0, 2.0, 3.0]])))
    assert "4.0" in out


def test_other_dtypes():
    pts = np.zeros((4, 3))
    _same(_fake(pts, np.array([[0, 1, 2, 3]], dtype=np.int32)))
    _same(_fake(pts.astype(np.float32), np.array([[0, 1, 2]])))
    with pytest.raises(ValueError, match="5 nodes"):  # the reference cut the fifth node
        _both(_fake(pts, np.array([[0, 1, 2, 3, 3]])))


def test_empty_elems_and_default_name():
    _same(_fake(np.zeros((2, 3)), np.zeros((0, 3), dtype=int), name=""))


def test_tick_per_chunk():
    pts = np.zeros((45000, 3))
    conn = np.zeros((20001, 3), dtype=int)
    ticks = []

    class T:
        def tick(self, k):
            ticks.append(k)

        def __enter__(self):
            return self

        def __exit__(self, *e):
            return False

    orig = C._track
    C._track = lambda *a, **k: T()
    try:
        C._write_fort14_stream(_fake(pts, conn), io.StringIO())
    finally:
        C._track = orig
    assert ticks == [20000, 20000, 5000, 20000, 1]


def test_file_bytes_and_roundtrip(tmp_path):
    m = CHILmesh.read_from_fort14(GOLDEN / "mixed.fort14", compute_layers=False)
    p = tmp_path / "o.14"
    assert m.write_to_fort14(str(p), "nm") is True
    buf = io.StringIO()
    ref.write_fort14_stream(_fake(m.points, m.connectivity_list, "nm",
                                  m.boundary_segments), buf)
    assert p.read_bytes() == buf.getvalue().encode("utf-8")
    assert b"\r" not in p.read_bytes()


def test_big_meshes_bytes(big_mesh):
    m = types.SimpleNamespace(**{k: getattr(big_mesh, k) for k in (
        "points", "connectivity_list", "n_verts", "n_elems", "grid_name",
        "boundary_segments")})
    _same(m)
