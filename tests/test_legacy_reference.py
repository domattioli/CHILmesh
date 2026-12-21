"""Self-test: the frozen legacy copies reproduce the live implementations.

Run on the bundled meshes, the golden fort.14 files and (when
``CHILMESH_BIG_MESH_DIR`` is set) three large meshes.
"""
from __future__ import annotations

import io
from pathlib import Path

import numpy as np
import pytest

import _legacy_reference as legacy
import _reference_1_10 as ref110
from _fixture_names import FIXTURE_NAMES, _load
from chilmesh import CHILmesh
import sys
import chilmesh.CHILmesh  # noqa: F401
live = sys.modules["chilmesh.CHILmesh"]
import chilmesh.chilplotting as cp

GOLDEN = Path(__file__).parent / "_golden"
GOLDEN_FILES = [GOLDEN / f"{n}.fort14" for n in ("quad", "mixed", "annulus")]
GOLDEN_FILES = [p for p in GOLDEN_FILES if p.is_file()]
DATA = Path(live.__file__).parent / "data"
FILES = sorted(DATA.glob("*.14")) + GOLDEN_FILES


def _same(a, b):
    a, b = np.asarray(a), np.asarray(b)
    assert a.dtype == b.dtype
    assert a.shape == b.shape
    assert np.array_equal(a, b)


def check_quality(mesh):
    for metric in ("aspect_ratio", "min_angle", "max_angle"):
        _same(ref110.element_quality(mesh, metric), mesh.element_quality(metric))
        for ids in (None, 0, [0, mesh.n_elems - 1], np.arange(0, mesh.n_elems, 3)):
            _same(ref110.element_quality(mesh, metric, ids),
                  mesh.element_quality(metric, ids))


def check_adjacency(mesh):
    a, b = mesh.copy(), mesh.copy()
    ref110.build_adjacencies(a, True)
    b._build_adjacencies(True)
    assert a.type == b.type and a.n_edges == b.n_edges
    _same(a.connectivity_list, b.connectivity_list)
    assert list(a.adjacencies.keys()) == list(b.adjacencies.keys())
    for k, va in a.adjacencies.items():
        vb = b.adjacencies[k]
        if k == "EdgeMap":
            assert list(va._map.items()) == list(vb._map.items())
            assert all(type(x) is int for key in va._map for x in key)
            assert all(type(x) is int for key in vb._map for x in key)
            assert va._next_id == vb._next_id
        elif isinstance(va, dict):
            assert list(va.keys()) == list(vb.keys())
            for kk in va:
                assert type(kk) is int
                assert type(va[kk]) is type(vb[kk]) is set
                assert kk in vb and va[kk] == vb[kk]
                assert all(type(x) is int for x in va[kk])
                assert all(type(x) is int for x in vb[kk])
        else:
            _same(va, vb)
    legacy.validate_adjacencies(a)
    live.CHILmesh._validate_adjacencies(b)


def check_peel(mesh):
    a, b = mesh.copy(), mesh.copy()
    legacy.peel(a)
    b._peel()
    assert a._peel_backend == "python"
    assert a.n_layers == b.n_layers
    assert list(a.layers.keys()) == list(b.layers.keys())
    for k in a.layers:
        assert len(a.layers[k]) == len(b.layers[k])
        for x, y in zip(a.layers[k], b.layers[k]):
            _same(x, y)


def _read_both(lines, i, n_elems, n_verts, use_pos=True):
    """Run legacy and live point and connectivity parsers; compare or compare errors."""
    ids_a, ids_b = [], []
    pa, ia = legacy.read_fort14_points(lines, i, n_verts, ids_a)
    pb, ib = live._read_fort14_points(lines, i, n_verts, ids_b)
    _same(pa, pb)
    assert ia == ib and ids_a == ids_b
    nid = np.fromiter(map(int, ids_b), np.int64, len(ids_b))
    ra = legacy.plan_ids(nid, "fort.14")
    rb = live._plan_ids(nid, "fort.14")
    assert (ra[0] is None) == (rb[0] is None)
    if ra[0] is not None:
        _same(ra[0], rb[0])
    assert (ra[1] is None) == (rb[1] is None)
    if ra[1] is not None:
        _same(ra[1], rb[1])
    assert ra[2] == rb[2]
    first = None
    for p in (rb[2], None):
        ea, eb = [], []
        err = []
        out = []
        for fn, e in ((legacy.read_fort14_connectivity, ea),
                      (live._read_fort14_connectivity, eb)):
            try:
                out.append(fn(lines, ia, n_elems, n_verts, p, e))
                err.append(None)
            except Exception as exc:  # compare type and message
                out.append(None)
                err.append((type(exc).__name__, str(exc)))
        assert err[0] == err[1]
        assert ea == eb
        if p is rb[2]:
            first = err[0]
        if err[0] is None:
            _same(out[0][0], out[1][0])
            assert out[0][1] == out[1][1]
    return first


def check_reader(path):
    lines = Path(path).read_text(encoding="utf-8").splitlines(keepends=True)
    n_elems, n_verts = (int(t) for t in lines[1].split()[:2])
    assert _read_both(lines, 2, n_elems, n_verts) is None


def check_writer(mesh, tmp_path=None):
    sa, sb = io.StringIO(), io.StringIO()
    fa = legacy.write_fort14_stream(mesh, sa)
    fb = live._write_fort14_stream(mesh, sb)
    assert sa.getvalue().encode() == sb.getvalue().encode()
    assert fa == fb
    if tmp_path is not None:  # the public file writer must give the same bytes
        out = Path(tmp_path) / "out.14"
        import warnings
        with warnings.catch_warnings():
            warnings.simplefilter("ignore")
            mesh.write_to_fort14(str(out))
        assert out.read_bytes() == sa.getvalue().encode()


def check_plot_edges(mesh, monkeypatch):
    import matplotlib
    matplotlib.use("Agg")
    import matplotlib.pyplot as plt
    got = []
    monkeypatch.setattr(cp, "plot_edge", lambda m, edges, **k: got.append(np.asarray(edges)))
    monkeypatch.setattr(cp, "axis_chilmesh", lambda *a, **k: None)
    try:
        cp.plot(mesh)
        _same(np.unique(legacy.plot_wireframe_edges(mesh)), got[0])  # #339: deduped
        ids = np.arange(0, mesh.n_elems, 2)
        got.clear()
        cp.plot(mesh, elem_ids=ids)
        _same(np.unique(legacy.plot_wireframe_edges(mesh, ids)), got[0])
    finally:
        plt.close("all")


def test_chunk_constant():
    assert legacy._PROGRESS_CHUNK == live._PROGRESS_CHUNK


@pytest.mark.parametrize("name", FIXTURE_NAMES)
class TestBundled:
    def test_quality(self, name):
        check_quality(_load(name))

    def test_adjacency(self, name):
        check_adjacency(_load(name))

    def test_peel(self, name):
        check_peel(_load(name))

    def test_writer(self, name, tmp_path):
        check_writer(_load(name), tmp_path)

    def test_plot_edges(self, name, monkeypatch):
        check_plot_edges(_load(name), monkeypatch)


@pytest.mark.parametrize("path", FILES, ids=lambda p: p.name)
class TestFiles:
    def test_reader(self, path):
        check_reader(path)

    def test_all(self, path, monkeypatch, tmp_path):
        m = CHILmesh.read_from_fort14(
            path, compute_layers=False, compute_adjacencies=True)
        check_quality(m)
        check_adjacency(m)
        check_peel(m)
        check_writer(m, tmp_path)
        check_plot_edges(m, monkeypatch)


@pytest.mark.slow
class TestBig:
    def test_reader(self, big_mesh_path):
        check_reader(big_mesh_path)

    def test_quality(self, big_mesh):
        check_quality(big_mesh)

    def test_adjacency(self, big_mesh):
        check_adjacency(big_mesh)

    def test_peel(self, big_mesh):
        check_peel(big_mesh)

    def test_writer(self, big_mesh, tmp_path):
        check_writer(big_mesh, tmp_path)

    def test_plot_edges(self, big_mesh, monkeypatch):
        check_plot_edges(big_mesh, monkeypatch)


def _fort14(node_ids, elems, n_verts=None):
    rows = [f"{nid} {float(k)} {float(k) * 2} 1.0" for k, nid in enumerate(node_ids)]
    erows = [f"{eid} {len(v)} " + " ".join(str(x) for x in v) for eid, v in elems]
    head = ["synthetic\n", f"{len(elems)} {len(node_ids)}\n"]
    return head + [r + "\n" for r in rows + erows]


SYNTHETIC = {
    "dense": ([1, 2, 3, 4], [(1, [1, 2, 3]), (2, [1, 3, 4])]),
    "sparse": ([10, 20, 30, 50], [(5, [10, 20, 30]), (7, [10, 30, 50])]),
    "permuted": ([3, 1, 4, 2], [(2, [3, 1, 4]), (1, [1, 4, 2])]),
    "float_tokens": ([1, 2, 3, 4], [(1, ["1.0", "2.0", "3.0"]), (2, [1, "3.0", 4])]),
    "mixed_tri_quad": ([1, 2, 3, 4, 5], [(1, [1, 2, 3]), (2, [1, 3, 4, 5])]),
    "bad_unknown_sparse": ([10, 20, 30, 50], [(5, [10, 20, 31])]),
    "bad_out_of_range": ([1, 2, 3, 4], [(1, [1, 2, 9])]),
    "bad_zero": ([1, 2, 3, 4], [(1, [0, 2, 3])]),
}


@pytest.mark.parametrize("case", sorted(SYNTHETIC))
def test_reader_synthetic(case):
    ids, elems = SYNTHETIC[case]
    lines = _fort14(ids, elems)
    err = _read_both(lines, 2, len(elems), len(ids))
    assert (err is not None) == case.startswith("bad_")
    if err:
        assert "node id" in err[1]


def test_reader_duplicate_node_id():
    nid = np.array([1, 2, 2, 4])
    msgs = []
    for fn in (legacy.plan_ids, live._plan_ids):
        with pytest.raises(live._MeshIdError) as ei:
            fn(nid, "fort.14")
        msgs.append(str(ei.value))
    assert msgs[0] == msgs[1]


def test_peel_oracle_vs_cpp_backend(monkeypatch):
    """Under CHILMESH_BACKEND=cpp the live code uses C++; the oracle stays Python."""
    from chilmesh.backends.cpp_backend import CPP_AVAILABLE
    if not CPP_AVAILABLE:
        pytest.skip("chilmesh_cpp not built")
    monkeypatch.setenv("CHILMESH_BACKEND", "cpp")
    m = CHILmesh.read_from_fort14(
        DATA / "annulus_200pts.fort.14", compute_layers=True)
    if getattr(m, "_peel_backend", None) != "cpp":
        pytest.skip("C++ backend not selected for this mesh")
    check_adjacency(m)
    a = m.copy()
    legacy.peel(a)
    assert a._peel_backend == "python"
    b = m.copy()
    b._peel()
    assert b._peel_backend == "cpp"
    assert a.n_layers == b.n_layers
    for k in a.layers:
        for x, y in zip(a.layers[k], b.layers[k]):
            _same(x, y)
