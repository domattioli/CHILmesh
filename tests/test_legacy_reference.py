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
        _same(legacy.element_quality(mesh, metric), mesh.element_quality(metric))
    ids = np.arange(0, mesh.n_elems, 3)
    _same(legacy.element_quality(mesh, "aspect_ratio", ids),
          mesh.element_quality("aspect_ratio", ids))


def check_adjacency(mesh):
    a, b = mesh.copy(), mesh.copy()
    legacy.build_adjacencies(a, True)
    b._build_adjacencies(True)
    assert a.type == b.type and a.n_edges == b.n_edges
    _same(a.connectivity_list, b.connectivity_list)
    assert a.adjacencies.keys() == b.adjacencies.keys()
    for k, va in a.adjacencies.items():
        vb = b.adjacencies[k]
        if k == "EdgeMap":
            assert va._map == vb._map and va._next_id == vb._next_id
        elif isinstance(va, dict):
            assert va == vb
        else:
            _same(va, vb)
    legacy.validate_adjacencies(a)
    live.CHILmesh._validate_adjacencies(b)


def check_peel(mesh):
    a, b = mesh.copy(), mesh.copy()
    legacy.peel(a)
    b._peel()
    assert a.n_layers == b.n_layers
    assert a.layers.keys() == b.layers.keys()
    for k in a.layers:
        assert len(a.layers[k]) == len(b.layers[k])
        for x, y in zip(a.layers[k], b.layers[k]):
            _same(x, y)


def check_reader(path):
    lines = Path(path).read_text(encoding="utf-8").splitlines(keepends=True)
    n_elems, n_verts = (int(t) for t in lines[1].split()[:2])
    ids_a, ids_b = [], []
    pa, ia = legacy.read_fort14_points(lines, 2, n_verts, ids_a)
    pb, ib = live._read_fort14_points(lines, 2, n_verts, ids_b)
    _same(pa, pb)
    assert ia == ib and ids_a == ids_b
    nid = np.fromiter(map(int, ids_b), np.int64, len(ids_b))
    _, _, pos = live._plan_ids(nid, "fort.14")
    for p in (pos, None):
        ea, eb = [], []
        ca, ja = legacy.read_fort14_connectivity(lines, ia, n_elems, n_verts, p, ea)
        cb, jb = live._read_fort14_connectivity(lines, ib, n_elems, n_verts, p, eb)
        _same(ca, cb)
        assert ja == jb and ea == eb


def check_writer(mesh):
    sa, sb = io.StringIO(), io.StringIO()
    fa = legacy.write_fort14_stream(mesh, sa)
    fb = live._write_fort14_stream(mesh, sb)
    assert sa.getvalue().encode() == sb.getvalue().encode()
    assert fa == fb


def check_plot_edges(mesh, monkeypatch):
    got = []
    monkeypatch.setattr(cp, "plot_edge", lambda m, edges, **k: got.append(np.asarray(edges)))
    monkeypatch.setattr(cp, "axis_chilmesh", lambda *a, **k: None)
    import matplotlib
    matplotlib.use("Agg")
    cp.plot(mesh)
    _same(legacy.plot_wireframe_edges(mesh), got[0])
    ids = np.arange(0, mesh.n_elems, 2)
    got.clear()
    cp.plot(mesh, elem_ids=ids)
    _same(legacy.plot_wireframe_edges(mesh, ids), got[0])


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

    def test_writer(self, name):
        check_writer(_load(name))

    def test_plot_edges(self, name, monkeypatch):
        check_plot_edges(_load(name), monkeypatch)


@pytest.mark.parametrize("path", FILES, ids=lambda p: p.name)
class TestFiles:
    def test_reader(self, path):
        check_reader(path)

    def test_all(self, path, monkeypatch):
        m = CHILmesh.read_from_fort14(
            path, compute_layers=False, compute_adjacencies=True)
        check_quality(m)
        check_adjacency(m)
        check_peel(m)
        check_writer(m)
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

    def test_writer(self, big_mesh):
        check_writer(big_mesh)

    def test_plot_edges(self, big_mesh, monkeypatch):
        check_plot_edges(big_mesh, monkeypatch)
