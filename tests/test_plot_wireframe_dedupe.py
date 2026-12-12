"""plot() wireframe draws each edge once (#339). Oracle: tests/_legacy_reference."""
from pathlib import Path

import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt
import numpy as np
import pytest
from matplotlib.collections import LineCollection

from chilmesh import CHILmesh, examples
from tests import _legacy_reference as ref

GOLDEN = Path(__file__).parent / "_golden"


def _load(name):
    return CHILmesh.read_from_fort14(GOLDEN / name)


MESHES = {
    "tri": examples.annulus,
    "quad": examples.quad_2x2,
    "structured": examples.structured,
    "mixed": lambda: _load("mixed.fort14"),
}


def _seg_set(lc):
    out = set()
    for s in lc.get_segments():
        a, b = tuple(map(float, s[0])), tuple(map(float, s[1]))
        out.add(tuple(sorted((a, b))))
    return out


def _expected(mesh, elem_ids):
    edges = ref.plot_wireframe_edges(mesh, elem_ids)
    uniq = np.unique(edges)
    ev = mesh.edge2vert(uniq)
    pts = mesh.points[:, :2]
    exp = {tuple(sorted((tuple(map(float, pts[a])), tuple(map(float, pts[b])))))
           for a, b in ev}
    return len(uniq), exp


@pytest.mark.parametrize("name", list(MESHES))
@pytest.mark.parametrize("subset", [False, True])
def test_wireframe_unique_edges(name, subset):
    mesh = MESHES[name]()
    ids = np.arange(0, mesh.n_elems, 2) if subset else None
    fig, ax = mesh.plot(elem_ids=ids)
    lcs = [c for c in ax.collections if isinstance(c, LineCollection)]
    assert len(lcs) == 1
    n, exp = _expected(mesh, ids)
    assert len(lcs[0].get_segments()) == n
    assert _seg_set(lcs[0]) == exp
    plt.close(fig)


def test_wireframe_scalar_elem():
    mesh = examples.annulus()
    fig, ax = mesh.plot(elem_ids=3)
    lc = [c for c in ax.collections if isinstance(c, LineCollection)]
    assert len(lc) == 1
    assert len(lc[0].get_segments()) == 3
    plt.close(fig)


def test_plot_edge_keeps_one_segment_per_id():
    mesh = examples.annulus()
    ids = np.array([0, 0, 1])
    fig, ax = mesh.plot_edge(ids)
    assert len(ax.collections[-1].get_segments()) == 3
    plt.close(fig)


def test_wireframe_big_mesh(big_mesh):
    fig, ax = big_mesh.plot()
    lc = [c for c in ax.collections if isinstance(c, LineCollection)]
    assert len(lc) == 1
    n, exp = _expected(big_mesh, None)
    assert len(lc[0].get_segments()) == n
    assert _seg_set(lc[0]) == exp
    plt.close(fig)
