"""Tests for element coloring (spec 005 US2), node and edge coloring."""
from itertools import combinations

import numpy as np
import pytest
from scipy.spatial import Delaunay

import chilmesh
from chilmesh import CHILmesh, check_coloring, color_edges, color_elements, color_nodes
from chilmesh.coloring import _misra_gries

BUNDLED = ["annulus", "donut", "block_o", "structured", "quad_2x2"]


def _neighbors(mesh):
    v2e = mesh.adjacencies["Vert2Elem"]
    out = []
    for e, row in enumerate(mesh.connectivity_list):
        s = set()
        for v in set(int(x) for x in row):
            s |= v2e[v]
        s.discard(e)
        out.append(s)
    return out


def _assert_valid(mesh):
    col = color_elements(mesh)
    nb = _neighbors(mesh)
    for e, s in enumerate(nb):
        assert all(col.colors[m] != col.colors[e] for m in s)
    assert col.n_colors <= max(len(s) for s in nb) + 1
    assert check_coloring(mesh, col)
    return col


def test_single_element():
    pts = np.array([[0, 0, 0], [1, 0, 0], [0, 1, 0]], float)
    m = CHILmesh(connectivity=np.array([[0, 1, 2]]), points=pts)
    col = color_elements(m)
    assert col.n_colors == 1 and col.colors.tolist() == [0]


def test_mixed_mesh():
    pts = np.array([[0, 0, 0], [1, 0, 0], [1, 1, 0], [0, 1, 0], [2, 0, 0]], float)
    m = CHILmesh(connectivity=np.array([[0, 1, 2, 3], [1, 4, 2, 1]]), points=pts)
    col = _assert_valid(m)
    assert col.n_colors == 2


def test_deterministic():
    m = chilmesh.examples.donut()
    assert np.array_equal(color_elements(m).colors, color_elements(m).colors)


def test_check_coloring_detects_bad():
    m = chilmesh.examples.donut()
    assert not check_coloring(m, np.zeros(m.n_elems, dtype=int))
    assert not check_coloring(m, np.zeros(3, dtype=int))


@pytest.mark.parametrize("name", BUNDLED)
def test_all_bundled_meshes(name):  # SC-003
    _assert_valid(getattr(chilmesh.examples, name)())


def test_deleted_rows_after_merge():
    """merge_elements leaves a row of -1; coloring must skip it."""
    pts = np.array([[0, 0, 0], [1, 0, 0], [1, 1, 0], [0, 1, 0]], float)
    mesh = CHILmesh(connectivity=np.array([[0, 1, 2], [0, 2, 3]]), points=pts)
    chilmesh.MutableMesh(mesh).merge_elements(0, 1)
    assert check_coloring(mesh, color_elements(mesh))


# --- nodes and edges -------------------------------------------------------


def _assert_nodes(mesh, by="edge"):
    col = color_nodes(mesh, by=by)
    c = col.colors
    if by == "edge":
        pairs = mesh.adjacencies["Edge2Vert"]
    else:
        pairs = np.array([p for row in mesh.connectivity_list
                          for p in combinations(sorted({int(v) for v in row if v >= 0}), 2)])
    assert (c[pairs[:, 0]] != c[pairs[:, 1]]).all()
    ids = np.concatenate(col.groups())
    assert np.array_equal(np.sort(ids), np.arange(mesh.n_verts))
    return col


def _assert_edges(mesh, graph):
    col = color_edges(mesh, graph=graph)
    table = np.asarray(mesh.adjacencies["Edge2Vert" if graph == "nodes" else "Edge2Elem"])
    live = (table >= 0).all(axis=1)
    assert ((col.colors >= 0) == live).all()
    for g in col.groups():  # a matching: nothing appears twice
        assert len(g) and len(np.unique(table[g])) == 2 * len(g)
    degree = np.bincount(table[live].ravel()).max() if live.any() else 0
    assert col.n_colors <= degree + 1
    return col


@pytest.mark.parametrize("name", BUNDLED)
def test_nodes_and_edges_of_bundled_meshes(name):
    mesh = getattr(chilmesh.examples, name)()
    assert _assert_nodes(mesh).n_colors <= 6  # planar, smallest-last order
    _assert_nodes(mesh, by="element")
    _assert_edges(mesh, "nodes")
    _assert_edges(mesh, "elements")


@pytest.mark.parametrize("seed", range(12))
def test_random_triangulations(seed):
    rng = np.random.default_rng(seed)
    p = rng.random((int(rng.integers(3, 300)), 2))
    mesh = CHILmesh(connectivity=Delaunay(p).simplices, points=np.c_[p, np.zeros(len(p))])
    assert _assert_nodes(mesh).n_colors <= 6
    _assert_edges(mesh, "nodes")
    assert _assert_edges(mesh, "elements").n_colors <= 4


@pytest.mark.parametrize("seed", range(40))
def test_edge_colors_stay_in_vizings_bound_on_dense_graphs(seed):
    """Meshes rarely reach the hard cases of the method, random graphs do."""
    rng = np.random.default_rng(seed)
    n = int(rng.integers(2, 25))
    pairs = [e for e in combinations(range(n), 2) if rng.random() < rng.choice([0.2, 0.6, 1.0])]
    rng.shuffle(pairs)
    pairs = [tuple(int(v) for v in e) for e in pairs]
    colors = _misra_gries(pairs)
    ends = [(v, c) for e, c in zip(pairs, colors) for v in e]
    assert len(set(ends)) == len(ends)
    if pairs:
        assert max(colors) <= np.bincount(np.ravel(pairs)).max()


def test_quad_corners_conflict_only_by_element():
    pts = np.array([[0, 0, 0], [1, 0, 0], [1, 1, 0], [0, 1, 0]], float)
    mesh = CHILmesh(connectivity=np.array([[0, 1, 2, 3]]), points=pts)
    assert color_nodes(mesh).n_colors == 2
    assert color_nodes(mesh, by="element").n_colors == 4
    lone = color_edges(mesh, graph="elements")
    assert lone.n_colors == 0 and (lone.colors == -1).all() and lone.groups() == []


def test_two_elements_that_share_two_edges():
    pts = np.array([[0, 0, 0], [2, 0, 0], [2, 2, 0], [0.5, 1.5, 0], [0, 2, 0]], float)
    # The triangle lies in the notch of the quad: edges 2-3 and 3-0 are both shared.
    mesh = CHILmesh(connectivity=np.array([[0, 1, 2, 3], [3, 2, 0, 3]]), points=pts)
    assert _assert_edges_multi(mesh) == 2


def _assert_edges_multi(mesh):
    col = color_edges(mesh, graph="elements")
    for g in col.groups():
        assert len(np.unique(mesh.adjacencies["Edge2Elem"][g])) == 2 * len(g)
    return col.n_colors


def test_nodes_and_edges_after_merge():
    pts = np.array([[0, 0, 0], [1, 0, 0], [1, 1, 0], [0, 1, 0], [2, 0, 0]], float)
    mesh = CHILmesh(connectivity=np.array([[0, 1, 2], [0, 2, 3], [1, 4, 2]]), points=pts)
    chilmesh.MutableMesh(mesh).merge_elements(0, 1)
    _assert_nodes(mesh)
    _assert_nodes(mesh, by="element")
    _assert_edges(mesh, "nodes")
    _assert_edges(mesh, "elements")


def test_colorings_are_deterministic_and_check_their_arguments():
    mesh = chilmesh.examples.donut()
    assert np.array_equal(color_nodes(mesh).colors, color_nodes(mesh).colors)
    assert np.array_equal(color_edges(mesh).colors, color_edges(mesh).colors)
    with pytest.raises(ValueError, match="by must be"):
        color_nodes(mesh, by="face")
    with pytest.raises(ValueError, match="graph must be"):
        color_edges(mesh, graph="dual")
    assert sum(len(g) for g in color_elements(mesh).groups()) == mesh.n_elems
