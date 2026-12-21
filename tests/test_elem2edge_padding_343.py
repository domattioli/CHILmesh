"""#343: the padded slot of a triangle in a mixed mesh is -1, not edge 0."""
from __future__ import annotations

import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt
import numpy as np
import pytest

from chilmesh import CHILmesh
from chilmesh.bridge import MeshAdapterForMADMESHR
from chilmesh.mutations import MutableMesh


@pytest.fixture
def mixed():
    # quad 0 owns edge 0; triangles 1 and 2 share edge (4, 5); 1 touches the quad
    pts = np.array([[0, 0, 0], [1, 0, 0], [1, 1, 0], [0, 1, 0], [2, 0, 0], [2, 1, 0], [3, 0, 0]],
                   float)
    conn = np.array([[0, 1, 2, 3], [1, 4, 5, 1], [4, 6, 5, 4]])
    return CHILmesh(conn, pts)


def test_padded_slot_is_minus_one(mixed):
    e2e = mixed.elem2edge()
    assert e2e[1:, 3].tolist() == [-1, -1]
    assert (e2e[0] >= 0).all() and (e2e[1:, :3] >= 0).all()


def test_subset_plot_draws_only_its_own_edges(mixed):
    fig, ax = mixed.plot(elem_ids=[2])
    drawn = {frozenset(map(tuple, np.round(s, 9))) for c in ax.collections for s in c.get_segments()}
    plt.close(fig)
    xy = [tuple(p) for p in mixed.points[[4, 6, 5], :2]]
    assert drawn == {frozenset((xy[k], xy[(k + 1) % 3])) for k in range(3)}


def test_shared_edge_ignores_padding(mixed):
    mm = MutableMesh(mixed)
    assert mm._find_shared_edge(1, 2) == mixed.adjacencies["EdgeMap"].find_edge(4, 5)


def test_unrelated_triangles_share_no_edge():
    pts = np.array([[0, 0, 0], [1, 0, 0], [1, 1, 0], [0, 1, 0],
                    [5, 0, 0], [6, 0, 0], [5, 1, 0], [8, 0, 0], [9, 0, 0], [8, 1, 0]], float)
    m = CHILmesh(np.array([[0, 1, 2, 3], [4, 5, 6, 4], [7, 8, 9, 7]]), pts, compute_layers=False,
                 compute_adjacencies=True)
    assert MutableMesh(m)._find_shared_edge(1, 2) is None


def test_element_neighbors_cover_every_edge(mixed):
    adapter = MeshAdapterForMADMESHR(mixed)
    assert [set(map(int, adapter.get_element_neighbors(e))) for e in range(3)] == [set(), {2}, {1}]
