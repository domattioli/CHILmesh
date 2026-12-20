"""Mutation guards use relative tolerances, not fixed cutoffs (#365).

``_is_swap_valid`` (1e-10) and the 1e-12 guards in ``collapse_edge``,
``move_boundary_node`` and ``remove_vertex`` refused valid edits on meshes with
small coordinates (area scales with the square of the coordinates). Each guard
now compares against the size of the element (longest edge squared), as
``split_triangle`` does. Every valid edit below is made at unit scale and at
coordinates scaled by 1e-6 and 1e6; every truly degenerate edit is refused at
all three.
"""
from __future__ import annotations

import numpy as np
import pytest

from chilmesh import CHILmesh, MutableMesh

SCALES = [1.0, 1e-6, 1e6]

_SQUARE = [(0.0, 0.0), (1.0, 0.0), (1.0, 1.0), (0.0, 1.0)]


def _mesh(pts, conn, s):
    p = np.array([(x * s, y * s, 0.0) for x, y in pts])
    return CHILmesh(np.array(conn), p)


def _fan(s):
    """Unit square split into four triangles around the centre vertex 4."""
    return _mesh(_SQUARE + [(0.5, 0.5)], [(0, 1, 4), (1, 2, 4), (2, 3, 4), (3, 0, 4)], s)


def _pair(s):
    """Unit square split into two triangles along the diagonal 0-2."""
    return _mesh(_SQUARE, [(0, 1, 2), (0, 2, 3)], s)


def _interior_edge(mesh, a=None, b=None):
    e2e = mesh.edge2elem()
    for e in range(mesh.n_edges):
        if -1 in [int(x) for x in e2e[e]]:
            continue
        ev = tuple(int(v) for v in mesh.edge2vert(np.array([e]))[0])
        if a is None or set(ev) == {a, b}:
            return e
    raise AssertionError("no such interior edge")


def _live_areas(mesh):
    out = []
    for row in mesh.connectivity_list:
        v = [int(i) for i in row if int(i) >= 0]
        v = list(dict.fromkeys(v))
        if len(v) < 3:
            continue
        xy = mesh.points[v, :2]
        x, y = xy[:, 0], xy[:, 1]
        out.append(0.5 * (np.dot(x, np.roll(y, -1)) - np.dot(np.roll(x, -1), y)))
    return out


# ------------------------------------------------------------- swap_edge

@pytest.mark.parametrize("s", SCALES)
def test_swap_valid_at_any_scale(s):
    m = _pair(s)
    new_ids = MutableMesh(m).swap_edge(_interior_edge(m))
    assert len(new_ids) == 2
    assert all(a > 0 for a in _live_areas(m))


@pytest.mark.parametrize("s", SCALES)
def test_swap_refuses_zero_length_new_diagonal(s):
    m = _pair(s)
    m.points[3, :2] = m.points[1, :2]            # new diagonal 1-3 has length 0
    with pytest.raises(RuntimeError, match="invalid geometry"):
        MutableMesh(m).swap_edge(_interior_edge(m))


@pytest.mark.parametrize("s", SCALES)
def test_swap_refuses_zero_area_new_triangle(s):
    m = _pair(s)
    m.points[0, :2] = 0.5 * (m.points[1, :2] + m.points[3, :2])   # 0 on the new diagonal 1-3
    with pytest.raises(RuntimeError, match="invalid geometry"):
        MutableMesh(m).swap_edge(_interior_edge(m))


# ---------------------------------------------------------- collapse_edge

@pytest.mark.parametrize("s", SCALES)
def test_collapse_valid_at_any_scale(s):
    m = _fan(s)
    mm = MutableMesh(m)
    survivor = mm.collapse_edge(_interior_edge(m, 0, 4))
    assert survivor in (0, 4)
    assert all(a > 0 for a in _live_areas(m))


@pytest.mark.parametrize("s", SCALES)
def test_collapse_refuses_zero_area_result(s):
    m = _fan(s)
    e = _interior_edge(m, 1, 4)
    survivor, removed = (int(v) for v in m.edge2vert(np.array([e]))[0])
    assert (survivor, removed) == (1, 4)
    # Collapsing 4 into 1 rewrites the element (2, 3, 4) to (2, 3, 1); put
    # vertex 1 on the line through 2 and 3 so that element has zero area.
    m.points[1, :2] = 0.5 * (m.points[2, :2] + m.points[3, :2])
    before = m.connectivity_list.copy()
    with pytest.raises(RuntimeError, match="invert"):
        MutableMesh(m).collapse_edge(e)
    np.testing.assert_array_equal(m.connectivity_list, before)


# ------------------------------------------------------ move_boundary_node

@pytest.mark.parametrize("s", SCALES)
def test_move_boundary_node_valid_at_any_scale(s):
    m = _fan(s)
    new_xy = np.array([0.1, 0.1]) * s
    MutableMesh(m).move_boundary_node(0, new_xy)
    np.testing.assert_allclose(m.points[0, :2], new_xy)
    assert all(a > 0 for a in _live_areas(m))


@pytest.mark.parametrize("s", SCALES)
@pytest.mark.parametrize("target", ["neighbour", "collinear"])
def test_move_boundary_node_refuses_degenerate(s, target):
    m = _fan(s)
    old = m.points[0, :2].copy()
    if target == "neighbour":
        new_xy = m.points[1, :2].copy()                 # onto vertex 1: zero area
    else:
        new_xy = 2.0 * m.points[4, :2] - m.points[1, :2]  # on the line 1-4: zero area
    with pytest.raises(RuntimeError, match="invert"):
        MutableMesh(m).move_boundary_node(0, new_xy)
    np.testing.assert_array_equal(m.points[0, :2], old)


# ----------------------------------------------------------- remove_vertex

@pytest.mark.parametrize("s", SCALES)
def test_remove_vertex_valid_at_any_scale(s):
    m = _fan(s)
    MutableMesh(m).remove_vertex(4)
    assert len(m.get_vertex_elements(4)) == 0
    assert all(a > 0 for a in _live_areas(m))


@pytest.mark.parametrize("s", SCALES)
def test_remove_vertex_refuses_degenerate_ring(s):
    m = _fan(s)
    for k in range(4):                                  # whole ring on one line
        m.points[k, :2] = np.array([0.25 * k, 0.0]) * s
    before = m.connectivity_list.copy()
    with pytest.raises(RuntimeError, match="not fan-triangulable"):
        MutableMesh(m).remove_vertex(4)
    np.testing.assert_array_equal(m.connectivity_list, before)
