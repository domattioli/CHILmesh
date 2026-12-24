"""Meshes whose longitudes jump by 360 degrees at the date line."""
import numpy as np
import pytest

from chilmesh import CHILmesh
from chilmesh import _date_line


def _strip(kind, west=170.0, n=12):
    """The same mesh twice: x running past the jump, and x with the jump; ids are shuffled."""
    rng = np.random.default_rng(7)
    i = np.arange((n + 1) ** 2).reshape(n + 1, n + 1)
    x, y = np.meshgrid(np.linspace(west, west + 20, n + 1), np.linspace(-5, 15, n + 1))
    x[1:-1, 1:-1] += rng.uniform(-.3, .3, (n - 1, n - 1))
    q = np.stack([i[:-1, :-1], i[:-1, 1:], i[1:, 1:], i[1:, :-1]], -1).reshape(-1, 4)
    tri = np.r_[q[:, [0, 1, 2]], q[:, [0, 2, 3]]]
    conn = {"tri": tri, "quad": q, "mixed": np.r_[q[::2], np.c_[q[1::2, :3], q[1::2, 0]],
                                                np.c_[q[1::2][:, [0, 2, 3]], q[1::2, 0]]]}[kind]
    conn = conn[rng.permutation(len(conn))]
    top = 180.0 if west < 200 else 360.0
    flat = np.c_[x.ravel(), y.ravel()]
    jump = flat.copy()
    jump[jump[:, 0] > top, 0] -= 360
    return conn, flat, jump, top


def _pair(kind, west=170.0):
    conn, flat, jump, top = _strip(kind, west)
    return (CHILmesh(connectivity=conn.copy(), points=flat), CHILmesh(connectivity=conn.copy(), points=jump), top)


def _wrap(x, top):
    return np.where(x > top, x - 360, x)


@pytest.mark.parametrize("west", [170.0, 350.0])
@pytest.mark.parametrize("kind", ["tri", "quad", "mixed"])
def test_geometry_matches_the_mesh_without_the_jump(kind, west):
    a, b, top = _pair(kind, west)
    assert len(np.flatnonzero(_date_line.crosses(b.points[b.connectivity_list, 0], b.points[b.connectivity_list, 1]))) > 5
    np.testing.assert_array_equal(a.connectivity_list, b.connectivity_list)
    np.testing.assert_allclose(a.signed_area(), b.signed_area(), atol=1e-10)
    np.testing.assert_allclose(a.signed_area([3]), b.signed_area([3]), atol=1e-10)
    np.testing.assert_allclose(a.interior_angles(), b.interior_angles(), atol=1e-9)
    for metric in ("aspect_ratio", "min_angle", "max_angle"):
        np.testing.assert_allclose(a.element_quality(metric), b.element_quality(metric), atol=1e-9)
    np.testing.assert_allclose(a.elem_quality()[0], b.elem_quality()[0], atol=1e-9)
    np.testing.assert_allclose(_wrap(a.centroids[:, 0], top), b.centroids[:, 0], atol=1e-9)
    assert a.n_layers == b.n_layers and a.pinch_points(.5) == b.pinch_points(.5)
    for v in range(0, a.n_verts, 7):
        assert a.ccw_edges_around_vert(v) == b.ccw_edges_around_vert(v)


@pytest.mark.parametrize("west", [170.0, 350.0])
@pytest.mark.parametrize("kind", ["tri", "quad", "mixed"])
def test_queries_match_the_mesh_without_the_jump(kind, west):
    a, b, top = _pair(kind, west)
    rng = np.random.default_rng(1)
    for x, y in rng.uniform([west - 1, -6], [west + 21, 16], (300, 2)):
        p, q = np.array([x, y]), np.array([x - 360 if x > top else x, y])
        assert a.find_element(p) == b.find_element(q)
        assert sorted(a.nearest_vertices(p, 4)) == sorted(b.nearest_vertices(q, 4))
        assert a.nearest_vertices(p)[0] == b.nearest_vertices(q)[0]
        assert a.nearest_elements(p, 3).tolist() == b.nearest_elements(q, 3).tolist()
        assert sorted(a.find_elements_in_radius(p, 3.0)) == sorted(b.find_elements_in_radius(q, 3.0))
    for far in ([60.0, 5.0], [90.0, 0.0], [-100.0, 10.0]):
        assert b.find_element(np.array(far)) == -1


def test_large_element_is_found_across_the_line_by_the_second_pass():
    # One wide element among many small ones, so its centroid is not among the nearest.
    pts = [[178.0, 0.0], [-170.0, 0.0], [-170.0, 20.0]]
    conn = [[0, 1, 2]]
    for k in range(40):
        c = len(pts)
        x, y = 178.2 + .01 * k, -1.0
        pts += [[x, y], [x + .005, y], [x, y + .005]]
        conn.append([c, c + 1, c + 2])
    m = CHILmesh(connectivity=np.array(conn), points=np.array(pts), compute_layers=False)
    assert m.find_element(np.array([178.3, 0.1])) == 0
    assert m.find_element(np.array([-170.1, 0.1])) == 0
    assert m.find_element(np.array([0.0, 0.1])) == -1


@pytest.mark.parametrize("call", [lambda m: m.smooth(1), lambda m: m.smooth_mesh("fem", True),
                                  lambda m: m.angle_based_smoother(1), lambda m: m.direct_smoother()])
def test_smoothing_refuses_the_jump(call):
    a, b, _ = _pair("tri")
    before = b.points.copy()
    with pytest.raises(ValueError, match="date line"):
        call(b)
    np.testing.assert_array_equal(b.points, before)
    call(a)


@pytest.mark.parametrize("pts", [
    [[-170, 0], [170, 0], [0, 80]],          # one corner in the middle
    [[-150, 0], [150, 0], [150, 50]],        # narrower than the limit
    [[-1700, 0], [1700, 0], [1700, 500]],    # not degrees
    [[-170, 0], [170, 0], [170, 500]],       # not a latitude
])
def test_plane_elements_stay_plane(pts):
    pts = np.array(pts, dtype=float)
    m = CHILmesh(connectivity=np.array([[0, 1, 2]]), points=pts, compute_layers=False)
    e1, e2 = pts[1] - pts[0], pts[2] - pts[0]
    assert m.signed_area()[0] == pytest.approx((e1[0] * e2[1] - e1[1] * e2[0]) / 2)
    assert m.find_element(pts.mean(axis=0)) == 0


def _bands(widths, kind, height=8.0, rows=4):
    """Plane mesh of columns with the given widths, from x = 0."""
    x, y = np.meshgrid(np.r_[0.0, np.cumsum(widths)], np.linspace(-height, height, rows + 1))
    i = np.arange(x.size).reshape(x.shape)
    q = np.stack([i[:-1, :-1], i[:-1, 1:], i[1:, 1:], i[1:, :-1]], -1).reshape(-1, 4)
    conn = {"tri": np.r_[q[:, [0, 1, 2]], q[:, [0, 2, 3]]], "quad": q,
            "mixed": np.r_[q[::2], np.c_[q[1::2, :3], q[1::2, 0]], np.c_[q[1::2][:, [0, 2, 3]], q[1::2, 0]]]}[kind]
    return np.c_[x.ravel(), y.ravel()], conn


def _turned(conn, how, seed=3):
    """The same elements with the corners of none, all or a random half in the other order."""
    pick = {"ccw": np.zeros(len(conn), bool), "cw": np.ones(len(conn), bool),
            "random": np.random.default_rng(seed).random(len(conn)) < .5}[how]
    out = conn.copy()
    out[pick] = out[pick][:, ::-1]
    return out


@pytest.mark.parametrize("how", ["ccw", "cw", "random"])
@pytest.mark.parametrize("kind", ["tri", "quad", "mixed"])
@pytest.mark.parametrize("widths", [[350.0], [350.0, 3.0], [2.0, 330.0, 3.0], [1.0, 1.0, 340.0]])
def test_wide_plane_mesh_is_not_a_date_line_mesh(widths, kind, how):
    pts, conn = _bands(widths, kind)
    m = CHILmesh(connectivity=_turned(conn, how), points=pts)
    far = CHILmesh(connectivity=_turned(conn, how), points=pts + [0.0, 1000.0])  # not a latitude
    assert m.signed_area().sum() == pytest.approx(sum(widths) * 16.0)
    np.testing.assert_allclose(m.signed_area(), far.signed_area())
    np.testing.assert_allclose(m.interior_angles(), far.interior_angles(), atol=1e-9)
    np.testing.assert_allclose(m.centroids[:, 0], far.centroids[:, 0])
    assert m.find_element(np.array([sum(widths) / 2, 1.1])) == far.find_element(np.array([sum(widths) / 2, 1001.1])) >= 0
    m.smooth(1)


def test_two_wide_plane_triangles():
    m = CHILmesh(points=np.array([[0, 0], [350, 0], [350, 50], [0, 50.0]]), connectivity=np.array([[0, 1, 2], [0, 2, 3]]))
    np.testing.assert_allclose(m.signed_area(), 8750.0)


@pytest.mark.parametrize("how", ["ccw", "cw", "random"])
@pytest.mark.parametrize("west", [170.0, 350.0])
@pytest.mark.parametrize("kind", ["tri", "quad", "mixed"])
def test_date_line_is_found_for_any_corner_order(kind, west, how):
    conn, flat, jump, _ = _strip(kind, west)
    a, b = (CHILmesh(connectivity=_turned(conn, how), points=p) for p in (flat, jump))
    np.testing.assert_array_equal(a.connectivity_list, b.connectivity_list)
    np.testing.assert_allclose(a.signed_area(), b.signed_area(), atol=1e-10)


def test_fort14_round_trip_keeps_the_file_order(tmp_path):
    conn, _, jump, _ = _strip("tri")
    m = CHILmesh(connectivity=conn.copy(), points=jump, compute_layers=False)
    np.testing.assert_array_equal(m.connectivity_list, conn)  # already counter-clockwise: nothing is turned
    m.write_to_fort14(tmp_path / "a.14")
    np.testing.assert_array_equal(CHILmesh.read_from_fort14(tmp_path / "a.14").connectivity_list, conn)
