"""Meshes whose longitudes jump by 360 degrees at the date line."""
import matplotlib.pyplot as plt
import numpy as np
import pytest

import chilmesh
import chilmesh.mutations
from chilmesh import CHILmesh
from chilmesh import _date_line
from chilmesh import chilplotting as cp
from chilmesh.mesh_topology import quad_from_tri_pair, quads_from_tri_pairs
from chilmesh.picturesheet import draw_sheet
from chilmesh.scoresheet import score_mesh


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


# --- every other public function that reads x and y -------------------------------------------------

METRICS = ["aspect_ratio", "min_angle", "max_angle", "skew", "eas"]


@pytest.mark.parametrize("west", [170.0, 350.0])
@pytest.mark.parametrize("kind", ["tri", "quad", "mixed"])
def test_raw_array_functions_match_the_mesh_without_the_jump(kind, west):
    conn, flat, jump, _ = _strip(kind, west)
    for metric in METRICS:
        a = chilmesh.element_quality(flat, conn, metric)
        np.testing.assert_allclose(chilmesh.element_quality(jump, conn, metric), a, atol=1e-9)
        np.testing.assert_allclose(chilmesh.element_quality(jump, conn.tolist(), metric), a, atol=1e-9)
        assert (a > 0).all()


@pytest.mark.parametrize("west", [170.0, 350.0])
def test_quads_from_triangle_pairs_across_the_line(west):
    conn, flat, jump, _ = _strip("tri", west)
    m = CHILmesh(connectivity=conn.copy(), points=flat)
    pairs = m.adjacencies["Edge2Elem"]
    pairs = pairs[(pairs >= 0).all(axis=1)]
    want = quads_from_tri_pairs(flat, m.connectivity_list, pairs)
    np.testing.assert_array_equal(quads_from_tri_pairs(jump, m.connectivity_list, pairs), want)
    for (a, b), quad in zip(pairs, want):
        got = quad_from_tri_pair(jump, m.connectivity_list[a], m.connectivity_list[b])
        np.testing.assert_array_equal(got, quad)


def test_quad_from_two_wide_plane_triangles():
    pts = np.array([[0, 0], [350, 0], [350, 50], [0, 50.0]])
    assert quad_from_tri_pair(pts, [0, 1, 2], [0, 2, 3]).tolist() == quad_from_tri_pair(pts * 2, [0, 1, 2], [0, 2, 3]).tolist()


@pytest.mark.parametrize("kind", ["tri", "quad", "mixed"])
def test_topology_functions_match_the_mesh_without_the_jump(kind):
    a, b, _ = _pair(kind)
    np.testing.assert_array_equal(chilmesh.color_elements(a).colors, chilmesh.color_elements(b).colors)
    np.testing.assert_array_equal(chilmesh.partition_mesh(a, 4), chilmesh.partition_mesh(b, 4))
    for i in range(a.n_layers):
        for p, q in zip(a.paths_on_outer_vertices(i), b.paths_on_outer_vertices(i), strict=True):
            np.testing.assert_array_equal(p, q)
    ids = a.elements_in_layer(1)
    np.testing.assert_allclose(a.submesh(ids).elem_quality()[0], b.submesh(ids).elem_quality()[0], atol=1e-9)
    ra, rb = (chilmesh.MeshAdapterForADMESH(m).get_mesh_quality_report() for m in (a, b))
    for key in ra:
        if isinstance(ra[key], float):
            assert rb[key] == pytest.approx(ra[key])


@pytest.mark.parametrize("kind", ["tri", "quad", "mixed"])
def test_submesh_of_only_crossing_elements(kind, recwarn):
    a, b, _ = _pair(kind)
    ids = np.flatnonzero(_date_line.crosses(b.points[b.connectivity_list, 0], b.points[b.connectivity_list, 1]))
    sa, sb = a.submesh(ids), b.submesh(ids)
    np.testing.assert_array_equal(sa.connectivity_list, sb.connectivity_list)
    np.testing.assert_allclose(sa.signed_area(), sb.signed_area(), atol=1e-10)
    np.testing.assert_allclose(sa.element_quality(), sb.element_quality(), atol=1e-10)
    middle = sa.centroids[0]
    assert sa.find_element(middle) == sb.find_element(middle) == 0
    assert not [w for w in recwarn if "spans more than" in str(w.message)]


def test_only_wide_elements_say_how_they_are_read():
    conn, flat, jump, _ = _strip("tri")
    wide = conn[_date_line.crosses(jump[conn, 0], jump[conn, 1])]
    np.testing.assert_allclose(chilmesh.element_quality(jump, wide), chilmesh.element_quality(flat, wide))
    with pytest.warns(UserWarning, match="read as a plane mesh"):
        chilmesh.element_quality(jump, wide[:1])  # no shared edge


def test_paths_turn_the_short_way(monkeypatch):
    """At a junction the straightest edge wins, also when it runs across the line."""
    from chilmesh.layer_paths import _pick_next
    pts = np.array([[179.0, 0, 0], [180.0, 0, 0], [-179.0, 0, 0], [180.0, 1, 0]])
    faces = {0: {0}, 1: {1}, 2: {2}}
    assert _pick_next(1, 0, 0, [(3, 1), (2, 2)], faces, pts, True) == (2, 2)


EDITS = {
    "split_triangle": lambda m, t: m.split_triangle(t),
    "split_triangles": lambda m, t: m.split_triangles(np.array([t])),
    "split_edge": lambda m, t: m.split_edge(*_inner_edge(m.mesh)),
    "split_boundary_edge": lambda m, t: m.split_boundary_edge(*map(int, m.mesh.edge2vert(m.mesh.boundary_edges()[0])[0])),
    "swap_edge": lambda m, t: m.swap_edge(0),
    "merge_elements": lambda m, t: m.merge_elements(0, 1),
    "remove_vertex": lambda m, t: m.remove_vertex(30),
    "collapse_edge": lambda m, t: m.collapse_edge(0),
    "move_boundary_node": lambda m, t: m.move_boundary_node(0, m.mesh.points[0, :2] + 0.01),
    "smooth_topology": lambda m, t: m.smooth_topology(0.5),
    "insert_vertex": lambda m, t: m.insert_vertex(m.mesh.centroids[t]),
}


def _inner_edge(mesh):
    inner = np.setdiff1d(np.arange(mesh.n_edges), mesh.boundary_edges())
    return map(int, mesh.edge2vert(inner[:1])[0])


@pytest.mark.parametrize("edit", EDITS)
def test_edits_refuse_the_jump(edit):
    _, b, _ = _pair("tri")
    points, conn = b.points.copy(), b.connectivity_list.copy()
    with pytest.raises(ValueError, match="cross the date line"):
        EDITS[edit](chilmesh.mutations.MutableMesh(b), 5)
    np.testing.assert_array_equal(b.points, points)
    np.testing.assert_array_equal(b.connectivity_list, conn)


def test_every_public_edit_is_in_the_test_above():
    names = {n for n in vars(chilmesh.mutations.MutableMesh) if not n.startswith("_")}
    assert names - {"repeel_local", "layers_diff"} == set(EDITS)


def test_scores_and_truss_refuse_the_jump(tmp_path):
    a, b, _ = _pair("tri")
    conn = b.connectivity_list

    def sdf(p):
        return np.maximum(np.abs(p[:, 0] - 180) - 10, np.abs(p[:, 1] - 5) - 10)

    calls = [lambda: score_mesh(b), lambda: score_mesh(b.points[:, :2], conn.tolist()),
             lambda: draw_sheet(b, score_mesh(a), tmp_path / "x.png", title="", subtitle_lines=[]),
             lambda: chilmesh.optimize_with_admesh_truss(b, sdf),
             lambda: chilmesh.optimize_with_admesh_truss_arrays(b.points, conn, sdf),
             lambda: b.smooth_mesh("sdf", True, sdf=sdf)]
    for call in calls:
        with pytest.raises(ValueError, match="cross the date line"):
            call()
    assert score_mesh(a).clean


# --- plots ------------------------------------------------------------------------------------------

def _drawn(ax):
    """Width in x of every polygon and segment on the axes, and their total number."""
    out = []
    for c in ax.collections:
        for path in c.get_paths():
            if len(path.vertices):
                out.append(np.ptp(path.vertices[:, 0]))
    for p in ax.patches:
        v = p.get_path().vertices.reshape(-1, 2, 2)
        out += np.ptp(v[:, :, 0], axis=1).tolist()
    return np.array(out)


PLOTS = {
    "plot": lambda m: m.plot(),
    "plot fast": lambda m: m.plot(fast=True),
    "plot filled": lambda m: m.plot(elem_color="b"),
    "plot_edge": lambda m: m.plot_edge(),
    "plot_boundary": lambda m: m.plot_boundary(),
    "plot_interior_edges": lambda m: m.plot_interior_edges(),
    "plot_elem": lambda m: m.plot_elem(),
    "plot_layer": lambda m: m.plot_layer(),
    "plot_quality": lambda m: m.plot_quality(),
    "plot_field": lambda m: cp.plot_field(m, m.points[:, 1]),
    "plot_mesh": lambda m: cp.plot_mesh(m.points, m.connectivity_list),
    "plot_filled": lambda m: cp.plot_filled(m.points, m.connectivity_list, values=np.arange(m.n_elems)),
    "plot_label": lambda m: m.plot_label(label="element"),
}


@pytest.mark.parametrize("name", PLOTS)
@pytest.mark.parametrize("kind", ["tri", "mixed"])
def test_no_plot_draws_across_the_map(name, kind):
    a, b, top = _pair(kind)
    try:
        want = _drawn(PLOTS[name](a)[1])
        plt.close("all")
        got = _drawn(PLOTS[name](b)[1])
        assert len(got) == len(want) > 0
        np.testing.assert_allclose(np.sort(got), np.sort(want), atol=1e-9)
        ax = plt.gca()
        assert ax.get_xlim()[1] >= top + 1.0  # the elements past the line are in view
    finally:
        plt.close("all")


def test_points_and_labels_sit_on_the_drawn_elements():
    a, b, _ = _pair("tri")
    try:
        for kind in ("edge", "centroid"):
            (xa, ya), (xb, yb) = (cp.plot_point(m, point_type=kind)[1].lines[-1].get_data() for m in (a, b))
            np.testing.assert_allclose(ya, yb)
            np.testing.assert_allclose((xa - xb + 180) % 360, 180.0, atol=1e-9)
            plt.close("all")
    finally:
        plt.close("all")


def test_bare_edges_across_the_map_are_refused():
    a, b, _ = _pair("tri")
    with pytest.raises(ValueError, match="could cross the date line"):
        cp.plot_edges(b.points, b.edge2vert())
    cp.plot_edges(a.points, a.edge2vert())
    plt.close("all")


def test_wide_plane_mesh_is_drawn_as_it_is():
    pts, conn = _bands([2.0, 330.0, 3.0], "tri")
    _, ax = cp.plot_mesh(pts, conn)
    assert _drawn(ax).max() == 330.0
    plt.close("all")
