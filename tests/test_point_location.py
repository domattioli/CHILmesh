"""Point location on graded meshes and tiny elements (#365), spatial-index refresh after edits (#366)."""
import warnings

import numpy as np
import pytest
from scipy.spatial import Delaunay

from chilmesh import CHILmesh as Mesh
from chilmesh.examples import fixture_path
from chilmesh.mutations import MutableMesh

FIXTURES = ["annulus_200pts.fort.14", "donut_domain.fort.14", "Block_O.14",
            "structuredMesh1.14", "quad_2x2.fort.14"]


# ---------------------------------------------------------------- builders
def graded_mesh():
    """One 100x100 right triangle plus 30 tiny triangles just beyond its hypotenuse."""
    pts = [(0.0, 0.0), (100.0, 0.0), (0.0, 100.0)]
    conn = [(0, 1, 2)]
    for k in range(30):
        cx = 45.0 + k * 0.4
        cy = 100.0 - cx + 0.6
        b = len(pts)
        pts += [(cx, cy), (cx + 0.3, cy), (cx, cy + 0.3)]
        conn.append((b, b + 1, b + 2))
    return Mesh(np.array(conn), np.array([(x, y, 0.0) for x, y in pts]),
                compute_layers=False, validate=False)


def grid_mesh(nx, ny, h=1.0, ox=0.0, oy=0.0, quads=False, jitter=0.0, **kw):
    xs, ys = np.meshgrid(np.arange(nx + 1), np.arange(ny + 1), indexing="xy")
    pts = np.column_stack([ox + h * xs.ravel(), oy + h * ys.ravel(), np.zeros(xs.size)])
    if jitter:
        inner = (xs.ravel() > 0) & (xs.ravel() < nx) & (ys.ravel() > 0) & (ys.ravel() < ny)
        pts[inner, :2] += np.random.default_rng(0).uniform(-jitter * h, jitter * h, (int(inner.sum()), 2))
    conn = []
    for j in range(ny):
        for i in range(nx):
            a = j * (nx + 1) + i
            b, c, d = a + 1, a + nx + 2, a + nx + 1
            conn += [(a, b, c, d)] if quads else [(a, b, c), (a, c, d)]
    kw.setdefault("compute_layers", False)
    kw.setdefault("compute_adjacencies", True)
    return Mesh(np.array(conn), pts, **kw)


def graded_delaunay(n_pts=1500, seed=0):
    """Delaunay mesh whose element size grows about 1000x from the centre outwards, with a hole."""
    rng = np.random.default_rng(seed)
    r = 100.0 * rng.random(n_pts) ** 2.5
    th = rng.random(n_pts) * 2 * np.pi
    xy = np.column_stack([r * np.cos(th), r * np.sin(th)])
    tri = Delaunay(xy).simplices
    c = xy[tri].mean(axis=1)
    tri = tri[np.hypot(c[:, 0], c[:, 1]) > 0.5]          # hole in the finest region
    return Mesh(tri, np.column_stack([xy, np.zeros(n_pts)]),
                compute_layers=False, compute_adjacencies=False, validate=False)


def live_rows(mesh):
    conn = mesh.connectivity_list
    return np.flatnonzero((conn >= 0).all(axis=1) & ~(conn == 0).all(axis=1))


def true_centroid(mesh, e):
    row = list(dict.fromkeys(int(v) for v in mesh.connectivity_list[e]))
    return mesh.points[row, :2].mean(axis=0)


def brute_force(mesh, q):
    return [int(e) for e in live_rows(mesh) if mesh._point_in_element(q, e)]


def assert_spatial_fresh(mesh):
    """Every spatial structure describes the mesh as it is now."""
    mesh.find_element(mesh.points[0, :2])                 # any query; lazy rebuild happens here
    fresh = mesh._get_centroids()
    assert mesh._centroid_tree.n == mesh.connectivity_list.shape[0] == mesh.n_elems
    assert np.array_equal(mesh._centroid_tree.data, fresh)
    assert np.array_equal(mesh._vertex_tree.data, mesh.points[:, :2])
    assert np.array_equal(mesh.centroids, fresh)
    for e in live_rows(mesh):
        assert mesh.find_element(true_centroid(mesh, e)) == e


# ---------------------------------------------------------------- #365 item 7: complete search
def test_graded_mesh_interior_point_found():
    assert graded_mesh().find_element(np.array([49.5, 49.9])) == 0


@pytest.mark.parametrize("q", [(60.0, 60.0), (-1.0, 50.0), (50.0, 50.3), (1e4, 1e4)])
def test_graded_mesh_outside_point_returns_minus_one(q):
    assert graded_mesh().find_element(np.array(q)) == -1


def test_graded_mesh_small_elements_still_found():
    m = graded_mesh()
    for e in range(1, 31):
        assert m.find_element(true_centroid(m, e)) == e


def test_find_element_complete_on_graded_delaunay():
    m = graded_delaunay()
    tri = m.connectivity_list[:, :3]
    w = np.array([[0.96, 0.02, 0.02], [0.02, 0.96, 0.02], [0.02, 0.02, 0.96]])
    pts = np.einsum("sk,ekd->esd", w, m.points[tri, :2])  # 3 strictly interior points per element, near its corners
    wrong = [(e, s) for e in range(m.n_elems) for s in range(3) if m.find_element(pts[e, s]) != e]
    assert wrong == []                                    # 1.9.0: 15 of 7872 return -1
    rng = np.random.default_rng(11)
    for q in (rng.random((60, 2)) - 0.5) * 220.0:         # inside, in the hole, outside the hull
        got, truth = m.find_element(q), brute_force(m, q)
        assert (got in truth) if truth else (got == -1)
    assert m.find_element(np.array([0.0, 0.0])) == -1     # centre of the hole
    assert m.find_element(np.array([150.0, 0.0])) == -1   # outside the hull


def test_find_element_returns_python_int():
    m = graded_mesh()
    assert type(m.find_element(np.array([49.5, 49.9]))) is int
    assert type(m.find_element(np.array([60.0, 60.0]))) is int


# ---------------------------------------------------------------- #365 item 8: scale-relative containment
def test_tiny_triangle():
    pts = np.array([(0, 0, 0), (1e-6, 0, 0), (0, 1e-6, 0)], float)
    m = Mesh(np.array([[0, 1, 2]]), pts, compute_layers=False, validate=False)
    assert m.find_element(np.array([2e-7, 2e-7])) == 0    # interior
    assert m.find_element(np.array([1e-6, 0.0])) == 0     # vertex
    assert m.find_element(np.array([5e-7, 5e-7])) == 0    # hypotenuse midpoint
    assert m.find_element(np.array([8e-7, 8e-7])) == -1   # outside


@pytest.mark.parametrize("s", [1e-6, 1e-3, 1e3, 1e6])
def test_find_element_is_scale_invariant(s):
    q = np.random.default_rng(1).random((500, 2)) * 8.0 - 1.0
    unit = grid_mesh(6, 6)
    scaled = grid_mesh(6, 6, h=s)
    assert [scaled.find_element(p * s) for p in q] == [unit.find_element(p) for p in q]


@pytest.mark.parametrize("quads", [False, True])
def test_lonlat_one_metre_elements(quads):
    m = grid_mesh(10, 10, h=1e-5, ox=-75.2, oy=35.1, quads=quads)
    for e in range(m.n_elems):
        assert m.find_element(true_centroid(m, e)) == e
    assert m.find_element(np.array([-75.2 - 3e-5, 35.1 - 3e-5])) == -1


@pytest.mark.parametrize("quads", [False, True])
def test_utm_scale_coordinates(quads):
    ox, oy = 500000.0, 4000000.0
    m = grid_mesh(10, 10, h=1.0, ox=ox, oy=oy, quads=quads)
    for e in range(m.n_elems):
        assert m.find_element(true_centroid(m, e)) == e
    for v in range(m.n_verts):
        q = m.points[v, :2]
        assert v in m.connectivity_list[m.find_element(q)]
    e2v, e2e = np.asarray(m.edge2vert()), np.asarray(m.edge2elem())
    for eid in np.flatnonzero((e2e >= 0).all(axis=1)):    # interior edges
        assert m.find_element(m.points[e2v[eid], :2].mean(axis=0)) in e2e[eid]
    assert m.find_element(np.array([ox - 3.0, oy - 3.0])) == -1


@pytest.mark.parametrize("s", [1e-6, 1.0, 1e6])
def test_degenerate_triangle_contains_nothing(s):
    m = grid_mesh(1, 1)
    z = np.zeros(2)
    a, b, c = np.array([0.0, 0.0]), np.array([s, 0.0]), np.array([2 * s, 0.0])
    assert not m._point_in_triangle(np.array([s, 0.0]), a, b, c)     # collinear
    assert not m._point_in_triangle(z, z, z, z)                      # zero size
    assert m._point_in_triangle(np.array([0.2 * s, 0.2 * s]), a, b, np.array([0.0, s]))


def test_shared_edge_and_vertex_go_to_nearest_centroid():
    pts = np.array([(0, 0, 0), (2, 0, 0), (2, 1, 0), (0, 1, 0)], float)
    m = Mesh(np.array([[0, 1, 2], [0, 2, 3]]), pts, compute_layers=False)
    assert m.find_element(np.array([0.5, 0.25])) == 1     # on the shared diagonal, nearer elem 1
    assert m.find_element(np.array([1.5, 0.75])) == 0     # on the shared diagonal, nearer elem 0
    assert m.find_element(np.array([0.0, 0.0])) == 1      # shared vertex
    assert m.find_element(np.array([2.0, 1.0])) == 0      # shared vertex
    assert m.find_element(np.array([1.0, 0.0])) == 0      # boundary edge counts as inside


@pytest.mark.parametrize("name", FIXTURES)
def test_fixture_interior_points_keep_their_element(name):
    m = Mesh.read_from_fort14(fixture_path(name), compute_layers=False)
    tri = m.connectivity_list[:, :3]
    w = np.random.default_rng(0).dirichlet([1, 1, 1], size=(len(tri), 3))
    pts = np.einsum("esk,ekd->esd", w, m.points[tri, :2])
    for e in range(m.n_elems):
        assert m.find_element(true_centroid(m, e)) == e
        for p in pts[e]:
            assert m.find_element(p) == e


# ---------------------------------------------------------------- #366: refresh after edits
def test_remove_boundary_loop_then_find_element():
    m = grid_mesh(2, 2)
    m.find_element(np.array([0.1, 0.1]))
    m.remove_boundary_loop(list(m.boundary_edges()[:1]))
    assert m.n_elems == 7
    q = np.array([1.7, 1.6])
    assert m.find_element(q) == brute_force(m, q)[0]
    assert_spatial_fresh(m)


def test_add_advancing_front_element_then_find_element():
    full = grid_mesh(2, 2)
    m = Mesh(full.connectivity_list[:-1].copy(), full.points.copy(),
             compute_layers=False, compute_adjacencies=True)
    q = np.array([1.3, 1.7])                              # inside the missing triangle (4, 8, 7)
    assert m.find_element(q) == -1
    new_id = m.add_advancing_front_element([4, 8, 7], "tri")
    assert new_id == 7
    assert m.find_element(q) == 7
    assert_spatial_fresh(m)


def _translate(m):
    m.change_points(m.points[:, :2] + 100.0, acknowledge_change=True)


@pytest.mark.parametrize("first_query", ["find_element", "nearest_vertices", "nearest_elements",
                                         "find_elements_in_radius", "centroids"])
def test_change_points_refreshes_every_query(first_query):
    m = grid_mesh(8, 8)                                   # 128 elements, more than the 20-candidate window
    m.find_element(np.array([0.3, 0.2]))
    _ = m.centroids
    _translate(m)
    c0 = true_centroid(m, 0)                              # element 0 now sits near (100.67, 100.33)
    if first_query == "find_element":
        assert m.find_element(c0) == 0
    elif first_query == "nearest_vertices":
        assert m.nearest_vertices(m.points[0, :2], k=1)[0] == 0
    elif first_query == "nearest_elements":
        assert m.nearest_elements(m._get_centroids()[0], k=1)[0] == 0
    elif first_query == "find_elements_in_radius":
        assert 0 in m.find_elements_in_radius(m._get_centroids()[0], 1e-9)
    else:
        assert np.array_equal(m.centroids, m._get_centroids())
    assert_spatial_fresh(m)


def _interior_edge(m):
    return int(np.flatnonzero((np.asarray(m.edge2elem()) >= 0).all(axis=1))[0])


def _interior_vertex(m):
    b = {int(v) for v in m.boundary_node_indices()}
    return next(v for v in range(m.n_verts) if v not in b)


def _edge_verts(m, eid):
    return [int(v) for v in m.edge2vert(np.array([eid]))[0]]


def _add_advancing_front(m):
    row = [int(v) for v in m.connectivity_list[0]]
    m.remove_boundary_loop([int(m.boundary_edges()[0])])  # drops element 0 (corner triangle)
    m.find_element(np.array([0.3, 0.2]))                  # rebuild trees for the smaller mesh
    _ = m.centroids
    m.add_advancing_front_element(row, "tri")             # element comes back as the last row


def _smooth_mesh_sdf(m):
    import chilmesh.admesh_warmstart as warm

    def fake_optimize(mesh, sdf, size_fn=None, **kw):
        out = Mesh(mesh.connectivity_list.copy(), mesh.points + np.array([100.0, 100.0, 0.0]),
                   compute_layers=False, compute_adjacencies=True, build_spatial_indices=False)
        return out

    real = warm.optimize_with_admesh_truss
    warm.optimize_with_admesh_truss = fake_optimize
    try:
        m.smooth_mesh("sdf", acknowledge_change=True, sdf=lambda p: p[:, 0])
    finally:
        warm.optimize_with_admesh_truss = real


MUTATORS = {
    "change_points": _translate,
    "add_advancing_front_element": _add_advancing_front,
    "remove_boundary_loop": lambda m: m.remove_boundary_loop([int(m.boundary_edges()[0])]),
    "smooth_mesh_sdf": _smooth_mesh_sdf,
    "smooth": lambda m: m.smooth(n_iter=2),
    "smooth_mesh_fem": lambda m: m.smooth_mesh("fem", acknowledge_change=True),
    "smooth_mesh_angle_based": lambda m: m.smooth_mesh("angle-based", acknowledge_change=True),
    "rebuild_adjacencies_after_direct_edit": lambda m: (
        m.points.__setitem__((slice(None), slice(0, 2)), m.points[:, :2] * 2.0), m.rebuild_adjacencies()),
    "split_triangle": lambda m: MutableMesh(m).split_triangle(0),
    "split_triangles": lambda m: MutableMesh(m).split_triangles(np.array([0, 5])),
    "split_edge": lambda m: MutableMesh(m).split_edge(*_edge_verts(m, _interior_edge(m))),
    "split_boundary_edge": lambda m: MutableMesh(m).split_boundary_edge(*_edge_verts(m, int(m.boundary_edges()[0]))),
    "swap_edge": lambda m: MutableMesh(m).swap_edge(_interior_edge(m)),
    "smooth_topology": lambda m: MutableMesh(m).smooth_topology(),
    "merge_elements": lambda m: MutableMesh(m).merge_elements(0, 1),
    "remove_vertex": lambda m: MutableMesh(m).remove_vertex(_interior_vertex(m)),
    "collapse_edge": lambda m: MutableMesh(m).collapse_edge(_interior_edge(m)),
    "move_boundary_node": lambda m: MutableMesh(m).move_boundary_node(1, np.array([1.1, 0.0])),
    "insert_vertex": lambda m: MutableMesh(m).insert_vertex(np.array([1.3, 1.2])),
}


@pytest.mark.parametrize("name", sorted(MUTATORS))
def test_spatial_indices_fresh_after(name):
    m = grid_mesh(4, 4, jitter=0.2)
    m.find_element(np.array([0.3, 0.2]))                  # build the trees
    _ = m.centroids                                       # and the centroid cache
    before = (m.points.copy(), m.connectivity_list.copy())
    with warnings.catch_warnings():
        warnings.simplefilter("ignore")
        MUTATORS[name](m)
    assert not (np.array_equal(before[0], m.points) and np.array_equal(before[1], m.connectivity_list)), \
        "mutator did not change the mesh; the test would prove nothing"
    assert_spatial_fresh(m)


def test_swap_edge_keeps_deferred_rebuild():
    m = grid_mesh(4, 4, jitter=0.2)
    tree = m._centroid_tree
    MutableMesh(m).swap_edge(_interior_edge(m))
    assert m._centroid_tree is tree                       # no rebuild inside swap_edge (CHANGELOG 1.x: one rebuild per sweep)
    assert_spatial_fresh(m)                               # rebuilt by the next query
    assert m._centroid_tree is not tree


def test_query_builds_indices_when_constructor_skipped_them():
    m = grid_mesh(2, 2, build_spatial_indices=False)
    assert not hasattr(m, "_centroid_tree")
    assert m.find_element(np.array([0.1, 0.2])) == brute_force(m, np.array([0.1, 0.2]))[0]
    assert m.nearest_vertices(np.array([0.0, 0.0]), k=1)[0] == 0


def test_rebuild_adjacencies_flag_still_controls_tree_identity():
    m = grid_mesh(2, 2)
    tree = m._vertex_tree
    m.rebuild_adjacencies(rebuild_spatial_indices=False)
    assert m._vertex_tree is tree
    m.rebuild_adjacencies()
    assert m._vertex_tree is not tree


# ---------------------------------------------------------------- quad elements (#365)
def _quad_mesh(mixed):
    pts = [(0.0, 0.0), (100.0, 0.0), (100.0, 100.0), (0.0, 100.0)]
    conn = [(0, 1, 2, 3)]
    for k in range(30):
        x0, y0 = 100.5, 44.0 + 0.4 * k
        b = len(pts)
        pts += [(x0, y0), (x0 + 0.3, y0), (x0 + 0.3, y0 + 0.3), (x0, y0 + 0.3)]
        conn.append((b, b + 1, b + 2, b) if mixed and k % 2 else (b, b + 1, b + 2, b + 3))
    return Mesh(np.array(conn), np.array([(x, y, 0.0) for x, y in pts]),
                compute_layers=False, validate=False)


@pytest.mark.parametrize("mixed", [False, True])
def test_graded_quad_mesh(mixed):
    m = _quad_mesh(mixed)
    assert m.find_element(np.array([99.5, 50.0])) == 0
    assert m.find_element(np.array([100.1, 50.0])) == -1


def test_single_tiny_quad():
    pts = np.array([(0, 0, 0), (1e-6, 0, 0), (1e-6, 1e-6, 0), (0, 1e-6, 0)], float)
    m = Mesh(np.array([[0, 1, 2, 3]]), pts, compute_layers=False, validate=False)
    assert m.find_element(np.array([7e-7, 2e-7])) == 0    # lower-right half
    assert m.find_element(np.array([2e-7, 7e-7])) == 0    # upper-left half
    assert m.find_element(np.array([2e-6, 2e-6])) == -1


# ---------------------------------------------------------------- lazy build (#366)
QUERIES = {
    "find_element": lambda m: m.find_element(np.array([1.3, 0.8])),
    "find_elements_in_radius": lambda m: sorted(m.find_elements_in_radius(np.array([1.3, 0.8]), 0.9).tolist()),
    "nearest_vertices": lambda m: m.nearest_vertices(np.array([1.3, 0.8]), k=3).tolist(),
    "nearest_elements": lambda m: m.nearest_elements(np.array([1.3, 0.8]), k=3).tolist(),
}


@pytest.mark.parametrize("name", sorted(QUERIES))
def test_first_query_builds_indices_when_construction_skipped_them(name):
    lazy = grid_mesh(4, 4, build_spatial_indices=False)
    ref = grid_mesh(4, 4)
    assert not hasattr(lazy, "_centroid_tree") and not hasattr(lazy, "_vertex_tree")
    assert QUERIES[name](lazy) == QUERIES[name](ref)
    assert hasattr(lazy, "_centroid_tree") and hasattr(lazy, "_vertex_tree")


# ---------------------------------------------------------------- split_triangle guard (#365 ruling)
def _single_triangle(leg):
    pts = np.array([(0, 0, 0), (leg, 0, 0), (0, leg, 0)], float)
    return Mesh(np.array([[0, 1, 2]]), pts, compute_layers=False, compute_adjacencies=True)


@pytest.mark.parametrize("leg", [9e-4, 1e-6, 1e-9])
@pytest.mark.parametrize("many", [False, True])
def test_split_triangle_on_small_right_triangle(leg, many):
    m = _single_triangle(leg)
    mut = MutableMesh(m)
    ids = mut.split_triangles(np.array([0])) if many else mut.split_triangle(0)
    assert m.n_elems == 3 and len(ids) == 3
    for e in ids:
        assert m.find_element(true_centroid(m, int(e))) == e


@pytest.mark.parametrize("leg", [1.0, 1e-6])
def test_split_triangle_still_rejects_outside_point_and_collinear_triangle(leg):
    m = _single_triangle(leg)
    with pytest.raises(RuntimeError):
        MutableMesh(m).split_triangle(0, np.array([leg, leg]))
    flat = Mesh(np.array([[0, 1, 2]]), np.array([(0, 0, 0), (leg, 0, 0), (2 * leg, 0, 0)], float),
                compute_layers=False, compute_adjacencies=True, validate=False)
    with pytest.raises(RuntimeError):
        MutableMesh(flat).split_triangle(0)
    with pytest.raises(RuntimeError):
        MutableMesh(flat).split_triangles(np.array([0]))


# ---------------------------------------------------------------- tombstoned rows
def test_find_element_ignores_tombstoned_rows():
    m = grid_mesh(12, 12)
    mut = MutableMesh(m)
    for ix, iy in [(2, 2), (5, 2), (8, 2), (2, 6), (5, 6), (8, 6)]:
        mut.remove_vertex(iy * 13 + ix)
    last = m.points[-1, :2]
    q = last + np.array([-0.3, -0.1])                     # dead rows point at the last vertex
    truth = brute_force(m, q)
    assert truth
    assert m.find_element(q) in truth


# ---------------------------------------------------------------- regression against 1.9.0
def _old_point_in_triangle(p, v0, v1, v2):
    denom = (v1[1] - v2[1]) * (v0[0] - v2[0]) + (v2[0] - v1[0]) * (v0[1] - v2[1])
    if abs(denom) < 1e-10:
        return False
    a = ((v1[1] - v2[1]) * (p[0] - v2[0]) + (v2[0] - v1[0]) * (p[1] - v2[1])) / denom
    b = ((v2[1] - v0[1]) * (p[0] - v2[0]) + (v0[0] - v2[0]) * (p[1] - v2[1])) / denom
    c = 1 - a - b
    return a >= -1e-10 and b >= -1e-10 and c >= -1e-10


def _old_find_element(mesh, tree, p):
    """Frozen copy of the 1.9.0 algorithm: 20 nearest centroids, first hit wins."""
    _, cand = tree.query(p, k=min(20, mesh.n_elems))
    for e in np.atleast_1d(cand):
        row = mesh.connectivity_list[e]
        if np.all(row == 0):
            continue
        v = mesh.points[row, :2]
        if row.size == 3 or row[3] == row[0]:
            hit = _old_point_in_triangle(p, v[0], v[1], v[2])
        else:
            hit = _old_point_in_triangle(p, v[0], v[1], v[2]) or _old_point_in_triangle(p, v[0], v[2], v[3])
        if hit:
            return int(e)
    return -1


@pytest.mark.parametrize("name", FIXTURES)
def test_matches_1_9_0_on_fixtures(name):
    from scipy.spatial import cKDTree
    m = Mesh.read_from_fort14(fixture_path(name), compute_layers=False)
    tree = cKDTree(m._get_centroids())
    lo, hi = m.points[:, :2].min(axis=0), m.points[:, :2].max(axis=0)
    pad = 0.1 * (hi - lo)
    pts = np.random.default_rng(7).uniform(lo - pad, hi + pad, size=(2000, 2))
    assert [m.find_element(p) for p in pts] == [_old_find_element(m, tree, p) for p in pts]


# ---------------------------------------------------------------- copy
def test_copy_after_fallback_query_answers_the_same():
    m = graded_mesh()
    qs = [np.array(q) for q in [(49.5, 49.9), (60.0, 60.0), (10.0, 10.0), (1e4, 1e4)]]
    expected = [m.find_element(q) for q in qs]            # (49.5, 49.9) and the outside points use pass 2
    c = m.copy()
    assert [c.find_element(q) for q in qs] == expected
    c.change_points(c.points[:, :2] + 5.0, acknowledge_change=True)
    assert c.find_element(np.array([54.5, 54.9])) == 0
    assert m.find_element(np.array([49.5, 49.9])) == 0


# ---------------------------------------------------------------- reflex quads (#374)

_DART = np.array([[4, 0], [1, 1], [0, 4], [0, 0]], float)   # reflex corner at (1, 1)


@pytest.mark.parametrize("shift", range(4))
@pytest.mark.parametrize("flip", [False, True])
@pytest.mark.parametrize("scale", [1.0, 1e-5])
def test_reflex_quad_matches_polygon(shift, flip, scale):
    """Every start vertex and both windings agree with a reference polygon test."""
    from matplotlib.path import Path as Polygon
    xy = np.roll(_DART, shift, axis=0)
    if flip:
        xy = xy[::-1]
    m = Mesh(np.array([[0, 1, 2, 3]]), np.column_stack([xy * scale, np.zeros(4)]),
             compute_layers=False)
    grid = np.random.default_rng(374).uniform(-0.5, 4.5, (400, 2))
    want = Polygon(_DART).contains_points(grid)
    got = [m.find_element(p * scale) == 0 for p in grid]
    assert want.any() and not want.all()
    np.testing.assert_array_equal(got, want)


def test_reflex_quad_issue_repro():
    pts = np.column_stack([_DART, np.zeros(4)])
    m = Mesh(connectivity=np.array([[0, 1, 2, 3]]), points=pts, compute_layers=False)
    p = np.array([1.5, 1.5])
    assert not m._point_in_quad(p, *pts[:, :2])
    assert m.find_element(p) == -1
    assert m.find_element(np.array([0.5, 0.5])) == 0


def test_convex_quads_keep_their_split():
    """Convex quads give the result of the two v0-v2 triangles, edges included."""
    rng = np.random.default_rng(0)
    m = Mesh(np.array([[0, 1, 2, 3]]), np.array([[0, 0, 0], [1, 0, 0], [1, 1, 0], [0, 1, 0]], float),
             compute_layers=False)
    for _ in range(200):
        t = np.sort(rng.uniform(0, 2 * np.pi, 4))
        q = np.column_stack([np.cos(t), np.sin(t)])
        pts = np.vstack([rng.uniform(-1, 1, (10, 2)), q, (q + np.roll(q, -1, axis=0)) / 2])
        for p in pts:
            old = (m._point_in_triangle(p, q[0], q[1], q[2])
                   or m._point_in_triangle(p, q[0], q[2], q[3]))
            assert m._point_in_quad(p, *q) == old
