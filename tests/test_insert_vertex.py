"""insert_vertex keeps every vertex, the area and the depth field."""
import numpy as np
import pytest

from chilmesh import CHILmesh, MutableMesh, examples


def fresh(name):
    f = getattr(examples, name)
    return getattr(f, "__wrapped__", f)()


def grid(n=6, quads=False, jitter=0.0):
    x, y = np.meshgrid(np.arange(n, dtype=float), np.arange(n, dtype=float))
    p = np.c_[x.ravel(), y.ravel()]
    inner = ((p > 0) & (p < n - 1)).all(axis=1)
    p[inner] += np.random.default_rng(1).uniform(-jitter, jitter, (inner.sum(), 2))
    i = (np.arange(n - 1)[:, None] * n + np.arange(n - 1)).ravel()
    conn = (np.c_[i, i + 1, i + n + 1, i + n] if quads
            else np.r_[np.c_[i, i + 1, i + n + 1], np.c_[i, i + n + 1, i + n]])
    return CHILmesh(connectivity=conn, points=np.c_[p, 3 + 2 * p[:, 0] - p[:, 1]])


def live(mesh):
    return mesh.connectivity_list[mesh.connectivity_list[:, 0] >= 0]


def used(mesh):
    return set(np.unique(live(mesh)).tolist())


def check(mesh, area, before, inserted):
    areas = mesh.signed_area()[mesh.connectivity_list[:, 0] >= 0]
    assert (areas > 0).all() and areas.sum() == pytest.approx(area)
    assert used(mesh) == before | set(inserted)
    e2e = mesh.adjacencies["Edge2Elem"]
    assert len(mesh.adjacencies["EdgeMap"]) == mesh.n_edges == len(e2e)


@pytest.mark.parametrize("make", [
    lambda: fresh("annulus"), lambda: fresh("donut"), lambda: fresh("structured"), lambda: fresh("quad_2x2"),
    lambda: grid(jitter=0.35), lambda: grid(quads=True), lambda: grid(quads=True, jitter=0.2)])
def test_random_inserts_keep_vertices_and_area(make):
    mesh = make()
    area, before = mesh.signed_area().sum(), used(mesh)
    rng, inserted = np.random.default_rng(0), []
    for _ in range(25):
        rows = live(mesh)
        ring = list(dict.fromkeys(int(v) for v in rows[rng.integers(len(rows))]))[:3]
        point = rng.dirichlet(np.ones(3)) @ mesh.points[ring, :2]
        inserted.append(MutableMesh(mesh).insert_vertex(point))
        check(mesh, area, before, inserted)


@pytest.mark.parametrize("quads", [False, True])
def test_depth_is_interpolated(quads):
    """The grid depth is a plane, so linear interpolation is exact."""
    mesh = grid(quads=quads, jitter=0.0)
    m = MutableMesh(mesh)
    ids = [m.insert_vertex(np.array(p)) for p in ([2.3, 1.4], [0.2, 4.7])]
    if not quads:
        n = mesh.n_verts
        m.split_triangle(int(np.flatnonzero(mesh.connectivity_list[:, 0] >= 0)[0]))
        ids.append(n)
        u, v = next((int(a), int(b)) for e, (a, b) in enumerate(mesh.edge2vert())
                    if (mesh.edge2elem()[e] >= 0).all())
        n = mesh.n_verts
        m.split_edge(u, v, at=0.25)
        ids.append(n)
    p = mesh.points[ids]
    assert p[:, 2] == pytest.approx(3 + 2 * p[:, 0] - p[:, 1])


def test_point_on_interior_and_boundary_edges():
    mesh = grid()
    before, inserted = used(mesh), []
    for point in ([2.5, 2.0], [2.5, 3.5], [1.5, 0.0], [5.0, 2.25]):
        inserted.append(MutableMesh(mesh).insert_vertex(np.array(point)))
        check(mesh, 25.0, before, inserted)
    rim = set(mesh.edge2vert(mesh.boundary_edges()).ravel().tolist())
    assert set(inserted[2:]) <= rim and not set(inserted[:2]) & rim


def test_point_on_a_vertex_raises_and_changes_nothing():
    mesh = grid()
    conn = mesh.connectivity_list.copy()
    with pytest.raises(ValueError, match="existing vertex"):
        MutableMesh(mesh).insert_vertex(np.array([2.0, 2.0]))
    assert np.array_equal(mesh.connectivity_list, conn) and mesh.n_verts == 36


def test_delaunay_mesh_stays_delaunay():
    from scipy.spatial import Delaunay
    pts = np.random.default_rng(3).uniform(size=(40, 2))
    tri = Delaunay(pts).simplices
    mesh = CHILmesh(connectivity=tri, points=np.c_[pts, np.zeros(40)])
    extra = np.random.default_rng(4).uniform(0.35, 0.65, (15, 2))
    for p in extra:
        MutableMesh(mesh).insert_vertex(p)
    want = {frozenset(map(int, t)) for t in Delaunay(np.vstack([pts, extra])).simplices}
    assert {frozenset(map(int, t)) for t in live(mesh)} == want


def test_smooth_topology_runs_whole_passes():
    """One pass used to stop after its first swap."""
    mesh = grid(9, jitter=0.4)
    swapped = MutableMesh(mesh).smooth_topology(max_passes=50)
    assert MutableMesh(mesh).smooth_topology() == 0 and swapped > 0
    other = grid(9, jitter=0.4)
    assert MutableMesh(other).smooth_topology(max_passes=1) > 1
    assert other.signed_area().min() > 0
    assert other.signed_area().sum() == pytest.approx(64.0)
