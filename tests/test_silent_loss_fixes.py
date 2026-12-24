"""Readers, writers and helpers that used to lose data or miscount without an error."""
import copy
import datetime as dt

import numpy as np
import pytest

from chilmesh import CHILmesh, examples, read_fort14_raw
from chilmesh.boundary_forcing_io import read_fort24
from chilmesh.bridge import MeshAdapterForADMESH
from chilmesh.fort14_io import Fort14ParseError
from chilmesh.fort22_io import StormRecord, StormTrack, read_fort22_besttrack, write_fort22_besttrack
from chilmesh.geometry import hausdorff_distance, haversine_m
from chilmesh.layer_paths import _SeedPicker
from chilmesh.mutations import MutableMesh
from chilmesh.owi_io import OWISnapshot, read_owi, write_owi

HEAD = "g\n1 3\n1 0 0 1\n2 1 0 1\n3 0 1 1\n1 3 1 2 3\n"
BOUNDARY = "1\n2\n2\n1\n2\n0\n0\n"
SQUARE = np.array([[0, 0, 0], [1, 0, 0], [1, 1, 0], [0, 1, 0]], float)


def put(tmp_path, text, name="a.14"):
    p = tmp_path / name
    p.write_text(text)
    return p


# --- fort.14 -----------------------------------------------------------------
def test_raw_blank_row_before_boundaries_raises(tmp_path):
    with pytest.raises(Fort14ParseError, match="blank line 7 before the boundary block at line 8"):
        read_fort14_raw(put(tmp_path, HEAD + "\n" + BOUNDARY))
    assert len(read_fort14_raw(put(tmp_path, HEAD + BOUNDARY)).open_boundaries) == 1


@pytest.mark.parametrize("tail", ["", "\n", "\n\n", "\nmade by hand\n"])
def test_raw_blank_tail_is_still_no_boundary(tmp_path, tail):
    assert not read_fort14_raw(put(tmp_path, HEAD + tail)).boundaries_present


@pytest.mark.parametrize("text, what", [
    ("g\n1 3\n1 0 0 1\n1 1 0 1\n3 0 1 1\n1 3 1 2 3\n", "duplicate node id 1"),
    ("g\n2 4\n1 0 0 1\n2 1 0 1\n3 1 1 1\n4 0 1 1\n1 3 1 2 3\n1 3 1 3 4\n", "duplicate element id 1"),
])
def test_raw_duplicate_ids_raise(tmp_path, text, what):
    with pytest.raises(Fort14ParseError, match=what):
        read_fort14_raw(put(tmp_path, text))


def test_report_says_where_the_ids_are(tmp_path):
    rows = "{0} 0 0 1\n{1} 1 0 1\n{2} 0 1 1\n1 3 1 2 3\n"
    swapped = CHILmesh.read_from_fort14(put(tmp_path, "g\n1 3\n" + rows.format(2, 1, 3)), report=True)
    text = swapped.last_fort14_report.by_block("nodes")[0].detail
    assert "id order" in text and "source_node_ids" not in text
    sparse = CHILmesh.read_from_fort14(
        put(tmp_path, "g\n1 3\n10 0 0 1\n5 1 0 1\n7 0 1 1\n1 3 10 5 7\n"), report=True)
    assert "source_node_ids" in sparse.last_fort14_report.by_block("nodes")[0].detail
    assert sparse.source_node_ids.tolist() == [5, 7, 10]


@pytest.mark.parametrize("ext", ["14", "2dm", "gr3"])
def test_five_node_element_is_not_cut(tmp_path, ext):
    pts = np.array([[0, 0, 0], [2, 0, 0], [3, 2, 0], [1, 3, 0], [-1, 2, 0]], float)
    mesh = CHILmesh(connectivity=np.array([[0, 1, 2, 3, 4]]), points=pts, compute_layers=False)
    out = put(tmp_path, "keep me", f"p.{ext}")
    with pytest.raises(ValueError, match="5 nodes"):
        mesh.save(out)
    assert out.read_text() == "keep me"


@pytest.mark.parametrize("adjacencies", [True, False])
def test_padded_triangles_are_written_as_triangles(tmp_path, adjacencies):
    conn = np.array([[0, 1, 2, 2], [0, 2, 3, 3]])
    mesh = CHILmesh(connectivity=conn, points=SQUARE, compute_layers=False, compute_adjacencies=adjacencies)
    out = tmp_path / "t.14"
    mesh.write_to_fort14(out)
    assert out.read_text().splitlines()[6:8] == ["1 3 1 2 3", "2 3 1 3 4"]


def test_split_triangle_after_split_edge_on_padded_mesh():
    mesh = CHILmesh(connectivity=np.array([[0, 1, 2, 2], [0, 2, 3, 3]]), points=SQUARE)
    edit = MutableMesh(mesh)
    edit.split_edge(0, 2)
    edit.split_triangle(0, mesh.points[mesh.connectivity_list[0, :3], :2].mean(axis=0))
    assert (mesh.connectivity_list[:, 3] == mesh.connectivity_list[:, 0]).all()
    assert mesh.signed_area().sum() == pytest.approx(1)


# --- other files ---------------------------------------------------------------
def test_owi_wind_file_cut_after_a_u_block_raises(tmp_path):
    p = tmp_path / "fort.222"
    ones = np.ones((2, 3))
    write_owi([OWISnapshot(dt.datetime(2011, 8, 21, h), 2, 3, .25, .25, 10., -80., u=ones, v=ones) for h in (0, 1)], p)
    assert len(read_owi(p)) == 2
    p.write_text("\n".join(p.read_text().splitlines()[:-1]) + "\n")
    with pytest.raises(ValueError, match="number of value blocks"):
        read_owi(p)


def test_owi_value_too_wide_raises(tmp_path):
    snap = OWISnapshot(dt.datetime(2011, 8, 21), 1, 2, .25, .25, 10., -80., values=np.full((1, 2), 101325.0))
    with pytest.raises(ValueError, match="hPa"):
        write_owi([snap], tmp_path / "fort.221")
    assert not (tmp_path / "fort.221").exists()


def test_fort24_gap_in_node_numbers_raises(tmp_path):
    rows = [f"{i} 0.0{i} {i}0.0" for i in range(1, 8)]
    head = ["M2 SAL", "0.00014", "1", "M2"]
    assert len(read_fort24(put(tmp_path, "\n".join(head + rows) + "\n", "fort.24"))[0].amp) == 7
    with pytest.raises(ValueError, match="expected node 4, found node 5"):
        read_fort24(put(tmp_path, "\n".join(head + rows[:3] + rows[4:]) + "\n", "fort.24"))
    with pytest.raises(ValueError, match="no node lines"):
        read_fort24(put(tmp_path, "\n".join(head) + "\n", "fort.24"))


def test_fort22_record_built_in_code_is_written(tmp_path):
    def record(extra):
        return StormRecord(time=dt.datetime(2011, 8, 21), lat=15., lon=-60., vmax=50., pmin=990.,
                           isotach=34., radii=[10., 20., 30., 40.], rmw=25., extra=extra)
    p = tmp_path / "fort.22"
    extra = ["AL", "09", "", "BEST", "0", "TS", "NEQ", "", ""]
    write_fort22_besttrack(StormTrack([record(extra)]), p)
    back = read_fort22_besttrack(p).records[0]
    assert (back.vmax, back.pmin, back.rmw, back.radii) == (50., 990., 25., [10., 20., 30., 40.])
    with pytest.raises(ValueError, match="record 1: extra has 0 values"):
        write_fort22_besttrack(StormTrack([record([])]), tmp_path / "x.22")


# --- adapter on a mixed mesh -----------------------------------------------------
@pytest.fixture
def mixed():
    """Unit square, a right triangle on its right side and a flat triangle on top."""
    pts = np.array([[0, 0, 0], [1, 0, 0], [1, 1, 0], [0, 1, 0], [2, 0, 0], [.5, 1.1, 0]], float)
    return CHILmesh(connectivity=np.array([[0, 1, 2, 3], [1, 4, 2, 1], [3, 2, 5, 3]]), points=pts)


def test_angle_summary_ignores_the_padding_slot(mixed):
    s = MeshAdapterForADMESH(mixed).get_element_angles_summary()
    flat = np.degrees(np.arctan2(.1, .5))
    assert s["min_angle_degrees"] == pytest.approx(flat)
    assert s["max_angle_degrees"] == pytest.approx(180 - 2 * flat)
    assert (s["elements_with_acute"], s["elements_with_obtuse"]) == (1, 1)
    s = MeshAdapterForADMESH(mixed).get_element_angles_summary(np.array([0, 1]))
    assert s["min_angle_degrees"] == pytest.approx(45)
    assert (s["elements_with_acute"], s["elements_with_obtuse"]) == (0, 0)


# --- tables --------------------------------------------------------------------
def test_compact_table_keeps_small_dict_habits():
    table = examples.quad_2x2().adjacencies["Vert2Edge"]
    assert list(reversed(table.keys())) == list(table)[::-1] and table.is_compact
    kind = type(table)
    assert kind() == {} and kind({1: {2}}) == {1: {2}} and kind.fromkeys([1]) == {1: None}


def test_edge_map_shallow_copy_is_independent():
    original = examples.quad_2x2().adjacencies["EdgeMap"]
    n = len(original)
    other = copy.copy(original)
    original.add_edge(0, 8)
    assert (len(original), len(other)) == (n + 1, n)
    assert len(other.to_list()) == n and other.find_edge(0, 8) is None


# --- same answers from the faster code ------------------------------------------
@pytest.mark.parametrize("crs", ["cartesian", "spherical"])
def test_hausdorff_matches_the_full_matrix(crs):
    rng = np.random.default_rng(1)
    a, b = (np.column_stack([rng.uniform(-180, 180, n), rng.uniform(-90, 90, n)]) for n in (80, 50))
    ax, ay, bx, by = a[:, None, 0], a[:, None, 1], b[None, :, 0], b[None, :, 1]
    d = np.hypot(ax - bx, ay - by) if crs == "cartesian" else haversine_m(ax, ay, bx, by)
    assert hausdorff_distance(a, b, crs=crs) == pytest.approx(max(d.min(1).max(), d.min(0).max()))


def test_seed_picker_matches_a_full_scan():
    rng = np.random.default_rng(2)
    for _ in range(30):
        pairs = {tuple(sorted(p)) for p in rng.integers(0, 15, (30, 2)).tolist() if p[0] != p[1]}
        adj = {v: [] for v in rng.permutation(15).tolist()}
        for e, (u, v) in enumerate(pairs):
            adj[u].append((v, e))
            adj[v].append((u, e))
        left, picker = {v: len(x) for v, x in adj.items()}, _SeedPicker(adj)
        for u, v in pairs:
            most = max(left.values())
            assert picker.pick() == next(w for w in adj if left[w] == most or (most <= 2 and left[w]))
            picker.use([u, v])
            left[u] -= 1
            left[v] -= 1
        assert picker.pick() is None


@pytest.mark.parametrize("pad", [False, True])
def test_split_triangles_matches_one_by_one(pad):
    def build():
        mesh = examples.annulus.__wrapped__()
        conn = mesh.connectivity_list[:, :3]
        return CHILmesh(connectivity=np.column_stack([conn, conn[:, 0]]) if pad else conn.copy(), points=mesh.points.copy())
    ids = [3, 0, 7, 3]  # element 3 twice: its first part is split again
    bulk, single = build(), build()
    new = MutableMesh(bulk).split_triangles(ids)
    old = [MutableMesh(single).split_triangle(i, single.points[single.connectivity_list[i, :3], :2].mean(axis=0)) for i in ids]
    assert new.tolist() == np.concatenate(old).tolist()
    assert np.array_equal(bulk.connectivity_list, single.connectivity_list)
    assert np.allclose(bulk.points, single.points)


# --- truss smoothing -----------------------------------------------------------
@pytest.mark.parametrize("guard", [False, True])
def test_sdf_smoothing_keeps_depths_and_boundary(guard):
    n = 9
    rng = np.random.default_rng(3)
    x, y = (g.ravel() for g in np.meshgrid(np.linspace(0, 1, n), np.linspace(0, 1, n)))
    inside = (x > 0) & (x < 1) & (y > 0) & (y < 1)
    x, y = x + inside * rng.uniform(-.03, .03, n * n), y + inside * rng.uniform(-.03, .03, n * n)
    order = rng.permutation(n * n)  # boundary vertices are not first
    pts = np.empty((n * n, 3))
    pts[order] = np.column_stack([x, y, 5 + 2 * x - 3 * y])
    quads = [(j * n + i, j * n + i + 1, (j + 1) * n + i + 1, (j + 1) * n + i) for j in range(n - 1) for i in range(n - 1)]
    tris = order[np.array([t for a, b, c, d in quads for t in ((a, b, c), (a, c, d))])]
    mesh = CHILmesh(connectivity=tris, points=pts)
    south = order[:n]
    mesh.boundary_segments, mesh.boundaries_present = [{"kind": "open", "ibtype": None, "nodes": south.copy()}], True
    where = mesh.points[south, :2].copy()

    def sdf(p):
        return -np.minimum(np.minimum(p[:, 0], 1 - p[:, 0]), np.minimum(p[:, 1], 1 - p[:, 1]))

    import warnings
    with warnings.catch_warnings():
        warnings.simplefilter("ignore")
        mesh.smooth_mesh("sdf", True, sdf=sdf, niter=20, enforce_non_degradation=guard)
        with pytest.raises(TypeError):
            mesh.smooth_mesh("sdf", True, sdf=sdf, bogus=3)
    assert np.allclose(mesh.points[:, 2], 5 + 2 * mesh.points[:, 0] - 3 * mesh.points[:, 1])
    assert mesh.boundaries_present and np.array_equal(mesh.points[mesh.boundary_segments[0]["nodes"], :2], where)
