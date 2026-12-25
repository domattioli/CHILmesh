"""collapse_edge keeps the domain; writers leave deleted elements out."""
import warnings

import numpy as np
import pytest

from chilmesh import CHILmesh, MutableMesh

SQUARE = np.array([[1, 1, 0], [0, 0, 0], [2, 0, 0], [2, 2, 0], [0, 2, 0]], float)


def grid(n=6, quads=False):
    x, y = np.meshgrid(np.arange(n, dtype=float), np.arange(n, dtype=float))
    i = (np.arange(n - 1)[:, None] * n + np.arange(n - 1)).ravel()
    conn = (np.c_[i, i + 1, i + n + 1, i + n] if quads
            else np.r_[np.c_[i, i + 1, i + n + 1], np.c_[i, i + n + 1, i + n]])
    return CHILmesh(connectivity=conn, points=np.c_[x.ravel(), y.ravel(), np.zeros(n * n)])


def area(mesh):
    live = mesh.connectivity_list[:, 0] >= 0
    return np.abs(mesh.signed_area()[live]).sum()


def edge(mesh, a, b):
    return mesh.adjacencies["EdgeMap"].find_edge(a, b)


def test_collapse_keeps_the_boundary_endpoint():
    """Node 0 is the centre, so the lower id used to win and cut the square in half."""
    mesh = CHILmesh(connectivity=np.array([[1, 2, 0], [2, 3, 0], [3, 4, 0], [4, 1, 0]]), points=SQUARE)
    assert MutableMesh(mesh).collapse_edge(edge(mesh, 0, 1)) == 1
    assert area(mesh) == pytest.approx(4.0)


def test_collapse_refuses_quads_and_two_boundary_ends():
    quads = grid(4, quads=True)
    with pytest.raises(ValueError, match="not a triangle"):
        MutableMesh(quads).collapse_edge(edge(quads, 5, 6))
    two = CHILmesh(connectivity=np.array([[0, 1, 2], [0, 2, 3]]), points=SQUARE[[1, 2, 3, 4]])
    with pytest.raises(ValueError, match="boundary vertices"):
        MutableMesh(two).collapse_edge(edge(two, 0, 2))
    assert area(quads) == pytest.approx(9.0) and area(two) == pytest.approx(4.0)


def test_random_collapses_keep_the_area():
    rng = np.random.default_rng(0)
    done = 0
    for _ in range(60):
        mesh = grid(5)
        try:
            MutableMesh(mesh).collapse_edge(int(rng.integers(mesh.n_edges)))
        except (ValueError, RuntimeError):
            continue
        done += 1
        assert area(mesh) == pytest.approx(16.0)
    assert done > 5


FORMATS = {
    "out.14": (lambda m, p: m.write_to_fort14(p), CHILmesh.read_from_fort14),
    "out.2dm": (lambda m, p: m.write_to_2dm(p), CHILmesh.read_from_2dm),
    "out.gr3": (lambda m, p: m.write_to_gr3(p), CHILmesh.read_from_gr3),
    "v4.msh": (lambda m, p: m.write_to_msh(p), CHILmesh.read_from_msh),
    "v2.msh": (lambda m, p: m.write_to_msh(p, version="2.2"), CHILmesh.read_from_msh),
    "out.chil": (lambda m, p: m.save(p), CHILmesh.load),
}
EDITS = {
    "collapse_edge": lambda m: MutableMesh(m).collapse_edge(edge(m, 14, 15)),
    "remove_vertex": lambda m: MutableMesh(m).remove_vertex(14),
    "merge_elements": lambda m: MutableMesh(m).merge_elements(0, 25),
    "insert_vertex": lambda m: MutableMesh(m).insert_vertex(np.array([2.4, 2.2])),
}


@pytest.mark.parametrize("name", FORMATS)
@pytest.mark.parametrize("edit", EDITS)
def test_file_written_after_a_delete_loads(tmp_path, name, edit):
    write, read = FORMATS[name]
    mesh = grid()
    EDITS[edit](mesh)
    conn = mesh.connectivity_list
    live = conn[conn[:, 0] >= 0]
    assert len(live) < mesh.n_elems
    before = conn.copy()
    path = tmp_path / name
    with pytest.warns(UserWarning, match=f"{mesh.n_elems - len(live)} deleted element") as rec:
        write(mesh, str(path))
    assert len([w for w in rec if "deleted element" in str(w.message)]) == 1
    assert rec[0].filename == __file__
    assert np.array_equal(mesh.connectivity_list, before)
    back = read(path)
    assert back.n_elems == len(live)
    assert (sorted(tuple(sorted({int(v) for v in r})) for r in back.connectivity_list)
            == sorted(tuple(sorted({int(v) for v in r})) for r in live))


def test_no_warning_without_deleted_rows(tmp_path):
    with warnings.catch_warnings():
        warnings.simplefilter("error")
        for name, (write, _) in FORMATS.items():
            write(grid(), str(tmp_path / name))


def test_gr3_id_map_skips_deleted_elements(tmp_path):
    mesh = grid()
    mesh.source_element_ids = np.arange(mesh.n_elems) + 100
    EDITS["merge_elements"](mesh)
    with pytest.warns(UserWarning, match="deleted"):
        ids = mesh.write_to_gr3(tmp_path / "o.gr3")["element_id_map"]
    assert len(ids) == mesh.n_elems - 1 and 125 not in ids and ids[126] == 26


@pytest.mark.parametrize("edit", EDITS)
def test_element_searches_skip_deleted_elements(edit):
    mesh = grid()
    EDITS[edit](mesh)
    live = set(np.flatnonzero(mesh.connectivity_list[:, 0] >= 0).tolist())
    everywhere = mesh.points.mean(axis=0)[:2]
    assert set(mesh.nearest_elements(everywhere, k=mesh.n_elems).tolist()) == live
    assert set(mesh.find_elements_in_radius(everywhere, 1e3).tolist()) == live
    for p in mesh.points[[0, -1], :2]:
        got = mesh.nearest_elements(p, k=1)
        assert got.shape == (1,) and int(got[0]) in live


@pytest.mark.parametrize("solver", ["direct", "iterative"])
@pytest.mark.parametrize("edit", EDITS)
def test_fem_smoother_runs_after_a_delete(edit, solver):
    mesh = grid()
    inner = np.setdiff1d(np.arange(36), mesh.edge2vert(mesh.boundary_edges()).ravel())
    mesh.points[inner, :2] += np.random.default_rng(0).uniform(-.2, .2, (len(inner), 2))
    mesh.rebuild_adjacencies()
    EDITS[edit](mesh)
    old = mesh.points.copy()
    new = mesh.direct_smoother(solver=solver)
    used = np.unique(mesh.connectivity_list[mesh.connectivity_list[:, 0] >= 0])
    loose = np.setdiff1d(np.arange(mesh.n_verts), used)
    assert np.isfinite(new).all() and not np.allclose(new, old)
    assert np.array_equal(new[loose], old[loose])
    # Same answer as on a clean mesh that never had deleted rows or loose vertices.
    remap = np.full(mesh.n_verts, -1)
    remap[used] = np.arange(len(used))
    clean = CHILmesh(connectivity=remap[mesh.connectivity_list[mesh.connectivity_list[:, 0] >= 0]],
                     points=old[used])
    assert np.allclose(new[used], clean.direct_smoother(solver=solver), atol=1e-5)
