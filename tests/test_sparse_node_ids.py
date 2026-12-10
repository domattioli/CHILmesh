"""Sparse node and element ids in fort.14 and 2dm readers.

Ids are mapped through file order; the file ids are kept in
``source_node_ids`` / ``source_element_ids`` only when they are not 1..N.
"""
import numpy as np
import pytest

from chilmesh import CHILmesh

# Nodes 10..60 (6 nodes), elements 5, 7, 9: one quad (10 20 30 40) and two tris.
SPARSE_14 = """sparse
3 6
10 0.0 0.0 0.0
20 1.0 0.0 0.0
30 1.0 1.0 0.0
40 0.0 1.0 0.0
50 2.0 0.0 0.0
60 2.0 1.0 0.0
5 4 10 20 30 40
7 3 20 50 30
9 3 50 60 30
1
2
2 0
60
50
1
5
5 0
50
20
10
40
30
"""

CONTIG_14 = """contig
2 4
1 0.0 0.0 0.0
2 1.0 0.0 0.0
3 1.0 1.0 0.0
4 0.0 1.0 0.0
1 3 1 2 3
2 3 1 3 4
1
2
2 0
1
2
1
3
3 0
2
3
4
"""

SPARSE_2DM = """MESH2D
E4Q 3 10 20 30 40 1
E3T 8 20 50 30 1
ND 10 0.0 0.0 0.0
ND 20 1.0 0.0 0.0
ND 30 1.0 1.0 0.0
ND 40 0.0 1.0 0.0
ND 50 2.0 0.0 0.0
NS 50 20 10 -40
"""


def _w(tmp_path, text, name):
    p = tmp_path / name
    p.write_text(text, encoding="utf-8")
    return p


def test_fort14_sparse_ids(tmp_path):
    m = CHILmesh.read_from_fort14(_w(tmp_path, SPARSE_14, "m.14"))
    assert m.n_verts == 6 and m.n_elems == 3
    assert np.array_equal(m.source_node_ids, [10, 20, 30, 40, 50, 60])
    assert np.array_equal(m.source_element_ids, [5, 7, 9])
    assert np.allclose(m.points[4], [2.0, 0.0, 0.0])
    segs = m.boundary_segments
    assert [s["kind"] for s in segs] == ["open", "flow"]
    assert segs[0]["nodes"].tolist() == [5, 4]
    assert segs[1]["nodes"].tolist() == [4, 1, 0, 3, 2]
    # element 7 is the tri on file nodes 20, 50, 30
    tri = sorted(sorted(set(r.tolist())) for r in m.connectivity_list)
    assert [1, 2, 4] in tri and [2, 4, 5] in tri


def test_fort14_unknown_element_id(tmp_path):
    bad = SPARSE_14.replace("7 3 20 50 30", "7 3 20 51 30")
    with pytest.raises(ValueError, match="element 7.*unknown node id 51"):
        CHILmesh.read_from_fort14(_w(tmp_path, bad, "m.14"))


def test_fort14_unknown_boundary_id(tmp_path):
    bad = SPARSE_14.replace("\n60\n50\n", "\n60\n55\n", 1)
    with pytest.raises(ValueError, match="boundary.*unknown node id 55"):
        CHILmesh.read_from_fort14(_w(tmp_path, bad, "m.14"))


def test_fort14_duplicate_node_id(tmp_path):
    bad = SPARSE_14.replace("20 1.0 0.0 0.0", "10 1.0 0.0 0.0", 1)
    with pytest.raises(ValueError, match="duplicate node id 10"):
        CHILmesh.read_from_fort14(_w(tmp_path, bad, "m.14"))


def test_fort14_contiguous_unchanged(tmp_path):
    m = CHILmesh.read_from_fort14(_w(tmp_path, CONTIG_14, "c.14"))
    assert not hasattr(m, "source_node_ids")
    assert not hasattr(m, "source_element_ids")
    assert m.n_verts == 4 and m.n_elems == 2
    assert m.boundary_segments[0]["nodes"].tolist() == [0, 1]
    assert m.boundary_segments[1]["nodes"].tolist() == [1, 2, 3]


def test_2dm_sparse_ids(tmp_path):
    m = CHILmesh.read_from_2dm(_w(tmp_path, SPARSE_2DM, "m.2dm"))
    assert m.n_verts == 5 and m.n_elems == 2  # no max+1 padding
    assert np.array_equal(m.source_node_ids, [10, 20, 30, 40, 50])
    assert np.array_equal(m.source_element_ids, [3, 8])
    assert m.boundary_segments[0]["kind"] == "nodestring"
    assert m.boundary_segments[0]["nodes"].tolist() == [4, 1, 0, 3]


def test_2dm_duplicate_node_id(tmp_path):
    bad = SPARSE_2DM.replace("ND 20", "ND 10")
    with pytest.raises(ValueError, match="duplicate node id 10"):
        CHILmesh.read_from_2dm(_w(tmp_path, bad, "m.2dm"))


def test_2dm_unknown_element_and_ns_id(tmp_path):
    with pytest.raises(ValueError, match="element 8.*unknown node id 51"):
        CHILmesh.read_from_2dm(_w(tmp_path, SPARSE_2DM.replace("E3T 8 20 50", "E3T 8 20 51"), "a.2dm"))
    with pytest.raises(ValueError, match="nodestring.*unknown node id 99"):
        CHILmesh.read_from_2dm(_w(tmp_path, SPARSE_2DM.replace("NS 50", "NS 99"), "b.2dm"))


def test_2dm_contiguous_unchanged(tmp_path):
    txt = "MESH2D\nE3T 1 1 2 3 1\nND 1 0 0 0\nND 2 1 0 0\nND 3 0 1 0\nNS 1 2 -3\n"
    m = CHILmesh.read_from_2dm(_w(tmp_path, txt, "c.2dm"))
    assert not hasattr(m, "source_node_ids") and not hasattr(m, "source_element_ids")
    assert m.n_verts == 3
    assert m.boundary_segments[0]["nodes"].tolist() == [0, 1, 2]


def test_writers_renumber_to_1_to_n(tmp_path):
    m = CHILmesh.read_from_fort14(_w(tmp_path, SPARSE_14, "m.14"))
    out = tmp_path / "o.14"
    m.write_to_fort14(str(out))
    back = CHILmesh.read_from_fort14(out)
    assert not hasattr(back, "source_node_ids")
    assert back.n_verts == 6


def test_fort14_permutation_ids_match_dev_layout(tmp_path):
    # ids are a permutation of 1..N: node id k lands at index k-1, no attribute.
    txt = """perm
2 4
3 1.0 1.0 0.0
1 0.0 0.0 0.0
2 1.0 0.0 0.0
4 0.0 1.0 0.0
1 3 1 2 3
2 3 1 3 4
0
0
0
0
"""
    m = CHILmesh.read_from_fort14(_w(tmp_path, txt, "p.14"))
    assert np.allclose(m.points[:, :2], [[0, 0], [1, 0], [1, 1], [0, 1]])
    assert m.connectivity_list.tolist() == [[0, 1, 2], [0, 2, 3]]
    assert not hasattr(m, "source_node_ids")
    assert not hasattr(m, "source_element_ids")


def test_2dm_permutation_ids_match_dev_layout(tmp_path):
    txt = ("MESH2D\nE3T 1 1 2 3 1\nND 3 0 1 0\nND 1 0 0 0\nND 2 1 0 0\n"
           "NS 1 2 -3\n")
    m = CHILmesh.read_from_2dm(_w(tmp_path, txt, "p.2dm"))
    assert np.allclose(m.points[:, :2], [[0, 0], [1, 0], [0, 1]])
    assert m.connectivity_list.tolist() == [[0, 1, 2]]
    assert not hasattr(m, "source_node_ids")
    assert m.boundary_segments[0]["nodes"].tolist() == [0, 1, 2]


def test_sparse_unsorted_ids_use_sorted_order(tmp_path):
    txt = SPARSE_2DM.replace("ND 10 0.0 0.0 0.0\n", "").replace(
        "ND 50 2.0 0.0 0.0\n", "ND 50 2.0 0.0 0.0\nND 10 0.0 0.0 0.0\n")
    m = CHILmesh.read_from_2dm(_w(tmp_path, txt, "u.2dm"))
    assert np.array_equal(m.source_node_ids, [10, 20, 30, 40, 50])
    assert np.allclose(m.points[0], [0, 0, 0]) and np.allclose(m.points[4], [2, 0, 0])


def test_fort14_boundary_id_outside_file_raises(tmp_path):
    bad = CONTIG_14.replace("\n1\n2\n2 0\n1\n2\n", "\n1\n2\n2 0\n1\n9\n", 1)
    with pytest.raises(ValueError, match=r"fort\.14 boundary.*unknown node id 9"):
        CHILmesh.read_from_fort14(_w(tmp_path, bad, "b.14"))


def test_id_errors_share_one_class(tmp_path):
    from chilmesh.CHILmesh import _MeshIdError
    with pytest.raises(_MeshIdError, match="2dm duplicate node id"):
        CHILmesh.read_from_2dm(_w(tmp_path, SPARSE_2DM.replace("ND 20", "ND 10"), "d.2dm"))
    with pytest.raises(_MeshIdError, match="fort.14 duplicate node id"):
        CHILmesh.read_from_fort14(_w(
            tmp_path, SPARSE_14.replace("20 1.0 0.0 0.0", "10 1.0 0.0 0.0", 1), "d.14"))
