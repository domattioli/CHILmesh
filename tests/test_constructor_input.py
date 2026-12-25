"""The constructor stores one padding form and leaves the arrays of the caller alone."""
import numpy as np
import pytest

from chilmesh import CHILmesh

PTS = np.array([[0, 0, 1], [1, 0, 1], [0, 1, 1], [1, 1, 1.0]])
FORMS = [[0, 1, 2, -1], [0, 1, 2, 2], [0, 0, 1, 2], [0, 1, 1, 2], [0, 1, 2, 0], [0, 1, 2, 1], [0, 1, 0, 2]]
BACK = [[0, 2, 1, -1], [0, 2, 1, 1], [0, 0, 2, 1], [0, 2, 2, 1], [0, 2, 1, 0]]


@pytest.mark.parametrize("row", FORMS + BACK)
@pytest.mark.parametrize("layers", [True, False])
def test_every_padded_form_is_a_triangle(row, layers, tmp_path):
    m = CHILmesh(np.array([row, [1, 3, 2, 1]]), PTS.copy(), compute_layers=layers)
    assert m.connectivity_list.tolist() == [[0, 1, 2, 0], [1, 3, 2, 1]]
    assert m.type == "Triangular"
    np.testing.assert_allclose(m.signed_area(), 0.5)
    m.write_to_fort14(str(tmp_path / "a.14"))
    assert (tmp_path / "a.14").read_text().splitlines()[6:8] == ["1 3 1 2 3", "2 3 2 4 3"]
    assert CHILmesh.read_from_fort14(tmp_path / "a.14").connectivity_list.shape == (2, 3)


def test_padded_form_next_to_a_quad(tmp_path):
    pts = np.array([[0, 0], [1, 0], [1, 1], [0, 1], [2, 0.5]])
    m = CHILmesh(np.array([[0, 1, 2, 3], [1, 4, 2, -1]]), pts)
    assert m.connectivity_list.tolist() == [[0, 1, 2, 3], [1, 4, 2, 1]]
    assert m.type == "Mixed-Element" and m.n_edges == 6
    np.testing.assert_allclose(m.signed_area(), [1.0, 0.5])


@pytest.mark.parametrize("gone", [[-1, -1, -1, -1], [0, 0, 0, 0]])
def test_deleted_rows_stay(gone):
    conn = np.array([[0, 1, 2, -1], gone, [1, 3, 2, 1]])
    m = CHILmesh(conn, PTS, compute_layers=False)
    assert m.connectivity_list.tolist() == [[0, 1, 2, 0], gone, [1, 3, 2, 1]]


@pytest.mark.parametrize("row", [[0, 1, -1, -1], [0, -1, 1, 2], [-1, 0, 1, 2]])
def test_a_row_without_three_corners_is_refused(row):
    with pytest.raises(ValueError, match="negative vertex id"):
        CHILmesh(np.array([[0, 1, 2, 0], row]), PTS)


def test_padding_after_an_edit_by_hand():
    m = CHILmesh(np.array([[0, 1, 2, 0], [1, 3, 2, 1]]), PTS)
    m.connectivity_list = np.array([[0, 0, 1, 2], [1, 3, 2, -1]])
    m.rebuild_adjacencies()
    assert m.connectivity_list.tolist() == [[0, 1, 2, 0], [1, 3, 2, 1]]


@pytest.mark.parametrize("conn", [[[0, 2, 1]], [[0, 2, 1, 0]], [[0, 1, 2, -1]], [[0, 1, 2, 2]], [[0, 2, 3, 1]], [[0, 1, 2]]])
@pytest.mark.parametrize("cols", [2, 3])
@pytest.mark.parametrize("read_only", [False, True])
def test_input_arrays_are_not_changed(conn, cols, read_only):
    conn, pts = np.array(conn), PTS[:, :cols].copy()
    conn.setflags(write=not read_only)
    pts.setflags(write=not read_only)
    before = conn.copy(), pts.copy()
    m = CHILmesh(conn, pts)
    assert (m.signed_area() > 0).all()
    np.testing.assert_array_equal(conn, before[0])
    np.testing.assert_array_equal(pts, before[1])


def test_input_is_kept_when_nothing_changes():
    conn, pts = np.array([[0, 1, 2], [1, 3, 2]]), PTS.copy()
    m = CHILmesh(conn, pts)
    assert m.connectivity_list is conn and m.points is pts


def test_change_points_does_not_write_into_the_input():
    pts = PTS.copy()
    m = CHILmesh(np.array([[0, 1, 2]]), pts)
    m.change_points(PTS[:, :2] * 2, acknowledge_change=True)
    np.testing.assert_array_equal(pts, PTS)
    np.testing.assert_array_equal(m.points[:, :2], PTS[:, :2] * 2)
    assert m.signed_area()[0] == 2.0


def test_fort14_reader_turns_rows_in_place(tmp_path, monkeypatch):
    """The reader's table is new, so a large file needs no second one."""
    (tmp_path / "cw.14").write_text("g\n2 4\n1 0 0 1\n2 1 0 1\n3 0 1 1\n4 1 1 1\n1 3 1 3 2\n2 3 2 4 3\n0\n0\n0\n0\n")
    seen = []
    pad = CHILmesh._pad_triangles
    monkeypatch.setattr(CHILmesh, "_pad_triangles", lambda self: (seen.append(self.connectivity_list), pad(self))[1])
    m = CHILmesh.read_from_fort14(tmp_path / "cw.14", compute_layers=False)
    assert m.connectivity_list is seen[0]
    assert m.connectivity_list.tolist() == [[0, 1, 2], [1, 3, 2]]
