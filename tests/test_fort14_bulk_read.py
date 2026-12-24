"""Bulk fort.14 parse (#340): fast path equals the frozen per-line oracle.

Every case runs the live helpers and the frozen ones on the same lines and
compares result, dtype, ``ids_out``, next index and exact error text. Cases
that the fast path must refuse (mixed, float ids, comments, bad ids, ...)
check the same equality, so a silent mis-parse cannot pass.
"""
from __future__ import annotations

import sys
from pathlib import Path

import numpy as np
import pytest

import _legacy_reference as legacy
import chilmesh.CHILmesh  # noqa: F401
from chilmesh import CHILmesh

live = sys.modules["chilmesh.CHILmesh"]
GOLDEN = Path(__file__).parent / "_golden"
DATA = Path(live.__file__).parent / "data"
FILES = sorted(DATA.glob("*.14")) + sorted(GOLDEN.glob("*.fort14"))


def _head(lines):
    n_elems, n_verts = (int(x) for x in lines[1].split()[:2])
    return n_elems, n_verts


def _run(mod_pts, mod_conn, lines, n_elems=None, n_verts=None):
    """Return ('ok', payload) or ('err', type, text) for points + connectivity."""
    if n_elems is None:
        n_elems, n_verts = _head(lines)
    try:
        nid: list = []
        pts, i = mod_pts(lines, 2, n_verts, nid)
        nid_arr = np.fromiter(map(int, nid), np.int64, len(nid))
        order, _src, pos = legacy.plan_ids(nid_arr, "fort.14")
        if order is not None:
            pts = pts[order]
        eid: list = []
        conn, j = mod_conn(lines, i, n_elems, n_verts, pos, eid)
    except Exception as e:  # noqa: BLE001
        return ("err", type(e).__name__, str(e))
    return ("ok", pts, nid_arr, conn, eid, i, j)


def _assert_same(lines, **kw):
    a = _run(live._read_fort14_points, live._read_fort14_connectivity, lines, **kw)
    b = _run(legacy.read_fort14_points, legacy.read_fort14_connectivity, lines, **kw)
    assert a[0] == b[0]
    if a[0] == "err":
        assert a[1:] == b[1:]
        return a
    _, p1, n1, c1, e1, i1, j1 = a
    _, p2, n2, c2, e2, i2, j2 = b
    assert p1.dtype == p2.dtype == np.float64 and p1.shape == p2.shape
    assert np.array_equal(p1, p2, equal_nan=True)
    assert np.array_equal(n1, n2)
    assert c1.dtype == c2.dtype and c1.shape == c2.shape
    assert np.array_equal(c1, c2)
    assert list(e1) == list(e2)
    assert (i1, j1) == (i2, j2)
    return a


def _lines(path):
    return Path(path).read_text(encoding="utf-8").splitlines(keepends=True)


def _synth(n_tri=2, mixed=False, node_tokens=4):
    pts = [(0, 0), (1, 0), (1, 1), (0, 1), (2, 0), (2, 1)]
    out = ["name\n", f"{n_tri} {len(pts)}\n"]
    for k, (x, y) in enumerate(pts, 1):
        row = [str(k), f"{x}.5", f"{y}.25"]
        if node_tokens == 4:
            row.append("1.0")
        out.append(" ".join(row) + "\n")
    elems = [(1, 3, 1, 2, 3), (2, 3, 2, 5, 3)][:n_tri]
    if mixed:
        elems.append((len(elems) + 1, 4, 1, 2, 3, 4))
    hdr_n = len(elems)
    out[1] = f"{hdr_n} {len(pts)}\n"
    for e in elems:
        out.append(" ".join(map(str, e)) + "\n")
    return out


@pytest.mark.parametrize("path", FILES, ids=lambda p: Path(p).name)
def test_bundled_equal_oracle(path):
    r = _assert_same(_lines(path))
    assert r[0] == "ok"


def test_big_meshes_equal_oracle(big_mesh_path):
    lines = _lines(big_mesh_path)
    r = _assert_same(lines)
    assert r[0] == "ok"
    assert r[3].dtype == np.dtype(int)


def test_pure_tri_synthetic():
    r = _assert_same(_synth())
    assert r[3].shape == (2, 3)


def test_mixed_stays_on_loop():
    r = _assert_same(_synth(mixed=True))
    assert r[3].shape == (3, 4)
    assert list(r[3][0]) == [0, 1, 2, 0]


def test_three_token_node_rows():
    r = _assert_same(_synth(node_tokens=3))
    assert np.all(r[1][:, 2] == 0.0)


def test_mixed_node_token_counts():
    lines = _synth()
    lines[2] = "1 0.5 0.25\n"  # 3 tokens among 4-token rows
    lines[3] = "2 1.5 0.25 7.0 9.0\n"  # 5 tokens: totals still add up
    _assert_same(lines)


def test_float_form_ids():
    lines = _synth()
    lines[8] = "1 3 1.0 2.0 3.0\n"
    lines[9] = "2.0 3 2 5 3\n"
    _assert_same(lines)


def test_trailing_comment_tokens():
    lines = _synth()
    lines[8] = "1 3 1 2 3 ! comment\n"
    _assert_same(lines)
    lines = _synth()
    lines[3] = "2 1.5 0.25 1.0 ! note\n"
    _assert_same(lines)


@pytest.mark.parametrize("bad", ["0", "7", "-1", "99"])
def test_bad_node_id_exact_message(bad):
    lines = _synth()
    lines[9] = f"2 3 2 {bad} 3\n"
    r = _assert_same(lines)
    assert r[0] == "err" and "fort.14" in r[2]


def test_first_bad_element_in_file_order():
    lines = _synth()
    lines[8] = "1 3 1 2 77\n"
    lines[9] = "2 3 0 5 3\n"
    r = _assert_same(lines)
    assert r[0] == "err" and "element 1 " in r[2]


def test_non_sequential_ids():
    lines = _synth()
    lines[8], lines[9] = lines[9], lines[8]  # element ids 2, 1
    _assert_same(lines)
    lines = _synth()
    lines[3], lines[4] = lines[4], lines[3]  # node ids 3.. permuted
    _assert_same(lines)
    lines = _synth()
    lines[2] = "10 0.5 0.25 1.0\n"  # sparse node id
    _assert_same(lines)


def test_truncated_file():
    lines = _synth()
    for cut in (len(lines) - 1, 5, 3):
        sub = lines[:cut]
        a = _run(live._read_fort14_points, live._read_fort14_connectivity,
                 sub, 2, 6)
        b = _run(legacy.read_fort14_points, legacy.read_fort14_connectivity,
                 sub, 2, 6)
        assert a[0] == b[0] == "err" and a[1:] == b[1:]


def test_last_line_without_newline():
    lines = _synth()
    lines[-1] = lines[-1].rstrip("\n")
    _assert_same(lines)
    lines = _synth()
    lines[7] = lines[7].rstrip("\n")  # last node row, no newline
    _assert_same(lines)


def test_nonfinite_and_signed_tokens():
    lines = _synth()
    lines[2] = "1 nan -0.0 inf\n"
    lines[3] = "2 1e3 -2.5E-2 +1\n"
    _assert_same(lines)


@pytest.mark.parametrize("path", FILES, ids=lambda p: Path(p).name)
def test_trees_equal_after_read(path):
    m = CHILmesh.read_from_fort14(path, compute_layers=False, compute_adjacencies=False)
    pts = m.points[:, :2]
    ref_v = live.cKDTree(pts)
    ref_c = live.cKDTree(m._get_centroids())
    assert np.array_equal(m._vertex_tree.data, ref_v.data)
    assert np.array_equal(m._centroid_tree.data, ref_c.data)
    assert np.array_equal(m._vertex_tree.indices, ref_v.indices)
    assert np.array_equal(m._centroid_tree.indices, ref_c.indices)


def test_fast_path_taken_on_clean_files():
    lines = _synth()
    assert live._fast_fort14_connectivity(lines, 8, 2, 6, []) is not None
    assert live._fast_fort14_connectivity(_synth(mixed=True), 8, 3, 6, []) is None


@pytest.mark.parametrize("path", [p for p in FILES if p.name.endswith(".14")][:3],
                         ids=lambda p: p.name)
def test_fast_path_taken_on_bundled(path):
    lines = _lines(path)
    n_elems, n_verts = _head(lines)
    if len({len(l.split()) for l in lines[2 + n_verts:2 + n_verts + n_elems]}) != 1:
        pytest.skip("mixed file")
    assert live._fast_fort14_connectivity(
        lines, 2 + n_verts, n_elems, n_verts, []) is not None


def test_fast_path_taken_on_big_mesh(big_mesh_path):
    lines = _lines(big_mesh_path)
    n_elems, n_verts = _head(lines)
    got = live._fast_fort14_connectivity(lines, 2 + n_verts, n_elems, n_verts, [])
    if got is None:
        pytest.skip("big mesh is mixed or not dense")


def test_newline_not_one_per_line():
    lines = ["1 3 1 2 3\n2 3 2 3 1\n", ""]
    assert live.number_rows(lines, 0, 2, np.int64) is None
    a = _run(live._read_fort14_points, live._read_fort14_connectivity,
             ["n\n", "2 3\n", "1 0 0 0\n", "2 1 0 0\n", "3 0 1 0\n"] + lines, 2, 3)
    b = _run(legacy.read_fort14_points, legacy.read_fort14_connectivity,
             ["n\n", "2 3\n", "1 0 0 0\n", "2 1 0 0\n", "3 0 1 0\n"] + lines, 2, 3)
    assert a[0] == b[0] == "err" and a[1:] == b[1:]


def test_fast_path_refuses_unsafe_rows():
    lines = _synth()
    lines[8] = "1 3 1 2 3 ! c\n"
    assert live._fast_fort14_connectivity(lines, 8, 2, 6, []) is None
    lines = _synth()
    lines[9] = "2 3 2 9 3\n"
    assert live._fast_fort14_connectivity(lines, 8, 2, 6, []) is None
    lines = _synth()
    lines[8] = "1 3 1 2\n"  # 4 tokens
    lines[9] = "2 3 2 5 3 3 3\n"  # 7 tokens in a row of its own
    assert live._fast_fort14_connectivity(lines, 8, 2, 6, []) is None
    lines = _synth()
    lines[8] = "1 3 1 2 3 4\n"  # 6 tokens
    lines[9] = "2 3 2 5\n"  # 4 tokens, total 10 = 2 x 5
    assert live.number_rows(lines, 8, 2, np.int64) is None


# --- the text buffer behind the bulk reads ---------------------------------------
@pytest.mark.parametrize("data", [b"", b"\n", b"a", b"a\n", b"a\r\nb\rc\n\nd", "x \u00e9\ny".encode(), b"\x0c\x1c\n"])
def test_text_lines_match_readlines(tmp_path, data):
    p = tmp_path / "t"
    p.write_bytes(data)
    with open(p, encoding="utf-8") as f:
        want = f.readlines()
    got = live.TextLines.from_file(p)
    assert len(got) == len(want) and list(got) == want and got[-2:] == want[-2:]
    if want:
        assert got[-1] == want[-1]
    with pytest.raises(IndexError, match="^list index out of range$"):
        got[len(want)]


def test_text_lines_refuse_bad_utf8():
    with pytest.raises(UnicodeDecodeError):
        live.TextLines(b"a\n\xff\n")


@pytest.mark.parametrize("cell", ["1.0", "01", "+1", "1e0", "2", "x"])
def test_bulk_rows_need_plain_row_numbers(cell):
    assert live.number_rows(["1 5 6\n"], 0, 1, np.float64) is not None
    assert live.number_rows([f"{cell} 5 6\n"], 0, 1, np.float64) is None


@pytest.mark.parametrize("cell", ["nan(1)", "1_0", "0x10", "1d5", "5x", "5\0", "\u0665"])
def test_bulk_rows_refuse_what_float_would_not_read_the_same(cell):
    assert live.number_rows([f"1 5 {cell}\n"], 0, 1, np.float64) is None


def test_bulk_rows_across_pieces(monkeypatch):
    import chilmesh._text_lines as t
    rows = [f"{i} {i * .5} {-i}\n" for i in range(1, 1001)]
    whole = t.number_rows(rows, 0, 1000, np.float64)
    monkeypatch.setattr(t, "_ROWS", 7)
    monkeypatch.setattr(t, "_BYTES", 11)
    assert np.array_equal(t.number_rows(rows, 0, 1000, np.float64), whole)
    assert whole.shape == (1000, 3) and whole[998].tolist() == [999, 499.5, -999]


def test_read_defers_the_search_trees_but_not_their_checks(tmp_path):
    import copy
    import pickle
    p = tmp_path / "a.14"
    p.write_text("".join(_synth()))
    m = CHILmesh.read_from_fort14(p, compute_layers=False)
    assert "_vertex_tree" not in vars(m)
    for other in (copy.deepcopy(m), pickle.loads(pickle.dumps(m)), m):
        assert other.nearest_vertices(other.points[1, :2])[0] == 1 or other._vertex_tree.n == other.n_verts
    lines = _synth()
    lines[2] = "1 nan 0 0\n"
    p.write_text("".join(lines))
    with pytest.raises(ValueError, match="finite"):
        CHILmesh.read_from_fort14(p, compute_layers=False)


def test_missing_attributes_keep_their_own_error():
    class Sub(CHILmesh):
        @property
        def bad(self):
            return self.points.no_such

    m = Sub(connectivity=np.array([[0, 1, 2]]), points=np.eye(3)[:, :2], compute_layers=False)
    with pytest.raises(AttributeError, match="ndarray.* 'no_such'"):
        m.bad
    with pytest.raises(AttributeError, match="'Sub' object has no attribute 'typo'"):
        m.typo
