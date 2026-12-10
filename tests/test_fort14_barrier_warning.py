"""write_fort14 warns (or raises under strict) when it cannot keep barrier data."""
import sys
import warnings

import numpy as np
import pytest

from chilmesh import CHILmesh


def _mesh(segments):
    pts = np.array([[0, 0, 0], [1, 0, 0], [1, 1, 0], [0, 1, 0]], dtype=float)
    conn = np.array([[0, 1, 2], [0, 2, 3]])
    m = CHILmesh(connectivity=conn, points=pts, compute_layers=False)
    m.boundary_segments = segments
    return m


def _seg(kind, ibtype, nodes=(0, 1, 2)):
    return {"kind": kind, "ibtype": ibtype, "nodes": np.array(nodes, dtype=int)}


@pytest.mark.parametrize("ibtype", [3, 24])
def test_barrier_warns(tmp_path, ibtype):
    m = _mesh([_seg("flow", 0), _seg("flow", ibtype)])
    with pytest.warns(UserWarning, match=rf"1 barrier segments truncated \(ibtype {ibtype} at 1\).*read_fort14_raw"):
        m.write_to_fort14(str(tmp_path / "o.14"))


@pytest.mark.parametrize("ibtype", [3, 24])
def test_barrier_strict_raises(tmp_path, ibtype):
    m = _mesh([_seg("flow", ibtype)])
    out = tmp_path / "o.14"
    with pytest.raises(ValueError, match=rf"ibtype {ibtype} at 0"):
        m.write_to_fort14(str(out), strict=True)
    assert not out.exists()


def test_nodestring_warns_and_strict_raises(tmp_path):
    m = _mesh([_seg("nodestring", None)])
    with pytest.warns(UserWarning, match=r"1 nodestring segments dropped \(indices 0\)"):
        m.write_to_fort14(str(tmp_path / "o.14"))
    with pytest.raises(ValueError, match="nodestring"):
        m.write_to_fort14(str(tmp_path / "p.14"), strict=True)


@pytest.mark.parametrize("segs", [
    [_seg("flow", 0)],
    [_seg("flow", 1)],
    [_seg("open", None)],
    [_seg("open", 0), _seg("flow", None)],
    [],
])
def test_no_warning_for_plain_segments(tmp_path, segs):
    m = _mesh(segs)
    with warnings.catch_warnings():
        warnings.simplefilter("error")
        m.write_to_fort14(str(tmp_path / "o.14"), strict=True)
        m.save(str(tmp_path / "s.14"))


def _mixed():
    return _mesh([_seg("nodestring", None), _seg("flow", 24), _seg("open", None),
                  _seg("nodestring", None), _seg("flow", 3), _seg("nodestring", None)])


_SUMMARY = (r"3 nodestring segments dropped \(indices 0, 3, 5\), 2 barrier segments "
            r"truncated \(ibtype 24 at 1, ibtype 3 at 4\); use "
            r"fort14_io.read_fort14_raw/write_fort14_raw to keep barrier columns")


@pytest.mark.parametrize("call", ["write_to_fort14", "write_fort14", "save14"])
def test_one_summary_warning_points_at_caller(tmp_path, call):
    from chilmesh.CHILmesh import write_fort14
    m = _mixed()
    out = str(tmp_path / "o.14")
    with warnings.catch_warnings(record=True) as rec:
        warnings.simplefilter("always")
        if call == "write_to_fort14":
            m.write_to_fort14(out)
        elif call == "write_fort14":
            write_fort14(m, out)
        else:
            m.save(out)
    assert len(rec) == 1
    assert rec[0].filename == __file__
    import re
    assert re.search(r"^fort\.14 write: " + _SUMMARY, str(rec[0].message))


@pytest.mark.parametrize("via", ["save", "save_chil"])
def test_chil_warns_once_names_chil_save(tmp_path, via):
    from chilmesh import chil_io
    m = _mixed()
    out = str(tmp_path / "o.chil")
    with warnings.catch_warnings(record=True) as rec:
        warnings.simplefilter("always")
        if via == "save":
            m.save(out)
        else:
            chil_io.save_chil(m, out)
    assert len(rec) == 1
    assert rec[0].filename == __file__
    msg = str(rec[0].message)
    assert msg.startswith(".chil save: ") and "write_fort14:" not in msg


@pytest.mark.parametrize("name", ["o.14", "o.fort14", "o.chil"])
def test_save_strict_raises_before_file_created(tmp_path, name):
    out = tmp_path / name
    with pytest.raises(ValueError, match="barrier segments truncated"):
        _mixed().save(str(out), strict=True)
    assert not out.exists()
    assert list(tmp_path.iterdir()) == []


def test_save_chil_strict_message_names_chil(tmp_path):
    from chilmesh import chil_io
    out = tmp_path / "o.chil"
    with pytest.raises(ValueError, match=r"^\.chil save: "):
        chil_io.save_chil(_mixed(), str(out), strict=True)
    assert not out.exists()


def test_boundary_writer_returns_findings_and_does_not_warn(tmp_path):
    mod = sys.modules["chilmesh.CHILmesh"]
    with warnings.catch_warnings():
        warnings.simplefilter("error")
        with open(tmp_path / "b.txt", "w") as f:
            found = mod._write_fort14_boundaries(f, _mixed())
    assert found == [("nodestring", 0, None), ("barrier", 1, 24),
                     ("nodestring", 3, None), ("barrier", 4, 3), ("nodestring", 5, None)]
