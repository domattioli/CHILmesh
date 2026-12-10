"""write_fort14 warns (or raises under strict) when it cannot keep barrier data."""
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
    with pytest.warns(UserWarning, match=rf"segment 1 has ibtype {ibtype}.*back nodes.*read_fort14_raw"):
        m.write_to_fort14(str(tmp_path / "o.14"))


@pytest.mark.parametrize("ibtype", [3, 24])
def test_barrier_strict_raises(tmp_path, ibtype):
    m = _mesh([_seg("flow", ibtype)])
    out = tmp_path / "o.14"
    with pytest.raises(ValueError, match=rf"segment 0 has ibtype {ibtype}"):
        m.write_to_fort14(str(out), strict=True)
    assert not out.exists()


def test_nodestring_warns_and_strict_raises(tmp_path):
    m = _mesh([_seg("nodestring", None)])
    with pytest.warns(UserWarning, match=r"segment 0 is a nodestring.*dropped"):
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
