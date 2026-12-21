"""fort.14 boundary headers with trailing free text (#334)."""
from __future__ import annotations

import warnings

import numpy as np

from chilmesh.CHILmesh import CHILmesh

TEXT = """test mesh
2 4
1 0.0 0.0 0.0
2 1.0 0.0 0.0
3 1.0 1.0 0.0
4 0.0 1.0 0.0
1 3 1 2 3
2 3 1 3 4
2                    ! Number of open boundaries
4                    ! Total number of open boundary nodes
2                    ! Number of nodes for open boundary 1
1
2
2 = Number of nodes for open boundary 2
3
4
1                    ! Number of land boundaries
2                    ! Total land nodes
2 0 = Number of nodes for land boundary 1
4
1
"""


def _read(path):
    with warnings.catch_warnings():
        warnings.simplefilter("error")
        return CHILmesh.read_from_fort14(path)


def test_comment_headers_keep_segments(tmp_path):
    p = tmp_path / "a.14"
    p.write_text(TEXT)
    m = _read(p)
    segs = m.boundary_segments
    assert [s["kind"] for s in segs] == ["open", "open", "flow"]
    assert [s["ibtype"] for s in segs] == [None, None, 0]
    assert [s["nodes"].tolist() for s in segs] == [[0, 1], [2, 3], [3, 0]]


def test_comment_headers_round_trip(tmp_path):
    p = tmp_path / "a.14"
    p.write_text(TEXT)
    m = _read(p)
    q = tmp_path / "b.14"
    m.write_to_fort14(str(q))
    m2 = _read(q)
    assert len(m.boundary_segments) == len(m2.boundary_segments)
    for a, b in zip(m.boundary_segments, m2.boundary_segments):
        assert (a["kind"], a["ibtype"]) == (b["kind"], b["ibtype"])
        assert np.array_equal(a["nodes"], b["nodes"])


import pytest

from chilmesh.fort14_io import read_fort14_raw, _lead_int


def _variant(open_hdr, land_hdr="2 0 = land"):
    t = TEXT.replace("2                    ! Number of open boundaries", "1                    ! Number of open boundaries")
    t = t.replace("4                    ! Total number of open boundary nodes", "2 ! total")
    t = t.replace("2                    ! Number of nodes for open boundary 1", open_hdr)
    t = t.replace("2 = Number of nodes for open boundary 2\n3\n4\n", "")
    t = t.replace("2 0 = Number of nodes for land boundary 1", land_hdr)
    return t


@pytest.mark.parametrize("hdr,expected", [
    ("2 0 ! c", 0),
    ("2\t!\tc", None),
    ("2\t0\t! c", 0),
    ("2 0.0", 0),
    ("2 1.0e0", 1),
    ("2 = c", None),
    ("2 word", None),
])
def test_open_header_forms_mesh_raw_agree(tmp_path, hdr, expected):
    p = tmp_path / "v.14"
    p.write_text(_variant(hdr))
    m = _read(p)
    raw = read_fort14_raw(str(p))
    assert m.boundary_segments[0]["ibtype"] == expected
    assert raw.open_boundaries[0].ibtype == expected
    assert [s["kind"] for s in m.boundary_segments] == ["open", "flow"]


def test_land_header_comment_only(tmp_path):
    p = tmp_path / "v.14"
    p.write_text(_variant("2 ! open", "2 ! land"))
    m = _read(p)
    raw = read_fort14_raw(str(p))
    assert m.boundary_segments[1]["ibtype"] is None
    assert raw.flow_boundaries[0].ibtype is None


def test_glued_comment_after_ibtype(tmp_path):
    p = tmp_path / "v.14"
    p.write_text(_variant("2 0!c"))
    assert _read(p).boundary_segments[0]["ibtype"] == 0  # #346: comment stripped first
    assert read_fort14_raw(p).open_boundaries[0].ibtype == 0


def test_glued_numeric_token_warns(tmp_path):
    p = tmp_path / "v.14"
    p.write_text(_variant("2 0x"))
    with pytest.warns(UserWarning, match="not an integer IBTYPE"):
        m = CHILmesh.read_from_fort14(p)
    assert m.boundary_segments[0]["ibtype"] is None
    assert len(m.boundary_segments) == 2


def test_report_true_entry(tmp_path):
    p = tmp_path / "v.14"
    p.write_text(_variant("2 ! open"))
    m = CHILmesh.read_from_fort14(p, report=True)
    assert m.last_fort14_report is not None
    assert len(m.boundary_segments) == 2


def test_lead_int_inf_does_not_raise():
    with pytest.warns(UserWarning):
        assert _lead_int(["75", "-inf"], 1) is None
    assert _lead_int(["75", "inf"], 1) is None
