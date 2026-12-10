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
