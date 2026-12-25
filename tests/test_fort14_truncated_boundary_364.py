"""A fort.14 boundary block that ends early is refused.

When the file ends before the boundary rows its header declares, both readers
raise ``Fort14ParseError`` naming the file and the line where the file ends.
With ``strict=False`` they warn (``TruncatedBoundaryWarning``) and load what is
there. A complete file warns nothing.
"""
from __future__ import annotations

import re
import warnings

import pytest

from chilmesh import CHILmesh
from chilmesh.fort14_io import Fort14ParseError, TruncatedBoundaryWarning, read_fort14_raw

_HEAD = ["t364", "2 4",
         "1 0.0 0.0 0.0", "2 1.0 0.0 0.0", "3 1.0 1.0 0.0", "4 0.0 1.0 0.0",
         "1 3 1 2 3", "2 3 1 3 4"]  # boundary rows start on file line 9

_COMPLETE = ["0", "0", "1", "4", "4 0", "1", "2", "3", "4"]
_SHORT_FLOW = ["0", "0", "1", "4", "4 0", "1", "2"]          # 2 of 4 node rows; ends on line 15
_SHORT_OPEN = ["1", "3", "3", "1", "2"]                       # 2 of 3 node rows; ends on line 13
_NO_NVEL = ["0 0", "0", "0"]                                  # NBOU total-node line absent; ends on line 11
_MISSING_SEGMENTS = ["0", "0", "2", "4", "2 0", "1", "2"]     # NBOU declares 2, one present


def _write(tmp_path, boundary, name="m.14"):
    p = tmp_path / name
    p.write_text("\n".join(_HEAD + boundary) + "\n")
    return p


def _plain(p, **kw):
    return CHILmesh.read_from_fort14(p, compute_layers=False, **kw)


def _truncs(rec):
    return [w for w in rec if issubclass(w.category, TruncatedBoundaryWarning)]


@pytest.mark.parametrize("strict", [True, False])
@pytest.mark.parametrize("reader", ["plain", "raw"])
@pytest.mark.parametrize("boundary,line,detail", [
    (_SHORT_FLOW, 15, r"NBOU segment 1 \(header at line 13\) declares 4 node rows, found 2"),
    (_SHORT_OPEN, 13, r"NOPE segment 1 \(header at line 11\) declares 3 node rows, found 2"),
    (_MISSING_SEGMENTS, 15, r"NBOU declares 2 segments, found 1"),
    (_NO_NVEL, 11, r"NBOU total-node count line is missing"),
])
def test_truncated_boundary_is_refused_unless_lenient(tmp_path, strict, reader, boundary, line, detail):
    p = _write(tmp_path, boundary)
    read = _plain if reader == "plain" else read_fort14_raw
    if strict and boundary is not _NO_NVEL:  # a missing total after a count of 0 loses nothing
        with pytest.raises(Fort14ParseError, match=detail) as err:
            read(p, strict=True)
        assert str(p) in str(err.value) and f"line {line}" in str(err.value)
        return
    with pytest.warns(TruncatedBoundaryWarning) as rec:
        mesh = read(p, strict=strict)
    got = _truncs(rec)
    assert len(got) == 1
    msg = str(got[0].message)
    assert str(p) in msg
    assert f"line {line}" in msg
    assert re.search(detail, msg)
    assert got[0].filename == __file__  # points at the caller, not at chilmesh
    if reader == "plain":
        assert mesh.n_elems == 2
    else:
        assert len(mesh.elements) == 2


@pytest.mark.parametrize("strict", [True, False])
@pytest.mark.parametrize("reader", ["plain", "raw"])
def test_complete_boundary_is_silent(tmp_path, strict, reader):
    p = _write(tmp_path, _COMPLETE)
    read = _plain if reader == "plain" else read_fort14_raw
    with warnings.catch_warnings():
        warnings.simplefilter("error")
        read(p, strict=strict)


@pytest.mark.parametrize("boundary", [[], ["0", "0"], ["0", "0", "0", "0"]])
def test_absent_or_empty_boundary_is_silent(tmp_path, boundary):
    p = _write(tmp_path, boundary)
    with warnings.catch_warnings():
        warnings.simplefilter("error")
        _plain(p)
        read_fort14_raw(p)


def test_trailing_blank_lines_do_not_move_the_line(tmp_path):
    p = tmp_path / "m.14"
    p.write_text("\n".join(_HEAD + _SHORT_FLOW) + "\n\n\n")
    with pytest.warns(TruncatedBoundaryWarning, match=r"line 15"):
        _plain(p, strict=False)


def test_report_read_warns_once(tmp_path):
    p = _write(tmp_path, _SHORT_FLOW)
    with pytest.warns(TruncatedBoundaryWarning) as rec:
        _plain(p, report=True, strict=False)
    assert len(_truncs(rec)) == 1


def test_load_follows_strict(tmp_path):
    p = _write(tmp_path, _SHORT_FLOW)
    with pytest.raises(Fort14ParseError, match=r"line 15"):
        CHILmesh.load(p, compute_layers=False)
    with pytest.warns(TruncatedBoundaryWarning, match=r"line 15") as rec:
        CHILmesh.load(p, compute_layers=False, strict=False)
    assert rec[0].filename == __file__


def test_bundled_examples_are_silent():
    from chilmesh import examples
    with warnings.catch_warnings():
        warnings.simplefilter("error", TruncatedBoundaryWarning)
        for name in ("annulus", "donut", "block_o", "structured"):
            getattr(examples, name)()
