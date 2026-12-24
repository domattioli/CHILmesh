"""#346: boundary readers strip ``!`` comments and report what they skip."""
from __future__ import annotations

import warnings

import pytest

from chilmesh import CHILmesh
from chilmesh.fort14_io import (
    Fort14ParseError, TruncatedBoundaryWarning, read_fort14_raw, write_fort14_raw,
)
from chilmesh.gr3_io import Gr3ParseError

_HEAD = ["t346", "2 4",
         "1 0.0 0.0 0.0", "2 1.0 0.0 0.0", "3 1.0 1.0 0.0", "4 0.0 1.0 0.0",
         "1 3 1 2 3", "2 3 1 3 4"]  # boundary rows start on file line 9
_GLUED = ["1!nope", "2!neta", "2!open", "1!a", "2 !b",
          "1!nbou", "3!nvel", "3 1!land", "2!c", "3! d", "4"]


def _write(tmp_path, boundary, suffix=".14"):
    p = tmp_path / f"m{suffix}"
    p.write_text("\n".join(_HEAD + boundary) + "\n")
    return p


def _load(p):
    return CHILmesh.load(p, compute_layers=False)


@pytest.mark.parametrize("suffix", [".14", ".gr3"])
def test_glued_comments_keep_every_segment(tmp_path, suffix):
    p = _write(tmp_path, _GLUED, suffix)
    with warnings.catch_warnings():
        warnings.simplefilter("error")
        segs = _load(p).boundary_segments
    assert [(s["kind"], s["ibtype"], s["nodes"].tolist()) for s in segs] == [
        ("open", None, [0, 1]),
        ("flow", 1, [1, 2, 3] if suffix == ".14" else [1, 2, 3, 1])]  # a gr3 island is a closed ring


def test_glued_comments_raw_reader_round_trip(tmp_path):
    raw = read_fort14_raw(_write(tmp_path, _GLUED))
    assert raw.open_boundaries[0].nodes == [1, 2]
    flow = raw.flow_boundaries[0]
    assert (flow.ibtype, flow.nodes) == (1, [2, 3, 4])
    assert flow.node_extra == [["!c"], ["!", "d"], []]
    out = tmp_path / "out.14"
    write_fort14_raw(raw, out)
    assert read_fort14_raw(out) == raw


def test_barrier_row_comment_is_not_a_column(tmp_path):
    p = _write(tmp_path, ["0", "0", "1", "1", "1 3", "2 1.5 0.9!crest"])
    flow = read_fort14_raw(p).flow_boundaries[0]
    assert (flow.heights, flow.coeffs) == ([1.5], [[0.9]])


@pytest.mark.parametrize("bad", ["x9", "", "! only a comment"])
def test_malformed_row_warns_with_line_and_kept_segments(tmp_path, bad):
    p = _write(tmp_path, ["1", "2", "2", "1", "2", "2", "4", "2 0", "3", "4", "2 0", bad, "4"])
    with pytest.warns(UserWarning, match="Malformed boundary section") as rec:
        segs = _load(p).boundary_segments
    assert len(rec) == 1
    msg = str(rec[0].message)
    assert str(p) in msg and "line 20" in msg
    assert "Kept the 2 segments before it (1 open, 1 flow)" in msg
    assert rec[0].filename == __file__
    assert len(segs) == 2
    with pytest.raises(Fort14ParseError):
        read_fort14_raw(p)


def test_gr3_malformed_row_raises_with_line(tmp_path):
    with pytest.raises(Gr3ParseError, match="line 12.*'x'"):
        _load(_write(tmp_path, ["1", "2", "2", "x", "2"], ".gr3"))


def test_gr3_land_header_with_comment(tmp_path):
    p = _write(tmp_path, ["0", "0", "1", "2", "2 ! land", "1", "2"], ".gr3")
    assert _load(p).boundary_segments[0]["ibtype"] == 0


def test_gr3_truncated_block_warns(tmp_path):
    p = _write(tmp_path, ["2", "4", "2", "1", "2"], ".gr3")
    with pytest.warns(TruncatedBoundaryWarning, match="NOPE declares 2 segments, found 1") as rec:
        mesh = _load(p)
    assert rec[0].filename == __file__
    assert len(mesh.boundary_segments) == 1


@pytest.mark.parametrize("suffix", [".14", ".gr3"])
@pytest.mark.parametrize("tail", [[], ["", ""]])
def test_no_boundary_section_is_silent(tmp_path, suffix, tail):
    with warnings.catch_warnings():
        warnings.simplefilter("error")
        mesh = _load(_write(tmp_path, tail, suffix))
    assert mesh.boundary_segments == [] and not mesh.boundaries_present


def test_lenient_infinite_back_node_is_a_parse_error(tmp_path):
    p = _write(tmp_path, ["0", "0", "1", "1", "1 4", "2 inf 1 1 1"])
    with pytest.raises(Fort14ParseError):
        read_fort14_raw(p, strict=False)


def test_chil_scan_checks_ids_behind_glued_comments(tmp_path):
    from chilmesh.chil_io import ChilFormatError, _Fort14Scanner
    text = "\n".join(_HEAD + ["1!nope", "1!neta", "1!open", "9!bad"]) + "\n"
    scan = _Fort14Scanner()
    with pytest.raises(ChilFormatError, match="node id 9"):
        scan.feed(text.encode())
        scan.finish()
