"""#364: strict element rows and integer ids in the fort.14 readers.

``CHILmesh.read_from_fort14`` used to pad a short element row into a smaller
element and to truncate a fractional node id (``1.9`` to 1). The default is now
strict. ``strict=False`` restores the old output and warns once with
``fort14_io.LenientParseWarning``.
"""
from __future__ import annotations

import dataclasses
import importlib
import re
import warnings

import numpy as np
import pytest

import _chil_builders as B
from chilmesh import CHILmesh
from chilmesh.fort14_io import (
    Fort14ParseError,
    LenientParseWarning,
    read_fort14_raw,
)

chil_io = importlib.import_module("chilmesh.chil_io")

_NODES = ["1 0.0 0.0 0.0", "2 1.0 0.0 0.0", "3 1.0 1.0 0.0", "4 0.0 1.0 0.0"]
_EMPTY_BOUNDARY = ["0", "0", "0", "0"]


def _f14(elems, *, header=None, nodes=None, boundary=None, name="t364"):
    """fort.14 text. Element rows start on file line 7 (name, header, 4 nodes)."""
    nodes = _NODES if nodes is None else nodes
    boundary = _EMPTY_BOUNDARY if boundary is None else boundary
    header = f"{len(elems)} {len(nodes)}" if header is None else header
    return "\n".join([name, header, *nodes, *elems, *boundary]) + "\n"


def _write(tmp_path, text, name="m.14"):
    p = tmp_path / name
    p.write_text(text)
    return p


_SHORT = ["1 3 1 2 3", "2 4 1 3 4"]  # element 2 declares 4 nodes, lists 3
_CLEAN = ["1 3 1 2 3", "2 3 1 3 4"]


def _read(p, **kw):
    return CHILmesh.read_from_fort14(p, compute_layers=False, **kw)


# --------------------------------------------------------------- plain reader

def test_short_row_rejected(tmp_path):
    p = _write(tmp_path, _f14(_SHORT))
    with pytest.raises(Fort14ParseError, match=r"line 8: element 2 declares 4 nodes, found 3"):
        _read(p)


def test_uniform_short_rows_rejected(tmp_path):
    p = _write(tmp_path, _f14(["1 4 1 2 3", "2 4 1 3 4"]))
    with pytest.raises(Fort14ParseError, match=r"line 7: element 1 declares 4 nodes, found 3"):
        _read(p)


@pytest.mark.parametrize("tok", ["1.9", "1e-1", "nan", "inf", "x"])
def test_non_integer_node_id_rejected(tmp_path, tok):
    p = _write(tmp_path, _f14([f"1 3 {tok} 2 3"]))
    with pytest.raises(Fort14ParseError,
                       match=rf"line 7: element 1 has non-integer node id '{tok}'"):
        _read(p)


def test_integer_valued_tokens_accepted(tmp_path):
    p = _write(tmp_path, _f14(["1 3 1.0 2e0 +3", "2 3 1 3 4.000"]))
    with warnings.catch_warnings():
        warnings.simplefilter("error")
        m = _read(p)
    assert m.connectivity_list.tolist() == [[0, 1, 2], [0, 2, 3]]


def test_trailing_tokens_accepted(tmp_path):
    p = _write(tmp_path, _f14(["1 3 1 2 3 77 NaN ! c"]))
    with warnings.catch_warnings():
        warnings.simplefilter("error")
        m = _read(p)
    assert m.connectivity_list.tolist() == [[0, 1, 2]]


def test_five_node_uniform_still_loads(tmp_path):
    nodes = _NODES + ["5 2.0 0.0 0.0"]
    p = _write(tmp_path, _f14(["7 5 1 2 3 4 5"], nodes=nodes))
    m = _read(p)
    assert m.connectivity_list.shape == (1, 5)


def test_strict_false_short_row_old_output(tmp_path):
    p = _write(tmp_path, _f14(_SHORT))
    with pytest.warns(LenientParseWarning,
                      match=r"strict=False.*element 2 declares 4 nodes, found 3") as rec:
        m = _read(p, strict=False)
    assert m.connectivity_list.tolist() == [[0, 1, 2, 0], [0, 2, 3, 0]]
    assert len([w for w in rec if issubclass(w.category, LenientParseWarning)]) == 1
    assert rec[0].filename == __file__


def test_strict_false_fractional_old_output(tmp_path):
    p = _write(tmp_path, _f14(["1 3 1.9 2 3"]))
    with pytest.warns(LenientParseWarning, match=r"'1\.9'") as rec:
        m = _read(p, strict=False)
    assert m.connectivity_list.tolist() == [[0, 1, 2]]
    assert len([w for w in rec if issubclass(w.category, LenientParseWarning)]) == 1


def test_strict_false_clean_file_silent(tmp_path):
    p = _write(tmp_path, _f14(_CLEAN))
    with warnings.catch_warnings():
        warnings.simplefilter("error")
        lenient = _read(p, strict=False)
        strict = _read(p)
    assert np.array_equal(lenient.connectivity_list, strict.connectivity_list)
    assert np.array_equal(lenient.points, strict.points)


def test_load_forwards_strict(tmp_path):
    p = _write(tmp_path, _f14(_SHORT))
    with pytest.raises(Fort14ParseError):
        CHILmesh.load(p, compute_layers=False)
    with pytest.warns(LenientParseWarning, match=r"element 2 declares 4 nodes, found 3") as rec:
        m = CHILmesh.load(p, compute_layers=False, strict=False)
    assert m.connectivity_list.tolist() == [[0, 1, 2, 0], [0, 2, 3, 0]]
    assert rec[0].filename == __file__


def test_parse_error_is_value_error(tmp_path):
    p = _write(tmp_path, _f14(_SHORT))
    with pytest.raises(ValueError):
        _read(p)


def test_report_true_strict_false_warns_once(tmp_path):
    p = _write(tmp_path, _f14(_SHORT))
    with pytest.warns(LenientParseWarning) as rec:
        _read(p, strict=False, report=True)
    assert len([w for w in rec if issubclass(w.category, LenientParseWarning)]) == 1


# ------------------------------------------------------------------ raw reader

_BAD_RAW = {
    # id: (kwargs for _f14, offending token, expected message fragment)
    "NE": (dict(header="2.5 4"), "2.5", r"bad NE/NP header: non-integer count '2\.5'"),
    "node id": (dict(nodes=["1.9 0.0 0.0 0.0", *_NODES[1:]]), "1.9",
                r"bad node row near line 3: non-integer node id '1\.9'"),
    "element id": (dict(elems=["1.5 3 1 2 3", "2 3 1 3 4"]), "1.5",
                   r"bad element row near line 7: non-integer element id '1\.5'"),
    "node count": (dict(elems=["1 3.5 1 2 3", "2 3 1 3 4"]), "3.5",
                   r"bad element row near line 7: non-integer node count '3\.5'"),
    "element node": (dict(elems=["1 3 1.9 2 3", "2 3 1 3 4"]), "1.9",
                     r"bad element row near line 7: element 1 has non-integer node id '1\.9'"),
    "IBCONN": (dict(boundary=["0", "0", "1", "1", "1 24", "1 2.5 1 1 1"]), "2.5",
               r"malformed boundary block near line \d+: non-integer node id '2\.5'"),
}

_CLEAN_RAW_FIXES = {
    "NE": {},
    "node id": {},
    "element id": {},
    "node count": {},
    "element node": {},
    "IBCONN": dict(boundary=["0", "0", "1", "1", "1 24", "1 2 1 1 1"]),
}


def _raw_text(case):
    kw = dict(_BAD_RAW[case][0])
    kw.setdefault("elems", list(_CLEAN))
    return _f14(**kw)


def _clean_raw_text(case):
    kw = dict(_CLEAN_RAW_FIXES[case])
    kw.setdefault("elems", list(_CLEAN))
    return _f14(**kw)


@pytest.mark.parametrize("case", list(_BAD_RAW))
def test_raw_non_integer_rejected(tmp_path, case):
    p = _write(tmp_path, _raw_text(case))
    _, tok, pattern = _BAD_RAW[case]
    with pytest.raises(Fort14ParseError, match="non-integer") as ei:
        read_fort14_raw(p)
    assert tok in str(ei.value)
    assert ei.value.args[0].startswith(str(p))
    assert re.search(pattern, str(ei.value)), str(ei.value)


def test_raw_integer_valued_accepted(tmp_path):
    float_form = _f14(["1.0 3.0 1.0 2.0 3.0", "2 3 1 3 4"],
                      header="2.0 4.0",
                      nodes=["1.0 0.0 0.0 0.0", *_NODES[1:]])
    plain = _f14(list(_CLEAN))
    with warnings.catch_warnings():
        warnings.simplefilter("error")
        a = read_fort14_raw(_write(tmp_path, float_form, "a.14"))
        b = read_fort14_raw(_write(tmp_path, plain, "b.14"))
    assert a == b


@pytest.mark.parametrize("case", list(_BAD_RAW))
def test_raw_strict_false_truncates_with_warning(tmp_path, case):
    p = _write(tmp_path, _raw_text(case), "bad.14")
    clean = read_fort14_raw(_write(tmp_path, _clean_raw_text(case), "clean.14"))
    with pytest.warns(LenientParseWarning, match=r"strict=False") as rec:
        got = read_fort14_raw(p, strict=False)
    assert len([w for w in rec if issubclass(w.category, LenientParseWarning)]) == 1
    assert rec[0].filename == __file__
    # node_extra keeps the raw trailing tokens verbatim, so compare flow rows apart.
    assert (dataclasses.replace(got, flow_boundaries=[])
            == dataclasses.replace(clean, flow_boundaries=[]))
    if case == "IBCONN":
        assert got.flow_boundaries[0].back_nodes == [2]
        assert got.flow_boundaries[0].nodes == clean.flow_boundaries[0].nodes


@pytest.mark.parametrize("strict", [True, False])
def test_raw_short_row_rejected_in_both_modes(tmp_path, strict):
    p = _write(tmp_path, _f14(["1 4 1 2 3", "2 4 1 3 4"]))
    with pytest.raises(Fort14ParseError, match=r"element 1 declares 4 nodes, found 3"):
        read_fort14_raw(p, strict=strict)


_OPEN_FRAC = ["1", "2", "2 1.9", "1", "2", "0", "0"]


def test_fractional_ibtype_plain_and_raw(tmp_path):
    p = _write(tmp_path, _f14(list(_CLEAN), boundary=_OPEN_FRAC))
    # strict (default): None with the existing #334 warning
    with pytest.warns(UserWarning, match="not an integer IBTYPE") as rec:
        m = _read(p)
    assert not [w for w in rec if issubclass(w.category, LenientParseWarning)]
    assert m.boundary_segments[0]["ibtype"] is None
    with pytest.warns(UserWarning, match="not an integer IBTYPE"):
        raw = read_fort14_raw(p)
    assert raw.open_boundaries[0].ibtype is None
    # strict=False: old truncation plus one LenientParseWarning
    with pytest.warns(LenientParseWarning, match="IBTYPE"):
        m = _read(p, strict=False)
    assert m.boundary_segments[0]["ibtype"] == 1
    with pytest.warns(LenientParseWarning, match="IBTYPE"):
        raw = read_fort14_raw(p, strict=False)
    assert raw.open_boundaries[0].ibtype == 1


# ------------------------------------------------------------ .chil container

def _chil_archive(tmp_path, text):
    p = tmp_path / "a.chil"
    p.write_bytes(B.build_archive({"fort.14": text.encode()}))
    return str(p)


def _refuses(check, fn, *a, **k):
    with pytest.raises(chil_io.ChilFormatError) as ei:
        fn(*a, **k)
    assert ei.value.check == check, ei.value


def test_chil_refuses_fractional_node_id(tmp_path):
    text = _f14(["1 3 1.9 2 3"])
    src = _write(tmp_path, text, "src.14")
    _refuses("fort14-parse", chil_io.pack, tmp_path / "o.chil", src)
    arc = _chil_archive(tmp_path, text)
    _refuses("fort14-parse", chil_io.validate_chil, arc)
    _refuses("fort14-parse", CHILmesh.load, arc)
    _refuses("fort14-parse", chil_io.summary_chil, arc, deep=True)


def test_chil_accepts_integer_valued_ids(tmp_path):
    text = _f14(["1 3 1.0 2.0 3.0"])
    src = _write(tmp_path, text, "src.14")
    out = tmp_path / "o.chil"
    chil_io.pack(out, src)
    m = CHILmesh.load(out, compute_layers=False)
    assert m.connectivity_list.tolist() == [[0, 1, 2]]
