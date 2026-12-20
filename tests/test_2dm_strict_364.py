"""#364: strict element and nodestring ids in ``CHILmesh.read_from_2dm``.

A short ``E3T``/``E4Q`` card used to become a smaller element and a fractional
node id (``1.9``) was truncated. The default is now strict; ``strict=False``
restores the old output and warns once with ``fort14_io.LenientParseWarning``.
"""
from __future__ import annotations

import warnings

import numpy as np
import pytest

from chilmesh import CHILmesh
from chilmesh.fort14_io import LenientParseWarning

_ND = ["ND 1 0.0 0.0 0.0", "ND 2 1.0 0.0 0.0", "ND 3 1.0 1.0 0.0", "ND 4 0.0 1.0 0.0",
       "ND 5 2.0 0.0 0.0", "ND 6 2.0 1.0 0.0"]


def _2dm(cards):
    return "\n".join(["MESH2D", *cards, *_ND]) + "\n"


def _write(tmp_path, cards, name="m.2dm"):
    p = tmp_path / name
    p.write_text(_2dm(cards))
    return p


def _read(p, **kw):
    return CHILmesh.read_from_2dm(p, compute_layers=False, **kw)


_SHORT_E4Q = ["E3T 1 1 2 3", "E4Q 2 2 5 6 3", "E4Q 3 1 3 4"]


def test_2dm_short_e4q_rejected(tmp_path):
    p = _write(tmp_path, _SHORT_E4Q)
    with pytest.raises(ValueError, match=r"2dm line 4: E4Q element 3 needs 4 node ids, found 3"):
        _read(p)


def test_2dm_short_e3t_rejected(tmp_path):
    p = _write(tmp_path, ["E3T 1 1 2"])
    with pytest.raises(ValueError, match=r"E3T element 1 needs 3 node ids, found 2"):
        _read(p)


@pytest.mark.parametrize("tok", ["1.9", "nan", "inf"])
def test_2dm_non_integer_node_id(tmp_path, tok):
    p = _write(tmp_path, [f"E3T 1 {tok} 2 3 1"])
    with pytest.raises(ValueError,
                       match=rf"2dm line 2: element 1 has non-integer node id '{tok}'"):
        _read(p)


def test_2dm_ns_non_integer(tmp_path):
    p = _write(tmp_path, ["E3T 1 1 2 3 1", "NS 1 2.7 -3"])
    with pytest.raises(ValueError, match=r"nodestring has non-integer node id '2\.7'"):
        _read(p)


def test_2dm_integer_valued_accepted(tmp_path):
    p = _write(tmp_path, ["E3T 1 1.0 2e0 3.0 1", "NS 1.0 2 -3.0"])
    with warnings.catch_warnings():
        warnings.simplefilter("error")
        m = _read(p)
    assert m.connectivity_list.tolist() == [[0, 1, 2]]
    assert [s["nodes"].tolist() for s in m.boundary_segments] == [[0, 1, 2]]


def _one_warning(rec):
    got = [w for w in rec if issubclass(w.category, LenientParseWarning)]
    assert len(got) == 1
    return got[0]


def test_2dm_strict_false_old_output(tmp_path):
    with pytest.warns(LenientParseWarning, match=r"2dm.*strict=False.*E4Q element 3") as rec:
        m = _read(_write(tmp_path, _SHORT_E4Q, "a.2dm"), strict=False)
    assert m.connectivity_list.tolist() == [[0, 1, 2, 0], [1, 4, 5, 2], [0, 2, 3, 0]]
    assert _one_warning(rec).filename == __file__

    with pytest.warns(LenientParseWarning, match=r"'1\.9'") as rec:
        m = _read(_write(tmp_path, ["E3T 1 1.9 2 3 1"], "b.2dm"), strict=False)
    assert m.connectivity_list.tolist() == [[0, 1, 2]]
    _one_warning(rec)

    with pytest.warns(LenientParseWarning, match=r"'2\.7'") as rec:
        m = _read(_write(tmp_path, ["E3T 1 1 2 3 1", "NS 1 2.7 -3"], "c.2dm"), strict=False)
    assert [s["nodes"].tolist() for s in m.boundary_segments] == [[0, 1, 2]]
    _one_warning(rec)


def test_2dm_strict_false_clean_file_silent(tmp_path):
    p = _write(tmp_path, ["E3T 1 1 2 3 1", "E4Q 2 2 5 6 3 1", "NS 1 2 -3"])
    with warnings.catch_warnings():
        warnings.simplefilter("error")
        lenient = _read(p, strict=False)
        strict = _read(p)
    assert np.array_equal(lenient.connectivity_list, strict.connectivity_list)
    assert np.array_equal(lenient.points, strict.points)


def test_2dm_load_forwards_strict(tmp_path):
    p = _write(tmp_path, _SHORT_E4Q)
    with pytest.raises(ValueError, match="E4Q element 3 needs 4 node ids"):
        CHILmesh.load(p, compute_layers=False)
    with pytest.warns(LenientParseWarning, match="E4Q element 3 needs 4 node ids") as rec:
        m = CHILmesh.load(p, compute_layers=False, strict=False)
    assert m.connectivity_list.tolist() == [[0, 1, 2, 0], [1, 4, 5, 2], [0, 2, 3, 0]]
    assert _one_warning(rec).filename == __file__
