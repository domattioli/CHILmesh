"""Tests for edit_fort15, the named-scalar patch for fort.15 (#289)."""
from __future__ import annotations

import difflib
from pathlib import Path

import pytest

from chilmesh.fort15_io import edit_fort15, read_fort15, write_fort15

FIXTURE = Path(__file__).parent / "fixtures" / "fort15" / "sample.15"


def _changed(a: Path, b: Path) -> list:
    la = a.read_bytes().splitlines(keepends=True)
    lb = b.read_bytes().splitlines(keepends=True)
    assert len(la) == len(lb)
    return [i for i, (x, y) in enumerate(zip(la, lb)) if x != y]


def test_no_fields_is_byte_identical(tmp_path):
    out = tmp_path / "out.15"
    edit_fort15(FIXTURE, out)
    assert out.read_bytes() == FIXTURE.read_bytes()
    # matches the existing byte-preserving round trip
    rt = tmp_path / "rt.15"
    write_fort15(read_fort15(FIXTURE), rt)
    assert rt.read_bytes() == out.read_bytes()


def test_edit_three_fields(tmp_path):
    out = tmp_path / "out.15"
    edit_fort15(FIXTURE, out, dtdp=1.5, nramp=2, g=9.8)
    assert len(_changed(FIXTURE, out)) == 3
    f = read_fort15(out, deep=True)
    assert (f.dtdp, f.nramp, f.g) == (1.5, 2, 9.8)
    # untouched values and the comment text survive
    assert f.ncor == 1
    new = out.read_text().splitlines()
    old = FIXTURE.read_text().splitlines()
    for i in _changed(FIXTURE, out):
        assert new[i].split("!", 1)[1] == old[i].split("!", 1)[1]


def test_int_value_for_float_field(tmp_path):
    out = tmp_path / "out.15"
    edit_fort15(FIXTURE, out, dtdp=3)
    assert read_fort15(out, deep=True).dtdp == 3.0


def test_crlf_preserved(tmp_path):
    src = tmp_path / "crlf.15"
    src.write_bytes(FIXTURE.read_bytes().replace(b"\n", b"\r\n"))
    out = tmp_path / "out.15"
    edit_fort15(src, out, nws=0, ntip=1)
    diff = _changed(src, out)
    assert len(diff) == 1
    assert out.read_bytes().count(b"\r\n") == src.read_bytes().count(b"\r\n")


@pytest.mark.parametrize("name", ["nwp", "nodal_attribute_names"])
def test_line_count_fields_refused(tmp_path, name):
    with pytest.raises(NotImplementedError, match=name):
        edit_fort15(FIXTURE, tmp_path / "o.15", **{name: 1})
    assert not (tmp_path / "o.15").exists()


def test_tau0_to_minus5_refused(tmp_path):
    with pytest.raises(NotImplementedError, match="tau0"):
        edit_fort15(FIXTURE, tmp_path / "o.15", tau0=-5.0)


def test_unknown_and_bad_type(tmp_path):
    with pytest.raises(ValueError, match="rnday"):
        edit_fort15(FIXTURE, tmp_path / "o.15", rnday=1.0)
    with pytest.raises(ValueError, match="nramp"):
        edit_fort15(FIXTURE, tmp_path / "o.15", nramp=1.5)
