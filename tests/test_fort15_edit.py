"""Tests for edit_fort15, the named-scalar patch for fort.15 (#289)."""
from __future__ import annotations

from pathlib import Path

import pytest

from chilmesh.fort15_io import Fort15ParseError, edit_fort15, read_fort15, write_fort15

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
    with pytest.raises(ValueError, match="nbfr"):
        edit_fort15(FIXTURE, tmp_path / "o.15", nbfr=1)
    with pytest.raises(ValueError, match="nramp"):
        edit_fort15(FIXTURE, tmp_path / "o.15", nramp=1.5)


# --- review fixes (Opus review of #289) ---

def _mk(tmp_path, tau0="-5.0", extra=("0.1 0.9",), dtdp="0.5!DTDP", comment=""):
    lines = ["run" + comment, "id", "1", "1", "0", "0", "1", "1",
             "0", "0", "0", "0", "0", "0", "0", "0", "0",
             "9.81 ! G", tau0, *extra, dtdp, "7.0 ! STATIM", "0.0 ! REFTIM", "tail"]
    p = tmp_path / "f.15"
    p.write_bytes(("\n".join(lines) + "\n").encode())
    return p


def test_tau0_minus5_min_max_share_one_line(tmp_path):
    # ADCIRC read_input.F (adcirc/adcirc@456d454, l.2535): one READ(15,*) of both values.
    p = _mk(tmp_path)
    f = read_fort15(p, deep=True)
    assert (f.tau0, f.dtdp, f.statim, f.reftim) == (-5.0, 0.5, 7.0, 0.0)
    out = tmp_path / "o.15"
    edit_fort15(p, out, dtdp=1.0)
    new = out.read_text().split("\n")
    assert new[20] == "1.0!DTDP"
    assert new[21] == "7.0 ! STATIM"
    assert new[19] == "0.1 0.9"


def test_token_stops_at_bang(tmp_path):
    p = _mk(tmp_path, tau0="0.0", extra=())
    out = tmp_path / "o.15"
    edit_fort15(p, out, dtdp=1.0)
    assert "1.0!DTDP" in out.read_text().split("\n")


def test_nonfinite_rejected(tmp_path):
    p = _mk(tmp_path, tau0="0.0", extra=())
    for bad in (float("nan"), float("inf"), -float("inf")):
        with pytest.raises(ValueError):
            edit_fort15(p, tmp_path / "o.15", dtdp=bad)
    p2 = _mk(tmp_path, tau0="0.0", extra=(), dtdp="nan")
    with pytest.warns(UserWarning):
        assert read_fort15(p2, deep=True).dtdp is None


def test_form_feed_in_comment_does_not_shift_lines(tmp_path):
    p = _mk(tmp_path, tau0="0.0", extra=(), comment=" a\x0cb")
    f = read_fort15(p, deep=True)
    assert f.dtdp == 0.5
    out = tmp_path / "o.15"
    edit_fort15(p, out, dtdp=2.0, statim=3.0)
    f2 = read_fort15(out, deep=True)
    assert (f2.dtdp, f2.statim, f2.reftim) == (2.0, 3.0, 0.0)
    assert out.read_bytes().count(b"\x0c") == 1


def test_crlf_preserved_deep_dtdp(tmp_path):
    p = _mk(tmp_path, tau0="0.0", extra=())
    p.write_bytes(p.read_bytes().replace(b"\n", b"\r\n"))
    out = tmp_path / "o.15"
    edit_fort15(p, out, dtdp=2.0)
    assert out.read_bytes().count(b"\r\n") == p.read_bytes().count(b"\r\n")
    assert read_fort15(out, deep=True).dtdp == 2.0


# --- lines after REFTIM, by the reads in ADCIRC read_input.F (#289) ---

def _run(tmp_path, nws="0", wind=(), nramp="1", ramp="1.0 ! DRAMP", nolifa="1", h0="0.1 ! H0",
         nolibf="1", friction="0.0025 ! CF", im="0", eslm="2.0 ! ESLM"):
    lines = ["run", "id", "1", "1", "0", "0", "2", im, nolibf, nolifa, "1", "1", "0", "1", "0", nws, nramp,
             "9.81", "0.005", "0.5", "0.0", "0.0", *wind, "14 ! RNDAY", ramp, "0.35 0.30 0.35", h0,
             "-76.0, 33.0 ! SLAM0, SFEA0", friction, eslm, "0.0 ! CORI", "0 ! NTIF"]
    p = tmp_path / "f.15"
    p.write_text("\n".join(lines) + "\n")
    return p


@pytest.mark.parametrize("nws,wind,interval", [
    ("0", [], None), ("1", [], None), ("100", ["600"], None), ("101", ["600"], None),
    ("2", ["3600"], 3600), ("-2", ["3600"], 3600), ("302", ["3600 600"], 3600),
    ("3", ["00 09 13 00 00 0.", "2 2 36.4 -77 2 2 3600"], 3600),
    ("5", ["900"], 900), ("6", ["2 2 36.4 -77 2 2 3600"], 3600),
    ("8", ["2011 08 21 00 1 0.9"], None), ("320", ["2011 08 21 00 1 0.9 1 600"], None),
    ("11", [], None), ("111", ["600"], None), ("12", ["10800"], 10800),
    ("-14", ["10800 900"], 10800), ("14014", ["10800 3600"], 10800),
    ("30", ["2011 08 21 00 1 0.9 1 900 6 8"], 900),
])
def test_wind_lines_by_nws(tmp_path, nws, wind, interval):
    p = _run(tmp_path, nws=nws, wind=wind)
    f = read_fort15(p, deep=True)
    assert (f.wtiminc, f.rnday, f.dramp, f.h0, f.cori) == (interval, 14.0, 1.0, 0.1, 0.0)
    out = tmp_path / "o.15"
    edit_fort15(p, out, rnday=3)
    assert [out.read_text().split("\n")[i] for i in _changed(p, out)] == ["3.0 ! RNDAY"]


def test_edit_values_inside_a_line(tmp_path):
    p = _run(tmp_path, nws="3", wind=["00 09 13 00 00 0.", "2 2 36.4 -77 2 2 3600 ! GRID"],
             nolifa="2", h0="0.1 0 0 0.01 ! H0")
    out = tmp_path / "o.15"
    edit_fort15(p, out, ihot=68, wtiminc=900, velmin=0.05, sfea0=30.5, c00=0.4)
    new = out.read_text().split("\n")
    assert "2 2 36.4 -77 2 2 900.0 ! GRID" in new
    assert "0.1 0 0 0.05 ! H0" in new
    assert "-76.0, 30.5 ! SLAM0, SFEA0" in new
    assert "0.35 0.30 0.4" in new
    assert new[5] == "68"
    assert len(_changed(p, out)) == 5


@pytest.mark.parametrize("edit", [dict(nws=12), dict(nws=8), dict(nramp=3), dict(nolifa=2), dict(nolibf=0)])
def test_edit_that_changes_the_later_lines_is_refused(tmp_path, edit):
    p = _run(tmp_path)
    with pytest.raises(NotImplementedError):
        edit_fort15(p, tmp_path / "o.15", **edit)
    assert not (tmp_path / "o.15").exists()


def test_nws_with_the_same_wind_line_is_allowed(tmp_path):
    p = _run(tmp_path, nws="2", wind=["3600"])
    edit_fort15(p, tmp_path / "o.15", nws=5)
    assert read_fort15(tmp_path / "o.15", deep=True).nws == 5
    # NWS 8 also has one line, but a date stands first on it.
    with pytest.raises(NotImplementedError, match="wind lines"):
        edit_fort15(p, tmp_path / "o2.15", nws=8)


def test_field_the_file_does_not_have(tmp_path):
    with pytest.raises(Fort15ParseError, match="wtiminc"):
        edit_fort15(_run(tmp_path), tmp_path / "o.15", wtiminc=60)
    with pytest.raises(Fort15ParseError, match="h0.*file ends"):
        edit_fort15(FIXTURE, tmp_path / "o.15", h0=1.0)


def test_read_stops_at_the_first_line_that_does_not_fit(tmp_path):
    f = read_fort15(_run(tmp_path, ramp="oops"), deep=True)
    assert (f.reftim, f.rnday, f.dramp, f.h0) == (0.0, 14.0, None, None)


def test_fortran_exponent(tmp_path):
    f = read_fort15(_run(tmp_path, friction="2.5D-3"), deep=True)
    assert f.cf == 0.0025
