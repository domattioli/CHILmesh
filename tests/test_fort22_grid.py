"""fort.22 for NWS 1, 2, 3, 5 and 12 (#289). Real files: ``check_adcirc_testsuite.py --stage B5``."""
from __future__ import annotations

import numpy as np
import pytest

import chilmesh as cm


def _file(tmp_path, text):
    p = tmp_path / "fort.22"
    p.write_text(text)
    return p


# --- nodal ---

def test_nodal_round_trip_is_exact(tmp_path):
    rng = np.random.default_rng(1)
    w = cm.NodalWind(*(rng.normal(size=(3, 5)) for _ in range(3)))
    cm.write_fort22_nodal(w, tmp_path / "f")
    r = cm.read_fort22_nodal(tmp_path / "f", 5)
    for name in ("x", "y", "pressure"):
        assert np.array_equal(getattr(r, name), getattr(w, name))


def test_nodal_reads_fortran_text(tmp_path):
    p = _file(tmp_path, "  1  1.0D+00, -2.5E0 10.3\n\n 2 0 0 10.3 ! calm\n")
    r = cm.read_fort22_nodal(p, 2)
    assert (r.x.tolist(), r.y.tolist()) == ([[1.0, 0.0]], [[-2.5, 0.0]])


@pytest.mark.parametrize("text,match", [
    ("1 0 0 1\n3 0 0 1\n", "expected node 2 of 2, got 3"),
    ("1 0 0 1\n2 0 0 1\n1 0 0 1\n", "whole number of records"),
    ("1 0 0\n2 0 0 1\n", "got 3 value"),
    ("1 0 nan 1\n2 0 0 1\n", "not a finite number"),
    ("1 0 x 1\n2 0 0 1\n", "not a number"),
    ("", "whole number of records"),
])
def test_nodal_refuses(tmp_path, text, match):
    with pytest.raises(ValueError, match=match):
        cm.read_fort22_nodal(_file(tmp_path, text), 2)


def test_nodal_write_refuses_and_leaves_no_file(tmp_path):
    ok = np.ones((1, 2))
    for bad in (np.ones((1, 3)), np.full((1, 2), np.nan), np.ones(2)):
        with pytest.raises(ValueError):
            cm.write_fort22_nodal(cm.NodalWind(ok, ok, bad), tmp_path / "f")
    assert not (tmp_path / "f").exists()


# --- fleet ---

FLEET = "00091300\n1 2 3\n4 5 6\n0 90 180\n270 360 45\n00091301\n1 1\n1\n1 1 1\n0 0 0\n0 0 0\n"


def test_fleet_reads_rows_north_first_and_continued_lines(tmp_path):
    w = cm.read_fort22_fleet(_file(tmp_path, FLEET), 2, 3)
    assert w.times == [91300, 91301]
    assert w.speed[0].tolist() == [[1, 2, 3], [4, 5, 6]]
    assert w.direction[0].tolist() == [[0, 90, 180], [270, 360, 45]]
    # From the north blows south, from the east blows west (wind.F, NWS3GET).
    assert np.allclose(w.u[0, 0], [0, -2, 0])
    assert np.allclose(w.v[0, 0], [-1, 0, 3])


def test_fleet_round_trip_keeps_year_zeros(tmp_path):
    w = cm.read_fort22_fleet(_file(tmp_path, FLEET), 2, 3)
    cm.write_fort22_fleet(w, tmp_path / "out")
    assert (tmp_path / "out").read_text().startswith("00091300\n")
    r = cm.read_fort22_fleet(tmp_path / "out", 2, 3)
    assert r.times == w.times
    assert np.array_equal(r.speed, w.speed) and np.array_equal(r.direction, w.direction)


@pytest.mark.parametrize("text,shape,match", [
    (FLEET, (2, 2), "expected 2 values in a row"),
    (FLEET, (1, 3), "check n_lat and n_lon"),
    ("00091300\n1 2\n", (1, 2), "ends inside record 1"),
    ("00131300\n1 2\n0 0\n", (1, 2), "not a time stamp"),
    ("4000010100\n1 2\n0 0\n", (1, 2), "4-byte integer"),
    ("", (1, 2), "no records"),
])
def test_fleet_refuses(tmp_path, text, shape, match):
    with pytest.raises(ValueError, match=match):
        cm.read_fort22_fleet(_file(tmp_path, text), *shape)


# --- OWI control ---

@pytest.mark.parametrize("control,pairs", [
    (cm.OWIControl(1), [("fort.221", "fort.222")]),
    (cm.OWIControl(3, -4, 1.04), [("fort.221", "fort.222"), ("fort.223", "fort.224"), ("fort.217", "fort.218")]),
    (cm.OWIControl(1, files=[("met/a.pre", "met/a.wnd")]), [("met/a.pre", "met/a.wnd")]),
])
def test_owi_control_round_trip(tmp_path, control, pairs):
    cm.write_fort22_owi(control, tmp_path / "f")
    r = cm.read_fort22_owi(tmp_path / "f")
    assert r == control
    assert r.file_pairs == pairs


def test_owi_control_reads_comma_separated_names(tmp_path):
    r = cm.read_fort22_owi(_file(tmp_path, "-2\n0\n1.0\na.pre, a.wnd\nb.pre,b.wnd\n"))
    assert (r.n_sets, r.files) == (2, [("a.pre", "a.wnd"), ("b.pre", "b.wnd")])


@pytest.mark.parametrize("text,match", [
    ("1\n0\n", "three lines"),
    ("0\n0\n1\n", "at least 1"),
    ("4\n0\n1\n", "need a list of file names"),
    ("-2\n0\n1\na b\n", "2 wind sets, but 1 pairs"),
    ("1.5\n0\n1\n", "must be integers"),
])
def test_owi_control_refuses(tmp_path, text, match):
    with pytest.raises(ValueError, match=match):
        cm.read_fort22_owi(_file(tmp_path, text))


def test_owi_control_write_refuses_names_fortran_would_split(tmp_path):
    with pytest.raises(ValueError, match="blank"):
        cm.write_fort22_owi(cm.OWIControl(1, files=[("a b.pre", "a.wnd")]), tmp_path / "f")
