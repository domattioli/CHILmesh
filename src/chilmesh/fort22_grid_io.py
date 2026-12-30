"""Plain-text fort.22 files other than best-track: NWS 1, 2, 3, 5 and 12.

- NWS 1, 2 and 5: one row ``node, x, y, pressure`` per mesh node and record.
  NWS 5 holds wind velocity (m/s), NWS 1 and 2 hold wind stress divided by the
  water density (m2/s2). Pressure is in metres of water.
- NWS 3: US Navy Fleet Numeric wind on a regular grid. Each record has a time
  stamp, the wind speeds and the directions, with the north row first.
- NWS 12: a short control file for the OWI grids that
  :func:`chilmesh.read_owi` reads (fort.221, fort.222, ...).

The layouts follow the ADCIRC source (wind.F and owiwind.F,
adcirc/adcirc@452678a). ADCIRC keeps the grid of NWS 3 and all time intervals in
the fort.15, not in the fort.22.
"""
from __future__ import annotations

import datetime as _dt
from dataclasses import dataclass, field
from typing import List, Tuple

import numpy as np

__all__ = ["NodalWind", "read_fort22_nodal", "write_fort22_nodal",
           "FleetWind", "read_fort22_fleet", "write_fort22_fleet",
           "OWIControl", "read_fort22_owi", "write_fort22_owi"]


def _rows(path):
    """Yield ``(line number, tokens)`` for every line that is not blank."""
    with open(path, "r", encoding="utf-8", errors="replace") as f:
        for no, line in enumerate(f, start=1):
            tokens = line.split("!", 1)[0].replace(",", " ").split()
            if tokens:
                yield no, tokens


def _number(token: str, path, no: int) -> float:
    try:
        value = float(token.lower().replace("d", "e"))
    except ValueError:
        raise ValueError(f"{path}:{no}: {token!r} is not a number") from None
    if not np.isfinite(value):
        raise ValueError(f"{path}:{no}: {token!r} is not a finite number")
    return value


def _finite(name: str, value, ndim: int) -> np.ndarray:
    arr = np.asarray(value, dtype=float)
    if arr.ndim != ndim or arr.size == 0:
        raise ValueError(f"{name} must be a non-empty array with {ndim} axes, got shape {arr.shape}")
    if not np.isfinite(arr).all():
        raise ValueError(f"{name} holds a value that is not finite")
    return arr


# --- NWS 1, 2, 5 ---------------------------------------------------------------

@dataclass
class NodalWind:
    """Forcing at the mesh nodes; every array has the shape ``(records, nodes)``.

    ``x`` and ``y`` are wind velocity for NWS 5 and kinematic wind stress for
    NWS 1 and 2; the file does not say which. ``pressure`` is in metres of water.
    """

    x: np.ndarray
    y: np.ndarray
    pressure: np.ndarray


def read_fort22_nodal(path, n_nodes: int) -> NodalWind:
    """Read a fort.22 with one row per mesh node (NWS 1, 2 or 5).

    ADCIRC goes by the order of the rows and ignores the node numbers. This
    reader raises ``ValueError`` when they do not run from 1 to ``n_nodes`` in
    every record, and when the last record is incomplete.

    Example
    -------
    >>> import os, tempfile
    >>> p = os.path.join(tempfile.mkdtemp(), "fort.22")
    >>> write_fort22_nodal(NodalWind(np.ones((2, 3)), np.zeros((2, 3)), np.full((2, 3), 10.0)), p)
    >>> read_fort22_nodal(p, n_nodes=3).x.shape
    (2, 3)
    """
    if n_nodes < 1:
        raise ValueError(f"n_nodes must be at least 1, got {n_nodes}")
    out: List[Tuple[float, float, float]] = []
    for no, tokens in _rows(path):
        if len(tokens) < 4:
            raise ValueError(f"{path}:{no}: expected node, x, y and pressure, got {len(tokens)} value(s)")
        node, want = tokens[0], len(out) % n_nodes + 1
        if node != str(want):
            raise ValueError(f"{path}:{no}: expected node {want} of {n_nodes}, got {node}")
        out.append(tuple(_number(t, path, no) for t in tokens[1:4]))
    if not out or len(out) % n_nodes:
        raise ValueError(f"{path}: {len(out)} rows are not a whole number of records of {n_nodes} nodes")
    data = np.array(out).reshape(-1, n_nodes, 3)
    return NodalWind(data[..., 0].copy(), data[..., 1].copy(), data[..., 2].copy())


def write_fort22_nodal(wind: NodalWind, path) -> None:
    """Write a fort.22 with one row per mesh node (NWS 1, 2 or 5)."""
    x, y, p = (_finite(n, getattr(wind, n), 2) for n in ("x", "y", "pressure"))
    if not x.shape == y.shape == p.shape:
        raise ValueError(f"x, y and pressure differ in shape: {x.shape}, {y.shape}, {p.shape}")
    with open(path, "w", encoding="utf-8", newline="\n") as f:
        for rec in range(x.shape[0]):
            f.writelines(f"{i} {a!r} {b!r} {c!r}\n" for i, (a, b, c) in enumerate(
                zip(x[rec].tolist(), y[rec].tolist(), p[rec].tolist()), start=1))


# --- NWS 3 -----------------------------------------------------------------------

@dataclass
class FleetWind:
    """Fleet Numeric wind; ``speed`` and ``direction`` are ``(records, lat, lon)``.

    Row 0 is the northern edge. ``direction`` is where the wind comes from, in
    degrees clockwise from north. ``times`` holds the stamps as the integers of
    the file, YYMMDDHH or YYYYMMDDHH: ADCIRC compares the year as written with
    IREFYR of the fort.15, so the century is not filled in.
    """

    times: List[int]
    speed: np.ndarray
    direction: np.ndarray

    @property
    def u(self) -> np.ndarray:
        """Eastward velocity, as ADCIRC computes it."""
        return -self.speed * np.sin(np.radians(self.direction))

    @property
    def v(self) -> np.ndarray:
        """Northward velocity, as ADCIRC computes it."""
        return -self.speed * np.cos(np.radians(self.direction))


def _check_stamp(stamp: int, where: str) -> int:
    rest, hour = divmod(stamp, 100)
    rest, day = divmod(rest, 100)
    year, month = divmod(rest, 100)
    try:
        # 2000 stands in for a two-digit year; both calendars agree on leap years.
        _dt.datetime(year if year > 99 else 2000 + year, month, day, hour)
    except ValueError:
        raise ValueError(f"{where}: {stamp} is not a time stamp YYMMDDHH or YYYYMMDDHH") from None
    if stamp > 2**31 - 1:
        raise ValueError(f"{where}: {stamp} does not fit the 4-byte integer ADCIRC reads it into")
    return stamp


def read_fort22_fleet(path, n_lat: int, n_lon: int) -> FleetWind:
    """Read a Fleet Numeric fort.22 (NWS 3).

    ``n_lat`` and ``n_lon`` are NWLAT and NWLON of the fort.15. A row of the
    grid may continue on the next line. A row with too many values, or a file
    that ends inside a record, raises ``ValueError``.

    Example
    -------
    >>> import os, tempfile
    >>> p = os.path.join(tempfile.mkdtemp(), "fort.22")
    >>> north = FleetWind([91300], np.full((1, 2, 2), 5.0), np.zeros((1, 2, 2)))
    >>> write_fort22_fleet(north, p)
    >>> read_fort22_fleet(p, 2, 2).v[0, 0].tolist()
    [-5.0, -5.0]
    """
    if n_lat < 1 or n_lon < 1:
        raise ValueError(f"n_lat and n_lon must be at least 1, got {n_lat} and {n_lon}")
    rows = _rows(path)
    times, blocks = [], []
    for no, tokens in rows:
        if len(tokens) != 1 or not tokens[0].isdigit():
            raise ValueError(f"{path}:{no}: expected one time stamp; check n_lat and n_lon")
        times.append(_check_stamp(int(tokens[0]), f"{path}:{no}"))
        grid = []
        for _ in range(2 * n_lat):
            row: List[float] = []
            while len(row) < n_lon:
                no, tokens = next(rows, (None, None))
                if no is None:
                    raise ValueError(f"{path}: the file ends inside record {len(times)}")
                row += [_number(t, path, no) for t in tokens]
            if len(row) > n_lon:
                raise ValueError(f"{path}:{no}: expected {n_lon} values in a row, got {len(row)}")
            grid.append(row)
        blocks.append(grid)
    if not times:
        raise ValueError(f"{path}: no records")
    data = np.array(blocks)
    return FleetWind(times, data[:, :n_lat].copy(), data[:, n_lat:].copy())


def write_fort22_fleet(wind: FleetWind, path) -> None:
    """Write a Fleet Numeric fort.22 (NWS 3); two-digit years keep their zeros."""
    speed, direction = _finite("speed", wind.speed, 3), _finite("direction", wind.direction, 3)
    if speed.shape != direction.shape or len(wind.times) != len(speed):
        raise ValueError(f"times, speed and direction differ in length or shape: "
                         f"{len(wind.times)}, {speed.shape}, {direction.shape}")
    stamps = [_check_stamp(int(t), f"record {i}") for i, t in enumerate(wind.times, start=1)]
    with open(path, "w", encoding="utf-8", newline="\n") as f:
        for stamp, *grids in zip(stamps, speed.tolist(), direction.tolist()):
            f.write(f"{stamp:08d}\n")
            for grid in grids:
                f.writelines(" ".join(map(repr, row)) + "\n" for row in grid)


# --- NWS 12 ----------------------------------------------------------------------

_DEFAULT_FILES = [("fort.221", "fort.222"), ("fort.223", "fort.224"), ("fort.217", "fort.218")]


@dataclass
class OWIControl:
    """The fort.22 of an OWI run (NWS 12).

    ``blank_snaps`` above 0 puts that many calm snapshots before the data; below
    0 skips that many snapshots. ``files`` holds ``(pressure, wind)`` names, one
    pair per grid, for a file with a negative set count. When it is empty,
    ADCIRC uses the default names (:attr:`file_pairs`), for at most 3 grids.
    """

    n_sets: int
    blank_snaps: int = 0
    wind_multiplier: float = 1.0
    files: List[Tuple[str, str]] = field(default_factory=list)

    @property
    def file_pairs(self) -> List[Tuple[str, str]]:
        """The ``(pressure, wind)`` file names ADCIRC opens."""
        return list(self.files) or _DEFAULT_FILES[:self.n_sets]

    def _validate(self) -> None:
        if self.n_sets < 1:
            raise ValueError(f"n_sets must be at least 1, got {self.n_sets}")
        if not self.files and self.n_sets > len(_DEFAULT_FILES):
            raise ValueError(f"{self.n_sets} wind sets need a list of file names")
        if self.files and len(self.files) != self.n_sets:
            raise ValueError(f"{self.n_sets} wind sets, but {len(self.files)} pairs of file names")
        if not np.isfinite(self.wind_multiplier):
            raise ValueError("wind_multiplier is not finite")


def read_fort22_owi(path) -> OWIControl:
    """Read the fort.22 control file of an OWI run (NWS 12).

    Example
    -------
    >>> import os, tempfile
    >>> p = os.path.join(tempfile.mkdtemp(), "fort.22")
    >>> write_fort22_owi(OWIControl(2, blank_snaps=48, wind_multiplier=1.04), p)
    >>> read_fort22_owi(p).file_pairs
    [('fort.221', 'fort.222'), ('fort.223', 'fort.224')]
    """
    rows = list(_rows(path))
    if len(rows) < 3:
        raise ValueError(f"{path}: expected the number of wind sets, the blank snapshots "
                         f"and the wind multiplier on three lines, got {len(rows)}")
    try:
        sets, blank = (int(tokens[0]) for _, tokens in rows[:2])
    except ValueError:
        raise ValueError(f"{path}: the number of wind sets and the blank snapshots must be integers") from None
    files: List[Tuple[str, str]] = []
    if sets < 0:
        for no, tokens in rows[3:3 - sets]:
            if len(tokens) < 2:
                raise ValueError(f"{path}:{no}: expected a pressure file and a wind file")
            files.append((tokens[0].strip("'\""), tokens[1].strip("'\"")))
        if len(files) != -sets:
            raise ValueError(f"{path}: {-sets} wind sets, but {len(files)} pairs of file names")
    out = OWIControl(abs(sets), blank, _number(rows[2][1][0], path, rows[2][0]), files)
    try:
        out._validate()
    except ValueError as e:
        raise ValueError(f"{path}: {e}") from None
    return out


def write_fort22_owi(control: OWIControl, path) -> None:
    """Write the fort.22 control file of an OWI run (NWS 12)."""
    control._validate()
    for name in (n for pair in control.files for n in pair):
        if not name or any(c in name for c in " \t\n,!'\""):
            raise ValueError(f"file name {name!r} is empty or holds a blank, comma, quote or '!'")
    sets = -control.n_sets if control.files else control.n_sets
    lines = [str(sets), str(int(control.blank_snaps)), repr(float(control.wind_multiplier))]
    # Quotes keep a "/" in a name from ending the Fortran read.
    lines += [f"'{p}' '{w}'" for p, w in control.files]
    with open(path, "w", encoding="utf-8", newline="\n") as f:
        f.write("\n".join(lines) + "\n")
