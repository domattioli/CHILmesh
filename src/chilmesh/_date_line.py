"""Elements that cross the date line of a mesh in longitude and latitude.

Longitudes jump by 360 degrees there, so in the plane such an element seems to
span the whole globe and to turn the other way. An element counts as crossing
when its corners look like degrees, span more than ``MIN_SPAN`` in x, and lie
within ``360 - MIN_SPAN`` of each other once the western ones are moved by 360.
A very wide element of a plane mesh can look the same, so ``mesh_crosses``
decides for the whole mesh: elements that share an edge lie on opposite sides
of it, and at the date line that holds only for the moved corners.

An element that encloses a pole, or a wide one that touches it, has no right
shape in the plane of longitude and latitude at all. ``pole_rows`` finds those.
"""
from __future__ import annotations

import sys
import warnings

import numpy as np

__all__ = ["may_cross", "mesh_crosses", "crosses", "unwrap_x", "corner_xy", "images", "pole_rows", "on_globe",
           "draw_xy", "refuse", "warn_pole"]

MIN_SPAN = 315.0
POLE_SPAN = 180.0  # no element of a mesh in longitude and latitude is wider, except at a pole
_POLE_LAT = 90.0 - 1e-6
_BLOCK = 1 << 17  # elements per pass


def may_cross(x: np.ndarray) -> bool:
    """False when no element over the coordinates ``x`` can cross; reads ``x`` once."""
    if not x.size:
        return False
    lo, hi = x.min(), x.max()
    return bool(lo >= -180 and hi <= 360 and hi - lo > MIN_SPAN)


def _split(x: np.ndarray, y: np.ndarray):
    """``(rows that cross, corners to move)`` for corners ``x``, ``y`` of shape (n, k), or None."""
    if not x.size:
        return None
    lo, hi = x.min(axis=1), x.max(axis=1)
    rows = np.flatnonzero((hi - lo > MIN_SPAN) & (lo >= -180) & (hi <= 360))
    if not rows.size:
        return None
    move = x[rows] < hi[rows, None] - 180
    moved = x[rows] + 360 * move
    ok = (np.ptp(moved, axis=1) < 360 - MIN_SPAN) & (np.abs(y[rows]).max(axis=1) <= 90)
    return (rows[ok], move[ok]) if ok.any() else None


def crosses(x: np.ndarray, y: np.ndarray) -> np.ndarray:
    """Mask of the rows of corners (n, k) that cross the date line."""
    out = np.zeros(len(x), dtype=bool)
    found = _split(x, y)
    if found is not None:
        out[found[0]] = True
    return out


def unwrap_x(x: np.ndarray, y: np.ndarray) -> np.ndarray:
    """``x`` of shape (n, k) with the western corners of crossing rows moved by 360 (else ``x`` itself)."""
    found = _split(x, y)
    if found is None:
        return x
    x = x.copy()
    x[found[0]] += 360 * found[1]
    return x


def corner_xy(points: np.ndarray, rows: np.ndarray, on_date_line) -> np.ndarray:
    """Plane corners ``points[rows, :2]`` with crossing rows unwrapped; ``rows`` is (n, k) or (k,).

    ``on_date_line(rows)`` is asked, with the rows that could cross, only when there are some; False leaves all
    corners as they are.
    """
    xy = points[rows, :2]
    flat = xy if xy.ndim == 3 else xy[None]
    x = flat[:, :, 0]
    moved = unwrap_x(x, flat[:, :, 1])
    if moved is not x and on_date_line(np.atleast_2d(rows)[(moved != x).any(axis=1)]):
        flat[:, :, 0] = moved
    return xy


def _turn(x: np.ndarray, y: np.ndarray) -> np.ndarray:
    """Sign of the area of polygons with corners (n, k): 1 for counter-clockwise."""
    x, y = x - x[:, :1], y - y[:, :1]
    return np.sign((x * np.roll(y, -1, axis=1) - np.roll(x, -1, axis=1) * y).sum(axis=1))


def _side(x: np.ndarray, y: np.ndarray, owner: np.ndarray, start: np.ndarray) -> np.ndarray:
    """On which side (1, 0, -1) of its own edge each element lies.

    Edge ``i`` runs from corner ``start[i, 0]`` to ``start[i, 1]`` of element ``owner[i]``.
    """
    ax, ay = x[owner, start[:, 0]], y[owner, start[:, 0]]
    bx, by = x[owner, start[:, 1]], y[owner, start[:, 1]]
    return np.sign((bx - ax) * (y.mean(axis=1)[owner] - ay) - (by - ay) * (x.mean(axis=1)[owner] - ax))


def _shared_edges(points: np.ndarray, conn: np.ndarray, wide: np.ndarray) -> tuple:
    """``(rows, owner, start, one, two)``: elements near the rows ``wide``, their edges, and the pairs of shared edges."""
    near = np.zeros(len(points), dtype=bool)
    near[wide] = True
    touch = []  # everything that can share an edge with a wide element
    for s in range(0, len(conn), _BLOCK):
        part = conn[s:s + _BLOCK]
        count = near[part[:, 0]].astype(np.int8)
        for k in range(1, part.shape[1]):
            count += near[part[:, k]]
        part = part[count >= 2]
        touch.append(part[part.min(axis=1) >= 0] if len(part) else part)
    rows = np.concatenate(touch)
    k = rows.shape[1]
    a, b = rows.ravel().astype(np.int64), np.roll(rows, -1, axis=1).ravel().astype(np.int64)
    corner = np.tile(np.arange(k), len(rows))
    keep = a != b  # not the repeated corner of a triangle
    owner = np.repeat(np.arange(len(rows)), k)[keep]
    start = np.column_stack([corner, (corner + 1) % k])[keep]
    a, b = a[keep], b[keep]
    start[a > b] = start[a > b][:, ::-1]  # both elements see the edge from the same end
    key = np.minimum(a, b) * len(points) + np.maximum(a, b)
    order = np.argsort(key, kind="stable")
    one, two = order[:-1], order[1:]
    same = key[one] == key[two]
    return rows, owner, start, one[same], two[same]


def _votes(points: np.ndarray, conn: np.ndarray, wide: np.ndarray) -> tuple:
    """``(for, against)`` a crossing: shared edges of the rows ``wide`` that fit only one of the two readings."""
    rows, owner, start, one, two = _shared_edges(points, conn, wide)
    x, y = points[rows, 0], points[rows, 1]
    is_wide = crosses(x, y)[owner]
    fits = []
    for corners in (unwrap_x(x, y), x):
        side = _side(corners, y, owner, start)
        fits.append((side[one] * side[two] < 0) & (is_wide[one] | is_wide[two]))
    return int((fits[0] & ~fits[1]).sum()), int((fits[1] & ~fits[0]).sum())


def mesh_crosses(points: np.ndarray, conn: np.ndarray, sample=None) -> bool:
    """True when the very wide elements of the mesh cross the date line, False when they are plane elements.

    ``sample`` holds vertex-id rows of some wide elements. When their edges all
    say the same, the rest of the mesh is not searched for more. When all
    elements are wide and their edges say nothing, there is nothing to compare
    with: the answer is False, with a warning.
    """
    x, y = points[:, 0], points[:, 1]
    if not len(conn) or not may_cross(x):
        return False
    if sample is not None and len(sample):
        yes, no = _votes(points, conn, sample)
        if bool(yes) != bool(no):
            return yes > 0
    wide = []
    for s in range(0, len(conn), _BLOCK):
        part = conn[s:s + _BLOCK]
        wide.append(s + np.flatnonzero(crosses(x[part], y[part]) & (part.min(axis=1) >= 0)))
    wide = np.concatenate(wide)
    if not wide.size:
        return False
    yes, no = _votes(points, conn, conn[wide])
    if yes != no:
        return yes > no
    if wide.size == len(conn):
        warnings.warn(
            "every element spans more than 315 in x, so the mesh was read as a plane mesh. If x is a longitude and the "
            "elements cross the date line, shift the longitudes so that the jump lies outside the mesh.",
            UserWarning, stacklevel=outside_level())
        return False

    # No shared edge tells them apart: compare the order of the corners with that of the other elements.
    other = np.setdiff1d(np.arange(min(len(conn), _BLOCK)), wide)
    other = other[conn[other].min(axis=1) >= 0]
    turn = _turn(x[conn[other]], y[conn[other]]).mean() if other.size else 0.0
    if abs(turn) < 0.9:
        return False
    wx, wy = x[conn[wide]], y[conn[wide]]
    return bool(((_turn(unwrap_x(wx, wy), wy) - _turn(wx, wy)) * turn).sum() > 0)


def images(point: np.ndarray) -> list:
    """``point`` and its copies one turn to the east and to the west."""
    east, west = np.array(point, dtype=float), np.array(point, dtype=float)
    east[0] += 360
    west[0] -= 360
    return [point, east, west]


def wide_rows(points: np.ndarray, conn: np.ndarray) -> np.ndarray:
    """Ids of the rows whose corners span more than ``POLE_SPAN`` in x."""
    out = [np.empty(0, dtype=np.intp)]
    for s in range(0, len(conn), _BLOCK):
        out.append(s + np.flatnonzero(np.ptp(points[conn[s:s + _BLOCK], 0], axis=1) > POLE_SPAN))
    return np.concatenate(out)


def pole_rows(points: np.ndarray, conn: np.ndarray, on_date_line, wide=None) -> np.ndarray:
    """Ids of the elements that enclose a pole, or are wide and touch it.

    These are the rows that still span more than ``POLE_SPAN`` in x after the
    ones at the date line are unwrapped (an element round a pole always does),
    and the rows with a corner at 90 degrees that span more than
    ``360 - MIN_SPAN``. In a mesh that does not cross the date line they count
    only when one of them overlaps a neighbour in the plane, which a plane mesh
    never does. ``on_date_line()`` says whether the mesh crosses, and is asked
    only when there are such rows. ``wide``: the result of ``wide_rows``, when it
    is known.
    """
    none = np.empty(0, dtype=np.intp)
    x, y = points[:, 0], points[:, 1]
    if not len(conn) or not x.size:
        return none
    lo, hi = x.min(), x.max()
    if hi - lo <= 360 - MIN_SPAN or lo < -180 or hi > 360:
        return none
    if wide is None:
        wide = wide_rows(points, conn) if hi - lo > POLE_SPAN else none
    touch = none
    if y.max() >= _POLE_LAT or y.min() <= -_POLE_LAT:
        touch = np.flatnonzero((np.abs(y) >= _POLE_LAT)[conn].any(axis=1))
        touch = touch[np.ptp(x[conn[touch]], axis=1) > 360 - MIN_SPAN]
    ids = np.union1d(wide, touch)
    ids = ids[(conn[ids].min(axis=1) >= 0) & (np.abs(y[conn[ids]]).max(axis=1) <= 90)]
    if ids.size and on_date_line():
        return ids[~crosses(x[conn[ids]], y[conn[ids]])]
    if not ids.size:
        return none
    rows, owner, start, one, two = _shared_edges(points, conn, conn[ids])
    rx, ry = x[rows], y[rows]
    span = np.ptp(rx, axis=1)
    mine = ((span > POLE_SPAN) | ((np.abs(ry) >= _POLE_LAT).any(axis=1) & (span > 360 - MIN_SPAN)))[owner]
    side = _side(rx, ry, owner, start)
    overlap = (side[one] * side[two] > 0) & (mine[one] | mine[two])
    return ids if overlap.any() else none


def on_globe(points: np.ndarray, conn: np.ndarray) -> bool:
    """True when elements of the mesh cross the date line or lie at a pole."""
    return mesh_crosses(points, conn) or bool(pole_rows(points, conn, lambda: False).size)


def draw_xy(points: np.ndarray, rows: np.ndarray, globe: bool) -> np.ndarray:
    """Corners ``points[rows, :2]`` of rows (n, k) to draw, none of them across the whole map.

    On the globe, a row wider than ``POLE_SPAN`` is cut at its widest gap in x
    and the corners west of the gap move by 360. An element that encloses a pole
    has no such gap; its corners are NaN, so that nothing is drawn.
    """
    xy = points[rows, :2]
    if not globe or not len(xy):
        return xy
    x = xy[:, :, 0]
    wide = np.flatnonzero(np.ptp(x, axis=1) > POLE_SPAN)
    if wide.size:
        w = np.sort(x[wide], axis=1)
        gaps = np.diff(w, axis=1)
        k = gaps.argmax(axis=1)
        at = np.arange(len(wide))
        x[wide] += 360 * (x[wide] <= w[at, k][:, None])
        xy[wide[gaps[at, k] < POLE_SPAN]] = np.nan
    return xy


_ADVICE = "Shift the longitudes so that the jump lies outside the mesh, or project the mesh."


def refuse(what: str, crossing: int, at_pole: int = 0) -> None:
    """Raise when elements cross the date line or lie at a pole; ``what`` works on raw x and y."""
    if crossing:
        raise ValueError(f"{what} works in the plane, and {crossing} elements cross the date line (longitudes jump by "
                         f"360 degrees). {_ADVICE}")
    if at_pole:
        raise ValueError(f"{what} works in the plane, and {at_pole} elements enclose or touch a pole. Project the mesh.")


def refuse_arrays(what: str, points: np.ndarray, conn: np.ndarray) -> None:
    """``refuse`` for a mesh given as arrays."""
    on = mesh_crosses(points, conn)
    at_pole = pole_rows(points, conn, lambda: on).size
    refuse(what, sum(int(crosses(points[p, 0], points[p, 1]).sum())
                     for p in (conn[s:s + _BLOCK] for s in range(0, len(conn), _BLOCK))) if on else 0, at_pole)


def outside_level() -> int:
    """``stacklevel`` with which the caller's warning names the first frame outside this package."""
    level, frame = 1, sys._getframe(1)
    while frame.f_back is not None and frame.f_globals.get("__name__", "").partition(".")[0] == __package__:
        level, frame = level + 1, frame.f_back
    return level


def warn_pole(ids: np.ndarray) -> None:
    """One ``UserWarning`` about the elements of ``pole_rows``."""
    shown = ", ".join(map(str, ids[:5].tolist())) + (", ..." if len(ids) > 5 else "")
    warnings.warn(
        f"{len(ids)} elements enclose or touch a pole (ids {shown}). They have no right shape in the plane of longitude "
        "and latitude: their area, angles, quality and centroid are wrong, and a point query can miss them. Leave them "
        "out, or project the mesh.", UserWarning, stacklevel=outside_level())
