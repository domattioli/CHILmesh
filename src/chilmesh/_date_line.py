"""Elements that cross the date line of a mesh in longitude and latitude.

Longitudes jump by 360 degrees there, so in the plane such an element seems to
span the whole globe and to turn the other way. An element counts as crossing
when its corners look like degrees, span more than ``MIN_SPAN`` in x, and lie
within ``360 - MIN_SPAN`` of each other once the western ones are moved by 360.
A very wide element of a plane mesh can look the same, so ``mesh_crosses``
decides for the whole mesh: elements that share an edge lie on opposite sides
of it, and at the date line that holds only for the moved corners.
"""
from __future__ import annotations

import numpy as np

__all__ = ["may_cross", "mesh_crosses", "crosses", "unwrap_x", "corner_xy", "images"]

MIN_SPAN = 315.0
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


def _votes(points: np.ndarray, conn: np.ndarray, wide: np.ndarray) -> tuple:
    """``(for, against)`` a crossing: shared edges of the rows ``wide`` that fit only one of the two readings."""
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
    one, two = one[same], two[same]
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
    say the same, the rest of the mesh is not searched for more. Without an
    element of normal width there is nothing to compare with, and the answer is
    False.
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
    if wide.size in (0, len(conn)):
        return False
    yes, no = _votes(points, conn, conn[wide])
    if yes != no:
        return yes > no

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
