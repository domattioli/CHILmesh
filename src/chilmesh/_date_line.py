"""Elements that cross the date line of a mesh in longitude and latitude.

Longitudes jump by 360 degrees there, so in the plane such an element seems to
span the whole globe and to turn the other way. An element counts as crossing
when its corners look like degrees, span more than ``MIN_SPAN`` in x, and lie
within ``360 - MIN_SPAN`` of each other once the western ones are moved by 360.
"""
from __future__ import annotations

import numpy as np

__all__ = ["may_cross", "crosses", "unwrap_x", "corner_xy", "images"]

MIN_SPAN = 315.0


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


def corner_xy(points: np.ndarray, rows: np.ndarray) -> np.ndarray:
    """Plane corners ``points[rows, :2]`` with crossing rows unwrapped; ``rows`` is (n, k) or (k,)."""
    xy = points[rows, :2]
    flat = xy if xy.ndim == 3 else xy[None]
    x = flat[:, :, 0]
    moved = unwrap_x(x, flat[:, :, 1])
    if moved is not x:
        flat[:, :, 0] = moved
    return xy


def images(point: np.ndarray) -> list:
    """``point`` and its copies one turn to the east and to the west."""
    east, west = np.array(point, dtype=float), np.array(point, dtype=float)
    east[0] += 360
    west[0] -= 360
    return [point, east, west]
