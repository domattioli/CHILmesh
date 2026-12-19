"""Canonical data-ready form shared by every phase adapter, and its hashes.

Both tools must produce the same bytes inside the timed region:

* ``nodes``: float64, shape (N, 3), C order, columns x, y, depth (fort.14 sign,
  positive down), rows in file order. No CRS transform.
* ``elements``: int64, shape (E, 4), C order, 0-based node *row offsets*
  (file node order), rows in file order, triangles padded with -1.
* ``boundaries``: int64, 1-D. Per segment ``[kind, ibtype, n, row offsets...]``.
  kind 0 = open (ibtype -1), kind 1 = land/flow. Open segments in file order,
  then land segments grouped by ibtype ascending, file order within a group
  (adcircpy groups by ibtype, so cross-type file order is not recoverable).
* ``queries``: int64, shape (Q,), nearest node row offset per query point,
  ties broken to the lowest row offset.

Only numpy and the standard library are imported: GPL tools never load here.
"""
from __future__ import annotations

import hashlib

import numpy as np

NODE_DTYPE = np.dtype("<f8")
INDEX_DTYPE = np.dtype("<i8")
OPEN, LAND = 0, 1


def array_sha256(array) -> str:
    """SHA-256 over dtype, shape and C-order bytes."""
    a = np.ascontiguousarray(array)
    h = hashlib.sha256()
    h.update(a.dtype.str.encode())
    h.update(repr(tuple(a.shape)).encode())
    h.update(a.tobytes())
    return h.hexdigest()


def boundary_array(open_segments, land_segments) -> np.ndarray:
    """``open_segments``: list of row-offset sequences (file order).
    ``land_segments``: list of ``(ibtype, row offsets)`` in file order."""
    out = []
    for nodes in open_segments:
        out += [OPEN, -1, len(nodes), *map(int, nodes)]
    for ibtype, nodes in sorted(land_segments, key=lambda s: int(s[0])):  # stable: file order kept per type
        out += [LAND, int(ibtype), len(nodes), *map(int, nodes)]
    return np.asarray(out, dtype=INDEX_DTYPE)


def pad_elements(rows_or_array, n_cols=None) -> np.ndarray:
    """Return an (E, 4) int64 array padded with -1."""
    a = np.asarray(rows_or_array, dtype=INDEX_DTYPE)
    if a.ndim != 2 or a.shape[1] not in (3, 4):
        raise ValueError(f"elements must be (E, 3) or (E, 4), got {a.shape}")
    if a.shape[1] == 4:
        return np.ascontiguousarray(a)
    out = np.full((a.shape[0], 4), -1, dtype=INDEX_DTYPE)
    out[:, :3] = a
    return out


def hashes(nodes, elements, boundaries, queries=None) -> dict:
    out = dict(nodes=array_sha256(np.asarray(nodes, dtype=NODE_DTYPE)),
               elements=array_sha256(np.asarray(elements, dtype=INDEX_DTYPE)),
               boundaries=array_sha256(np.asarray(boundaries, dtype=INDEX_DTYPE)))
    if queries is not None:
        out["queries"] = array_sha256(np.asarray(queries, dtype=INDEX_DTYPE))
    return out


def check_types(nodes, elements, boundaries) -> None:
    """Reject wrong dtype/shape/layout before hashing (same bytes rule)."""
    if not (isinstance(nodes, np.ndarray) and nodes.dtype == NODE_DTYPE and nodes.ndim == 2 and nodes.shape[1] == 3):
        raise TypeError("nodes must be float64 (N, 3)")
    if not (isinstance(elements, np.ndarray) and elements.dtype == INDEX_DTYPE and elements.ndim == 2 and elements.shape[1] == 4):
        raise TypeError("elements must be int64 (E, 4)")
    if not (isinstance(boundaries, np.ndarray) and boundaries.dtype == INDEX_DTYPE and boundaries.ndim == 1):
        raise TypeError("boundaries must be int64 1-D")
