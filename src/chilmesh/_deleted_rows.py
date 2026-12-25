"""Checks shared by the mesh writers: deleted elements and values that are not finite."""
from __future__ import annotations

import warnings

import numpy as np

__all__ = ["live_mask", "live_connectivity", "check_finite"]


def live_mask(connectivity) -> np.ndarray:
    """True for each row that is an element.

    ``MutableMesh`` marks a deleted element with a row of ``-1``, so that the
    other element ids stay the same.
    """
    conn = np.asarray(connectivity)
    if conn.ndim != 2 or conn.shape[1] == 0:
        return np.ones(len(conn), dtype=bool)
    return conn[:, 0] >= 0


def live_connectivity(connectivity, action: str = "", stacklevel: int = 2):
    """``connectivity`` without its deleted rows; the same object if it has none.

    With ``action`` (for example ``"fort.14 write"``), one ``UserWarning`` says
    how many rows were left out.
    """
    if np.ndim(connectivity) == 2 and np.shape(connectivity)[1] > 4:
        raise ValueError(f"cannot write elements with {np.shape(connectivity)[1]} nodes; only triangles and quads are supported")
    keep = live_mask(connectivity)
    if keep.all():
        return connectivity
    if action:
        warnings.warn(
            f"{action}: left out {int((~keep).sum())} deleted element(s); "
            "later elements get new ids in the file",
            UserWarning, stacklevel=stacklevel + 1)
    return np.asarray(connectivity)[keep]


def check_finite(points, action: str) -> None:
    """Raise ``ValueError`` if a coordinate or depth is NaN or infinite; no mesh reader takes these."""
    bad = np.flatnonzero(~np.isfinite(np.asarray(points, dtype=float)).all(axis=1))
    if len(bad):
        k = int(bad[0])
        raise ValueError(f"{action}: node {k + 1} has a coordinate or depth that is NaN or infinite: "
                         f"{tuple(np.asarray(points)[k].tolist())} ({len(bad)} such node(s))")
