"""References for behaviour that 1.10.0 changed on purpose.

``_legacy_reference`` is frozen and must not be edited. These wrappers apply the
two intended changes on top of it, without calling the live code under test:

* ``build_adjacencies`` (#343): a padded ``Elem2Edge`` slot holds -1, not 0.
* ``element_quality`` (#344): a quad is scored on all four vertices. Its aspect
  ratio is the lower value of triangles (0, 1, 2) and (0, 2, 3); its angles are
  the four corners. Triangles still come from the frozen loop.
"""
from __future__ import annotations

from types import SimpleNamespace

import numpy as np

import _legacy_reference as legacy


def build_adjacencies(mesh, validate: bool = True) -> None:
    legacy.build_adjacencies(mesh, validate)
    conn = mesh.connectivity_list
    nxt = np.roll(conn, -1, axis=1)
    mesh.adjacencies["Elem2Edge"][(conn < 0) | (nxt < 0) | (conn == nxt)] = -1


def _corner_angles(p) -> list:
    out = []
    for k in range(4):
        u, w = p[(k + 1) % 4] - p[k], p[k - 1] - p[k]
        cos = np.dot(u, w) / (np.linalg.norm(u) * np.linalg.norm(w) + 1e-300)
        out.append(np.arccos(np.clip(cos, -1, 1)))
    return out


def element_quality(mesh, metric="aspect_ratio", elem_ids=None) -> np.ndarray:
    out = legacy.element_quality(mesh, metric, elem_ids)
    ids = np.arange(mesh.n_elems) if elem_ids is None else np.atleast_1d(elem_ids).astype(int)
    for i, row in enumerate(mesh.connectivity_list[ids]):
        if len(set(row.tolist())) != 4:
            continue
        if metric == "aspect_ratio":
            other = SimpleNamespace(points=mesh.points, n_elems=1,
                                    connectivity_list=row[None, [0, 2, 3]])
            out[i] = min(out[i], legacy.element_quality(other, metric)[0])
        else:
            ang = _corner_angles(mesh.points[row, :2])
            out[i] = min(ang) if metric == "min_angle" else max(ang)
    return out
