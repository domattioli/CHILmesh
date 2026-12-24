"""C++ half-edge backend for CHILmesh.

This module wraps the compiled chilmesh_cpp extension (pybind11/C++17).
It provides the same logical interface as the Rust backend wrapper.

Usage::

    from chilmesh.backends.cpp_backend import CPP_AVAILABLE, fast_init, full_init
    if CPP_AVAILABLE:
        mesh = full_init(points, connectivity)
"""
from __future__ import annotations

import numpy as np
from typing import Any, Optional

try:
    import chilmesh_cpp as _cpp
    # An importable-but-empty namespace package (e.g. the source dir on sys.path
    # without a compiled module) must not report as available — assert the real
    # pybind11 API is present (CHILmesh #163).
    CPP_AVAILABLE = hasattr(_cpp, "full_init")
    if not CPP_AVAILABLE:
        _cpp = None  # type: ignore
except ImportError:
    CPP_AVAILABLE = False
    _cpp = None  # type: ignore


def _require_cpp() -> None:
    if not CPP_AVAILABLE:
        raise ImportError(
            "chilmesh_cpp C++ extension not available. "
            "Build it with: pip install ./src/chilmesh_cpp"
        )


def fast_init(points: np.ndarray, connectivity: np.ndarray) -> Any:
    """Build half-edge mesh without adjacency or skeletonization.

    Parameters
    ----------
    points : ndarray [n_verts, 2], float64
        Vertex x, y coordinates.
    connectivity : ndarray [n_elems, 3|4], int32
        Element vertex indices. Use -1 padding for triangles in a quad mesh.

    Returns
    -------
    CppMesh
        C++ half-edge mesh object.
    """
    _require_cpp()
    pts = np.asarray(points[:, :2], dtype=np.float64, order='C')
    conn = np.asarray(connectivity, dtype=np.int32, order='C')
    return _cpp.fast_init(pts, conn)


def full_init(points: np.ndarray, connectivity: np.ndarray) -> Any:
    """Build half-edge mesh with adjacency and skeletonization.

    Parameters
    ----------
    points : ndarray [n_verts, 2], float64
        Vertex x, y coordinates.
    connectivity : ndarray [n_elems, 3|4], int32
        Element vertex indices.

    Returns
    -------
    CppMesh
        C++ half-edge mesh with edge2vert, elem2edge, vert2edge, and layers.
    """
    _require_cpp()
    pts = np.asarray(points[:, :2], dtype=np.float64, order='C')
    conn = np.asarray(connectivity, dtype=np.int32, order='C')
    return _cpp.full_init(pts, conn)


def edge_tables(connectivity: np.ndarray, n_verts: int) -> Optional[dict]:
    """Adjacency tables of any element table, as ``CHILmesh._numpy_tables`` gives them.

    Returns None when the installed extension is too old to have this function, or
    when a vertex id is not below ``n_verts``.
    """
    _require_cpp()
    if not hasattr(_cpp, "edge_tables"):
        return None
    return _cpp.edge_tables(_c_int(connectivity), n_verts)


def peel_tables(connectivity: np.ndarray, edge2vert: np.ndarray, elem2edge: np.ndarray,
                edge2elem: np.ndarray, vert_ptr: np.ndarray, vert_edges: np.ndarray) -> Optional[dict]:
    """Peel layers from adjacency tables: lists of sorted int64 arrays by layer key.

    ``vert_edges[vert_ptr[v]:vert_ptr[v + 1]]`` are the edges of vertex ``v``. Returns
    None when the installed extension is too old to have this function, or when an id
    is out of range.
    """
    _require_cpp()
    if not hasattr(_cpp, "peel_tables") or not vert_ptr.dtype == vert_edges.dtype == np.int32:
        return None
    return _cpp.peel_tables(_c_int(connectivity), edge2vert, elem2edge, edge2elem, vert_ptr, vert_edges)


def _c_int(a: np.ndarray) -> np.ndarray:
    """``a`` in C order as int32 or int64, without a copy when it already is."""
    return np.ascontiguousarray(a, dtype=a.dtype if a.dtype in (np.int32, np.int64) else np.int64)


def quality_analysis(mesh: Any) -> np.ndarray:
    """Compute signed area for each element.

    Parameters
    ----------
    mesh : CppMesh
        Mesh returned by fast_init or full_init.

    Returns
    -------
    ndarray [n_elems], float64
        Signed area per element (positive = CCW).
    """
    _require_cpp()
    return _cpp.quality_analysis(mesh)


def get_vertex_edges(mesh: Any, vertex_id: int) -> np.ndarray:
    """Return edge IDs incident to a vertex.

    Parameters
    ----------
    mesh : CppMesh
        Mesh returned by full_init (adjacency required).
    vertex_id : int
        0-indexed vertex ID.

    Returns
    -------
    ndarray of int32
        Edge IDs incident to the given vertex.
    """
    _require_cpp()
    return _cpp.get_vertex_edges(mesh, vertex_id)


__all__ = [
    "CPP_AVAILABLE",
    "fast_init",
    "full_init",
    "edge_tables",
    "peel_tables",
    "quality_analysis",
    "get_vertex_edges",
]
