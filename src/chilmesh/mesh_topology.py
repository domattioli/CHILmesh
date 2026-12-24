"""Mesh topology utilities for efficient edge lookup and management."""
from __future__ import annotations


from typing import Dict, Tuple, Optional
import numpy as np

from . import _date_line
from ._compact_tables import as_index


class EdgeMap:
    """Edge ID lookup by vertex pair.

    Edges are stored in canonical form (v1, v2) where v1 < v2, so lookups do not
    depend on vertex order. A map built from a mesh keeps its edges in arrays
    grouped by the smaller vertex, and later edits in a small dict (#380). A
    lookup costs O(k), where k is the number of edges stored under that vertex.
    """

    def __init__(self) -> None:
        """Initialize empty edge map."""
        self._edits: Dict[Tuple[int, int], Optional[int]] = {}  # None = removed
        self._ptr: Optional[np.ndarray] = None  # row offsets by smaller vertex
        self._hi: Optional[np.ndarray] = None
        self._ids: Optional[np.ndarray] = None
        self._size: int = 0
        self._next_id: int = 0

    @classmethod
    def _from_arrays(cls, ptr: np.ndarray, hi: np.ndarray, ids: np.ndarray) -> "EdgeMap":
        """Map over edges grouped by lower vertex ``v``: rows ``ptr[v]:ptr[v + 1]`` of ``hi`` and ``ids``."""
        self = cls()
        self._ptr, self._hi, self._ids = ptr, hi, ids
        self._size = self._next_id = len(ids)
        return self

    def __setstate__(self, state: dict) -> None:
        # Maps pickled before 2.0.0 hold one plain dict named _map.
        old = state.pop("_map", None)
        self.__init__()
        self.__dict__.update(state)
        if old is not None:
            self._map = old

    def __copy__(self) -> "EdgeMap":
        # The arrays are never written, so sharing them is safe; the edits are not shared.
        new = type(self)()
        new.__dict__.update(self.__dict__)
        new._edits = dict(self._edits)
        return new

    @property
    def _map(self) -> Dict[Tuple[int, int], int]:
        """All edges as one live ``{(v1, v2): ID}`` dict. Reading it gives up the arrays."""
        if self._ptr is not None:
            ids, pairs = self._sorted_edges()
            self._map = dict(zip(map(tuple, pairs.tolist()), ids.tolist()))
        return self._edits  # type: ignore[return-value]

    @_map.setter
    def _map(self, edges: Dict[Tuple[int, int], int]) -> None:
        self._edits = edges  # type: ignore[assignment]
        self._ptr = self._hi = self._ids = None

    def _get(self, edge: Tuple[int, int]) -> Optional[int]:
        """ID of a canonical edge, or None."""
        if edge in self._edits:
            return self._edits[edge]
        if self._ptr is None:
            return None
        lo, hi = as_index(edge[0]), as_index(edge[1])
        if lo is None or hi is None or not 0 <= lo < len(self._ptr) - 1:
            return None
        start, stop = int(self._ptr[lo]), int(self._ptr[lo + 1])
        try:
            return int(self._ids[start + self._hi[start:stop].tolist().index(hi)])
        except ValueError:
            return None

    def _set(self, edge: Tuple[int, int], edge_id: int) -> None:
        """Store a canonical edge under ``edge_id``."""
        if self._get(edge) is None:
            self._size += 1
        self._edits[edge] = edge_id

    def _sorted_edges(self) -> Tuple[np.ndarray, np.ndarray]:
        """All edges as (IDs, vertex pairs), ascending by ID."""
        ids = np.empty(0, dtype=int)
        pairs = np.empty((0, 2), dtype=int)
        if self._ptr is not None:
            ids = self._ids.astype(int)
            lo = np.repeat(np.arange(len(self._ptr) - 1), np.diff(self._ptr))
            pairs = np.column_stack([lo, self._hi]).astype(int)
            in_arrays = [e for e in self._edits if e[0] < len(self._ptr) - 1]
            if in_arrays:
                edited = set(in_arrays)
                keep = np.ones(len(ids), dtype=bool)
                for lo_v in {e[0] for e in edited}:
                    for i in range(int(self._ptr[lo_v]), int(self._ptr[lo_v + 1])):
                        keep[i] = (lo_v, int(self._hi[i])) not in edited
                ids, pairs = ids[keep], pairs[keep]
        added = [(e, i) for e, i in self._edits.items() if i is not None]
        if added:
            ids = np.concatenate([ids, np.array([i for _, i in added], dtype=int)])
            pairs = np.concatenate([pairs, np.array([e for e, _ in added], dtype=int)])
        order = np.argsort(ids, kind="stable")
        return ids[order], pairs[order]

    def add_edge(self, v1: int, v2: int) -> int:
        """Add edge and return its ID.

        Edges are stored in canonical form (min, max). If edge already exists,
        returns its existing ID (idempotent).

        Parameters:
            v1, v2: Vertex indices

        Returns:
            Unique edge ID (0-indexed)
        """
        edge = (min(v1, v2), max(v1, v2))
        found = self._get(edge)
        if found is None:
            found = self._next_id
            self._set(edge, found)
            self._next_id += 1
        return found

    def find_edge(self, v1: int, v2: int) -> Optional[int]:
        """Find edge ID, or None if not found.

        Parameters:
            v1, v2: Vertex indices

        Returns:
            Edge ID if exists, None otherwise
        """
        return self._get((min(v1, v2), max(v1, v2)))

    def remove_edge(self, v1: int, v2: int) -> bool:
        """Remove edge, return True if existed.

        Parameters:
            v1, v2: Vertex indices

        Returns:
            True if edge was present and removed, False otherwise
        """
        edge = (min(v1, v2), max(v1, v2))
        if self._get(edge) is None:
            return False
        if self._ptr is None:
            del self._edits[edge]
        else:
            self._edits[edge] = None
        self._size -= 1
        return True

    def __len__(self) -> int:
        """Return total number of edges."""
        return len(self._edits) if self._ptr is None else self._size

    def __contains__(self, edge: Tuple[int, int]) -> bool:
        """Check if edge exists (in canonical form).

        Parameters:
            edge: Tuple of (v1, v2)

        Returns:
            True if edge exists
        """
        return self._get((min(edge[0], edge[1]), max(edge[0], edge[1]))) is not None

    def to_array(self) -> np.ndarray:
        """Convert to Edge2Vert ndarray format.

        Returns:
            ndarray of shape (n_edges, 2) where each row is (v1, v2)
            with v1 < v2. Rows are sorted by edge ID.
        """
        return self._sorted_edges()[1]

    def to_list(self) -> list:
        """Convert to list of edges.

        Returns:
            List of (v1, v2) tuples sorted by edge ID
        """
        return [(v1, v2) for v1, v2 in self.to_array().tolist()]


def _polygon_signed_area(pts: np.ndarray) -> float:
    """Shoelace signed area of an (n, 2) polygon; positive when CCW."""
    x = pts[:, 0]
    y = pts[:, 1]
    return 0.5 * float(np.dot(x, np.roll(y, -1)) - np.dot(np.roll(x, -1), y))


def _tri_pair_on_date_line(points: np.ndarray, tri_a, tri_b) -> bool:
    """True when two adjacent triangles cross the date line.

    Their shared edge decides, as for a mesh. When both are as wide as the map
    it cannot, and then their corner order does: counter-clockwise only when the
    longitudes are read across the line.
    """
    rows = np.array([[v for v in dict.fromkeys(map(int, t)) if v >= 0] for t in (tri_a, tri_b)])
    x, y = points[rows, 0], points[rows, 1]
    wide = _date_line.crosses(x, y)
    if wide.all():
        yes, no = _date_line._votes(points, rows, rows)
        if yes != no:
            return yes > no
        return bool((_date_line._turn(_date_line.unwrap_x(x, y), y) > 0).all() and (_date_line._turn(x, y) < 0).all())
    return bool(wide.any()) and _date_line.mesh_crosses(points, rows)


def quad_from_tri_pair(points: np.ndarray, tri_a: np.ndarray, tri_b: np.ndarray) -> np.ndarray:
    """Pure (non-mutating) quad vertex ordering from two adjacent triangles.

    Given two adjacent triangles sharing exactly one edge, construct the quad
    formed by removing the shared edge (interior diagonal) and retaining the
    four distinct vertices in CCW order.

    Parameters
    ----------
    points : np.ndarray
        (n, 2) or (n, 3) array of vertex coordinates. Only first 2 cols used.
    tri_a, tri_b : np.ndarray
        Integer vertex index arrays, shape (3,) or (4,) with padding.
        Padded arrays: [v0, v1, v2, v2] or with -1 sentinel for unused slots.
        Must each contain exactly 3 unique valid (>= 0) vertices when deduplicated.

    Returns
    -------
    np.ndarray
        Shape (4,) integer array [apex_a, s0, apex_b, s1] in CCW order,
        where (s0, s1) are the shared-edge vertices (sorted) and apex_a, apex_b
        are the opposite corners. Quad area computed via shoelace formula is > 0.

    Raises
    ------
    ValueError
        If tri_a and tri_b do not share exactly 2 vertices (non-adjacent or identical).
        If either input is not a valid triangle (< 3 unique valid vertices).

    Notes
    -----
    - Purity: input arrays are not modified; computation is side-effect-free.
    - Padding detection: trailing -1 or duplicate vertices are filtered.
    - Winding: result guaranteed CCW if input vertex coordinates are CCW-ordered.
    - Triangles that cross the date line are measured across it. For two
      triangles that both cross, that needs counter-clockwise input.
    """
    return _quad_from_tri_pair(points, tri_a, tri_b, None)


def _quad_from_tri_pair(points: np.ndarray, tri_a, tri_b, on_date_line) -> np.ndarray:
    """``quad_from_tri_pair``; ``on_date_line`` is known for a whole mesh, None for a pair alone."""
    # Extract unique valid verts from each triangle (filter -1 and duplicates).
    verts_a = [int(v) for v in tri_a if int(v) >= 0]
    verts_a = sorted(set(verts_a))

    verts_b = [int(v) for v in tri_b if int(v) >= 0]
    verts_b = sorted(set(verts_b))

    # Validate: must be exactly 3 verts each.
    if len(verts_a) != 3:
        raise ValueError(f"tri_a must have exactly 3 unique valid vertices; got {len(verts_a)}")
    if len(verts_b) != 3:
        raise ValueError(f"tri_b must have exactly 3 unique valid vertices; got {len(verts_b)}")

    # Find shared edge: must be exactly 2 common vertices.
    shared = set(verts_a) & set(verts_b)
    if len(shared) != 2:
        raise ValueError(
            f"triangles must share exactly 2 vertices; got {len(shared)}. "
            f"tri_a={verts_a}, tri_b={verts_b}"
        )

    # Opposite corners.
    apex_a = (set(verts_a) - shared).pop()
    apex_b = (set(verts_b) - shared).pop()

    # Shared edge in sorted order.
    s0, s1 = sorted(shared)

    # Build quad: [apex_a, s0, apex_b, s1].
    quad = np.array([apex_a, s0, apex_b, s1], dtype=np.int64)

    # Apply CCW winding correction.
    points = np.asarray(points)
    if on_date_line is None:
        on_date_line = _tri_pair_on_date_line(points, tri_a, tri_b)
    signed_area = _polygon_signed_area(_date_line.corner_xy(points, quad, lambda rows: on_date_line))
    if signed_area < 0:
        quad = np.array([apex_a, s1, apex_b, s0], dtype=np.int64)

    return quad


def quads_from_tri_pairs(
    points: np.ndarray, conn: np.ndarray, pairs: np.ndarray
) -> np.ndarray:
    """Batch form of quad_from_tri_pair.

    Parameters
    ----------
    points : np.ndarray
        (n, 2+) vertex coordinates.
    conn : np.ndarray
        Element connectivity array, shape (m, 3) or (m, 4).
        First 3 columns used as triangle vertices.
    pairs : np.ndarray or list
        (n_pairs, 2) array of element-index pairs.

    Returns
    -------
    np.ndarray
        Shape (n_pairs, 4) with one quad per row.

    Raises
    ------
    ValueError
        For any pair that violates quad_from_tri_pair preconditions.
    """
    pairs = np.asarray(pairs)
    if pairs.ndim != 2 or pairs.shape[1] != 2:
        raise ValueError(f"pairs must have shape (n, 2); got {pairs.shape}")

    points, conn = np.asarray(points), np.asarray(conn)
    on_date_line = _date_line.mesh_crosses(points, conn)
    quads = []
    for elem_a, elem_b in pairs:
        quad = _quad_from_tri_pair(points, conn[elem_a, :], conn[elem_b, :], on_date_line)
        quads.append(quad)

    if len(quads) == 0:
        return np.array([], dtype=np.int64).reshape(0, 4)
    return np.array(quads, dtype=np.int64)
