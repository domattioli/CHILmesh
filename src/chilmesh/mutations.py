"""Topology mutation operations for adaptive mesh refinement.

Provides single and bulk mesh modification operations (split, swap, merge, insert, remove)
without modifying the original CHILmesh instance. Preserves all adjacency invariants
and mixed-element padding conventions.

Ref: specs/phase-5-mutation/spec.md
"""

from __future__ import annotations

import numpy as np
from typing import Optional as Opt, Tuple
from .CHILmesh import CHILmesh, _DEGENERATE_TOL
from .mesh_topology import quad_from_tri_pair

# Relative length below which a swap's new diagonal counts as zero length: the
# diagonal over the longest pairwise distance of the four vertices. (#365)
_SWAP_DIAGONAL_TOL = 1e-10


class MutableMesh:
    """Wrapper enabling topology mutations on a CHILmesh instance.

    Operations are performed in-place on the wrapped mesh. All operations
    maintain adjacency invariants and element orientation (CCW).

    Edits work in the plane: each one raises ``ValueError`` on a mesh with
    elements that cross the date line or lie at a pole.

    Mixed-element padding: Operations respect quad padding (elem_type==4 means
    quad; elem_type==3 or <4 means triangle or padded quad element).
    """

    def __init__(self, mesh: CHILmesh):
        self.mesh = mesh
        self._validate_invariants()

    def _validate_invariants(self):
        """Verify mesh is in valid state for mutations."""
        n_elems = self.mesh.n_elems
        n_verts = self.mesh.n_verts

        assert self.mesh.connectivity_list.shape[0] == n_elems
        assert self.mesh.connectivity_list.shape[1] in [3, 4]
        assert self.mesh.points.shape[0] == n_verts
        assert self.mesh.points.shape[1] >= 2

    def _refuse_date_line(self) -> None:
        """Every edit measures raw x and y, so refuse a mesh that crosses the date line or a pole."""
        self.mesh._refuse_date_line("editing")

    def split_triangle(
        self, elem_id: int, point: Opt[np.ndarray] = None
    ) -> np.ndarray:
        """Split a triangle into 4 smaller triangles.

        Subdivides a single triangle into 4 congruent triangles by:
        1. Inserting a new vertex at the barycenter (or given point)
        2. Connecting it to all 3 original vertices
        3. Updating adjacency structures

        Parameters
        ----------
        elem_id : int
            Index of triangle to split
        point : ndarray, optional
            2D point (x, y) inside triangle. If None, uses barycenter.

        Returns
        -------
        ndarray
            Array of 4 new element IDs (original + 3 new)

        Raises
        ------
        IndexError
            If elem_id is out of range
        ValueError
            If element is not a triangle (has 4 vertices)
        RuntimeError
            If point is outside element bounds
        """
        self._refuse_date_line()
        if elem_id < 0 or elem_id >= self.mesh.n_elems:
            raise IndexError(f"Element {elem_id} out of range [0, {self.mesh.n_elems})")

        elem = self.mesh.connectivity_list[elem_id]
        n_cols = self.mesh.connectivity_list.shape[1]

        # Check element is triangle (3 vertices or padded quad with repeated vertex)
        if n_cols == 4 and elem[3] != elem[0]:
            raise ValueError(f"Element {elem_id} is not a triangle")

        tri_verts = elem[:3]

        # Compute insertion point
        if point is None:
            p0, p1, p2 = self.mesh.points[tri_verts, :2]
            point = (p0 + p1 + p2) / 3.0
        else:
            point = point.astype(float)

        # Validate point is inside triangle (barycentric coords)
        self._validate_point_in_triangle(point, tri_verts)

        # Insert new vertex
        new_vert_id = self._insert_vertex_internal(point, self._interpolated_depth(tri_verts, point))

        # Create 4 new triangles
        new_elem_ids = self._create_triangle_subdivisions(
            elem_id, tri_verts, new_vert_id
        )

        # Rebuild adjacencies and spatial indices (necessary after adding vertices/elements)
        self.mesh._build_adjacencies()
        self.mesh._build_spatial_indices()
        self._validate_invariants()
        return new_elem_ids

    def split_edge(self, u: int, v: int, at: float = 0.5) -> np.ndarray:
        """Split interior edge ``(u, v)`` into 4 triangles via a midpoint vertex.

        The two triangles incident to interior edge ``(u, v)`` are each bisected
        by a new vertex at ``u + at*(v - u)`` (midpoint when ``at == 0.5``),
        turning 2 triangles into 4. The new vertex has valence 4 (even), adding
        even-valence topology without the odd-valence injection that a
        point-in-triangle ``insert_vertex`` would cause (ref #237).

        Parameters
        ----------
        u, v : int
            Endpoint vertex IDs of an existing interior edge shared by exactly
            two triangles.
        at : float, optional
            Parametric position of the new vertex along ``u -> v``, open (0, 1).
            Defaults to 0.5 (midpoint).

        Returns
        -------
        ndarray
            The four element IDs after the split (two reused originals + two
            newly appended).

        Raises
        ------
        ValueError
            If ``at`` is not in (0, 1), ``(u, v)`` is not an edge, the edge is
            on the boundary, or either incident element is not a triangle.
        """
        self._refuse_date_line()
        if not (0.0 < at < 1.0):
            raise ValueError(f"at={at} must be in the open interval (0, 1)")

        u, v = int(u), int(v)
        edge_id = self._find_edge_by_verts(u, v)
        if edge_id is None:
            raise ValueError(f"No edge connects vertices {u} and {v}")

        elems = self.mesh.edge2elem()[edge_id]
        if elems[0] == -1 or elems[1] == -1:
            raise ValueError(f"Edge ({u}, {v}) is on the boundary; cannot split")

        elem_a_id, elem_b_id = int(elems[0]), int(elems[1])
        if not (self._is_triangle(elem_a_id) and self._is_triangle(elem_b_id)):
            raise ValueError("Both incident elements must be triangles")

        tri_a = self.mesh.connectivity_list[elem_a_id, :3]
        tri_b = self.mesh.connectivity_list[elem_b_id, :3]
        w = int([x for x in tri_a if x not in (u, v)][0])
        x = int([x for x in tri_b if x not in (u, v)][0])

        pu = self.mesh.points[u, :2]
        pv = self.mesh.points[v, :2]
        midpoint = pu + at * (pv - pu)
        m = self._insert_vertex_internal(midpoint, self._edge_depth(u, v, at))

        # Rewrite the two originals; append the two new triangles. Winding is
        # fixed per-triangle via signed area (mirrors _swap_edge_internal).
        self._set_triangle(elem_a_id, u, m, w)
        self._set_triangle(elem_b_id, u, m, x)
        id_c = self._append_triangle(m, v, w)
        id_d = self._append_triangle(m, v, x)

        self.mesh.n_elems = self.mesh.connectivity_list.shape[0]
        self.mesh._build_adjacencies()
        self.mesh._build_spatial_indices()
        self._validate_invariants()
        return np.array([elem_a_id, elem_b_id, id_c, id_d])

    def split_boundary_edge(self, u: int, v: int, at: float = 0.5) -> np.ndarray:
        """Split boundary edge ``(u, v)`` into 2 triangles via an edge vertex.

        The single triangle incident to boundary edge ``(u, v)`` is bisected by
        a new vertex at ``u + at*(v - u)`` (midpoint when ``at == 0.5``), turning
        1 triangle into 2. Companion to :meth:`split_edge` for the boundary case
        (ref #237, secondary acceptance item). The new vertex has valence 3 (two
        boundary edges to ``u``/``v`` plus one interior edge to the apex).

        Parameters
        ----------
        u, v : int
            Endpoint vertex IDs of an existing boundary edge (exactly one
            incident triangle).
        at : float, optional
            Parametric position of the new vertex along ``u -> v``, open (0, 1).
            Defaults to 0.5 (midpoint).

        Returns
        -------
        ndarray
            The two element IDs after the split (one reused original + one
            newly appended).

        Raises
        ------
        ValueError
            If ``at`` is not in (0, 1), ``(u, v)`` is not an edge, the edge is
            interior (two incident triangles), or the incident element is not a
            triangle.
        """
        self._refuse_date_line()
        if not (0.0 < at < 1.0):
            raise ValueError(f"at={at} must be in the open interval (0, 1)")

        u, v = int(u), int(v)
        edge_id = self._find_edge_by_verts(u, v)
        if edge_id is None:
            raise ValueError(f"No edge connects vertices {u} and {v}")

        elems = self.mesh.edge2elem()[edge_id]
        if elems[0] != -1 and elems[1] != -1:
            raise ValueError(f"Edge ({u}, {v}) is interior; use split_edge")

        elem_id = int(elems[0]) if elems[0] != -1 else int(elems[1])
        if not self._is_triangle(elem_id):
            raise ValueError("Incident element must be a triangle")

        tri = self.mesh.connectivity_list[elem_id, :3]
        w = int([x for x in tri if x not in (u, v)][0])

        pu = self.mesh.points[u, :2]
        pv = self.mesh.points[v, :2]
        midpoint = pu + at * (pv - pu)
        m = self._insert_vertex_internal(midpoint, self._edge_depth(u, v, at))

        self._set_triangle(elem_id, u, m, w)
        id_b = self._append_triangle(m, v, w)

        self.mesh.n_elems = self.mesh.connectivity_list.shape[0]
        self.mesh._build_adjacencies()
        self.mesh._build_spatial_indices()
        self._validate_invariants()
        return np.array([elem_id, id_b])

    def _find_edge_by_verts(self, u: int, v: int) -> Opt[int]:
        """Return the edge ID joining vertices ``u`` and ``v``, or None."""
        e2v = self.mesh.edge2vert()
        target = {int(u), int(v)}
        for eid in range(e2v.shape[0]):
            if {int(e2v[eid, 0]), int(e2v[eid, 1])} == target:
                return eid
        return None

    def _tri_ccw(self, a: int, b: int, c: int) -> list:
        """Return [a, b, c] reordered to counter-clockwise winding."""
        pts = self.mesh.points
        if self._signed_area(pts[a, :2], pts[b, :2], pts[c, :2]) < 0:
            return [a, c, b]
        return [a, b, c]

    def _set_triangle(self, elem_id: int, a: int, b: int, c: int) -> None:
        """Overwrite ``elem_id`` with CCW triangle (a, b, c), padding if 4-col."""
        tri = self._tri_ccw(a, b, c)
        self.mesh.connectivity_list[elem_id, :3] = tri
        if self.mesh.connectivity_list.shape[1] == 4:
            self.mesh.connectivity_list[elem_id, 3] = tri[0]

    def _append_triangle(self, a: int, b: int, c: int) -> int:
        """Append a new CCW triangle (a, b, c); return its element ID."""
        tri = self._tri_ccw(a, b, c)
        if self.mesh.connectivity_list.shape[1] == 4:
            row = [tri[0], tri[1], tri[2], tri[0]]
        else:
            row = tri
        self.mesh.connectivity_list = np.vstack(
            [self.mesh.connectivity_list, np.array([row])]
        )
        return self.mesh.connectivity_list.shape[0] - 1

    def swap_edge(self, edge_id: int) -> Tuple[int, int]:
        """Flip an edge shared by two triangles (Lawson swap).

        Replaces edge (v0, v1) shared by triangles (v0, v1, v2) and (v0, v1, v3)
        with edge (v2, v3), creating new triangles (v0, v2, v3) and (v1, v2, v3).

        Improves quality and restores anti-clockwise orientation violations.

        Parameters
        ----------
        edge_id : int
            Edge to swap (must be interior, shared by exactly 2 triangles)

        Returns
        -------
        tuple[int, int]
            IDs of the two new triangles post-swap

        Raises
        ------
        IndexError
            If edge_id is out of range
        ValueError
            If edge is on boundary (not shared by exactly 2 elements), or if
            one of the two elements is not a triangle
        RuntimeError
            If the two triangles form a concave quad, or the swap would
            violate another invariant
        """
        self._refuse_date_line()
        if edge_id < 0 or edge_id >= self.mesh.n_edges:
            raise IndexError(f"Edge {edge_id} out of range [0, {self.mesh.n_edges})")

        edge2elem_all = self.mesh.edge2elem()  # Call method
        elems = edge2elem_all[edge_id]

        # Check edge is interior
        if elems[0] == -1 or elems[1] == -1:
            raise ValueError(f"Edge {edge_id} is on boundary; cannot swap")

        elem_a_id, elem_b_id = elems
        for elem_id in (elem_a_id, elem_b_id):
            if not self._is_triangle(elem_id):
                raise ValueError(f"Element {elem_id} is not a triangle; cannot swap edge {edge_id}")

        # Extract shared edge and opposite vertices
        edge_verts = self.mesh.edge2vert(np.array([edge_id]))[0]
        v0, v1 = edge_verts[0], edge_verts[1]

        elem_a = self.mesh.connectivity_list[elem_a_id, :3]
        elem_b = self.mesh.connectivity_list[elem_b_id, :3]

        # Find opposite vertices
        v2 = [v for v in elem_a if v not in [v0, v1]][0]
        v3 = [v for v in elem_b if v not in [v0, v1]][0]

        # Check swap is geometrically valid (convexity)
        if not self._is_swap_valid(v0, v1, v2, v3):
            raise RuntimeError("Swap would create invalid geometry (concave quad)")

        # Perform swap: modify connectivity
        new_elem_ids = self._swap_edge_internal(elem_a_id, elem_b_id, v0, v1, v2, v3)

        # Incremental O(1) adjacency patch; KD-trees deferred (marked dirty).
        self._patch_swap_adjacency(edge_id, int(v0), int(v1), int(v2), int(v3),
                                   int(elem_a_id), int(elem_b_id))
        self.mesh._invalidate_spatial_indices()
        self._validate_invariants()
        return new_elem_ids

    def merge_elements(self, elem_a: int, elem_b: int) -> int:
        """Merge two adjacent triangles into a single quad.

        The shared edge becomes the quad's interior diagonal and is dropped.
        ``elem_a`` is rewritten as the resulting quad (CCW); ``elem_b`` is
        marked deleted in place so element IDs stay stable for the caller.

        Parameters
        ----------
        elem_a : int
            First triangle (becomes the merged quad).
        elem_b : int
            Second triangle; must share exactly one edge with ``elem_a``.

        Returns
        -------
        int
            Element ID of the merged quad (always ``elem_a``).

        Raises
        ------
        IndexError
            If either element ID is out of range.
        ValueError
            If merging an element with itself, if the elements are not
            adjacent, or if either element is not a triangle.
        """
        self._refuse_date_line()
        if elem_a == elem_b:
            raise ValueError("Cannot merge element with itself")

        n_elems = self.mesh.n_elems
        for eid in (elem_a, elem_b):
            if eid < 0 or eid >= n_elems:
                raise IndexError(f"Element {eid} out of range [0, {n_elems})")

        if not (self._is_triangle(elem_a) and self._is_triangle(elem_b)):
            raise ValueError("Both elements must be triangles")

        # Find shared edge
        shared_edge = self._find_shared_edge(elem_a, elem_b)
        if shared_edge is None:
            raise ValueError(f"Elements {elem_a} and {elem_b} are not adjacent")

        # Merge operation
        merged_id = self._merge_elements_internal(elem_a, elem_b, shared_edge)

        # Rebuild adjacencies and spatial indices (necessary after topology change)
        self.mesh._build_adjacencies()
        self.mesh._build_spatial_indices()
        self._validate_invariants()
        return merged_id

    def remove_vertex(self, vert_id: int) -> None:
        """Remove an interior vertex and re-triangulate the resulting cavity.

        Coarsening / degenerate-vertex removal. The incident elements (which
        must be triangles) are deleted and the surrounding ring is fan
        re-triangulated without the removed vertex.

        Tombstone convention: deleted elements are marked ``-1`` (consistent
        with ``merge_elements``); the removed vertex is left orphaned in
        ``points`` (``n_verts`` unchanged, no renumbering) so existing vertex
        IDs stay stable for callers and incremental adjacency (see #162).

        Parameters
        ----------
        vert_id : int
            Index of the interior vertex to remove.

        Raises
        ------
        IndexError
            If ``vert_id`` is out of range.
        ValueError
            If ``vert_id`` is a boundary vertex (would change the domain
            boundary), is already orphaned, or has a non-triangular incident
            element (not supported in v1).
        RuntimeError
            If the cavity cannot be fan re-triangulated without producing a
            non-positive-area element.
        """
        self._refuse_date_line()
        if vert_id < 0 or vert_id >= self.mesh.n_verts:
            raise IndexError(f"Vertex {vert_id} out of range [0, {self.mesh.n_verts})")

        if vert_id in {int(v) for v in self.mesh.boundary_node_indices()}:
            raise ValueError(f"Vertex {vert_id} is on the boundary; cannot remove in v1")

        incident = sorted(int(e) for e in self.mesh.get_vertex_elements(vert_id))
        if not incident:
            raise ValueError(f"Vertex {vert_id} is orphaned (no incident elements)")

        for eid in incident:
            if not self._is_triangle(eid):
                raise ValueError(
                    f"Vertex {vert_id} has a non-triangular incident element {eid}; "
                    "only triangular cavities are supported in v1"
                )

        # Each incident triangle, walked from vert_id in its stored CCW order,
        # contributes the directed edge opposite vert_id. Those directed edges
        # form a single CCW cycle (the cavity ring).
        ring_edges = []
        for eid in incident:
            tri = [int(v) for v in self.mesh.connectivity_list[eid, :3]]
            i = tri.index(vert_id)
            ring_edges.append((tri[(i + 1) % 3], tri[(i + 2) % 3]))

        ring = self._chain_ring(ring_edges)
        if ring is None or len(ring) < 3:
            raise RuntimeError(
                f"Cavity around vertex {vert_id} is not a simple ring; cannot re-triangulate"
            )

        # Fan-triangulate the ring. The cavity is star-shaped from the removed
        # vertex but not necessarily from an arbitrary ring vertex, so try each
        # ring vertex as the fan apex and keep the first that yields only
        # positive-area triangles.
        new_tris = self._fan_triangulate(ring)
        if new_tris is None:
            raise RuntimeError(
                f"Cavity around vertex {vert_id} is not fan-triangulable "
                "without inversion (non-convex); not supported in v1"
            )

        n_cols = self.mesh.connectivity_list.shape[1]
        for eid in incident:
            self.mesh.connectivity_list[eid] = [-1] * n_cols

        rows = [
            [a, b, c, a] if n_cols == 4 else [a, b, c]
            for (a, b, c) in new_tris
        ]
        if rows:
            self.mesh.connectivity_list = np.vstack(
                [self.mesh.connectivity_list, np.array(rows, dtype=self.mesh.connectivity_list.dtype)]
            )
        self.mesh.n_elems = self.mesh.connectivity_list.shape[0]

        self.mesh._build_adjacencies()
        self.mesh._build_spatial_indices()
        self._validate_invariants()

    def collapse_edge(self, edge_id: int) -> int:
        """Collapse an interior edge by merging its endpoints into one vertex.

        The two triangles incident to the edge degenerate to zero area and are
        deleted; every element referencing the removed endpoint is rewritten to
        reference the survivor. Standard coarsening / short-edge elimination.

        Survivor: ``v0`` (the first endpoint of the edge), or the endpoint on
        the boundary if only one is, so the domain keeps its shape. Tombstone ``-1`` for
        the two collapsed elements; the removed endpoint is left orphaned in
        ``points`` (``n_verts`` unchanged), consistent with ``remove_vertex``.

        Parameters
        ----------
        edge_id : int
            Interior edge to collapse.

        Returns
        -------
        int
            Surviving vertex ID.

        Raises
        ------
        IndexError
            If ``edge_id`` is out of range.
        ValueError
            If the edge is on the boundary (not supported in v1), if both
            endpoints are boundary vertices, or if one of its two elements is
            not a triangle.
        RuntimeError
            If the collapse would invert any incident element (signed-area sign
            flip); no mutation is applied in that case.
        """
        self._refuse_date_line()
        if edge_id < 0 or edge_id >= self.mesh.n_edges:
            raise IndexError(f"Edge {edge_id} out of range [0, {self.mesh.n_edges})")

        elems = [int(e) for e in self.mesh.edge2elem(np.array([edge_id]))[0]]
        if -1 in elems:
            raise ValueError(f"Edge {edge_id} is on the boundary; cannot collapse in v1")

        edge_verts = self.mesh.edge2vert(np.array([edge_id]))[0]
        survivor, removed = int(edge_verts[0]), int(edge_verts[1])
        for elem_id in elems:
            if not self._is_triangle(elem_id):
                raise ValueError(f"Element {elem_id} is not a triangle; cannot collapse edge {edge_id}")
        rim = self.mesh.edge2vert(self.mesh.boundary_edges())
        on_rim = [bool((rim == v).any()) for v in (survivor, removed)]
        if all(on_rim):
            raise ValueError(
                f"Both endpoints of edge {edge_id} are boundary vertices; "
                "a collapse would change the domain")
        if on_rim[1]:
            survivor, removed = removed, survivor
        collapsing = {int(e) for e in elems}

        conn = self.mesh.connectivity_list
        n_cols = conn.shape[1]

        affected = self._elems_referencing_vertex(removed, exclude=collapsing)
        self._check_collapse_no_inversion(edge_id, affected, survivor, removed)

        # Commit: rewrite survivors, tombstone the two collapsed elements.
        for eid in affected:
            for j in range(n_cols):
                if int(conn[eid, j]) == removed:
                    conn[eid, j] = survivor
        for eid in collapsing:
            conn[eid] = [-1] * n_cols

        self.mesh._build_adjacencies()
        self.mesh._build_spatial_indices()
        self._validate_invariants()
        return survivor

    def _elems_referencing_vertex(self, vert_id: int, exclude: set) -> list:
        """Return live element IDs (not in ``exclude``) that use ``vert_id``.

        Tombstoned rows (first entry ``< 0``) are skipped.
        """
        conn = self.mesh.connectivity_list
        affected = []
        for eid in range(self.mesh.n_elems):
            if eid in exclude:
                continue
            row = conn[eid]
            if int(row[0]) < 0:  # tombstoned
                continue
            if vert_id in (int(v) for v in row):
                affected.append(eid)
        return affected

    def _check_collapse_no_inversion(
        self, edge_id: int, affected: list, survivor: int, removed: int
    ) -> None:
        """Raise ``RuntimeError`` if substituting ``survivor`` for ``removed``
        would flip the signed area of any element in ``affected``.

        Runs before any mutation so a rejected collapse leaves the mesh intact.
        """
        conn = self.mesh.connectivity_list
        for eid in affected:
            before = self._element_signed_area(conn[eid])
            after_row = np.array(
                [survivor if int(v) == removed else int(v) for v in conn[eid]]
            )
            after = self._element_signed_area(after_row)
            # The cutoff scales with the element's size (longest pairwise
            # distance squared), not with a fixed area, so small coordinates
            # are not refused. (#365)
            floor = _DEGENERATE_TOL * self._max_sq_dist(
                self.mesh.points[self._distinct_verts(conn[eid]), :2]) / 2.0
            if (before > 0 and not after > floor) or (before < 0 and not after < -floor):
                raise RuntimeError(
                    f"collapse_edge({edge_id}) would invert element {eid}; aborted"
                )

    def move_boundary_node(self, vert_id: int, new_xy: np.ndarray) -> None:
        """Move a boundary vertex to new coordinates with inversion guard.

        Pure coordinate update — topology (connectivity) is unchanged. The move
        is validated against all incident elements before applying; if any
        element would become non-positive-area the move is aborted.

        Parameters
        ----------
        vert_id : int
            Boundary vertex to move.
        new_xy : array-like, shape (2,)
            New (x, y) position.

        Raises
        ------
        IndexError
            If ``vert_id`` is out of range.
        ValueError
            If ``vert_id`` is not a boundary vertex.
        RuntimeError
            If the move would invert any incident element; no mutation applied.
        """
        self._refuse_date_line()
        if vert_id < 0 or vert_id >= self.mesh.n_verts:
            raise IndexError(f"Vertex {vert_id} out of range [0, {self.mesh.n_verts})")

        boundary = {int(v) for v in self.mesh.boundary_node_indices()}
        if vert_id not in boundary:
            raise ValueError(f"Vertex {vert_id} is not on the boundary")

        new_xy = np.asarray(new_xy, dtype=float).ravel()[:2]
        incident = [int(e) for e in self.mesh.get_vertex_elements(vert_id)]

        for eid in incident:
            row = self.mesh.connectivity_list[eid]
            if int(row[0]) < 0:
                continue
            seen = self._distinct_verts(row)
            pts = [new_xy if vi == vert_id else self.mesh.points[vi, :2] for vi in seen]
            if len(pts) < 3:
                continue
            area = self._polygon_signed_area(np.array(pts))
            # Relative to the element's size before the move. (#365)
            floor = _DEGENERATE_TOL * self._max_sq_dist(self.mesh.points[seen, :2]) / 2.0
            if not area > floor:
                raise RuntimeError(
                    f"move_boundary_node({vert_id}) would invert element {eid}; aborted"
                )

        self.mesh.points[vert_id, :2] = new_xy
        self.mesh._build_spatial_indices()
        self._validate_invariants()

    def split_triangles(self, elem_ids: np.ndarray) -> np.ndarray:
        """Split multiple triangles atomically; rebuild adjacencies once.

        Equivalent to N sequential ``split_triangle`` calls but with a single
        adjacency + spatial-index rebuild at the end. Atomic: any per-element
        precondition failure rolls back to the pre-call state.

        Parameters
        ----------
        elem_ids : array-like of int
            Element IDs to split (must all be triangles).

        Returns
        -------
        ndarray
            Concatenated array of new element IDs from all splits.

        Raises
        ------
        IndexError
            If any element ID is out of range.
        ValueError
            If any element is not a triangle.
        RuntimeError
            If a provided split point is outside its element; full rollback.
        """
        self._refuse_date_line()
        elem_ids = np.asarray(elem_ids, dtype=int).ravel()
        snap = self._snapshot()
        new_ids_all: list = []
        n_verts, n_elems = self.mesh.n_verts, self.mesh.n_elems
        k = len(elem_ids)
        # Room for all new rows at once; appending one by one copies the tables per element.
        points = np.vstack([self.mesh.points, np.zeros((k, self.mesh.points.shape[1]))])
        conn = np.vstack([self.mesh.connectivity_list,
                          np.zeros((2 * k, self.mesh.connectivity_list.shape[1]), self.mesh.connectivity_list.dtype)])
        n_cols = conn.shape[1]
        self.mesh.points, self.mesh.connectivity_list = points, conn
        try:
            for eid in elem_ids:
                if eid < 0 or eid >= n_elems:
                    raise IndexError(f"Element {eid} out of range [0, {n_elems})")
                elem = conn[eid].copy()
                if n_cols == 4 and elem[3] != elem[0]:
                    raise ValueError(f"Element {eid} is not a triangle")
                tri_verts = elem[:3]
                p0, p1, p2 = self.mesh.points[tri_verts, :2]
                point = (p0 + p1 + p2) / 3.0
                self._validate_point_in_triangle(point, tri_verts)
                if points.shape[1] > 2:
                    points[n_verts, 2] = self._interpolated_depth(tri_verts, point)
                points[n_verts, :2] = point
                v0, v1, v2 = tri_verts
                for row, tri in ((eid, (v0, v1, n_verts)), (n_elems, (v1, v2, n_verts)), (n_elems + 1, (v2, v0, n_verts))):
                    conn[row, :3] = tri
                    if n_cols == 4:
                        conn[row, 3] = tri[0]
                new_ids_all.extend([int(eid), n_elems, n_elems + 1])
                n_verts, n_elems = n_verts + 1, n_elems + 2
            self.mesh.n_verts, self.mesh.n_elems = n_verts, n_elems
        except Exception:
            self._restore(snap)
            raise
        self.mesh._build_adjacencies()
        self.mesh._build_spatial_indices()
        self._validate_invariants()
        return np.array(new_ids_all, dtype=int)

    def smooth_topology(self, metric_threshold: float = 0.0, max_passes: int = 100) -> int:
        """Improve mesh quality by swapping interior edges that raise min angle.

        Scans all interior edges each pass; swaps any edge whose flip raises
        the minimum angle of the two adjacent triangles above
        ``metric_threshold``. Repeats until no improvement or ``max_passes``
        reached (monotone, always terminates).

        Parameters
        ----------
        metric_threshold : float
            Minimum angle improvement (radians) required to trigger a swap.
            Default 0.0 accepts any improvement.
        max_passes : int
            Maximum number of full-edge-scan passes.

        Returns
        -------
        int
            Total number of edges swapped.
        """
        self._refuse_date_line()
        n_swapped = 0
        for _ in range(max_passes):
            swapped_this_pass = 0
            edge2elem = self.mesh.edge2elem()
            for edge_id in range(self.mesh.n_edges):
                ea, eb = int(edge2elem[edge_id][0]), int(edge2elem[edge_id][1])
                if ea == -1 or eb == -1:
                    continue
                if not (self._is_triangle(ea) and self._is_triangle(eb)):
                    continue
                if not self._swap_improves_quality(edge_id, ea, eb, metric_threshold):
                    continue
                try:
                    self.swap_edge(edge_id)
                    n_swapped += 1
                    swapped_this_pass += 1
                    edge2elem = self.mesh.edge2elem()  # the swap patched it; edge ids are kept
                except (ValueError, RuntimeError):
                    pass
            if swapped_this_pass == 0:
                break
        if n_swapped > 0:
            self.mesh._build_spatial_indices()
        return n_swapped

    def repeel_local(
        self, elem_ids: np.ndarray, radius: int = 2
    ) -> None:
        """Re-peel only the neighborhood affected by mutated elements.

        Finds the earliest layer touched by ``elem_ids``, backs up ``radius``
        layers, replays consumption of all earlier layers into fresh working
        arrays, then re-peels from that start point — updating only
        ``layers[start_layer:]`` and ``n_layers``.

        Falls back to a full ``_peel()`` when the affected elements are
        in the first ``radius`` layers or when no layer data exists yet.

        Parameters
        ----------
        elem_ids : array-like of int
            Element IDs changed by the most recent mutation.
        radius : int
            How many layers *before* the first affected layer to start the
            partial re-peel (provides a safety margin). Default 2.
        """
        elem_ids = np.asarray(elem_ids, dtype=int).ravel()
        layers = self.mesh.layers

        if not layers.get('OE'):
            self.mesh._peel()
            return

        affected_layer = self._first_layer_containing(set(int(e) for e in elem_ids))
        if affected_layer is None:
            # Changed elements not in any existing layer — full rebuild.
            self.mesh._peel()
            return

        start_layer = max(0, affected_layer - radius)
        if start_layer == 0:
            self.mesh._peel()
            return

        edge2vert_work, edge2elem_work = self._replay_consumed_layers(start_layer)

        # Build new layers dict: keep 0..(start_layer-1), re-peel the rest.
        new_layers: dict = {
            key: list(layers[key][:start_layer])
            for key in ('OE', 'IE', 'OV', 'IV', 'bEdgeIDs')
        }

        while np.any(edge2elem_work >= 0):
            if not self._peel_one_layer(edge2vert_work, edge2elem_work, new_layers):
                break

        self.mesh.layers = new_layers
        self.mesh.n_layers = len(new_layers['OE'])

    def _first_layer_containing(self, elem_set: set):
        """Return the index of the first layer holding any element in ``elem_set``.

        Returns ``None`` when no existing layer contains one of them.
        """
        layers = self.mesh.layers
        for iL in range(self.mesh.n_layers):
            oe_set = set(int(e) for e in layers['OE'][iL])
            ie_set = set(int(e) for e in layers['IE'][iL])
            if elem_set & (oe_set | ie_set):
                return iL
        return None

    def _replay_consumed_layers(self, start_layer: int) -> tuple:
        """Rebuild the peel working arrays as they were before ``start_layer``.

        Replays consumption of layers ``0..start_layer-1``. Element/vertex IDs
        are stable across ``_build_adjacencies``, so this replay is valid even
        when edge IDs have been reassigned.

        Returns
        -------
        tuple
            ``(edge2vert_work, edge2elem_work)`` copies with consumed entries
            set to ``-1``.
        """
        layers = self.mesh.layers
        edge2vert_work = self.mesh.adjacencies['Edge2Vert'].copy()
        edge2elem_work = self.mesh.adjacencies['Edge2Elem'].copy()

        for iL in range(start_layer):
            oe = layers['OE'][iL]
            ov = layers['OV'][iL]
            ie = layers['IE'][iL]
            if len(oe) > 0:
                edge2elem_work[np.isin(edge2elem_work, oe)] = -1
            if len(ov) > 0:
                edge2vert_work[np.isin(edge2vert_work, ov)] = -1
            if len(ie) > 0:
                edge2elem_work[np.isin(edge2elem_work, ie)] = -1
        return edge2vert_work, edge2elem_work

    def _peel_one_layer(
        self, edge2vert_work: np.ndarray, edge2elem_work: np.ndarray, new_layers: dict
    ) -> bool:
        """Peel one layer from the working arrays and append it to ``new_layers``.

        Mutates ``edge2vert_work`` / ``edge2elem_work`` in place.

        Returns
        -------
        bool
            ``False`` if no boundary edge remains (nothing appended), else ``True``.
        """
        active_count = np.sum(edge2elem_work >= 0, axis=1)
        iLbEdgeIDs = np.where(active_count == 1)[0]
        if len(iLbEdgeIDs) == 0:
            return False

        ov_raw = edge2vert_work[iLbEdgeIDs].ravel()
        ov = np.unique(ov_raw[ov_raw >= 0]).astype(int)
        new_layers['OV'].append(ov)
        new_layers['bEdgeIDs'].append(iLbEdgeIDs)

        oe_raw = edge2elem_work[iLbEdgeIDs].ravel()
        oe = np.unique(oe_raw[oe_raw >= 0]).astype(int)
        new_layers['OE'].append(oe)
        if len(oe) > 0:
            edge2elem_work[np.isin(edge2elem_work, oe)] = -1

        ov_edge_mask = np.any(np.isin(edge2vert_work, ov), axis=1)
        ov_edge_indices = np.where(ov_edge_mask)[0]
        if len(ov_edge_indices) > 0:
            ie_raw = edge2elem_work[ov_edge_indices].ravel()
            ie = np.unique(ie_raw[ie_raw >= 0]).astype(int)
        else:
            ie = np.empty(0, dtype=int)
        new_layers['IE'].append(ie)

        if len(ov) > 0:
            edge2vert_work[np.isin(edge2vert_work, ov)] = -1
        if len(ie) > 0:
            edge2elem_work[np.isin(edge2elem_work, ie)] = -1

        if len(oe) > 0 or len(ie) > 0:
            layer_elems = np.concatenate((oe, ie))
            lv = self.mesh.connectivity_list[layer_elems].ravel()
            lv = lv[lv >= 0]
            iv = np.setdiff1d(np.unique(lv), ov).astype(int)
        else:
            iv = np.empty(0, dtype=int)
        new_layers['IV'].append(iv)
        return True

    def layers_diff(self, prev_layers: dict) -> dict:
        """Run a full re-peel and return which elements changed layer.

        Parameters
        ----------
        prev_layers : dict
            Snapshot captured before a mutation (via ``_snapshot_layers``).

        Returns
        -------
        dict
            ``{elem_id: {'old': (kind, layer_idx) | None,
                         'new': (kind, layer_idx) | None}}``
            for every element whose layer assignment changed.  ``kind`` is
            ``'OE'`` or ``'IE'``; ``None`` means the element was not in any
            layer (tombstoned or newly created).
        """
        prev_map: dict = {}
        for iL, (oe, ie) in enumerate(zip(prev_layers.get('OE', []),
                                          prev_layers.get('IE', []))):
            for e in oe:
                prev_map[int(e)] = ('OE', iL)
            for e in ie:
                prev_map[int(e)] = ('IE', iL)

        self.mesh._peel()

        new_map: dict = {}
        for iL, (oe, ie) in enumerate(zip(self.mesh.layers['OE'],
                                          self.mesh.layers['IE'])):
            for e in oe:
                new_map[int(e)] = ('OE', iL)
            for e in ie:
                new_map[int(e)] = ('IE', iL)

        changed: dict = {}
        for eid in set(prev_map) | set(new_map):
            old = prev_map.get(eid)
            new = new_map.get(eid)
            if old != new:
                changed[eid] = {'old': old, 'new': new}
        return changed

    def _snapshot_layers(self) -> dict:
        """Snapshot current layer arrays for ``layers_diff``."""
        return {
            key: [arr.copy() for arr in val]
            for key, val in self.mesh.layers.items()
        }

    def _snapshot(self) -> dict:
        """Capture mesh state for atomic rollback."""
        return {
            'points': self.mesh.points.copy(),
            'connectivity_list': self.mesh.connectivity_list.copy(),
            'n_verts': self.mesh.n_verts,
            'n_elems': self.mesh.n_elems,
        }

    def _restore(self, snap: dict) -> None:
        """Restore mesh state from snapshot and rebuild structures."""
        self.mesh.points = snap['points']
        self.mesh.connectivity_list = snap['connectivity_list']
        self.mesh.n_verts = snap['n_verts']
        self.mesh.n_elems = snap['n_elems']
        self.mesh._build_adjacencies()
        self.mesh._build_spatial_indices()

    def _swap_improves_quality(
        self, edge_id: int, elem_a: int, elem_b: int, threshold: float
    ) -> bool:
        """True if swapping this edge raises min angle of both adjacent triangles."""
        edge_verts = self.mesh.edge2vert(np.array([edge_id]))[0]
        v0, v1 = int(edge_verts[0]), int(edge_verts[1])
        row_a = self.mesh.connectivity_list[elem_a, :3]
        row_b = self.mesh.connectivity_list[elem_b, :3]
        try:
            v2 = next(int(v) for v in row_a if int(v) not in (v0, v1))
            v3 = next(int(v) for v in row_b if int(v) not in (v0, v1))
        except StopIteration:
            return False
        before = min(
            self._min_angle_from_verts(v0, v1, v2),
            self._min_angle_from_verts(v0, v1, v3),
        )
        after = min(
            self._min_angle_from_verts(v0, v2, v3),
            self._min_angle_from_verts(v1, v2, v3),
        )
        return after > before + threshold

    def _min_angle_from_verts(self, va: int, vb: int, vc: int) -> float:
        """Minimum interior angle (radians) of the triangle (va, vb, vc)."""
        pts = self.mesh.points[[va, vb, vc], :2]
        angles = []
        for i in range(3):
            a = pts[(i + 1) % 3] - pts[i]
            b = pts[(i + 2) % 3] - pts[i]
            na, nb = np.linalg.norm(a), np.linalg.norm(b)
            if na < 1e-14 or nb < 1e-14:
                return 0.0
            cos_a = np.clip(np.dot(a, b) / (na * nb), -1.0, 1.0)
            angles.append(float(np.arccos(cos_a)))
        return min(angles)

    def _patch_swap_adjacency(
        self,
        old_eid: int,
        v0: int, v1: int, v2: int, v3: int,
        ea: int, eb: int,
    ) -> None:
        """O(1) incremental adjacency patch after swapping edge old_eid (v0-v1)→(v2-v3).

        Reuses ``old_eid`` slot for the new edge (no array resizing). Updates:
        Edge2Vert, EdgeMap, Vert2Edge, Edge2Elem (for 3 affected edges),
        Vert2Elem (4 vertices), Elem2Edge (2 elements).  KD-trees are NOT
        rebuilt here — caller must call ``mesh._invalidate_spatial_indices()``.
        """
        adj = self.mesh.adjacencies
        edge_map = adj['EdgeMap']

        # Reuse old_eid slot for the new diagonal {v2, v3}.
        nv2, nv3 = min(v2, v3), max(v2, v3)
        adj['Edge2Vert'][old_eid] = [nv2, nv3]
        if not edge_map.remove_edge(v0, v1):
            raise KeyError((min(v0, v1), max(v0, v1)))
        edge_map._set((nv2, nv3), old_eid)

        # Vert2Edge: v0/v1 lose old_eid; v2/v3 gain it.
        adj['Vert2Edge'][v0].discard(old_eid)
        adj['Vert2Edge'][v1].discard(old_eid)
        adj['Vert2Edge'][v2].add(old_eid)
        adj['Vert2Edge'][v3].add(old_eid)

        # Edge2Elem for new diagonal: same two elements.
        adj['Edge2Elem'][old_eid] = [ea, eb]

        # Edge2Elem for {v1,v2}: ea→eb (ea no longer owns this edge).
        e12 = edge_map.find_edge(v1, v2)
        if e12 is not None:
            r = adj['Edge2Elem'][e12]
            if int(r[0]) == ea:
                adj['Edge2Elem'][e12, 0] = eb
            elif int(r[1]) == ea:
                adj['Edge2Elem'][e12, 1] = eb

        # Edge2Elem for {v0,v3}: eb→ea (eb no longer owns this edge).
        e03 = edge_map.find_edge(v0, v3)
        if e03 is not None:
            r = adj['Edge2Elem'][e03]
            if int(r[0]) == eb:
                adj['Edge2Elem'][e03, 0] = ea
            elif int(r[1]) == eb:
                adj['Edge2Elem'][e03, 1] = ea

        # Vert2Elem: v0 leaves eb; v1 leaves ea; v2 joins eb; v3 joins ea.
        adj['Vert2Elem'][v0].discard(eb)
        adj['Vert2Elem'][v1].discard(ea)
        adj['Vert2Elem'][v2].add(eb)
        adj['Vert2Elem'][v3].add(ea)

        # Elem2Edge: recompute from actual new connectivity rows.
        conn = self.mesh.connectivity_list
        n_cols = conn.shape[1]
        for elem_id in (ea, eb):
            row = conn[elem_id]
            adj['Elem2Edge'][elem_id] = -1  # padded slots stay -1 (#343)
            n_v = 3 if n_cols == 3 or int(row[2]) == int(row[3 if n_cols == 4 else 2]) else 4
            for i in range(n_v):
                va, vb = int(row[i]), int(row[(i + 1) % n_v])
                if va < 0 or vb < 0 or va == vb:
                    continue
                eid = edge_map.find_edge(va, vb)
                if eid is not None:
                    adj['Elem2Edge'][elem_id, i] = eid

    def _is_triangle(self, elem_id: int) -> bool:
        """True if the element is a triangle (3-col row, or 4-col with a repeated vertex)."""
        if self.mesh.connectivity_list.shape[1] == 3:
            return True
        row = self.mesh.connectivity_list[elem_id]
        return len({int(v) for v in row}) <= 3

    # ============================================================================
    # Internal helper methods
    # ============================================================================

    def _validate_point_in_triangle(self, point: np.ndarray, tri_verts: np.ndarray):
        """Check point is inside or on triangle boundary."""
        p0, p1, p2 = self.mesh.points[tri_verts, :2]

        # Barycentric coordinates
        v0 = p2 - p0
        v1 = p1 - p0
        v2 = point - p0

        dot00 = np.dot(v0, v0)
        dot01 = np.dot(v0, v1)
        dot02 = np.dot(v0, v2)
        dot11 = np.dot(v1, v1)
        dot12 = np.dot(v1, v2)

        denom = dot00 * dot11 - dot01 * dot01

        # Check for degenerate triangle (zero or near-zero area). The test is
        # relative to the longest edge, so it does not depend on coordinate units.
        cross = v1[0] * v0[1] - v1[1] * v0[0]
        scale = max(dot00, dot11, float(np.dot(v0 - v1, v0 - v1)))
        if not abs(cross) > _DEGENERATE_TOL * scale:
            raise RuntimeError(
                f"Point {point} cannot be validated against degenerate triangle (zero area)"
            )

        inv_denom = 1.0 / denom
        u = (dot11 * dot02 - dot01 * dot12) * inv_denom
        v = (dot00 * dot12 - dot01 * dot02) * inv_denom

        # Allow small tolerance for boundary points
        eps = 1e-9
        if u < -eps or v < -eps or u + v > 1.0 + eps:
            raise RuntimeError(
                f"Point {point} is outside triangle; barycentric u={u:.6f}, v={v:.6f}"
            )

    def _insert_vertex_internal(self, point: np.ndarray, depth: float) -> int:
        """Add a vertex with the given depth to the points array; return its ID."""
        points = self.mesh.points
        new_row = np.zeros((1, points.shape[1]))
        new_row[0, :2] = point[:2]
        if points.shape[1] > 2:
            new_row[0, 2] = depth
        self.mesh.points = np.vstack([points, new_row])
        self.mesh.n_verts = self.mesh.points.shape[0]
        return self.mesh.n_verts - 1

    def _edge_depth(self, u: int, v: int, at: float) -> float:
        """Depth at the fraction ``at`` of the way from ``u`` to ``v``."""
        if self.mesh.points.shape[1] < 3:
            return 0.0
        zu, zv = self.mesh.points[[u, v], 2]
        return float(zu + at * (zv - zu))

    def _create_triangle_subdivisions(
        self, elem_id: int, tri_verts: np.ndarray, center_vert: int
    ) -> np.ndarray:
        """Create 4 subdivisions of a triangle around center vertex.

        Original triangle (v0, v1, v2) becomes:
        - (v0, v1, center)
        - (v1, v2, center)
        - (v2, v0, center)
        - Original elem_id reused for first sub-triangle

        Returns array of 4 element IDs.
        """
        v0, v1, v2 = tri_verts
        n_cols = self.mesh.connectivity_list.shape[1]

        # Update original element to first sub-triangle
        self.mesh.connectivity_list[elem_id, :3] = [v0, v1, center_vert]
        if n_cols == 4:
            self.mesh.connectivity_list[elem_id, 3] = v0

        # Append 3 new sub-triangles
        sub_elems = [
            [v1, v2, center_vert],
            [v2, v0, center_vert],
        ]

        for sub in sub_elems:
            if n_cols == 3:
                new_row = np.array([sub])
            else:  # n_cols == 4
                new_row = np.array([[sub[0], sub[1], sub[2], sub[0]]])

            self.mesh.connectivity_list = np.vstack(
                [self.mesh.connectivity_list, new_row]
            )

        self.mesh.n_elems = self.mesh.connectivity_list.shape[0]
        new_ids = np.array([elem_id, self.mesh.n_elems - 2, self.mesh.n_elems - 1])
        return new_ids

    def _is_swap_valid(self, v0: int, v1: int, v2: int, v3: int) -> bool:
        """Check if swapping edge (v0,v1) to (v2,v3) creates valid geometry.

        The new diagonal must have non-zero length, v0 and v1 must lie strictly
        on opposite sides of it (the quad is convex), and neither new triangle
        may have zero area. Angles are not checked.
        """
        p0 = self.mesh.points[v0, :2]
        p1 = self.mesh.points[v1, :2]
        p2 = self.mesh.points[v2, :2]
        p3 = self.mesh.points[v3, :2]

        # Both tests are relative to the size of the configuration, so a mesh
        # with small coordinates is not refused. (#365)
        quad = np.array([p0, p1, p2, p3])

        # Check new diagonal has non-zero length
        diag_sq = float(np.dot(p3 - p2, p3 - p2))
        if not diag_sq > _SWAP_DIAGONAL_TOL ** 2 * self._max_sq_dist(quad):
            return False

        # Check neither new triangle has zero area
        areas = []
        for tri in (np.array([p0, p2, p3]), np.array([p1, p2, p3])):
            area = self._signed_area(tri[0], tri[1], tri[2])
            if not abs(area) > 0.5 * _DEGENERATE_TOL * self._max_sq_dist(tri):
                return False
            areas.append(area)
        # Same side: the quad is concave and the new triangles would overlap.
        return (areas[0] > 0) != (areas[1] > 0)

    def _swap_edge_internal(
        self, elem_a_id: int, elem_b_id: int, v0: int, v1: int, v2: int, v3: int
    ) -> Tuple[int, int]:
        """Perform edge swap in connectivity, enforcing CCW winding."""
        pts = self.mesh.points
        new_a = [v0, v2, v3]
        if self._signed_area(pts[v0, :2], pts[v2, :2], pts[v3, :2]) < 0:
            new_a = [v0, v3, v2]
        new_b = [v1, v2, v3]
        if self._signed_area(pts[v1, :2], pts[v2, :2], pts[v3, :2]) < 0:
            new_b = [v1, v3, v2]
        conn = self.mesh.connectivity_list
        for elem_id, tri in ((elem_a_id, new_a), (elem_b_id, new_b)):
            conn[elem_id, :3] = tri
            if conn.shape[1] == 4:
                # Re-pad as [a, b, c, a]: the old fourth entry may no longer
                # belong to the triangle, which would turn the row into a quad.
                conn[elem_id, 3] = tri[0]
        return (elem_a_id, elem_b_id)

    def _find_shared_edge(self, elem_a: int, elem_b: int) -> Opt[int]:
        """Find edge shared by two elements."""
        elem2edge_all = self.mesh.elem2edge()  # Call method
        edge_a = elem2edge_all[elem_a]
        edge_b = elem2edge_all[elem_b]

        shared = (set(edge_a) & set(edge_b)) - {-1}  # -1 = padded slot (#343)
        return list(shared)[0] if shared else None

    def _merge_elements_internal(
        self, elem_a: int, elem_b: int, shared_edge: int
    ) -> int:
        """Fuse two adjacent triangles into a quad written into ``elem_a``.

        The two shared-edge vertices become opposite corners' neighbours and
        the shared edge is dropped (it becomes the quad's interior diagonal).
        ``elem_b`` is marked deleted with the negative-vertex sentinel (``-1``),
        which the adjacency builder skips (only ``v >= 0`` entries are kept).
        Using ``-1`` rather
        than ``0`` avoids spuriously binding the deleted row to vertex 0.

        A triangle-only (3-column) table is widened to 4 columns first, padding
        existing triangles as ``[v0, v1, v2, v2]``; the caller's subsequent
        ``_build_adjacencies()`` normalises padding and flips ``mesh.type``.
        """
        quad = quad_from_tri_pair(self.mesh.points, self.mesh.connectivity_list[elem_a, :3], self.mesh.connectivity_list[elem_b, :3])

        if self.mesh.connectivity_list.shape[1] == 3:
            self.mesh.connectivity_list = np.column_stack([self.mesh.connectivity_list, self.mesh.connectivity_list[:, 0]])

        self.mesh.connectivity_list[elem_a, :] = quad
        self.mesh.connectivity_list[elem_b, :] = [-1, -1, -1, -1]

        return elem_a

    @staticmethod
    def _max_sq_dist(pts: np.ndarray) -> float:
        """Largest squared distance between two of the (n, 2) points; the size
        scale of the degeneracy guards (#365). NaN input gives NaN."""
        d = pts[:, None, :] - pts[None, :, :]
        return float((d * d).sum(axis=2).max())

    @staticmethod
    def _distinct_verts(row) -> list:
        """Distinct non-negative vertex ids of an element row, in order."""
        out: list = []
        for v in row:
            vi = int(v)
            if vi >= 0 and vi not in out:
                out.append(vi)
        return out

    @staticmethod
    def _polygon_signed_area(pts: np.ndarray) -> float:
        """Shoelace signed area of an (n, 2) polygon; positive when CCW."""
        x = pts[:, 0]
        y = pts[:, 1]
        return 0.5 * float(np.dot(x, np.roll(y, -1)) - np.dot(np.roll(x, -1), y))

    @staticmethod
    def _chain_ring(edges):
        """Chain directed edges into an ordered vertex cycle.

        ``edges`` is a list of ``(a, b)`` directed edges that should form a
        single simple cycle. Returns the ordered list of vertices around the
        cycle, or ``None`` if the edges branch or do not close into one cycle.
        """
        succ = {}
        for a, b in edges:
            if a in succ:  # branching: not a simple cycle
                return None
            succ[a] = b
        if len(succ) != len(edges):
            return None
        start = edges[0][0]
        ring = [start]
        cur = succ[start]
        while cur != start:
            if cur not in succ or len(ring) > len(edges):
                return None
            ring.append(cur)
            cur = succ[cur]
        return ring

    def _fan_triangulate(self, ring):
        """Fan-triangulate a vertex ring, trying each apex.

        Returns a list of ``(a, b, c)`` triangles whose signed areas are all
        positive, or ``None`` if no ring vertex works as a fan apex (cavity
        non-convex).
        """
        n = len(ring)
        for s in range(n):
            order = ring[s:] + ring[:s]
            apex = order[0]
            tris = []
            ok = True
            for i in range(1, n - 1):
                a, b, c = apex, order[i], order[i + 1]
                area = self._signed_area(
                    self.mesh.points[a, :2],
                    self.mesh.points[b, :2],
                    self.mesh.points[c, :2],
                )
                if not area > 0.5 * _DEGENERATE_TOL * self._max_sq_dist(
                        self.mesh.points[[a, b, c], :2]):
                    ok = False
                    break
                tris.append((a, b, c))
            if ok:
                return tris
        return None

    def _element_signed_area(self, row: np.ndarray) -> float:
        """Signed area of an element row over its distinct (non-negative) vertices."""
        verts = []
        for v in row:
            vi = int(v)
            if vi < 0 or vi in verts:
                continue
            verts.append(vi)
        if len(verts) < 3:
            return 0.0
        return self._polygon_signed_area(self.mesh.points[verts, :2])

    def insert_vertex(self, point: np.ndarray) -> int:
        """Insert a vertex and re-triangulate the elements around it.

        Bowyer-Watson: the element that holds ``point`` is removed, and so is
        each triangle reached from it across an edge whose circumcircle holds
        ``point``. An element is only removed when every vertex stays in use
        and every new triangle has positive area, so the domain, its area and
        all existing vertices are kept. A point on a boundary edge splits that
        edge. The depth is interpolated.

        Removed elements become rows of ``-1``; new triangles are appended.

        Parameters
        ----------
        point : ndarray
            2D coordinate (x, y) to insert

        Returns
        -------
        int
            New vertex ID

        Raises
        ------
        ValueError
            If point is outside the mesh or on an existing vertex
        RuntimeError
            If no valid triangulation is found, for example when the point is
            in a concave quad. The mesh is unchanged in that case.
        """
        self._refuse_date_line()
        point = np.asarray(point, dtype=float)[:2]
        elem_id = int(self.mesh.find_element(point))
        if elem_id == -1:
            raise ValueError(f"Point {point} is outside mesh")
        first = self._ccw_ring(elem_id)
        pts = self.mesh.points[first, :2]
        gap = float(np.min(((pts - point) ** 2).sum(axis=1)))
        if gap <= _DEGENERATE_TOL ** 2 * self._max_sq_dist(pts):
            raise ValueError(f"Point {point} is on an existing vertex")

        cavity, ring_edges = self._insertion_cavity(elem_id, first, point)
        depth = self._interpolated_depth(first, point)

        new_vert_id = self._insert_vertex_internal(point, depth)
        conn = self.mesh.connectivity_list
        n_cols = conn.shape[1]
        conn[cavity] = -1
        rows = [[a, b, new_vert_id, a][:n_cols] for a, b in ring_edges]
        self.mesh.connectivity_list = np.vstack([conn, np.array(rows, dtype=conn.dtype)])
        self.mesh.n_elems = self.mesh.connectivity_list.shape[0]

        self.mesh._build_adjacencies()
        self.mesh._build_spatial_indices()
        self._validate_invariants()
        return new_vert_id

    def _ccw_ring(self, elem_id: int) -> list:
        """Distinct vertices of an element in counter-clockwise order."""
        ring = self._distinct_verts(self.mesh.connectivity_list[elem_id])
        if self._polygon_signed_area(self.mesh.points[ring, :2]) < 0:
            ring.reverse()
        return ring

    def _sees_edge(self, point: np.ndarray, a: int, b: int) -> bool:
        """True when triangle (a, b, point) has positive, non-degenerate area."""
        tri = np.array([self.mesh.points[a, :2], self.mesh.points[b, :2], point])
        return self._signed_area(*tri) > 0.5 * _DEGENERATE_TOL * self._max_sq_dist(tri)

    def _in_circumcircle(self, point: np.ndarray, ring: list) -> bool:
        """True when ``point`` is strictly inside the circumcircle of a CCW triangle."""
        d = self.mesh.points[ring, :2] - point
        det = float(np.linalg.det(np.c_[d, (d ** 2).sum(axis=1)]))
        return det > 1e-12 * self._max_sq_dist(np.vstack([d, [0.0, 0.0]])) ** 2

    def _insertion_cavity(self, elem_id: int, first: list, point: np.ndarray) -> tuple:
        """Elements to remove, and the CCW edges to join to ``point``.

        Changes nothing. Taking an element across edge (a, b) replaces that
        edge by the element's other edges. This is skipped when one of its other
        vertices is already on the ring, because a vertex would then be lost.
        """
        edge2elem = self.mesh.edge2elem()
        cavity = [elem_id]
        on_ring = set(first)
        todo = list(zip(first, first[1:] + first[:1]))
        done = []
        while todo:
            a, b = todo.pop()
            seen = self._sees_edge(point, a, b)
            edge_id = self._find_edge_by_verts(a, b)
            pair = [int(e) for e in edge2elem[edge_id]]
            other = pair[0] if pair[1] in cavity else pair[1]
            if other < 0:
                if seen:
                    done.append((a, b))
                    continue
                d = self.mesh.points[[a, b], :2] - point
                if float(np.dot(d[0], d[1])) < 0 and self._near_line(point, a, b):
                    continue  # the point splits this boundary edge
                raise RuntimeError(f"No valid triangulation for a vertex at {point}")
            ring = self._ccw_ring(other)
            if seen and (len(ring) != 3 or not self._in_circumcircle(point, ring)):
                done.append((a, b))
                continue
            # Both rings are CCW, so the shared edge runs b -> a in this one.
            k = ring.index(a)
            chain = ring[k:] + ring[:k]
            if chain[-1] != b:
                raise RuntimeError(f"Element {other} does not match its edge ({a}, {b})")
            others = chain[1:-1]
            edges = list(zip(chain, chain[1:]))
            fits = not on_ring.intersection(others) and other not in cavity
            if fits and seen:
                fits = all(self._sees_edge(point, *e) for e in edges)
            if fits:
                cavity.append(other)
                on_ring.update(others)
                todo.extend(edges)
            elif seen:
                done.append((a, b))
            else:
                raise RuntimeError(f"No valid triangulation for a vertex at {point}")
        return cavity, done

    def _near_line(self, point: np.ndarray, a: int, b: int) -> bool:
        """True when triangle (a, b, point) is degenerate."""
        tri = np.array([self.mesh.points[a, :2], self.mesh.points[b, :2], point])
        return abs(self._signed_area(*tri)) <= 0.5 * _DEGENERATE_TOL * self._max_sq_dist(tri)

    def _interpolated_depth(self, ring: list, point: np.ndarray) -> float:
        """Depth at ``point`` in an element: linear on a triangle, on two for a quad."""
        if self.mesh.points.shape[1] < 3:
            return 0.0
        ring = [int(v) for v in ring]
        tris = [ring] if len(ring) == 3 else [[ring[0], ring[1], ring[2]], [ring[0], ring[2], ring[3]]]
        best = None
        for tri in tris:
            p0, p1, p2 = self.mesh.points[tri, :2]
            total = self._signed_area(p0, p1, p2)
            if total == 0:
                continue
            w = np.array([self._signed_area(point, p1, p2), self._signed_area(p0, point, p2),
                          self._signed_area(p0, p1, point)]) / total
            if best is None or w.min() > best[0]:
                best = (w.min(), float(w @ self.mesh.points[tri, 2]))
        return best[1]

    def _signed_area(self, p0: np.ndarray, p1: np.ndarray, p2: np.ndarray) -> float:
        """Compute signed area of triangle (p0, p1, p2)."""
        return 0.5 * ((p1[0] - p0[0]) * (p2[1] - p0[1]) - (p2[0] - p0[0]) * (p1[1] - p0[1]))
