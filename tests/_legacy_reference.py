"""Frozen pre-#335..#340 reference implementations (equivalence oracles).

These are verbatim copies of the development implementations taken before the
performance work in issues #335 to #340: element_quality, the adjacency build
and validation, the layer peel, the fort.14 point and connectivity parsers,
the fort.14 stream writer with its boundary block, id planning and lookup,
and the wireframe edge selection of ``chilplotting.plot``.

Mechanical changes only (no logic change):
  * methods take the mesh as the first argument (``self`` became ``mesh``);
  * the progress wrapper is a no-op;
  * relative imports are absolute;
  * the C++ backend is switched off: ``build_adjacencies`` uses ``cpp = None``
    and ``peel`` has no ``_peel_cpp`` early return, so both always run the
    pure-Python path (``mesh._peel_backend == "python"``). The oracle never
    compares C++ against C++.

Live code these copies still call (not frozen): ``EdgeMap``
(chilmesh.mesh_topology), ``mesh._elem_type``, ``mesh._edges_from_cpp`` (never
reached, ``cpp`` is None), ``mesh._resolve_seed_nodes`` (seeded peel only),
``mesh.elem2edge``, the barrier ibtype sets in ``chilmesh.fort14_io``, and
the class ``_MeshIdError`` (shared so ``pytest.raises`` sees one class).

They are used only as equivalence oracles by the perf tests. They must not
be edited. If a test of the live code fails against them, fix the live code
or justify the behaviour change in the PR; never edit this file to match.
"""
from __future__ import annotations

from typing import Dict, List, Optional as Opt, Set, Union

import numpy as np

from chilmesh.CHILmesh import _MeshIdError  # noqa: F401

_PROGRESS_CHUNK = 20000  # value at freeze time; checked in the self-test


class _NullTrack:
    def __enter__(self):
        return self

    def __exit__(self, *exc):
        return False

    def tick(self, *a, **k):
        pass


def build_adjacencies(mesh, validate: bool = True ) -> None:
    """Build adjacency lists for the mesh (vectorized)."""
    from chilmesh.mesh_topology import EdgeMap

    tri_elems, quad_elems = mesh._elem_type()
    if len(quad_elems) == 0:
        mesh.type = "Triangular"
    elif len(tri_elems) == 0:
        mesh.type = "Quadrilateral"
    else:
        mesh.type = "Mixed-Element"
        if mesh.connectivity_list.shape[1] == 4:
            mesh.connectivity_list[tri_elems, 3] = mesh.connectivity_list[tri_elems, 0]

    conn = mesh.connectivity_list
    n_elems, n_cols = conn.shape[0], conn.shape[1]
    n_verts = mesh.n_verts

    # Build flat (elem, slot) → (v0, v1) arrays in element-major, slot-minor order
    # (same traversal order as the legacy Python loop) so first-encounter edge IDs
    # remain consistent with the C++ backend.
    v0 = conn.ravel(order='C').astype(np.int64)
    v1 = np.roll(conn, -1, axis=1).ravel(order='C').astype(np.int64)
    elem_flat = np.repeat(np.arange(n_elems, dtype=np.int64), n_cols)
    slot_flat = np.tile(np.arange(n_cols, dtype=np.int64), n_elems)

    valid = (v0 >= 0) & (v1 >= 0) & (v0 != v1)
    v0 = v0[valid]; v1 = v1[valid]
    elem_flat = elem_flat[valid]; slot_flat = slot_flat[valid]

    cpp = None  # oracle is the Python backend
    cpp_edges = mesh._edges_from_cpp(cpp, elem_flat, slot_flat, v0, v1) if cpp is not None else None
    mesh._adjacency_backend = "cpp" if cpp_edges is not None else "python"
    if cpp_edges is not None:
        # C++ half-edge numbering is first-encounter, same as below (#301).
        unique_edges, inverse = cpp_edges
    else:
        edges_canon = np.column_stack([np.minimum(v0, v1), np.maximum(v0, v1)])
        unique_lex, first_occur, inverse_lex = np.unique(
            edges_canon, axis=0, return_index=True, return_inverse=True
        )
        # Restore first-encounter ordering so edge IDs match the C++ backend.
        insert_order = np.argsort(first_occur, kind='stable')
        unique_edges = unique_lex[insert_order]
        lex_to_ins = np.empty(len(insert_order), dtype=np.int64)
        lex_to_ins[insert_order] = np.arange(len(insert_order), dtype=np.int64)
        inverse = lex_to_ins[inverse_lex]

    n_edges = len(unique_edges)
    mesh.n_edges = n_edges
    edge2vert = unique_edges

    elem2edge = np.zeros((n_elems, n_cols), dtype=int)
    elem2edge[elem_flat, slot_flat] = inverse

    edge2elem = np.full((n_edges, 2), -1, dtype=int)
    ord2 = np.argsort(inverse, kind='stable')
    si = inverse[ord2]; se = elem_flat[ord2]
    keep = np.ones(len(si), dtype=bool)
    keep[1:] = ~((si[1:] == si[:-1]) & (se[1:] == se[:-1]))
    si = si[keep]; se = se[keep]
    new_grp = np.concatenate([[True], si[1:] != si[:-1]])
    edge2elem[si, np.where(new_grp, 0, 1)] = se

    edge_map = EdgeMap()
    edge_map._map = {(int(r[0]), int(r[1])): i for i, r in enumerate(unique_edges)}
    edge_map._next_id = n_edges

    e_ids = np.arange(n_edges, dtype=np.int64)
    verts_e = np.concatenate([unique_edges[:, 0], unique_edges[:, 1]])
    edges_e = np.tile(e_ids, 2)
    oe = np.argsort(verts_e, kind='stable')
    sve = verts_e[oe]; see = edges_e[oe]
    bnde = np.concatenate([[0], np.where(sve[1:] != sve[:-1])[0] + 1, [len(sve)]])
    vert2edge: Dict[int, Set[int]] = {}
    for k in range(len(bnde) - 1):
        vert2edge[int(sve[bnde[k]])] = set(see[bnde[k]:bnde[k + 1]].tolist())
    for v in range(n_verts):
        if v not in vert2edge:
            vert2edge[v] = set()

    flat_v = conn.ravel().astype(np.int64)
    flat_e2 = np.repeat(np.arange(n_elems, dtype=np.int64), n_cols)
    ok = flat_v >= 0
    flat_v = flat_v[ok]; flat_e2 = flat_e2[ok]
    ov = np.argsort(flat_v, kind='stable')
    svv = flat_v[ov]; sev = flat_e2[ov]
    bndv = np.concatenate([[0], np.where(svv[1:] != svv[:-1])[0] + 1, [len(svv)]])
    vert2elem: Dict[int, Set[int]] = {}
    for k in range(len(bndv) - 1):
        vert2elem[int(svv[bndv[k]])] = set(sev[bndv[k]:bndv[k + 1]].tolist())
    for v in range(n_verts):
        if v not in vert2elem:
            vert2elem[v] = set()

    mesh.adjacencies = {
        "Elem2Vert": conn,
        "Edge2Vert": edge2vert,
        "EdgeMap": edge_map,
        "Elem2Edge": elem2edge,
        "Vert2Edge": vert2edge,
        "Vert2Elem": vert2elem,
        "Edge2Elem": edge2elem,
    }
    if validate:
        validate_adjacencies(mesh)

def validate_adjacencies(mesh) -> None:
    """
    Validate adjacency structure invariants.

    Checks:
    - All vertices have entries in Vert2Edge and Vert2Elem
    - All edge IDs are valid [0, n_edges)
    - All element IDs are valid [0, n_elems)
    - Vert2Edge and Vert2Elem are dicts with set values
    - Edge ordering consistency (edges stored in canonical form)

    Raises:
        AssertionError: If any invariant is violated
    """
    v2e = mesh.adjacencies['Vert2Edge']
    v2m = mesh.adjacencies['Vert2Elem']
    e2v = mesh.adjacencies['Edge2Vert']

    # Check: All vertices have entries
    assert len(v2e) == mesh.n_verts, f"Vert2Edge has {len(v2e)} entries, expected {mesh.n_verts}"
    assert len(v2m) == mesh.n_verts, f"Vert2Elem has {len(v2m)} entries, expected {mesh.n_verts}"

    # Check: Vert2Edge structure
    for vert_id in range(mesh.n_verts):
        assert vert_id in v2e, f"Vertex {vert_id} missing from Vert2Edge"
        assert isinstance(v2e[vert_id], set), f"Vert2Edge[{vert_id}] is not a set"
        for edge_id in v2e[vert_id]:
            assert 0 <= edge_id < mesh.n_edges, f"Invalid edge ID {edge_id} in Vert2Edge[{vert_id}]"
            # Verify vertex is endpoint of edge
            v1, v2 = e2v[edge_id]
            assert vert_id in [v1, v2], f"Vertex {vert_id} not endpoint of edge {edge_id}"

    # Check: Vert2Elem structure
    for vert_id in range(mesh.n_verts):
        assert vert_id in v2m, f"Vertex {vert_id} missing from Vert2Elem"
        assert isinstance(v2m[vert_id], set), f"Vert2Elem[{vert_id}] is not a set"
        for elem_id in v2m[vert_id]:
            assert 0 <= elem_id < mesh.n_elems, f"Invalid element ID {elem_id} in Vert2Elem[{vert_id}]"

def peel(mesh, seed_boundary_kinds: Opt[List[str]] = None, seed_ibtypes: Opt[List[int]] = None,
          *, _progress=None, _tick=None) -> None:
    """
    Peel the mesh by iteratively peeling concentric layers inward.

    Peels the mesh into concentric layers (``OE``/``IE``/``OV``/``IV``).
    This approximates but is distinct from the geometric medial axis and
    from a topological skeleton (see issue #221).

    Faithful Python port of the MATLAB ``meshLayers`` function.  Each
    iteration of layer ``iL`` produces:

    - ``OV[iL]``: outer ring of vertices bounding the layer's outer side.
    - ``OE[iL]``: elements adjacent to the boundary edges of ``OV[iL]``.
    - ``IE[iL]``: active elements adjacent to ANY edge whose
      ``Edge2Vert`` entry references a vertex in ``OV[iL]``.
    - ``IV[iL]``: vertices of (``OE`` ∪ ``IE``) not in ``OV[iL]``.
    - ``bEdgeIDs[iL]``: boundary edges defining this layer's outer frontier.

    The vertex-adjacency definition of IE (broader than element-adjacency)
    guarantees the layer separation invariant: vertices from layer k cannot
    appear in any element of layer k+2 or beyond.

    Indexing: layers are 0-indexed; ``-1`` is the sentinel for consumed
    vertices/elements in the working copies of Edge2Vert/Edge2Elem.

    Parameters:
        seed_boundary_kinds: When not None, layer-0 seeds only from edges whose
            both vertices belong to boundary segments with matching ``kind``.
            ``None`` uses all boundary edges (default, MATLAB-parity). (#129)
        seed_ibtypes: When not None, layer-0 seeds only from edges whose both
            vertices belong to segments with matching IBTYPE. Combined with
            ``seed_boundary_kinds`` via intersection. (#129)
    """
    if _tick is None:
        _tick = lambda *a, **k: None  # progress wrapper removed
    mesh.layers = {"OE": [], "IE": [], "OV": [], "IV": [], "bEdgeIDs": []}
    mesh._peel_backend = "python"

    # Compute boundary-type seed node set for layer-0 filtering (#129).
    seed_nodes: Opt[np.ndarray] = None
    if seed_boundary_kinds is not None or seed_ibtypes is not None:
        seed_nodes = mesh._resolve_seed_nodes(seed_boundary_kinds, seed_ibtypes)

    edge2vert_work = mesh.adjacencies["Edge2Vert"].copy()
    edge2elem_work = mesh.adjacencies["Edge2Elem"].copy()

    iL = 0
    # Defensive termination guard (#203): a valid mesh cannot have more
    # layers than it has elements. If the peel ever exceeds this bound the
    # working set is not shrinking (malformed/non-manifold adjacency) — fail
    # loudly instead of spinning forever (the #155 hang class).
    max_layers = len(mesh.connectivity_list) + 1
    while np.any(edge2elem_work >= 0):
        if iL > max_layers:
            raise RuntimeError(
                f"_peel did not converge: exceeded max layer count "
                f"({max_layers}). The layer peel is not shrinking the active "
                f"element set, indicating a malformed or non-manifold mesh."
            )
        # Step 1: boundary edges
        if iL == 0:
            iLbEdgeIDs = np.where(mesh.adjacencies["Edge2Elem"][:, 1] == -1)[0]
            if seed_nodes is not None and len(iLbEdgeIDs) > 0:
                ev = mesh.adjacencies["Edge2Vert"][iLbEdgeIDs]  # (n, 2)
                mask = np.isin(ev[:, 0], seed_nodes) & np.isin(ev[:, 1], seed_nodes)
                iLbEdgeIDs = iLbEdgeIDs[mask]
                if len(iLbEdgeIDs) == 0:
                    raise ValueError(
                        "seed_boundary_kinds/seed_ibtypes matched segments but no "
                        "boundary edges have both vertices in the seed node set. "
                        "Check that segment nodes lie on actual boundary edges."
                    )
        else:
            active_count = np.sum(edge2elem_work >= 0, axis=1)
            iLbEdgeIDs = np.where(active_count == 1)[0]

        if len(iLbEdgeIDs) == 0:
            break

        # Step 2: OV = unique vertices on boundary edges (from working copy)
        ov_raw = edge2vert_work[iLbEdgeIDs].ravel()
        iLOV = np.unique(ov_raw[ov_raw >= 0]).astype(int)
        mesh.layers["OV"].append(iLOV)
        mesh.layers["bEdgeIDs"].append(iLbEdgeIDs)

        # Step 3: OE = active elements adjacent to those boundary edges
        oe_raw = edge2elem_work[iLbEdgeIDs].ravel()
        iLOE = np.unique(oe_raw[oe_raw >= 0]).astype(int)
        mesh.layers["OE"].append(iLOE)

        # Step 4: consume OE from edge2elem_work
        if len(iLOE) > 0:
            edge2elem_work[np.isin(edge2elem_work, iLOE)] = -1

        # Step 5: find edges touching ANY OV vertex (broader than just boundary edges)
        ov_edge_mask = np.any(np.isin(edge2vert_work, iLOV), axis=1)
        ov_edge_indices = np.where(ov_edge_mask)[0]

        # Step 6: IE = active elements adjacent to those edges
        if len(ov_edge_indices) > 0:
            ie_raw = edge2elem_work[ov_edge_indices].ravel()
            iLIE = np.unique(ie_raw[ie_raw >= 0]).astype(int)
        else:
            iLIE = np.empty(0, dtype=int)
        mesh.layers["IE"].append(iLIE)

        # Step 7: consume OV vertices and IE elements
        if len(iLOV) > 0:
            edge2vert_work[np.isin(edge2vert_work, iLOV)] = -1
        if len(iLIE) > 0:
            edge2elem_work[np.isin(edge2elem_work, iLIE)] = -1

        # Step 8: IV = vertices of (OE ∪ IE) connectivity, minus OV
        if len(iLOE) > 0 or len(iLIE) > 0:
            layer_elems = np.concatenate((iLOE, iLIE))
            lv = mesh.connectivity_list[layer_elems].ravel()
            lv = lv[lv >= 0]
            iLIV = np.setdiff1d(np.unique(lv), iLOV).astype(int)
        else:
            iLIV = np.empty(0, dtype=int)
        mesh.layers["IV"].append(iLIV)

        iL += 1
        _tick()

    mesh.n_layers = iL

def element_quality(mesh, metric: str = "aspect_ratio", elem_ids: Opt[Union[int, List[int], np.ndarray]] = None ) -> np.ndarray:
    """
    Compute element quality metric for elements in the mesh.

    Supported metrics:
        aspect_ratio (default): 2 * inradius / circumradius, range [0, 1].
            1 = equilateral, 0 = degenerate.
        min_angle: The minimum interior angle across all angles in the element (radians).
            Range [0, pi/3] for non-degenerate triangles.
        max_angle: The maximum interior angle across all angles in the element (radians).

    Parameters:
        metric: Quality metric to compute. One of 'aspect_ratio', 'min_angle', 'max_angle'.
        elem_ids: Indices of elements to evaluate.
            If None, all elements are evaluated.

    Returns:
        Array of quality values, one per element.

    Raises:
        ValueError: If metric is unknown.

    Example:
        >>> quality = mesh.element_quality()
        >>> print(f"Mean quality: {quality.mean():.3f}")
    """
    if metric not in ("aspect_ratio", "min_angle", "max_angle"):
        raise ValueError(f"Unknown metric: {metric!r}")

    if elem_ids is None:
        elem_ids = np.arange(mesh.n_elems)
    if np.isscalar(elem_ids):
        elem_ids = np.array([elem_ids])
    elem_ids = np.asarray(elem_ids, dtype=int)

    qualities = np.zeros(len(elem_ids))
    for i, eid in enumerate(elem_ids):
        elem = mesh.connectivity_list[eid]
        verts = mesh.points[elem[:3], :2]  # triangles only for now
        a = verts[1] - verts[0]
        b = verts[2] - verts[1]
        c = verts[0] - verts[2]
        la, lb, lc = np.linalg.norm(a), np.linalg.norm(b), np.linalg.norm(c)
        if metric == "aspect_ratio":
            s = (la + lb + lc) / 2
            d1 = verts[1] - verts[0]
            d2 = verts[2] - verts[0]
            area = abs(d1[0] * d2[1] - d1[1] * d2[0]) / 2
            if s <= 0 or la <= 0 or lb <= 0 or lc <= 0:
                qualities[i] = 0.0
            else:
                r_in = area / s
                r_circ = (la * lb * lc) / (4 * area) if area > 0 else 0
                qualities[i] = 2 * r_in / r_circ if r_circ > 0 else 0
        else:
            angles = np.array([
                np.arccos(np.clip(np.dot(-c, a) / (lc * la + 1e-300), -1, 1)),
                np.arccos(np.clip(np.dot(-a, b) / (la * lb + 1e-300), -1, 1)),
                np.arccos(np.clip(np.dot(-b, c) / (lb * lc + 1e-300), -1, 1)),
            ])
            qualities[i] = angles.min() if metric == "min_angle" else angles.max()

    return qualities

def plan_ids(ids, fmt: str, kind: str = "node") -> tuple:
    """Classify file ids; return ``(order, source_ids, pos)``.

    * ids exactly ``1..N`` in order: ``(None, None, None)``.
    * ids a permutation of ``1..N``: ``order`` sorts rows so row ``id-1`` is
      the row with that id; no ``source_ids``, ``pos`` is None (ids are dense).
    * truly sparse ids: rows in sorted-id order, ``source_ids`` the sorted ids,
      ``pos`` an ``{id: index}`` dict.

    A duplicate node id raises :class:`_MeshIdError`; repeated element ids keep
    file order with no ``source_ids``.
    """
    ids = np.asarray(ids, dtype=np.int64)
    n = len(ids)
    ref = np.arange(1, n + 1)
    if np.array_equal(ids, ref):
        return None, None, None
    order = np.argsort(ids, kind="stable")
    srt = ids[order]
    dup = np.flatnonzero(srt[1:] == srt[:-1])
    if len(dup):
        if kind == "element":
            return None, None, None  # repeated element ids: keep file order
        raise _MeshIdError(f"{fmt} duplicate {kind} id {int(srt[dup[0]])}")
    if np.array_equal(srt, ref):
        return order, None, None
    return order, srt, {int(v): k for k, v in enumerate(srt)}

def lookup_id(pos, n: int, nid: int, what: str, fmt: str) -> int:
    """Index of file node id ``nid``: via ``pos`` if sparse, else ``nid - 1``."""
    if pos is None:
        if 1 <= nid <= n:
            return nid - 1
    elif nid in pos:
        return pos[nid]
    raise _MeshIdError(f"{fmt} {what} references unknown node id {nid}")

def read_fort14_points(lines: list, i: int, n_verts: int, ids_out: Opt[list] = None) -> tuple:
    """Parse ``n_verts`` node rows starting at line ``i``.

    If ``ids_out`` is a list, the file node ids are appended to it in file order.

    Returns
    -------
    tuple
        ``(points, next_line_index)`` with ``points`` of shape ``(n_verts, 3)``.
        Rows are positional; node ids are reported through ``ids_out``.
    """
    pts = np.zeros((n_verts, 3))
    for j in range(n_verts):
        p = lines[i].split(); i += 1
        pts[j] = [float(p[1]), float(p[2]), float(p[3]) if len(p) > 3 else 0.0]
        if ids_out is not None:
            ids_out.append(p[0])  # raw token; converted in one C-level pass
    return pts, i

def read_fort14_connectivity(lines: list, i: int, n_elems: int, n_verts: int,
                              pos: Opt[dict] = None, ids_out: Opt[list] = None) -> tuple:
    """Parse ``n_elems`` element rows starting at line ``i``.

    Triangles are padded to 4 columns (``[v0, v1, v2, v0]``) only when the
    file mixes triangles and quads.

    Parameters
    ----------
    lines : list
        Text lines of the fort.14 file.
    i : int
        Starting line index.
    n_elems : int
        Number of elements to parse.
    n_verts : int
        Total number of vertices; used to validate node ids when ``pos`` is None.
    pos : dict, optional
        Node id -> 0-based index map built from the file's node rows. When
        given, element node ids are looked up in it (ids need not run 1..N).
    ids_out : list, optional
        Receives the element ids in file order.

    Returns
    -------
    tuple
        ``(connectivity, next_line_index)`` with 0-based vertex ids.

    Raises
    ------
    ValueError
        If any element references an unknown node id (with ``pos``: an id not
        in the file; without it: an id < 1 or > n_verts).
    """
    elem_verts = []
    elem_ids: list = []
    has_tri = False
    has_quad = False
    for j in range(n_elems):
        p = lines[i].split(); i += 1
        elem_id = int(p[0])
        n_verts_elem = int(p[1])
        slc = p[2:2 + n_verts_elem]
        try:
            node_ids_1based = [int(x) for x in slc]
        except ValueError:  # e.g. "3.0"
            node_ids_1based = [int(float(x)) for x in slc]
        elem_ids.append(elem_id)
        if pos is not None:
            node_ids_1based = [lookup_id(pos, n_verts, nid, f"element {elem_id}", "fort.14")
                               for nid in node_ids_1based]
        elem_verts.append(node_ids_1based)
        if n_verts_elem == 3:
            has_tri = True
        elif n_verts_elem == 4:
            has_quad = True
    if ids_out is not None:
        ids_out.extend(elem_ids)

    if has_tri and has_quad:
        # Mixed mesh: pad triangles to 4 cols by repeating first vertex.
        conn = np.array(
            [v if len(v) == 4 else [v[0], v[1], v[2], v[0]] for v in elem_verts],
            dtype=int,
        )
    else:
        conn = np.array(elem_verts, dtype=int)
    if pos is None:
        # Dense ids: vectorised range check on the 1-based ids, then shift.
        bad = (conn < 1) | (conn > n_verts)
        if bad.any():
            j = int(np.flatnonzero(bad.any(axis=1))[0])
            bad_ids = [nid for nid in elem_verts[j] if nid < 1 or nid > n_verts]
            raise _MeshIdError(
                f"fort.14 element {elem_ids[j]} references node id(s) {sorted(set(bad_ids))}; "
                f"valid ids are 1..{n_verts}"
            )
        conn -= 1
    return conn, i

def fort14_loss_findings(segs) -> list:
    """List the segments a fort.14 write cannot keep, as ``(category, index, ibtype)``.

    ``category`` is ``"barrier"`` (flow segment with a barrier ibtype: back
    nodes, heights and coefficients not written) or ``"nodestring"`` (dropped).
    """
    from chilmesh.fort14_io import _IBTYPE_1SIDED_BARRIER, _IBTYPE_2SIDED_BARRIER
    barrier = _IBTYPE_1SIDED_BARRIER | _IBTYPE_2SIDED_BARRIER
    found = []
    for k, s in enumerate(segs):
        if s["kind"] == "flow" and s.get("ibtype") in barrier:
            found.append(("barrier", k, s["ibtype"]))
        elif s["kind"] == "nodestring":
            found.append(("nodestring", k, None))
    return found

def write_fort14_boundaries(f, mesh) -> list:
    """Write the NOPE/NBOU block to the open file ``f``; return the loss findings.

    Always emitted — a canonical fort.14 carries the trailing block even with
    zero open/flow segments (written 0/0/0/0). (#216)

    Barrier flow segments lose their back nodes, heights and coefficients, and
    ``nodestring`` segments are dropped. The writer does not warn: it returns
    the findings (see :func:`_fort14_loss_findings`) and the public entry point
    warns once per write.
    """
    segs = getattr(mesh, 'boundary_segments', None) or []
    findings = fort14_loss_findings(segs)
    open_segs = [s for s in segs if s["kind"] == "open"]
    flow_segs = [s for s in segs if s["kind"] == "flow"]

    # NOPE open boundaries
    total_open_nodes = sum(len(s["nodes"]) for s in open_segs)
    f.write(f"{len(open_segs)}\n")
    f.write(f"{total_open_nodes}\n")
    for seg in open_segs:
        f.write(f"{len(seg['nodes'])}")
        if seg.get("ibtype") is not None:
            f.write(f" {seg['ibtype']}")
        f.write("\n")
        for node in seg["nodes"]:
            f.write(f"{node + 1}\n")

    # NBOU flow boundaries
    total_flow_nodes = sum(len(s["nodes"]) for s in flow_segs)
    f.write(f"{len(flow_segs)}\n")
    f.write(f"{total_flow_nodes}\n")
    for seg in flow_segs:
        f.write(f"{len(seg['nodes'])}")
        if seg["ibtype"] is not None:
            f.write(f" {seg['ibtype']}")
        f.write("\n")
        for node in seg["nodes"]:
            f.write(f"{node + 1}\n")
    return findings

def write_fort14_stream(mesh, f, *, _progress=None) -> list:
    """Write fort.14 text for ``mesh`` to the open text stream ``f`` (private).

    Returns the loss findings of the boundary block; the caller warns.
    """
    chunk = _PROGRESS_CHUNK
    with _NullTrack() as _t:
        name = mesh.grid_name or "CHILmesh"
        f.write(f"{name}\n")
        f.write(f"{mesh.n_elems} {mesh.n_verts}\n")
        for s in range(0, mesh.n_verts, chunk):
            block = mesh.points[s:s + chunk]
            for i, pt in enumerate(block, start=s):
                f.write(f"{i+1} {pt[0]:.10f} {pt[1]:.10f} {pt[2]:.10f}\n")
            _t.tick(len(block))
        for s in range(0, mesh.n_elems, chunk):
            block = mesh.connectivity_list[s:s + chunk]
            for i, elem in enumerate(block, start=s):
                if elem.size == 3 or (elem.size == 4 and elem[3] == elem[0]):
                    verts = elem[:3]
                    f.write(f"{i+1} 3 {' '.join(str(v+1) for v in verts)}\n")
                else:
                    verts = elem[:4]
                    f.write(f"{i+1} 4 {' '.join(str(v+1) for v in verts)}\n")
            _t.tick(len(block))

        return write_fort14_boundaries(f, mesh)

def plot_wireframe_edges(mesh, elem_ids=None):
    """Edge selection of ``chilplotting.plot`` for ``elem_color='none'``."""
    if elem_ids is None:
        elem_ids = np.arange(mesh.n_elems)
    elif np.isscalar(elem_ids):
        elem_ids = np.array([elem_ids])
    edges = mesh.elem2edge(elem_ids).flatten()
    edges = edges[edges >= 0]
    return edges
