"""SCHISM ``hgrid.gr3`` reader and writer for CHILmesh.

Layout (SCHISM manual, hgrid.gr3 section,
https://schism-dev.github.io/schism/master/input-output/hgrid.html):

* a title line;
* ``NE NP``;
* ``NP`` node rows ``id x y depth``;
* ``NE`` element rows ``id nv n1..nv`` with ``nv`` 3 or 4;
* an optional boundary block: ``NOPE``, ``NETA``, one open-boundary list per
  segment, then ``NBOU``, ``NVEL`` and one land-boundary list per segment whose
  header is ``n flag`` (flag 0 = land, 1 = island). The last node of an island
  differs from its first: the ring is closed without repeating the node.

Depth sign: SCHISM depth is positive below the datum, the same sign
convention as the ADCIRC fort.14 ``DP`` column. CHILmesh stores that value in
``points[:, 2]``; it is written and read unchanged, with no sign flip.

Verification status: the boundary block was checked only by CHILmesh's own
reader round trip (``tests/test_gr3_io.py``). No SCHISM reader is installed in
the development environment, so SCHISM itself has not parsed these files.
"""
from __future__ import annotations

from pathlib import Path
from typing import TYPE_CHECKING, Optional

import numpy as np

from ._deleted_rows import check_finite, live_connectivity, live_mask
from .fort14_io import _boundary_int, _check_boundary_block, _check_depths, _lead_int

if TYPE_CHECKING:
    from .CHILmesh import CHILmesh

# ADCIRC IBTYPE sets, matching the sets used by ``fort14_io``.
ISLAND_IBTYPES = frozenset({1, 11, 21})
ONE_SIDED_BARRIER_IBTYPES = frozenset({3, 13, 23})
TWO_SIDED_BARRIER_IBTYPES = frozenset({4, 24, 64, 5, 25})
PIPE_IBTYPES = frozenset({5, 25})


class Gr3ParseError(ValueError):
    """Raised when an hgrid.gr3 file cannot be parsed."""


def _seg_ids(mesh, key: str, n: int) -> Optional[np.ndarray]:
    """Return stored source ids when present, length ``n`` and non-sequential."""
    ids = getattr(mesh, key, None)
    if ids is None:
        return None
    ids = np.asarray(ids, dtype=np.int64)
    if ids.shape != (n,):
        return None
    if np.array_equal(ids, np.arange(1, n + 1)):
        return None
    return ids


def _classify_segment(idx: int, seg: dict, report: dict) -> tuple:
    """Map one boundary segment to ``(gr3_kind, gr3_flag)`` and fill the report."""
    ibtype = seg.get("ibtype")
    if seg.get("kind") == "open":
        kind, flag = "open", None
    else:
        kind = "land"
        flag = 1 if ibtype in ISLAND_IBTYPES else 0
    report["boundary_type_map"].append(
        {"segment": idx, "ibtype": ibtype, "gr3_kind": kind, "gr3_flag": flag})
    if kind == "land" and ibtype in ONE_SIDED_BARRIER_IBTYPES | TWO_SIDED_BARRIER_IBTYPES:
        reason = "hgrid.gr3 has no weir or barrier columns; main node string kept as land flag 0"
        if ibtype in TWO_SIDED_BARRIER_IBTYPES:
            report["dropped"].append({
                "segment": idx, "ibtype": ibtype,
                "what": "paired back-node column (IBCONN)", "reason": reason})
            what = "barrier attribute columns (BARINHT, BARINCFSB, BARINCFSP"
            what += ", PIPEHT, PIPECOEF, PIPEDIAM)" if ibtype in PIPE_IBTYPES else ")"
        else:
            what = "barrier attribute columns (BARLANHT, BARLANCFSP)"
        report["dropped"].append(
            {"segment": idx, "ibtype": ibtype, "what": what, "reason": reason})
    return kind, flag


def _open_ring(nodes):
    """Island nodes without the repeated first node at the end."""
    return nodes[:-1] if len(nodes) > 3 and nodes[0] == nodes[-1] else nodes


def _close_ring(nodes: list) -> list:
    """Island nodes with the first node repeated at the end, as in fort.14."""
    return nodes + nodes[:1] if len(nodes) > 2 and nodes[0] != nodes[-1] else nodes


def write_gr3(mesh: "CHILmesh", filename, title: Optional[str] = None,
              boundaries: bool = True) -> dict:
    """Write ``mesh`` as a SCHISM ``hgrid.gr3`` file and return a loss report.

    See :meth:`chilmesh.CHILmesh.write_to_gr3` for the full description.
    """
    n_np = int(mesh.n_verts)
    keep = live_mask(mesh.connectivity_list)
    conn = live_connectivity(mesh.connectivity_list, "gr3 write", 3)
    check_finite(mesh.points, "gr3 write")
    n_ne = len(conn)
    report: dict = {
        "renumbered_nodes": False, "node_id_map": {},
        "renumbered_elements": False, "element_id_map": {},
        "boundary_type_map": [], "dropped": [],
    }
    node_src = _seg_ids(mesh, "source_node_ids", n_np)
    if node_src is not None:
        report["renumbered_nodes"] = True
        report["node_id_map"] = {int(o): i + 1 for i, o in enumerate(node_src)}
    elem_src = _seg_ids(mesh, "source_element_ids", len(keep))
    if elem_src is not None:
        elem_src = np.asarray(elem_src)[keep]
        report["renumbered_elements"] = True
        report["element_id_map"] = {int(o): i + 1 for i, o in enumerate(elem_src)}

    segs = (getattr(mesh, "boundary_segments", None) or []) if boundaries else []
    open_segs, land_segs = [], []
    for idx, seg in enumerate(segs):
        kind, flag = _classify_segment(idx, seg, report)
        nodes = _open_ring(seg["nodes"]) if flag == 1 else seg["nodes"]
        (open_segs if kind == "open" else land_segs).append((nodes, flag))

    name = title if title is not None else (mesh.grid_name or "CHILmesh")
    name = " ".join(str(name).split())
    with open(filename, "w", encoding="utf-8", newline="\n") as f:
        f.write(f"{name}\n")
        f.write(f"{n_ne} {n_np}\n")
        for i, pt in enumerate(mesh.points):
            f.write(f"{i + 1} {pt[0]:.10f} {pt[1]:.10f} {pt[2]:.10f}\n")
        for i, elem in enumerate(conn):
            if elem.size == 3 or (elem.size == 4 and elem[3] == elem[0]):
                f.write(f"{i + 1} 3 {' '.join(str(int(v) + 1) for v in elem[:3])}\n")
            else:
                f.write(f"{i + 1} 4 {' '.join(str(int(v) + 1) for v in elem[:4])}\n")
        if boundaries:
            f.write(f"{len(open_segs)} = Number of open boundaries\n")
            f.write(f"{sum(len(s) for s, _ in open_segs)}"
                    " = Total number of open boundary nodes\n")
            for k, (nodes, _) in enumerate(open_segs, start=1):
                f.write(f"{len(nodes)} = Number of nodes for open boundary {k}\n")
                for n in nodes:
                    f.write(f"{int(n) + 1}\n")
            f.write(f"{len(land_segs)} = Number of land boundaries\n")
            f.write(f"{sum(len(s) for s, _ in land_segs)}"
                    " = Total number of land boundary nodes\n")
            for k, (nodes, flag) in enumerate(land_segs, start=1):
                f.write(f"{len(nodes)} {flag} = Number of nodes for land boundary {k}\n")
                for n in nodes:
                    f.write(f"{int(n) + 1}\n")
    return report


def read_gr3(filename, compute_layers: bool = True,
             compute_adjacencies: Optional[bool] = None, *,
             _stacklevel: int = 2) -> "CHILmesh":
    """Read a SCHISM ``hgrid.gr3`` file into a :class:`CHILmesh`.

    Node and element ids may be non-sequential; they are mapped to positions.
    When they are not ``1..N`` in order, the file ids are kept on the mesh as
    ``source_node_ids`` and ``source_element_ids`` so a later write reports the
    renumbering. The boundary block is optional. Open segments become
    ``{"kind": "open", "ibtype": None}``; land segments become
    ``{"kind": "flow", "ibtype": flag}`` (0 land, 1 island). SCHISM lists the
    nodes of an island once; an island of three or more nodes gets its first
    node again at the end, as in fort.14, where ADCIRC closes it the same way.

    Boundary rows follow the fort.14 comment rule: text from ``!`` on is
    dropped, and a land header without an integer flag reads as flag 0. A
    malformed boundary row raises :class:`Gr3ParseError` naming the line. A
    block that ends before its declared counts are met warns
    (:class:`~chilmesh.fort14_io.TruncatedBoundaryWarning`) and keeps the
    segments read before that point. The counts are checked as in fort.14, see
    :func:`~chilmesh.fort14_io._check_boundary_block`. (#346)
    """
    from .CHILmesh import CHILmesh

    lines = Path(filename).read_text(encoding="utf-8").splitlines()
    if len(lines) < 2:
        raise Gr3ParseError("gr3 file too short")
    title = lines[0].strip()
    try:
        ne, npts = (int(t) for t in lines[1].split()[:2])
    except ValueError:
        raise Gr3ParseError(f"malformed NE NP line: {lines[1]!r}") from None
    if min(ne, npts) < 0:
        raise Gr3ParseError(f"negative count in the NE NP line: {lines[1]!r}")
    if len(lines) < 2 + npts + ne:
        raise Gr3ParseError("gr3 file ends before the element block does")
    i = 2
    pts = np.zeros((npts, 3))
    node_ids = np.zeros(npts, dtype=np.int64)
    pos = {}
    bare: list = []
    for j in range(npts):
        p = lines[i].split(); i += 1
        try:
            node_ids[j] = int(p[0])
            pts[j] = [float(p[1]), float(p[2]), float(p[3]) if len(p) > 3 else 0.0]
        except (IndexError, ValueError):
            raise Gr3ParseError(f"malformed node row: {lines[i - 1]!r}") from None
        if len(p) < 4:
            bare.append(i)
        if int(node_ids[j]) in pos:
            raise Gr3ParseError(f"duplicate node id {int(node_ids[j])}")
        pos[int(node_ids[j])] = j
    _check_depths(bare, npts, filename, None, _stacklevel, Gr3ParseError)
    elems, elem_ids = [], np.zeros(ne, dtype=np.int64)
    has_tri = has_quad = False
    for j in range(ne):
        p = lines[i].split(); i += 1
        try:
            elem_ids[j] = int(p[0])
            nv = int(p[1])
            if nv not in (3, 4):
                raise Gr3ParseError(f"element {p[0]} has nv={nv}; only 3 or 4 supported")
            verts = [pos[int(t)] for t in p[2:2 + nv]]
        except KeyError as exc:
            raise Gr3ParseError(f"element row references unknown node id {exc.args[0]}") from None
        except (IndexError, ValueError):
            raise Gr3ParseError(f"malformed element row: {lines[i - 1]!r}") from None
        if len(verts) != nv:
            raise Gr3ParseError(f"element row has too few nodes: {lines[i - 1]!r}")
        elems.append(verts)
        has_tri |= nv == 3
        has_quad |= nv == 4
    if has_tri and has_quad:
        elems = [v if len(v) == 4 else [v[0], v[1], v[2], v[0]] for v in elems]
    conn = np.array(elems, dtype=int)

    segments: list = []
    present = False
    _check_boundary_block(lines, i, filename, _stacklevel, Gr3ParseError)
    try:
        nope, _ = _boundary_int(lines, i, "NOPE count"); i += 1
        _boundary_int(lines, i, "NETA count"); i += 1
        present = True
        for _ in range(nope):
            n, _toks = _boundary_int(lines, i, "open boundary node count"); i += 1
            nodes = [pos[_boundary_int(lines, i + k, "open boundary node id")[0]]
                     for k in range(n)]
            i += n
            segments.append({"kind": "open", "ibtype": None,
                             "nodes": np.array(nodes, dtype=int)})
        nbou, _ = _boundary_int(lines, i, "NBOU count"); i += 1
        _boundary_int(lines, i, "NVEL count"); i += 1
        for _ in range(nbou):
            n, hdr = _boundary_int(lines, i, "land boundary node count"); i += 1
            flag = _lead_int(hdr, 1) or 0
            nodes = [pos[_boundary_int(lines, i + k, "land boundary node id")[0]]
                     for k in range(n)]
            i += n
            if flag in ISLAND_IBTYPES:
                nodes = _close_ring(nodes)
            segments.append({"kind": "flow", "ibtype": flag,
                             "nodes": np.array(nodes, dtype=int)})
    except IndexError:
        pass  # block absent, or cut short (warned above): keep what was read
    except KeyError as exc:
        raise Gr3ParseError(f"boundary list references unknown node id {exc.args[0]}") from None
    except ValueError as exc:
        raise Gr3ParseError(f"malformed boundary block: {exc}") from None

    mesh = CHILmesh(connectivity=conn, points=pts, grid_name=title,
                    compute_layers=False, compute_adjacencies=False,
                    build_spatial_indices=False)  # built once below (#345)
    mesh.boundary_segments = segments
    mesh.boundaries_present = present
    if not np.array_equal(node_ids, np.arange(1, npts + 1)):
        mesh.source_node_ids = node_ids
    if not np.array_equal(elem_ids, np.arange(1, ne + 1)):
        mesh.source_element_ids = elem_ids
    if compute_adjacencies is None:
        compute_adjacencies = compute_layers
    if compute_layers:
        compute_adjacencies = True
    if compute_layers:
        mesh._build_adjacencies()
        mesh._peel()
    elif compute_adjacencies:
        mesh._build_adjacencies()
    mesh._defer_spatial_indices()
    return mesh
