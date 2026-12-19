"""CHILmesh fort.14 phase adapter (MODE=phase). One fresh process, one JSON line.

Variants (``--variant``):
  cpp      P1-P7 with the C++ backend selected (adjacency via chilmesh_cpp.full_init)
  python   P1-P7 with CHILMESH_BACKEND=python (set by the runner)
  legacy   P1 = ``CHILmesh.read_from_fort14(path, compute_layers=False)`` fused
           (read, parse, construct, boundaries, spatial trees built twice), then
           canonical conversion; reconciles with the earlier campaign timer.

Phases use CHILmesh's own reader steps in the same order as read_from_fort14:
P1 open+readlines, P2 node rows, P3 connectivity + construct (CCW check) + pad,
P4 boundary block, P5 vertex + centroid cKDTrees (built once), P5q nearest-node
queries via ``nearest_vertices``, P6 adjacency, P7 element quality.
"""
import importlib.metadata
import os
import sys

from benchmarks.competitors.phase import child


def main(argv=None):
    args = child.parser(__doc__.splitlines()[0]).parse_args(argv)
    import numpy as np
    import chilmesh
    from chilmesh import CHILmesh
    import chilmesh.mesh_topology  # noqa: F401  lazily imported by _build_adjacencies: load before READY
    import chilmesh.backends.cpp_backend  # noqa: F401
    from chilmesh.CHILmesh import (_read_fort14_points, _read_fort14_connectivity,
                                   _read_fort14_boundary_segments)
    from benchmarks.competitors.protocol import PhaseRecorder
    from benchmarks.competitors.phase import canonical

    info = child.meta("chilmesh", importlib.metadata.version("chilmesh"), args.variant,
                      backend=chilmesh.backend_info(), backend_env=os.environ.get("CHILMESH_BACKEND"))
    queries = child.load_queries(args.queries)
    if args.variant == "python" and info["backend"]["selected"] != "python":
        raise SystemExit("python variant requires CHILMESH_BACKEND=python")
    if args.variant == "cpp" and info["backend"]["selected"] != "cpp":
        raise SystemExit("cpp variant requires the C++ backend")

    def to_elements(conn):
        conn = np.asarray(conn)
        if conn.shape[1] == 3:
            return canonical.pad_elements(conn)
        el = conn.astype(np.int64, copy=True)
        el[el[:, 3] == el[:, 0], 3] = -1  # CHILmesh pads triangles by repeating vertex 0
        return el

    def to_boundaries(segments):
        return canonical.boundary_array([s["nodes"] for s in segments if s["kind"] == "open"],
                                        [(s["ibtype"], s["nodes"]) for s in segments if s["kind"] != "open"])

    rec = PhaseRecorder("chilmesh")
    out, current = {}, "READY"
    rec.ready()
    rec.start()
    try:
        if args.variant == "legacy":
            current = "P1"
            with rec.phase("P1", label="read_from_fort14(compute_layers=False)", fused=("P1", "P2", "P3", "P4", "P5")):
                mesh = CHILmesh.read_from_fort14(args.mesh, compute_layers=False)
            current = "P2"
            with rec.phase("P2", label="convert nodes"):
                out["nodes"] = np.ascontiguousarray(mesh.points, dtype=np.float64)
            current = "P3"
            with rec.phase("P3", label="convert elements"):
                out["elements"] = to_elements(mesh.connectivity_list)
            current = "P4"
            with rec.phase("P4", label="convert boundaries"):
                out["boundaries"] = to_boundaries(mesh.boundary_segments)
        else:
            current = "P1"
            with rec.phase("P1", label="open + readlines + header"):
                with open(args.mesh, encoding="utf-8") as f:
                    lines = f.readlines()
                grid_name = lines[0].strip()
                n_elems, n_verts = (int(v) for v in lines[1].split()[:2])
            current = "P2"
            with rec.phase("P2", label="node rows -> float64 (N, 3)"):
                pts, i = _read_fort14_points(lines, 2, n_verts)
                out["nodes"] = np.ascontiguousarray(pts, dtype=np.float64)
            current = "P3"
            with rec.phase("P3", label="connectivity rows + CHILmesh construct (CCW, type) + pad"):
                conn, i = _read_fort14_connectivity(lines, i, n_elems, n_verts)
                rec.mark("connectivity parsed")
                mesh = CHILmesh(connectivity=conn, points=pts, grid_name=grid_name, compute_layers=False,
                                compute_adjacencies=False, build_spatial_indices=False)
                rec.mark("mesh constructed")
                out["elements"] = to_elements(mesh.connectivity_list)
            current = "P4"
            with rec.phase("P4", label="boundary block"):
                segs, present = _read_fort14_boundary_segments(lines, i)
                mesh.boundary_segments, mesh.boundaries_present = segs, present
                out["boundaries"] = to_boundaries(segs)
            current = "P5"
            with rec.phase("P5", label="vertex + centroid cKDTree"):
                mesh._build_spatial_indices()
            if queries is not None:
                current = "P5q"
                with rec.phase("P5q", label=f"nearest_vertices x {len(queries)}"):
                    out["queries"] = np.fromiter((mesh.nearest_vertices(q, k=1)[0] for q in queries),
                                                 dtype=np.int64, count=len(queries))
            current = "P6"
            with rec.phase("P6", label=f"adjacency ({args.variant})"):
                mesh._cpp_init = mesh._cpp_full_init()
                rec.mark("cpp full_init" if mesh._cpp_init is not None else "no cpp init")
                try:
                    mesh._build_adjacencies()
                finally:
                    mesh._cpp_init = None
            current = "P7"
            with rec.phase("P7", label="elem_quality (skew)"):
                quality, _, _ = mesh.elem_quality()
            out["extra"] = dict(adjacency_backend=getattr(mesh, "_adjacency_backend", None), n_edges=int(mesh.n_edges),
                                edge2vert_sha256=canonical.array_sha256(np.asarray(mesh.adjacencies["Edge2Vert"], dtype=np.int64)),
                                quality_sha256=canonical.array_sha256(np.asarray(quality, dtype=np.float64)))
        rec.end()
    except Exception as exc:  # recorded as a failed attempt with its phase
        return child.finish(rec, info, out, error=child.failure(exc, current))
    if args.variant in ("cpp", "python") and out["extra"]["adjacency_backend"] != args.variant:
        return child.finish(rec, info, out, error=dict(phase="P6", type="BackendMismatch",
                                                       message=f"adjacency ran on {out['extra']['adjacency_backend']}"))
    return child.finish(rec, info, out)


if __name__ == "__main__":
    sys.exit(main())
