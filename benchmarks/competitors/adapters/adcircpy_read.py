"""Standalone adapter: read a fort.14 with adcircpy and print one JSON line.

Run ONLY in a subprocess inside the adcircpy environment (see envs/). adcircpy is
GPL-licensed; this script is the only place it is imported, and CHILmesh never
imports this file. API call shape is unverified until research.md (T002/T005)
confirms it; a mismatch surfaces as a non-zero exit, recorded as ``failed``.
"""
import argparse
import json
import importlib.metadata
import sys
import time


def main() -> int:
    ap = argparse.ArgumentParser()
    ap.add_argument("--mesh", required=True)
    ap.add_argument("--fair", action="store_true", help="emit materialized fair-campaign evidence")
    ap.add_argument("--phase", action="store_true", help="MODE=phase: per-phase timestamps (see phase_main)")
    ap.add_argument("--queries", help="MODE=phase: ignored (adcircpy has no nearest-node query)")
    ap.add_argument("--variant", default="crs-none", choices=("crs-none", "crs-false"))
    ap.add_argument("--no-detail", action="store_true", help="MODE=phase: skip read_csv/CRS sub-boundary marks")
    args = ap.parse_args()

    if args.phase:
        return phase_main(args)

    import adcircpy

    if args.fair:
        from benchmarks.competitors.protocol import run_adapter, adcircpy_output
        return run_adapter("adcircpy", lambda: adcircpy.AdcircMesh.open(args.mesh, crs=None), extract=adcircpy_output)

    t0 = time.perf_counter()
    mesh = adcircpy.AdcircMesh.open(args.mesh, crs=None)
    parse_s = time.perf_counter() - t0
    n_nodes = len(mesh.coords) if hasattr(mesh, "coords") else None
    n_elems = len(mesh.elements.elements) if hasattr(mesh, "elements") and hasattr(mesh.elements, "elements") else None
    print(json.dumps({"tool": "adcircpy", "version": importlib.metadata.version("adcircpy"),
                      "parse_s": parse_s, "n_nodes": n_nodes, "n_elems": n_elems, "input_format": "fort.14"}))
    return 0


class _Timed:
    """Attribute proxy that stamps rec.mark() around one callable (observation only)."""

    def __init__(self, target, name, rec, counter):
        self._target, self._name, self._rec, self._counter = target, name, rec, counter

    def __getattr__(self, attr):
        value = getattr(self._target, attr)
        if attr != self._name:
            return value

        def wrapped(*a, **k):
            n = self._counter[attr] = self._counter.get(attr, 0) + 1
            self._rec.mark(f"{attr}#{n} enter")
            try:
                return value(*a, **k)
            finally:
                self._rec.mark(f"{attr}#{n} exit")
        return wrapped


def phase_main(args) -> int:
    """MODE=phase. P1 = AdcircMesh.open (fused: read + parse nodes, elements,
    boundaries + CRS title probe). P2-P4 convert adcircpy's frames to the
    canonical arrays inside the timer. P5-P7 have no adcircpy equivalent.

    Detail marks wrap ``pandas.read_csv`` and ``CRS.from_user_input`` as seen
    by adcircpy's grd parser (direct timestamps; nothing is subtracted).
    """
    import numpy as np
    import adcircpy
    from adcircpy.mesh.parsers import grd as grd_parser
    from benchmarks.competitors.protocol import PhaseRecorder
    from benchmarks.competitors.phase import canonical, child

    crs = None if args.variant == "crs-none" else False
    info = child.meta("adcircpy", importlib.metadata.version("adcircpy"), args.variant, crs_argument=repr(crs),
                      pandas=importlib.metadata.version("pandas"), pyproj=importlib.metadata.version("pyproj"))
    rec = PhaseRecorder("adcircpy")
    counter = {}
    if not args.no_detail:
        grd_parser.pandas = _Timed(grd_parser.pandas, "read_csv", rec, counter)
        grd_parser.CRS = _Timed(grd_parser.CRS, "from_user_input", rec, counter)
    out, current = {}, "READY"
    rec.ready()
    rec.start()
    try:
        current = "P1"
        with rec.phase("P1", label=f"AdcircMesh.open(path, crs={crs!r})", fused=("P1", "P2", "P3", "P4")):
            mesh = adcircpy.AdcircMesh.open(args.mesh, crs=crs)
        current = "P2"
        with rec.phase("P2", label="nodes frame -> float64 (N, 3); depth = -value_1"):
            frame = mesh.nodes
            index = frame.index
            nodes = np.empty((len(frame), 3), dtype=np.float64)
            nodes[:, 0] = frame["x"].to_numpy(dtype=np.float64)
            nodes[:, 1] = frame["y"].to_numpy(dtype=np.float64)
            nodes[:, 2] = -frame["value_1"].to_numpy(dtype=np.float64)
            out["nodes"] = nodes
        current = "P3"
        with rec.phase("P3", label="elements frame -> int64 (E, 4) row offsets"):
            el = mesh.elements.elements
            arity = el["n"].to_numpy(dtype=np.int64)
            if arity.min() < 3 or arity.max() > 4:
                raise ValueError("element arity outside 3..4")
            ids = np.full((len(el), 4), -1, dtype=np.int64)
            for k in range(4):
                col = el[f"node_{k + 1}"].to_numpy(dtype=np.float64)
                mask = ~np.isnan(col)
                ids[mask, k] = col[mask].astype(np.int64)
            elements = np.full_like(ids, -1)
            used = ids >= 0
            rows = index.get_indexer(ids[used])
            if (rows < 0).any():
                raise ValueError("element references unknown node id")
            elements[used] = rows
            out["elements"] = elements
        current = "P4"
        with rec.phase("P4", label="boundaries dict -> canonical row offsets"):
            data = mesh.boundaries.to_dict()

            def to_rows(node_ids):
                r = index.get_indexer(np.asarray([int(v) for v in node_ids], dtype=np.int64))
                if (r < 0).any():
                    raise ValueError("boundary references unknown node id")
                return r
            opens = [to_rows(b["node_id"]) for b in data.get(None, [])]
            lands = [(int(t), to_rows(b["node_id"])) for t in sorted((t for t in data if t is not None), key=int)
                     for b in data[t]]
            out["boundaries"] = canonical.boundary_array(opens, lands)
        rec.end()
    except Exception as exc:
        return child.finish(rec, info, out, error=child.failure(exc, current))
    reason = "adcircpy 1.2.7 exposes no spatial index or nearest-node query"
    rec.no_equivalent("P5", reason)
    rec.no_equivalent("P5q", reason)
    rec.no_equivalent("P6", "chilmesh C++ vs Python only")
    rec.no_equivalent("P7", "chilmesh only")
    out["extra"] = dict(detail_calls=counter, description=mesh.description, crs=str(mesh.crs))
    return child.finish(rec, info, out)


if __name__ == "__main__":
    sys.exit(main())
