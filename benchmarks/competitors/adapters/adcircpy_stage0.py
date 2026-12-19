"""Stage 0 adcircpy probe child. GPL: imported only in this subprocess.

One process opens a sequence of meshes and prints one JSON line with, per open:
open() wall, /proc/self/io and getrusage deltas, CRS-probe call time (direct
enter/exit timestamps), optional forced materialisation (canonical arrays, as
in the phase adapter) and optional cProfile top-15 by cumulative time.

    python adcircpy_stage0.py --mesh A.14 --mesh B.14 [--repeat 6] [--crs none|false]
           [--materialize] [--profile 0,2] [--marker]

``--marker`` writes STAGE0-OPEN-<k>-START/END to fd 2 so an strace log can be
cut to exactly one open() call.
"""
import argparse
import cProfile
import io
import json
import os
import pstats
import sys
import time


def _io():
    out = {}
    try:
        with open("/proc/self/io") as stream:
            for line in stream:
                k, _, v = line.partition(":")
                out[k] = int(v)
    except OSError:
        pass
    return out


def _ru():
    import resource
    r = resource.getrusage(resource.RUSAGE_SELF)
    return dict(user_s=r.ru_utime, sys_s=r.ru_stime, minflt=r.ru_minflt, majflt=r.ru_majflt,
                nvcsw=r.ru_nvcsw, nivcsw=r.ru_nivcsw)


def _delta(a, b):
    return {k: b[k] - a[k] for k in a if k in b}


def materialise(mesh):
    import numpy as np
    frame = mesh.nodes
    index = frame.index
    nodes = np.empty((len(frame), 3))
    nodes[:, 0], nodes[:, 1], nodes[:, 2] = frame["x"].to_numpy(), frame["y"].to_numpy(), -frame["value_1"].to_numpy()
    el = mesh.elements.elements
    ids = np.full((len(el), 4), -1, dtype=np.int64)
    for k in range(4):
        col = el[f"node_{k + 1}"].to_numpy(dtype=float)
        m = ~np.isnan(col)
        ids[m, k] = col[m].astype(np.int64)
    rows = np.full_like(ids, -1)
    rows[ids >= 0] = index.get_indexer(ids[ids >= 0])
    data = mesh.boundaries.to_dict()
    total = 0
    for t, segs in data.items():
        for b in segs:
            total += len(index.get_indexer([int(v) for v in b["node_id"]]))
    return int(nodes.shape[0]), int(rows.shape[0]), total


def main():
    ap = argparse.ArgumentParser()
    ap.add_argument("--mesh", action="append", required=True)
    ap.add_argument("--repeat", type=int, default=1)
    ap.add_argument("--crs", choices=("none", "false"), default="none")
    ap.add_argument("--materialize", action="store_true")
    ap.add_argument("--profile", default="", help="comma-separated open indices to cProfile")
    ap.add_argument("--marker", action="store_true")
    args = ap.parse_args()
    t0 = time.perf_counter_ns()
    import adcircpy
    from adcircpy.mesh.parsers import grd as grd_parser
    import_ns = time.perf_counter_ns() - t0
    crs = None if args.crs == "none" else False
    profile_at = {int(x) for x in args.profile.split(",") if x}
    crs_calls = []
    real_from = grd_parser.CRS.from_user_input

    class CRSProxy:
        def __getattr__(self, name):
            return getattr(real_from.__self__ if hasattr(real_from, "__self__") else None, name)

        @staticmethod
        def from_user_input(*a, **k):
            s = time.perf_counter_ns()
            try:
                return real_from(*a, **k)
            finally:
                crs_calls.append((a[0] if a else None, time.perf_counter_ns() - s))

    grd_parser.CRS = CRSProxy
    opens = []
    k = 0
    for _ in range(args.repeat):
        for path in args.mesh:
            entry = dict(index=k, mesh=os.path.basename(path))
            crs_calls.clear()
            prof = cProfile.Profile() if k in profile_at else None
            io0, ru0 = _io(), _ru()
            if args.marker:
                os.write(2, f"STAGE0-OPEN-{k}-START\n".encode())
            s = time.perf_counter_ns()
            if prof:
                prof.enable()
            mesh = adcircpy.AdcircMesh.open(path, crs=crs)
            if prof:
                prof.disable()
            entry["open_ns"] = time.perf_counter_ns() - s
            if args.marker:
                os.write(2, f"STAGE0-OPEN-{k}-END\n".encode())
            entry["io"], entry["rusage"] = _delta(io0, _io()), _delta(ru0, _ru())
            entry["crs_calls"] = [dict(token=t, ns=ns) for t, ns in crs_calls]
            entry["crs_total_ns"] = sum(ns for _, ns in crs_calls)
            if prof:
                buf = io.StringIO()
                pstats.Stats(prof, stream=buf).sort_stats("cumulative").print_stats(15)
                entry["profile_top15"] = buf.getvalue()
            if args.materialize:
                s = time.perf_counter_ns()
                entry["materialised"] = materialise(mesh)
                entry["materialise_ns"] = time.perf_counter_ns() - s
                s = time.perf_counter_ns()
                materialise(mesh)
                entry["rematerialise_ns"] = time.perf_counter_ns() - s
            opens.append(entry)
            k += 1
            del mesh
    print(json.dumps(dict(import_ns=import_ns, crs=args.crs, opens=opens,
                          versions={m: __import__("importlib.metadata").metadata.version(m) for m in ("adcircpy", "pandas", "pyproj", "numpy")})))
    return 0


if __name__ == "__main__":
    sys.exit(main())
