"""Time each fort.14 pipeline stage on one mesh (median of N, no cProfile).

Usage: PYTHONPATH=src python benchmarks/perf_stages.py MESH.14 [--runs 5]

Stages: read (parse only), adjacency (build + validate), peel,
quality_<metric> (three metrics), write_fort14, plot (wireframe + savefig,
Agg, dpi 100). Each run gets a fresh mesh; setup is not timed.
"""
from __future__ import annotations

import argparse
import gc
import os
import statistics
import sys
import tempfile
import time
from pathlib import Path

import matplotlib

matplotlib.use("Agg")
import matplotlib.pyplot as plt  # noqa: E402
import numpy as np  # noqa: E402

from chilmesh import CHILmesh  # noqa: E402

_live = sys.modules["chilmesh.CHILmesh"]
METRICS = ("aspect_ratio", "min_angle", "max_angle")


def _fresh(path):
    return CHILmesh.read_from_fort14(path, compute_layers=False, compute_adjacencies=False)


def _timed(fn):
    gc.collect()
    gc.disable()
    try:
        t = time.perf_counter()
        fn()
        return time.perf_counter() - t
    finally:
        gc.enable()


def stage_read(path, lines):
    n_elems, n_verts = (int(t) for t in lines[1].split()[:2])
    ids: list = []
    eids: list = []

    def run():
        _, i = _live._read_fort14_points(lines, 2, n_verts, ids)
        nid = np.fromiter(map(int, ids), np.int64, len(ids))
        _, _, pos = _live._plan_ids(nid, "fort.14")
        _live._read_fort14_connectivity(lines, i, n_elems, n_verts, pos, eids)

    return _timed(run)


def stage_adjacency(path):
    m = _fresh(path)
    return _timed(lambda: m._build_adjacencies(True))


def stage_peel(path):
    m = _fresh(path)
    m._build_adjacencies(True)
    return _timed(m._peel)


def stage_quality(path, metric):
    m = _fresh(path)
    return _timed(lambda: m.element_quality(metric))


def stage_write(path):
    m = _fresh(path)
    m._build_adjacencies(False)
    with tempfile.TemporaryDirectory() as d:
        out = os.path.join(d, "out.14")
        return _timed(lambda: m.write_to_fort14(out))


def stage_plot(path):
    m = _fresh(path)
    m._build_adjacencies(False)
    with tempfile.TemporaryDirectory() as d:
        out = os.path.join(d, "out.png")

        def run():
            fig, _ = m.plot()
            fig.savefig(out, dpi=100)
            plt.close(fig)

        return _timed(run)


def main(argv=None):
    ap = argparse.ArgumentParser(description=__doc__.splitlines()[0])
    ap.add_argument("mesh", type=Path, help="path to a fort.14 file")
    ap.add_argument("--runs", type=int, default=5)
    a = ap.parse_args(argv)
    lines = a.mesh.read_text(encoding="utf-8").splitlines(keepends=True)
    stages = [("read_parse", lambda: stage_read(a.mesh, lines)),
              ("adjacency+validate", lambda: stage_adjacency(a.mesh)),
              ("peel", lambda: stage_peel(a.mesh))]
    stages += [(f"quality_{k}", (lambda k=k: stage_quality(a.mesh, k))) for k in METRICS]
    stages += [("write_fort14", lambda: stage_write(a.mesh)),
               ("plot+savefig", lambda: stage_plot(a.mesh))]
    import platform
    import chilmesh
    m = _fresh(a.mesh)
    print(f"python {platform.python_version()}, numpy {np.__version__}, "
          f"backend_info {chilmesh.backend_info()}")
    print(f"{a.mesh.name}: {m.n_verts} verts, {m.n_elems} elems, median of {a.runs}")
    print(f"{'stage':<22}{'median_s':>10}{'min_s':>10}{'max_s':>10}")
    for name, fn in stages:
        ts = [fn() for _ in range(a.runs)]
        print(f"{name:<22}{statistics.median(ts):>10.3f}{min(ts):>10.3f}{max(ts):>10.3f}", flush=True)


if __name__ == "__main__":
    main()
