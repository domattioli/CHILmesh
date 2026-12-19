"""Shared child-side helpers for phase adapters (numpy + stdlib; no tool imports)."""
from __future__ import annotations

import argparse
import json
import os
import sys
import traceback

import numpy as np

import benchmarks.competitors.protocol as protocol
from benchmarks.competitors.phase import canonical


def parser(description):
    ap = argparse.ArgumentParser(description=description)
    ap.add_argument("--mesh", required=True)
    ap.add_argument("--queries", help=".npy (Q, 2) float64 query points")
    ap.add_argument("--variant", default="default")
    return ap


def load_queries(path):
    return None if not path else np.load(path, allow_pickle=False)


def meta(tool, version, variant, **extra):
    return dict(tool=tool, version=version, variant=variant, pid=os.getpid(), python=sys.version.split()[0],
                executable=sys.executable, numpy=np.__version__,
                affinity=sorted(os.sched_getaffinity(0)) if hasattr(os, "sched_getaffinity") else None,
                threads={k: os.environ.get(k) for k in ("OMP_NUM_THREADS", "OPENBLAS_NUM_THREADS", "MKL_NUM_THREADS", "NUMEXPR_NUM_THREADS")},
                **extra)


def finish(rec, info, out, error=None):
    """Called after END (or on failure). Hash outside the timed region; print one JSON line."""
    result = dict(meta=info, status="ok")
    if error is not None:
        result.update(status="failed", error=error)
        if "START" in rec.events and "END" not in rec.events:
            rec.end()
        try:
            result["record"] = rec.record()
        except protocol.ProtocolError as exc:
            result["record_error"] = str(exc)
            result["partial_phases"] = rec.phases
    else:
        result["record"] = rec.record()
        canonical.check_types(out["nodes"], out["elements"], out["boundaries"])
        result["hashes"] = canonical.hashes(out["nodes"], out["elements"], out["boundaries"], out.get("queries"))
        result["counts"] = dict(n_nodes=int(out["nodes"].shape[0]), n_elems=int(out["elements"].shape[0]))
        result["extra"] = out.get("extra", {})
    sys.stdout.write(json.dumps(result, allow_nan=False, default=_default) + "\n")
    sys.stdout.flush()
    return 0 if error is None else 3


def failure(exc, phase):
    return dict(phase=phase, type=type(exc).__name__, message=str(exc)[:500],
                traceback=traceback.format_exc(limit=6)[-2000:])


def _default(o):
    if isinstance(o, (np.integer,)):
        return int(o)
    if isinstance(o, (np.floating,)):
        return float(o)
    raise TypeError(type(o))
