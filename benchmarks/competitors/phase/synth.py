"""Deterministic synthetic fort.14 fixtures with independently computed hashes.

Every value comes from a splitmix64 stream implemented here in numpy integer
arithmetic, so a fixture is bit-identical across numpy versions. Coordinates
are written with ``%.10f`` and depth with ``%.6f``; the expected node array is
``float()`` of those exact strings (correctly rounded), never a reader's output.

Fixture families
----------------
* ``uniform_<size>``: square lattice, two CCW triangles per cell, node and
  element IDs 1..N in order, 1 open + 3 land boundary segments.
* ``irregular_100k``: same lattice, node IDs a sparse random subset of 1..3N
  written in shuffled row order, element IDs likewise, ~20% quads (mixed).
* ``bseg<k>_3k``: the 3k lattice with its perimeter cut into k segments.

Usage::

    python -m benchmarks.competitors.phase.synth --out DIR [--only NAME ...]
"""
from __future__ import annotations

import argparse
import hashlib
import json
import sys
from dataclasses import dataclass, asdict
from pathlib import Path

import numpy as np

from . import canonical

M64 = np.uint64(0xFFFFFFFFFFFFFFFF)
GOLDEN = np.uint64(0x9E3779B97F4A7C15)
N_QUERIES = 1000
H = 0.001  # lattice spacing (degrees-like)


@dataclass(frozen=True)
class Spec:
    name: str
    side: int
    family: str = "uniform"  # uniform | irregular | boundary
    n_segments: int = 4
    seed: int = 1

    @property
    def n_nodes(self):
        return self.side * self.side


# Nominal sizes 1k, 3k, 10k, 50k, 100k, 273k and 1M nodes (side**2).
UNIFORM = (("1k", 32), ("3k", 55), ("10k", 100), ("50k", 224), ("100k", 316), ("273k", 522), ("1m", 1000))
SPECS = tuple([Spec(f"uniform_{tag}", side) for tag, side in UNIFORM]
              + [Spec("irregular_100k", 316, family="irregular", seed=7)]
              + [Spec(f"bseg{k}_3k", 55, family="boundary", n_segments=k, seed=1) for k in (2, 16, 64)])
BY_NAME = {s.name: s for s in SPECS}


def splitmix64(seed: int, count: int, stream: int) -> np.ndarray:
    """``count`` uint64 values; ``stream`` separates independent uses."""
    with np.errstate(over="ignore"):
        base = np.uint64((seed * 0x100000001B3 + stream * 0xC2B2AE3D27D4EB4F) & 0xFFFFFFFFFFFFFFFF)
        z = base + (np.arange(1, count + 1, dtype=np.uint64) * GOLDEN)
        z = (z ^ (z >> np.uint64(30))) * np.uint64(0xBF58476D1CE4E5B9)
        z = (z ^ (z >> np.uint64(27))) * np.uint64(0x94D049BB133111EB)
        z = z ^ (z >> np.uint64(31))
    return z


def uniform01(seed, count, stream):
    return (splitmix64(seed, count, stream) >> np.uint64(11)).astype(np.float64) * (1.0 / 9007199254740992.0)


def permutation(seed, count, stream):
    return np.argsort(splitmix64(seed, count, stream), kind="stable")


def perimeter(side):
    """Lattice (i, j) ring, counter-clockwise from (0, 0)."""
    s = side - 1
    ring = [(i, 0) for i in range(side)] + [(s, j) for j in range(1, side)]
    ring += [(i, s) for i in range(s - 1, -1, -1)] + [(0, j) for j in range(s - 1, 0, -1)]
    return ring


def segments(side, k):
    """Split the closed perimeter into ``k`` chunks sharing endpoints.
    First max(1, k // 4) are open; the rest are land with ibtype 0, 20, 0, ..."""
    ring = perimeter(side)
    L = len(ring)
    cuts = [round(t * L / k) for t in range(k + 1)]
    out = []
    n_open = max(1, k // 4)
    for t in range(k):
        chunk = [ring[(c) % L] for c in range(cuts[t], cuts[t + 1] + 1)]
        kind = "open" if t < n_open else "land"
        ibtype = None if kind == "open" else (0, 20)[(t - n_open) % 2]
        out.append((kind, ibtype, chunk))
    return out


def build(spec: Spec, description=None):
    """Return (text, expected) where expected holds canonical arrays."""
    side, n = spec.side, spec.n_nodes
    ii, jj = np.meshgrid(np.arange(side), np.arange(side), indexing="xy")
    lattice_i, lattice_j = ii.ravel(), jj.ravel()  # lattice node k = j*side + i
    jit = (uniform01(spec.seed, 2 * n, 1).reshape(n, 2) - 0.5) * 0.1 * H
    x = -75.0 + lattice_i * H + jit[:, 0]
    y = 35.0 + lattice_j * H + jit[:, 1]
    depth = 10.0 + 25.0 * np.sin(lattice_i * 0.07) * np.cos(lattice_j * 0.05) - 3.0 * uniform01(spec.seed, n, 2)
    xs = ["%.10f" % v for v in x.tolist()]
    ys = ["%.10f" % v for v in y.tolist()]
    ds = ["%.6f" % v for v in depth.tolist()]

    irregular = spec.family == "irregular"
    if irregular:
        row_of_lattice = np.empty(n, dtype=np.int64)
        order = permutation(spec.seed, n, 3)  # file row r holds lattice node order[r]
        row_of_lattice[order] = np.arange(n)
        node_ids = np.sort(permutation(spec.seed, 3 * n, 4)[:n] + 1)
        node_ids = node_ids[permutation(spec.seed, n, 5)]  # non-monotone, gapped
    else:
        order = np.arange(n)
        row_of_lattice = order
        node_ids = np.arange(1, n + 1)

    def L(i, j):
        return j * side + i

    elems = []  # lattice-node tuples, CCW
    quad_mask = None
    if irregular:
        quad_mask = (uniform01(spec.seed, (side - 1) ** 2, 6) < 0.2)
    c = 0
    for j in range(side - 1):
        for i in range(side - 1):
            a, b, cc, d = L(i, j), L(i + 1, j), L(i + 1, j + 1), L(i, j + 1)
            if quad_mask is not None and quad_mask[c]:
                elems.append((a, b, cc, d))
            else:
                elems.append((a, b, cc))
                elems.append((a, cc, d))
            c += 1
    n_elems = len(elems)
    if irregular:
        eorder = permutation(spec.seed, n_elems, 7)
        elem_ids = np.sort(permutation(spec.seed, 2 * n_elems, 8)[:n_elems] + 1)
        elem_ids = elem_ids[permutation(spec.seed, n_elems, 9)]
    else:
        eorder = np.arange(n_elems)
        elem_ids = np.arange(1, n_elems + 1)

    desc = description or f"CHILmesh phase fixture {spec.name}"
    out = [desc, f"{n_elems} {n}"]
    nodes = np.empty((n, 3), dtype=np.float64)
    for r in range(n):
        k = int(order[r])
        out.append(f"{int(node_ids[r])} {xs[k]} {ys[k]} {ds[k]}")
        nodes[r] = (float(xs[k]), float(ys[k]), float(ds[k]))
    elements = np.full((n_elems, 4), -1, dtype=np.int64)
    for r in range(n_elems):
        e = elems[int(eorder[r])]
        rows = [int(row_of_lattice[v]) for v in e]
        elements[r, :len(rows)] = rows
        out.append(f"{int(elem_ids[r])} {len(e)} " + " ".join(str(int(node_ids[q])) for q in rows))

    segs = segments(side, spec.n_segments)
    opens = [s for s in segs if s[0] == "open"]
    lands = [s for s in segs if s[0] == "land"]
    out += [str(len(opens)), str(sum(len(s[2]) for s in opens))]
    open_rows = []
    for _, _, chunk in opens:
        rows = [int(row_of_lattice[L(i, j)]) for i, j in chunk]
        open_rows.append(rows)
        out.append(str(len(rows)))
        out += [str(int(node_ids[q])) for q in rows]
    out += [str(len(lands)), str(sum(len(s[2]) for s in lands))]
    land_rows = []
    for _, ibtype, chunk in lands:
        rows = [int(row_of_lattice[L(i, j)]) for i, j in chunk]
        land_rows.append((ibtype, rows))
        out.append(f"{len(rows)} {ibtype}")
        out += [str(int(node_ids[q])) for q in rows]
    text = "\n".join(out) + "\n"

    # Queries: lattice node + offset within 0.3 H; expected = exact argmin over the
    # 3x3 lattice neighbourhood (complete: jitter <= 0.05 H), lowest row on ties.
    q_lat = (uniform01(spec.seed, N_QUERIES, 10) * n).astype(np.int64)
    off = (uniform01(spec.seed, 2 * N_QUERIES, 11).reshape(N_QUERIES, 2) - 0.5) * 0.6 * H
    qi, qj = lattice_i[q_lat], lattice_j[q_lat]
    base_rows = row_of_lattice[q_lat]
    queries = nodes[base_rows, :2] + off
    expected_q = np.empty(N_QUERIES, dtype=np.int64)
    for t in range(N_QUERIES):
        best = None
        for dj in (-1, 0, 1):
            for di in (-1, 0, 1):
                i2, j2 = qi[t] + di, qj[t] + dj
                if 0 <= i2 < side and 0 <= j2 < side:
                    r = int(row_of_lattice[L(i2, j2)])
                    dx, dy = queries[t, 0] - nodes[r, 0], queries[t, 1] - nodes[r, 1]
                    key = (dx * dx + dy * dy, r)
                    if best is None or key < best:
                        best = key
        expected_q[t] = best[1]
    expected = dict(nodes=nodes, elements=elements,
                    boundaries=canonical.boundary_array(open_rows, land_rows),
                    queries=expected_q, query_points=queries)
    return text, expected


def write(spec: Spec, out_dir, description=None) -> dict:
    """Write ``<name>.14`` and ``<name>.queries.npy``; return a manifest entry."""
    out_dir = Path(out_dir)
    out_dir.mkdir(parents=True, exist_ok=True)
    text, exp = build(spec, description)
    path = out_dir / f"{spec.name}.14"
    data = text.encode()
    path.write_bytes(data)
    qpath = out_dir / f"{spec.name}.queries.npy"
    np.save(qpath, exp["query_points"], allow_pickle=False)
    n_elems, n_nodes = map(int, text.split("\n", 2)[1].split())
    return dict(name=spec.name, family=spec.family, spec=asdict(spec), path=str(path), queries_path=str(qpath),
                n_nodes=n_nodes, n_elems=n_elems, n_segments=spec.n_segments,
                file_sha256=hashlib.sha256(data).hexdigest(), file_bytes=len(data),
                expected=canonical.hashes(exp["nodes"], exp["elements"], exp["boundaries"], exp["queries"]))


EXPECTED_PATH = Path(__file__).with_name("fixtures_expected.json")


def committed_expected() -> dict:
    return json.loads(EXPECTED_PATH.read_text())


def main(argv=None):
    ap = argparse.ArgumentParser(description=__doc__.splitlines()[0])
    ap.add_argument("--out", required=True)
    ap.add_argument("--only", action="append")
    ap.add_argument("--write-expected", action="store_true", help="rewrite fixtures_expected.json (maintainers)")
    args = ap.parse_args(argv)
    specs = [BY_NAME[n] for n in args.only] if args.only else list(SPECS)
    entries = [write(s, args.out) for s in specs]
    committed = committed_expected() if EXPECTED_PATH.exists() else {}
    bad = [e["name"] for e in entries if e["name"] in committed and
           (committed[e["name"]]["file_sha256"] != e["file_sha256"] or committed[e["name"]]["expected"] != e["expected"])]
    if args.write_expected:
        committed.update({e["name"]: {k: e[k] for k in ("file_sha256", "file_bytes", "n_nodes", "n_elems", "n_segments", "family", "expected")}
                          for e in entries})
        EXPECTED_PATH.write_text(json.dumps(committed, indent=1, sort_keys=True) + "\n")
    print(json.dumps([{k: e[k] for k in ("name", "n_nodes", "n_elems", "file_bytes")} for e in entries]))
    if bad and not args.write_expected:
        print(f"fixture drift from committed hashes: {bad}", file=sys.stderr)
        return 1
    return 0


if __name__ == "__main__":
    sys.exit(main())
