#!/usr/bin/env python3
"""Download SHA-256-pinned real ADCIRC/SMS files and parse them with chilmesh readers.

Usage: python scripts/check_adcirc_testsuite.py [--stage B1|B2|B3|B4|B5|all] [--cache DIR]

Exit 0 only when every selected manifest entry downloads, is not a Git LFS
pointer, matches its sha256, and parses with the reader registered for its
format. Downloaded files are data only and are never executed.
"""
from __future__ import annotations

import argparse
import hashlib
import json
import sys
import urllib.request
from pathlib import Path

ROOT = Path(__file__).resolve().parent.parent
MANIFEST = Path(__file__).resolve().parent / "adcirc_testsuite_manifest.json"
LFS_HEAD = b"version https://git-lfs.github.com/spec/"


def _read_2dm(path: Path) -> str:
    from chilmesh import CHILmesh
    m = CHILmesh.read_from_2dm(path, compute_layers=False)
    return f"{m.n_verts} nodes, {m.n_elems} elems, {len(m.boundary_segments)} nodestrings"


def _read_output(path: Path) -> str:
    from chilmesh import read_adcirc_output
    s = read_adcirc_output(path)
    if s.dropped_records:
        raise ValueError(f"{s.dropped_records} record(s) dropped (truncated file)")
    return f"{s.kind} {s.location} {s.values.shape}, t=[{s.times[0]:g}..{s.times[-1]:g}]"


def _read_output_nc(path: Path) -> str:
    from chilmesh import read_adcirc_output_nc
    s = read_adcirc_output_nc(path)
    return f"{s.kind} {s.location} {s.values.shape}, t=[{s.times[0]:g}..{s.times[-1]:g}]"


def _read_f19(path: Path) -> str:
    from chilmesh import read_fort19
    s = read_fort19(path)  # no mesh: flat series
    return f"dt={s.time_increment:g}, {s.values.size} values"


def _read_f20(path: Path) -> str:
    from chilmesh import read_fort20
    s = read_fort20(path)
    return f"dt={s.time_increment:g}, {s.values.size} values"


def _read_f22(nws: int):
    def reader(path: Path) -> str:
        from chilmesh import read_fort22_besttrack
        t = read_fort22_besttrack(path, nws=nws)
        return f"NWS {nws}: {len(t.records)} records, {t.records[0].time:%Y-%m-%d %H} .. {t.records[-1].time:%Y-%m-%d %H}"
    return reader


def _read_f22_fleet(path: Path) -> str:
    from chilmesh import read_fort22_fleet
    w = read_fort22_fleet(path, 2, 2)  # NWLAT, NWLON of the case's fort.15
    return f"NWS 3: {len(w.times)} records, {w.times[0]:08d} .. {w.times[-1]:08d}, max speed {w.speed.max():g}"


def _read_f22_owi(path: Path) -> str:
    from chilmesh import read_fort22_owi
    c = read_fort22_owi(path)
    return f"NWS 12: {c.n_sets} set(s), {c.blank_snaps} blank, x{c.wind_multiplier:g}, {c.file_pairs}"


def _read_f15(path: Path) -> str:
    """Parse through CORI, then edit RNDAY and compare all other lines."""
    from chilmesh import edit_fort15, read_fort15
    f = read_fort15(path, deep=True)
    if f.cori is None:
        raise ValueError("the parse stopped before CORI")
    out = path.with_name(path.name + ".edited")
    try:
        edit_fort15(path, out, rnday=f.rnday + 1.0)
        old, new = f.raw_text.split("\n"), read_fort15(out).raw_text.split("\n")
        changed = [i for i, (a, b) in enumerate(zip(old, new)) if a != b]
        if len(old) != len(new) or len(changed) != 1 or read_fort15(out, deep=True).rnday != f.rnday + 1.0:
            raise ValueError(f"the RNDAY edit changed lines {changed}")
    finally:
        out.unlink(missing_ok=True)
    return f"NWS {f.nws}, RNDAY {f.rnday:g} on line {changed[0] + 1}, H0 {f.h0:g}, CORI {f.cori:g}"


def _read_owi_file(path: Path) -> str:
    from chilmesh import read_owi
    snaps = read_owi(path)
    s = snaps[0]
    kind = "pressure" if s.values is not None else "wind"
    return f"{kind}, {len(snaps)} snapshots, grid {s.ilat}x{s.ilon}"


def _read_f24(path: Path) -> str:
    from chilmesh import read_fort24
    c = read_fort24(path)
    return f"{len(c)} constituent(s) [{', '.join(x.name for x in c)}], {c[0].amp.size} nodes"


def _read_hotstart(path: Path, entry: dict) -> str:
    """Parse a hot start file and compare it with the entry's ``expect`` block.

    ``expect`` holds NP and NE from the case's fort.14 and the time and
    iteration from its fort.15 (NHSINC x DTDP), so a reader that misplaces a
    header field fails here even when the file size happens to fit.
    """
    from types import SimpleNamespace

    import numpy as np
    from chilmesh import read_hotstart
    x = entry["expect"]
    hs = read_hotstart(path, mesh=SimpleNamespace(n_verts=x["np"], n_elems=x["ne"]))
    got = {"np": hs.n_nodes, "ne": hs.n_elems, "time": hs.time, "iths": hs.iths,
           "imhs": hs.imhs, "harmonic": hs.harmonic is not None,
           "radiation_stress": hs.radiation_stress is not None}
    bad = {k: (got[k], v) for k, v in x.items() if got[k] != v}
    if bad:
        raise ValueError(f"header differs from the case (got, expected): {bad}")
    for name in ("eta1", "eta2", "uu2", "vv2"):
        a = getattr(hs, name)
        if a.shape != (hs.n_nodes,) or not np.isfinite(a).all() or np.abs(a).max() > 100.0:
            raise ValueError(f"{name} is not a finite, plausible nodal array")
    if not (np.isin(hs.nodecode, (0, 1)).all() and np.isin(hs.noff, (0, 1)).all()):
        raise ValueError("NODECODE or NOFF holds a value other than 0 or 1")
    extra = ""
    if hs.harmonic is not None:
        h = hs.harmonic
        if not np.isfinite(h.lhs).all() or h.itud != hs.iths:
            raise ValueError("harmonic block is not consistent with the header")
        extra = f", harmonic {h.names} mm={h.mm}"
    if hs.radiation_stress is not None:
        extra += f", {len(hs.radiation_stress)} radiation stress arrays"
    return (f"{hs.form} IMHS={hs.imhs} t={hs.time:g} it={hs.iths} NP={hs.n_nodes} "
            f"NE={hs.n_elems}, eta2=[{hs.eta2.min():.4g}..{hs.eta2.max():.4g}]{extra}")


_read_hotstart.wants_entry = True

_B2_ASCII = ["fort.61", "fort.62", "fort.63", "fort.64", "maxele.63", "maxvel.63"]

# format -> reader(path) -> description; raises on parse failure.
READERS = {"2dm": _read_2dm}
READERS.update({f: _read_output for f in _B2_ASCII})
READERS.update({
    "fort.19": _read_f19, "fort.20": _read_f20,
    "fort.22": _read_f22(8), "fort.22.nws20": _read_f22(20),
    "fort.22.nws3": _read_f22_fleet, "fort.22.nws12": _read_f22_owi, "fort.15": _read_f15,
    "fort.221": _read_owi_file, "fort.222": _read_owi_file, "fort.24": _read_f24,
})
READERS.update({f + ".nc": _read_output_nc for f in _B2_ASCII})
READERS.update({f: _read_hotstart for f in ("fort.67", "fort.68", "fort.67.nc", "fort.68.nc")})


def _fetch(url: str, dest: Path) -> None:
    req = urllib.request.Request(url, headers={"User-Agent": "chilmesh-adcirc-gate/1"})
    with urllib.request.urlopen(req, timeout=120) as r, open(dest, "wb") as f:
        while chunk := r.read(1 << 20):
            f.write(chunk)


def check_entry(e: dict, cache: Path) -> str | None:
    """Return None on success or a failure message."""
    dest = cache / e["name"]
    try:
        if not dest.exists():
            _fetch(e["url"], dest)
        data = dest.read_bytes()
    except Exception as exc:  # network / IO
        return f"download failed: {exc}"
    if data.startswith(LFS_HEAD):
        dest.unlink()
        return "file is a Git LFS pointer (use the media.githubusercontent.com URL)"
    digest = hashlib.sha256(data).hexdigest()
    if digest != e["sha256"]:
        dest.unlink()
        return f"sha256 mismatch: expected {e['sha256']} got {digest}"
    if e.get("size") is not None and len(data) != e["size"]:
        return f"size mismatch: expected {e['size']} got {len(data)}"
    reader = READERS.get(e["format"])
    if reader is None:
        return f"no reader registered for format {e['format']!r}"
    try:
        info = reader(dest, e) if getattr(reader, "wants_entry", False) else reader(dest)
    except Exception as exc:
        return f"parse failed: {type(exc).__name__}: {exc}"
    print(f"  parsed: {info}")
    return None


def main(argv=None) -> int:
    ap = argparse.ArgumentParser(description=__doc__.splitlines()[0])
    ap.add_argument("--stage", default="all", choices=["B1", "B2", "B3", "B4", "B5", "all"])
    ap.add_argument("--cache", type=Path, default=ROOT / ".adcirc_testsuite")
    args = ap.parse_args(argv)
    entries = json.loads(MANIFEST.read_text())["entries"]
    if args.stage != "all":
        entries = [e for e in entries if e["stage"] == args.stage]
    args.cache.mkdir(parents=True, exist_ok=True)
    failures = 0
    for e in entries:
        print(f"[{e['stage']}] {e['name']} ({e['format']})")
        err = check_entry(e, args.cache)
        if err:
            failures += 1
            print(f"  FAIL: {err}")
        else:
            print("  PASS")
    print(f"{len(entries) - failures}/{len(entries)} passed")
    return 1 if failures else 0


if __name__ == "__main__":
    sys.exit(main())
