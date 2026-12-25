"""Synthetic ADCIRC-format writers for tests (skeleton; extended in Stage B2/B3)."""
from __future__ import annotations

from pathlib import Path


def write_text(path: Path, lines: list[str]) -> Path:
    """Write ``lines`` to ``path`` with LF endings and return the path."""
    path.write_text("\n".join(lines) + "\n", encoding="utf-8")
    return path


# --------------------------------------------------------------------------
# Stage B2: ADCIRC output files (fort.61/62/63/64, maxele.63, maxvel.63, .nc)
# --------------------------------------------------------------------------
import numpy as np

FILL = -99999.0


def _fmt_rec(i: int, row) -> str:
    return f"{i:10d}" + "".join(f" {v:20.10E}" for v in row)


def write_output_ascii(path, times, values, *, sparse: bool = False,
                       iterations=None, dt: float = 1.0, nspool: int = 1,
                       defval: float = FILL, header: str = "synthetic ADCIRC output") -> Path:
    """Write a global or station output file in ADCIRC ASCII layout.

    ``values`` has shape ``(nt, n)`` (scalar, IRTYPE 1) or ``(nt, n, 2)``
    (vector, IRTYPE 2). Station files use the same layout (``n`` = stations).
    NaN or ``defval`` entries are written as ``defval`` in full form and
    omitted in sparse form (header ``TIME IT NNONDEF DEFVAL``).
    """
    values = np.asarray(values, dtype=float)
    nt, n = values.shape[:2]
    irtype = 2 if values.ndim == 3 else 1
    if iterations is None:
        iterations = [(k + 1) * nspool for k in range(nt)]
    out = [header, f"{nt:10d} {n:10d} {dt:16.7E} {nspool:5d} {irtype:5d} FileFmtVersion: 1050624"]
    for k in range(nt):
        v = values[k].reshape(n, -1)
        bad = np.isnan(v).any(axis=1) | (v == defval).any(axis=1)
        if sparse:
            idx = np.nonzero(~bad)[0]
            out.append(f"{float(times[k]):20.10E} {int(iterations[k]):10d} {len(idx):10d} {defval:16.7E}")
        else:
            idx = np.arange(n)
            out.append(f"{float(times[k]):20.10E} {int(iterations[k]):10d}")
        for i in idx:
            row = np.full(v.shape[1], defval) if bad[i] else v[i]
            out.append(_fmt_rec(int(i) + 1, row))
    return write_text(Path(path), out)


def write_max_ascii(path, max_values, time_of_max, *, t_end: float = 100.0) -> Path:
    """Write a maxele.63 / maxvel.63 style file: two data sets (max, time of max)."""
    vals = np.vstack([np.asarray(max_values, float), np.asarray(time_of_max, float)])
    return write_output_ascii(path, [t_end, t_end], vals, iterations=[7, 7], dt=1.0, nspool=1)


def truncate_lines(path, drop: int) -> Path:
    """Remove the last ``drop`` lines of a text file (simulates an interrupted run)."""
    p = Path(path)
    lines = p.read_text().splitlines()
    p.write_text("\n".join(lines[: len(lines) - drop]) + "\n")
    return p


def write_output_nc(path, times, values, *, variable: str = "zeta", stations: bool = False) -> Path:
    """Write a minimal NetCDF output file (needs netCDF4; imported here, not at module load).

    ``values`` shape ``(nt, n)`` for ``variable='zeta'``, or ``(nt, n, 2)`` for
    ``u-vel``/``v-vel``. For max files pass ``variable='zeta_max'`` (or
    ``'vel_max'``) with ``values`` shape ``(2, n)``: row 0 the maximum, row 1 the
    time of maximum. NaN is stored as the ``_FillValue`` -99999.
    """
    import netCDF4
    values = np.asarray(values, dtype=float)
    dim = "station" if stations else "node"
    with netCDF4.Dataset(str(path), "w") as d:
        n = values.shape[1] if values.ndim >= 2 else values.shape[0]
        d.createDimension(dim, n)
        if variable in ("zeta_max", "vel_max"):
            d.createDimension("time", 1)
            t = d.createVariable("time", "f8", ("time",))
            t[:] = [times[0]]
            for name, row in ((variable, values[0]), ("time_of_" + variable, values[1])):
                v = d.createVariable(name, "f8", (dim,), fill_value=FILL)
                v[:] = np.ma.masked_invalid(row)
        else:
            d.createDimension("time", values.shape[0])
            t = d.createVariable("time", "f8", ("time",))
            t[:] = times
            if values.ndim == 3:
                for name, comp in (("u-vel", 0), ("v-vel", 1)):
                    v = d.createVariable(name, "f8", ("time", dim), fill_value=FILL)
                    v[:] = np.ma.masked_invalid(values[:, :, comp])
            else:
                v = d.createVariable(variable, "f8", ("time", dim), fill_value=FILL)
                v[:] = np.ma.masked_invalid(values)
        if stations:
            d.createDimension("namelen", 8)
            d.createVariable("station_name", "S1", (dim, "namelen"))
    return Path(path)


# --------------------------------------------------------------------------
# Stage B3: OWI grids, boundary forcing (fort.19/20), tidal load (fort.24)
# --------------------------------------------------------------------------
def write_owi_synth(path, snaps, *, wind: bool = False, start="2005082500", end="2005082506") -> Path:
    """Write an OWI WIN/PRE file from the format description.

    ``snaps`` is a list of ``(dt12, ilat, ilon, dx, dy, swlat, swlon, a, b)``
    where ``a`` (and ``b`` for wind) are ``(ilat, ilon)`` arrays.
    """
    lines = [f"{'Oceanweather WIN/PRE Format':<59}{start}     {end}"]
    for dt12, ilat, ilon, dx, dy, swlat, swlon, a, b in snaps:
        lines.append(f"iLat={ilat:4d}iLong={ilon:4d}DX={dx:6.4f}DY={dy:6.4f}"
                     f"SWLat={swlat:8.5f}SWLon={swlon:8.4f}DT={dt12}")
        blocks = [a, b] if wind else [a]
        for blk in blocks:
            flat = np.asarray(blk, float).ravel()
            for i in range(0, flat.size, 8):
                lines.append("".join(f"{v:10.4f}" for v in flat[i:i + 8]))
    return write_text(path, lines)


def write_forcing_synth(path, dt, flat_values, *, comments: bool = False) -> Path:
    """Write a fort.19/fort.20 style file: time increment, then one value per line."""
    suffix = "   ! note" if comments else ""
    lines = [f"{dt!r}{suffix}"] + [f"{float(v)!r}{suffix}" for v in flat_values]
    return write_text(path, lines)


def write_fort24_synth(path, consts) -> Path:
    """Write fort.24 from ``[(name, freq, amp_list, phase_list), ...]``."""
    lines = []
    for name, freq, amp, pha in consts:
        lines += [f"{name} SAL", f"{freq!r}", "1", name]
        lines += [f"{i + 1} \t{a:14.8f} {p:14.6f}" for i, (a, p) in enumerate(zip(amp, pha))]
    return write_text(path, lines)


# --------------------------------------------------------------------------
# Hot start files (fort.67/68 binary and .nc), issue #328
# --------------------------------------------------------------------------
import struct

HS_RS_NAMES = ("rsx1", "rsy1", "rsx2", "rsy2",
               "swan_rsx1", "swan_rsy1", "swan_rsx2", "swan_rsy2")
HS_COUNTER_SLOTS = {"nscoue": 1, "nscouv": 3, "nscouc": 5, "nscoum": 8,
                    "nscouge": 10, "nscougv": 12, "nscougc": 14, "nscougw": 17}


def hotstart_state(n_nodes: int = 7, n_elems: int = 5, *, imhs: int = 0, seed: int = 0) -> dict:
    """Return a dict of distinct, reproducible hot start fields."""
    r = np.random.default_rng(seed)
    st = dict(imhs=imhs, time=4321.5, iths=86, n_nodes=n_nodes, n_elems=n_elems,
              eta1=r.normal(size=n_nodes), eta2=r.normal(size=n_nodes),
              eta_disc=np.full(n_nodes, FILL), uu2=r.normal(size=n_nodes),
              vv2=r.normal(size=n_nodes), nodecode=r.integers(0, 2, n_nodes),
              noff=r.integers(0, 2, n_elems),
              counters={k: i + 3 for i, k in enumerate(HS_COUNTER_SLOTS)})
    if imhs == 10:
        st["ch1"] = r.normal(size=n_nodes)
    return st


def hotstart_harmonic(n_nodes: int, *, nstae: int = 2, nstav: int = 3, nfreq: int = 2,
                      nf: int = 1, flags=(1, 1, 1, 1), means: bool = False, seed: int = 1) -> dict:
    """Return harmonic analysis fields for :func:`write_hotstart_binary`."""
    r = np.random.default_rng(seed)
    mm, nc = 2 * nfreq + nf, nfreq + nf
    nhase, nhasv, nhage, nhagv = flags
    ha = dict(icha=4, nz=1 - nf, nf=nf, mm=mm, nstae=nstae, nstav=nstav, nhase=nhase,
              nhasv=nhasv, nhage=nhage, nhagv=nhagv, icall=17, nfreq=nfreq,
              names=(["STEADY"] if nf else []) + ["M2", "K1", "O1", "S2"][:nfreq],
              frequencies=r.random(nc), nodal_factors=r.random(nc),
              equilibrium_args=r.random(nc), timeud=4000.0, itud=80,
              lhs=r.normal(size=(mm, mm)),
              station_elev_lv=r.normal(size=(nstae, mm)) if nhase else None,
              station_vel_lv=r.normal(size=(nstav, mm, 2)) if nhasv else None,
              global_elev_lv=r.normal(size=(n_nodes, mm)) if nhage else None,
              global_vel_lv=r.normal(size=(n_nodes, mm, 2)) if nhagv else None)
    if means:
        ha.update(ntsteps=55,
                  elev_mean=r.normal(size=n_nodes) if nhage else None,
                  elev_variance=r.random(n_nodes) if nhage else None,
                  vel_mean=r.normal(size=(n_nodes, 2)) if nhagv else None,
                  vel_variance=r.random((n_nodes, 2)) if nhagv else None)
    return ha


def write_hotstart_binary(path, st: dict, *, rs=None, harmonic: dict | None = None,
                          version=(1, 2, 0), order: str = "<",
                          actual_counts: tuple[int, int] | None = None) -> Path:
    """Write a fort.67/68 file: flat 8-byte records, no record markers.

    An integer takes the first 4 bytes of its record, a real all 8. ``rs`` is
    ``None`` (no wave radiation stress block, as older ADCIRC builds write),
    ``"zeros"`` (the zero padding a run without wave coupling writes) or a dict
    of the eight nodal arrays. ``harmonic`` appends the harmonic analysis
    block, plus the means and variances block when it has ``ntsteps``.
    """
    def i(v) -> bytes:
        return struct.pack(order + "i4x", int(v))

    def r(a) -> bytes:
        return np.asarray(a, dtype=order + "f8").tobytes()

    def ia(a) -> bytes:
        out = np.zeros((len(a), 2), dtype=order + "i4")
        out[:, 0] = a
        return out.tobytes()

    n, ne = st["n_nodes"], st["n_elems"]
    na, nea = actual_counts or (n, ne)
    b = i((version[0] << 20) | (version[1] << 10) | version[2]) + i(st["imhs"])
    b += r([st["time"]]) + i(st["iths"]) + i(n) + i(ne) + i(na) + i(nea)
    for k in ("eta1", "eta2", "eta_disc", "uu2", "vv2"):
        b += r(st[k])
    if st["imhs"] == 10:
        b += r(st["ch1"])
    b += ia(st["nodecode"]) + ia(st["noff"])
    if isinstance(rs, str):
        b += bytes(8 * 8 * n)
    elif rs is not None:
        for k in HS_RS_NAMES:
            b += r(rs[k])
    c = [0] * 18
    for k, slot in HS_COUNTER_SLOTS.items():
        c[slot] = st["counters"][k]
    b += ia(c)
    if harmonic is not None:
        h = harmonic
        for k in ("icha", "nz", "nf", "mm"):
            b += i(h[k])
        b += i(n)
        for k in ("nstae", "nstav", "nhase", "nhasv", "nhage", "nhagv", "icall", "nfreq"):
            b += i(h[k])
        for j, name in enumerate(h["names"]):
            b += name.ljust(16).encode("ascii")
            b += r([h["frequencies"][j], h["nodal_factors"][j], h["equilibrium_args"][j]])
        b += r([h["timeud"]]) + i(h["itud"]) + r(h["lhs"])
        for k in ("station_elev_lv", "station_vel_lv", "global_elev_lv", "global_vel_lv"):
            if h[k] is not None:
                b += r(h[k])
        if "ntsteps" in h:
            b += i(h["ntsteps"])
            if h["elev_mean"] is not None:
                b += r(np.column_stack([h["elev_mean"], h["elev_variance"]]))
            if h["vel_mean"] is not None:
                b += r(np.column_stack([h["vel_mean"], h["vel_variance"]]))
    Path(path).write_bytes(b)
    return Path(path)


def write_hotstart_nc(path, st: dict, *, rs: dict | None = None,
                      harmonic: dict | None = None, harmonic_unstarted: bool = False) -> Path:
    """Write a fort.67.nc/68.nc file with the variable names ADCIRC uses (needs netCDF4)."""
    import netCDF4
    n, ne = st["n_nodes"], st["n_elems"]
    with netCDF4.Dataset(str(path), "w", format="NETCDF4_CLASSIC") as d:
        d.createDimension("time", 1)
        d.createDimension("node", n)
        d.createDimension("nele", ne)
        d.createVariable("time", "f8", ("time",))[:] = [st["time"]]

        def nodal(name, a):
            v = d.createVariable(name, "f8", ("time", "node"), fill_value=FILL)
            v[0] = np.ma.masked_values(np.asarray(a, float), FILL)

        for name, key in (("zeta1", "eta1"), ("zeta2", "eta2"), ("zetad", "eta_disc"),
                          ("u-vel", "uu2"), ("v-vel", "vv2")):
            nodal(name, st[key])
        if st["imhs"] == 10 and "ch1" in st:
            nodal("ch1", st["ch1"])
        d.createVariable("nodecode", "i4", ("time", "node"))[0] = st["nodecode"]
        d.createVariable("noff", "i4", ("time", "nele"))[0] = st["noff"]
        for k in HS_RS_NAMES if rs is not None else ():
            nodal(k, rs[k])

        def scalar(name, value, kind="i4"):
            d.createVariable(name, kind)[...] = value

        scalar("imhs", st["imhs"])
        scalar("iths", st["iths"])
        for k, val in st["counters"].items():
            if k in ("nscouc", "nscougc") and st["imhs"] != 10:
                continue
            scalar(k, val)
        if harmonic_unstarted:
            for k in ("icha", "nz", "nf", "mm", "nstae", "nstav", "nhase", "nhasv",
                      "nhage", "nhagv", "icall", "nfreq"):
                scalar(k, 0)
        if harmonic is not None:
            h = harmonic
            mm, nc = h["mm"], len(h["names"])
            d.createDimension("mnharf", nc)
            d.createDimension("mnharfx2", mm)
            d.createDimension("namefrlen", 10)
            d.createDimension("elevstation", h["nstae"])
            d.createDimension("velstation", h["nstav"])
            names = d.createVariable("namefr", "S1", ("mnharf", "namefrlen"))
            names[:] = netCDF4.stringtochar(np.array([s.ljust(10) for s in h["names"]], "S10"))
            for name, key in (("hafreq", "frequencies"), ("haff", "nodal_factors"),
                              ("haface", "equilibrium_args")):
                d.createVariable(name, "f8", ("mnharf",))[:] = h[key]
            # the Fortran writer stores HA column-major, i.e. transposed here
            d.createVariable("ha", "f8", ("mnharfx2", "mnharfx2"))[:] = h["lhs"].T
            for name, key, dim in (("gloelv", "global_elev_lv", "node"),
                                   ("staelv", "station_elev_lv", "elevstation")):
                if h[key] is not None:
                    d.createVariable(name, "f8", ("time", dim, "mnharfx2"))[0] = h[key]
            for (un, vn), key, dim in ((("gloulv", "glovlv"), "global_vel_lv", "node"),
                                       (("staulv", "stavlv"), "station_vel_lv", "velstation")):
                if h[key] is not None:
                    d.createVariable(un, "f8", ("time", dim, "mnharfx2"))[0] = h[key][..., 0]
                    d.createVariable(vn, "f8", ("time", dim, "mnharfx2"))[0] = h[key][..., 1]
            for k in ("icha", "nz", "nf", "mm", "nstae", "nstav", "nhase", "nhasv",
                      "nhage", "nhagv", "icall", "nfreq", "itud"):
                scalar(k, h[k])
            scalar("timeud", h["timeud"], "f8")
            if "ntsteps" in h:
                scalar("ntsteps", h["ntsteps"])
                if h["elev_mean"] is not None:
                    d.createVariable("elav", "f8", ("time", "node"))[0] = h["elev_mean"]
                    d.createVariable("elva", "f8", ("time", "node"))[0] = h["elev_variance"]
                if h["vel_mean"] is not None:
                    for name, key, col in (("xvelav", "vel_mean", 0), ("yvelav", "vel_mean", 1),
                                           ("xvelva", "vel_variance", 0),
                                           ("yvelva", "vel_variance", 1)):
                        d.createVariable(name, "f8", ("time", "node"))[0] = h[key][:, col]
    return Path(path)
