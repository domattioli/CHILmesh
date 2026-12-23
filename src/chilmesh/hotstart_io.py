"""Reader for ADCIRC hot start files: binary fort.67/68 and NetCDF fort.67.nc/68.nc.

Layout source: ``adcirc/adcirc`` at commit
``452678ad5fe5e7657b79e333820833a17b316328``: the read side is
``src/hstart.F`` (``CASE(67,68)``) with ``readBinaryHAHotstart`` in
``src/harmonic_analysis.F90``; the write side is ``writeHotstart`` in
``src/write_output.F``; the NetCDF side is ``readNetCDFHotstart`` and
``initNetCDFHotstart`` in ``src/netcdfio.F90``. No ADCIRC source is copied
here.

Binary form (IHOT 67/68)
------------------------
A Fortran direct-access file with ``RECL=8`` and no record markers, so the file
is a flat run of 8-byte records. A default INTEGER fills the first 4 bytes of
its record; a REAL(8) fills all 8. Records, in order:

1. Header, 8 records: FileFmtVersion (int), IMHS (int), time (real),
   ITHS (int), NP_G, NE_G, NP_A, NE_A (ints).
2. Nodal arrays, NP records each: ETA1, ETA2, ETADisc, UU2, VV2, then CH1 only
   when IMHS is 10 (all real).
3. NODECODE (NP ints) and NOFF (NE ints).
4. Wave radiation stress block, 8 x NP records: RSNX1, RSNY1, RSNX2, RSNY2,
   then the same four SWAN arrays, zero filled when the run has none. The
   writer at the commit above always writes this block; files from older
   ADCIRC builds do not have it. The header does not say which, so the reader
   decides from the file size.
5. Output counters, 18 int records. Eight are kept (NSCOUE, NSCOUV, NSCOUC,
   NSCOUM, NSCOUGE, NSCOUGV, NSCOUGC, NSCOUGW); the other ten are unused
   placeholders.
6. Optional harmonic analysis block, written once the run has passed the
   harmonic analysis start: 13 int records (ICHA, NZ, NF, MM, NP, NSTAE,
   NSTAV, NHASE, NHASV, NHAGE, NHAGV, ICALL, NFREQ); per constituent
   (NFREQ + NF of them) a 16-character name in two records then frequency,
   nodal factor and equilibrium argument; TIMEUD, ITUD; the MM x MM left-hand
   side matrix; then the load vectors for elevation stations, velocity
   stations, nodal elevation and nodal velocity, each present when its NHA*
   flag is non-zero.
7. Optional means and variances block: NTSTEPS, then per node ELAV, ELVA
   (when NHAGE) and XVELAV, YVELAV, XVELVA, YVELVA (when NHAGV).

What has been checked against real files (``scripts/check_adcirc_testsuite.py
--stage B4``, files from ``adcirc/adcirc-testsuite``): binary items 1-3, 5 and
6 without the radiation stress block, and the NetCDF form including its
radiation stress variables and harmonic analysis variables.

Experimental, taken from the source only, with no real file to check against:
the binary radiation stress block (item 4), the binary means and variances
block (item 7), the CH1 array (IMHS 10) in either form, the NetCDF means and
variances variables, big-endian binary files, and a six-digit IMHS in a binary
file (the source lays it out like IMHS 0; the real binary files all have IMHS 0).

Not supported: 3D hot start data. A 3D IMHS raises ``NotImplementedError``,
because the 3D block length depends on NFEN, which the file does not store.
"""
from __future__ import annotations

import os
from dataclasses import dataclass, field
from typing import Optional

import numpy as np

__all__ = ["HotStart", "HotStartHarmonic", "read_hotstart"]

FILL = -99999.0
ADCIRC_SOURCE_COMMIT = "452678ad5fe5e7657b79e333820833a17b316328"
#: (major, minor) file format versions this reader knows. ADCIRC itself
#: compares major and minor only and ignores the revision.
KNOWN_FORMAT_VERSIONS = frozenset({(1, 2)})

_REC = 8
_N_HEADER = 8
_N_COUNTERS = 18
# Position of each kept counter inside the 18-record counter block.
_COUNTER_SLOTS = {"nscoue": 1, "nscouv": 3, "nscouc": 5, "nscoum": 8,
                  "nscouge": 10, "nscougv": 12, "nscougc": 14, "nscougw": 17}
_RS_NAMES = ("rsx1", "rsy1", "rsx2", "rsy2",
             "swan_rsx1", "swan_rsy1", "swan_rsx2", "swan_rsy2")
_IM_3D = frozenset({1, 2, 11, 21, 31})
_HA_INTS = ("icha", "nz", "nf", "mm", "np", "nstae", "nstav", "nhase", "nhasv",
            "nhage", "nhagv", "icall", "nfreq")


@dataclass
class HotStartHarmonic:
    """Harmonic analysis state stored in a hot start file.

    ``lhs`` is the ``(mm, mm)`` left-hand side matrix. Load vectors are
    ``(n, mm)`` for elevation and ``(n, mm, 2)`` (u, v) for velocity, with
    ``n`` the station or node count; each is ``None`` when its ``NHA*`` flag is
    zero. The ``*_mean`` and ``*_variance`` arrays and ``ntsteps`` are ``None``
    unless the file holds the means and variances block.
    """

    icha: int
    nz: int
    nf: int
    mm: int
    nstae: int
    nstav: int
    nhase: int
    nhasv: int
    nhage: int
    nhagv: int
    icall: int
    nfreq: int
    names: list[str]
    frequencies: np.ndarray
    nodal_factors: np.ndarray
    equilibrium_args: np.ndarray
    timeud: float
    itud: int
    lhs: np.ndarray
    station_elev_lv: Optional[np.ndarray] = None
    station_vel_lv: Optional[np.ndarray] = None
    global_elev_lv: Optional[np.ndarray] = None
    global_vel_lv: Optional[np.ndarray] = None
    ntsteps: Optional[int] = None
    elev_mean: Optional[np.ndarray] = None
    elev_variance: Optional[np.ndarray] = None
    vel_mean: Optional[np.ndarray] = None
    vel_variance: Optional[np.ndarray] = None


@dataclass
class HotStart:
    """Model state read from an ADCIRC hot start file.

    Nodal arrays have length ``n_nodes``; ``noff`` has length ``n_elems``.
    ADCIRC's fill value -99999 (and a masked NetCDF value) is returned as NaN
    in the real arrays; ``eta_disc`` is all NaN in most runs. ``ch1`` is set
    only when ``imhs`` is 10. ``radiation_stress`` maps ``rsx1``, ``rsy1``,
    ``rsx2``, ``rsy2`` and the four ``swan_`` names to nodal arrays, or is
    ``None`` when the file has no such block. ``counters`` holds the output
    spool counters (``nscoue``, ``nscouv``, ``nscouc``, ``nscoum``,
    ``nscouge``, ``nscougv``, ``nscougc``, ``nscougw``; a NetCDF file has
    ``nscouc`` and ``nscougc`` only when ``imhs`` is 10). ``format_version`` is
    ``(major, minor, revision)`` for binary files and ``None`` for NetCDF,
    which stores none. ``form`` is ``"binary"`` or ``"netcdf"``.
    """

    form: str
    format_version: Optional[tuple[int, int, int]]
    imhs: int
    time: float
    iths: int
    n_nodes: int
    n_elems: int
    eta1: np.ndarray
    eta2: np.ndarray
    eta_disc: np.ndarray
    uu2: np.ndarray
    vv2: np.ndarray
    nodecode: np.ndarray
    noff: np.ndarray
    ch1: Optional[np.ndarray] = None
    radiation_stress: Optional[dict[str, np.ndarray]] = None
    counters: dict[str, int] = field(default_factory=dict)
    harmonic: Optional[HotStartHarmonic] = None


def _check_imhs(imhs: int) -> None:
    """Raise unless ``imhs`` is a 2D model type whose layout this reader knows."""
    if imhs in _IM_3D or (600000 <= imhs <= 734323):
        raise NotImplementedError(
            f"IMHS {imhs} is a 3D model type; the 3D hot start block is not supported "
            "(its length depends on NFEN, which the file does not store)")
    if imhs in (0, 10) or 111111 <= imhs < 600000:
        return
    raise ValueError(f"unknown IMHS {imhs} in hot start file; refusing to guess the layout")


def _check_mesh(n_nodes: int, n_elems: int, mesh) -> None:
    if mesh is None:
        return
    if n_nodes != mesh.n_verts or n_elems != mesh.n_elems:
        raise ValueError(
            f"hot start file has NP={n_nodes}, NE={n_elems} but mesh has "
            f"{mesh.n_verts} nodes, {mesh.n_elems} elements")


def _nan_fill(a) -> np.ndarray:
    a = np.array(np.ma.filled(np.ma.asarray(a, dtype=float), np.nan), dtype=float)
    a[a == FILL] = np.nan
    return a


# --------------------------------------------------------------------------
# Binary form
# --------------------------------------------------------------------------
class _Records:
    """8-byte record view of a direct-access file."""

    def __init__(self, data: bytes, order: str):
        n = len(data) // _REC
        self.n = n
        self.raw = data
        self.f8 = np.frombuffer(data, dtype=order + "f8", count=n)
        self.i4 = np.frombuffer(data, dtype=order + "i4", count=2 * n)[0::2]

    def ints(self, start: int, count: int) -> np.ndarray:
        return self.i4[start:start + count].astype(np.int64)

    def reals(self, start: int, count: int) -> np.ndarray:
        return self.f8[start:start + count].astype(float)

    def text(self, start: int, count: int) -> str:
        return self.raw[start * _REC:(start + count) * _REC].decode("latin-1")


def _parse_harmonic(rec: _Records, start: int, n_nodes: int) -> Optional[HotStartHarmonic]:
    """Parse the harmonic block from record ``start`` to the end of the file.

    Returns ``None`` unless the block is self-consistent and ends exactly at
    the last record, with or without the means and variances block.
    """
    if start + len(_HA_INTS) > rec.n:
        return None
    h = dict(zip(_HA_INTS, (int(v) for v in rec.ints(start, len(_HA_INTS)))))
    if h["np"] != n_nodes or h["nf"] not in (0, 1) or h["nz"] not in (0, 1):
        return None
    if h["nfreq"] < 0 or h["mm"] != 2 * h["nfreq"] + h["nf"] or h["mm"] <= 0:
        return None
    if h["nstae"] < 0 or h["nstav"] < 0:
        return None
    mm, nconst = h["mm"], h["nfreq"] + h["nf"]
    n_lv = ((h["nstae"] * mm if h["nhase"] else 0) + (2 * h["nstav"] * mm if h["nhasv"] else 0)
            + (n_nodes * mm if h["nhage"] else 0) + (2 * n_nodes * mm if h["nhagv"] else 0))
    n_means = 1 + (2 * n_nodes if h["nhage"] else 0) + (4 * n_nodes if h["nhagv"] else 0)
    core = len(_HA_INTS) + 5 * nconst + 2 + mm * mm + n_lv
    left = rec.n - start - core
    if left not in (0, n_means):
        return None
    q = start + len(_HA_INTS)
    names, freq, ff, face = [], [], [], []
    for _ in range(nconst):
        names.append(rec.text(q, 2).strip())
        v = rec.reals(q + 2, 3)
        freq.append(v[0]), ff.append(v[1]), face.append(v[2])
        q += 5
    timeud, itud = float(rec.reals(q, 1)[0]), int(rec.ints(q + 1, 1)[0])
    q += 2
    lhs = rec.reals(q, mm * mm).reshape(mm, mm)
    q += mm * mm
    out = HotStartHarmonic(
        **{k: v for k, v in h.items() if k != "np"}, names=names,
        frequencies=np.array(freq), nodal_factors=np.array(ff),
        equilibrium_args=np.array(face), timeud=timeud, itud=itud, lhs=lhs)
    if h["nhase"]:
        out.station_elev_lv = rec.reals(q, h["nstae"] * mm).reshape(h["nstae"], mm)
        q += h["nstae"] * mm
    if h["nhasv"]:
        out.station_vel_lv = rec.reals(q, 2 * h["nstav"] * mm).reshape(h["nstav"], mm, 2)
        q += 2 * h["nstav"] * mm
    if h["nhage"]:
        out.global_elev_lv = rec.reals(q, n_nodes * mm).reshape(n_nodes, mm)
        q += n_nodes * mm
    if h["nhagv"]:
        out.global_vel_lv = rec.reals(q, 2 * n_nodes * mm).reshape(n_nodes, mm, 2)
        q += 2 * n_nodes * mm
    if left:
        out.ntsteps = int(rec.ints(q, 1)[0])
        q += 1
        if h["nhage"]:
            a = rec.reals(q, 2 * n_nodes).reshape(n_nodes, 2)
            out.elev_mean, out.elev_variance = a[:, 0].copy(), a[:, 1].copy()
            q += 2 * n_nodes
        if h["nhagv"]:
            a = rec.reals(q, 4 * n_nodes).reshape(n_nodes, 4)
            out.vel_mean, out.vel_variance = a[:, :2].copy(), a[:, 2:].copy()
    return out


def _read_binary(path, data: bytes, mesh) -> HotStart:
    size = len(data)
    if size < _N_HEADER * _REC:
        raise ValueError(f"{path}: truncated hot start file: {size} bytes, "
                         f"the header alone needs {_N_HEADER * _REC}")
    version = None
    for order in ("<", ">"):
        raw = int(np.frombuffer(data, dtype=order + "i4", count=1)[0])
        ver = (raw >> 20, (raw >> 10) & 0x3FF, raw & 0x3FF)
        if raw > 0 and ver[:2] in KNOWN_FORMAT_VERSIONS:
            version = ver
            break
    if version is None:
        raw = int(np.frombuffer(data, dtype="<i4", count=1)[0])
        known = ", ".join(f"{a}.{b}" for a, b in sorted(KNOWN_FORMAT_VERSIONS))
        raise ValueError(
            f"{path}: unknown FileFmtVersion {raw} (major.minor.rev "
            f"{raw >> 20}.{(raw >> 10) & 0x3FF}.{raw & 0x3FF}); known major.minor: {known}")
    rec = _Records(data, order)
    hi = rec.ints(0, _N_HEADER)
    imhs, iths = int(hi[1]), int(hi[3])
    time = float(rec.reals(2, 1)[0])
    n_nodes, n_elems, np_a, ne_a = (int(v) for v in hi[4:8])
    _check_imhs(imhs)
    if n_nodes <= 0 or n_elems <= 0:
        raise ValueError(f"{path}: header has NP={n_nodes}, NE={n_elems}; both must be positive")
    if (np_a, ne_a) != (n_nodes, n_elems):
        raise ValueError(f"{path}: header NP_G={n_nodes}, NE_G={n_elems} differ from "
                         f"NP_A={np_a}, NE_A={ne_a}")
    _check_mesh(n_nodes, n_elems, mesh)

    n_real = 6 if imhs == 10 else 5
    base = _N_HEADER + n_real * n_nodes + n_nodes + n_elems
    plain = (base + _N_COUNTERS) * _REC
    with_rs = plain + 8 * n_nodes * _REC
    mismatch = (f"{path}: file size {size} bytes does not match the size the header implies "
                f"for NP={n_nodes}, NE={n_elems}, IMHS={imhs}: {plain} bytes, or {with_rs} "
                "with the wave radiation stress block, each optionally followed by a "
                "harmonic analysis block")
    if size % _REC:
        raise ValueError(mismatch + f" (size is not a multiple of {_REC}; truncated?)")
    fits = []
    for has_rs in (False, True):
        counters_at = base + (8 * n_nodes if has_rs else 0)
        tail = rec.n - counters_at - _N_COUNTERS
        if tail < 0:
            continue
        harmonic = None
        if tail:
            harmonic = _parse_harmonic(rec, counters_at + _N_COUNTERS, n_nodes)
            if harmonic is None:
                continue
        fits.append((has_rs, counters_at, harmonic))
    if not fits:
        raise ValueError(mismatch + (" (truncated?)" if size < plain else ""))
    if len(fits) > 1:
        raise ValueError(f"{path}: file size {size} bytes fits the layout both with and "
                         "without the wave radiation stress block; refusing to guess")
    has_rs, counters_at, harmonic = fits[0]

    q = _N_HEADER
    arrays = []
    for _ in range(n_real):
        arrays.append(_nan_fill(rec.reals(q, n_nodes)))
        q += n_nodes
    nodecode = rec.ints(q, n_nodes)
    q += n_nodes
    noff = rec.ints(q, n_elems)
    q += n_elems
    rs = None
    if has_rs:
        rs = {}
        for name in _RS_NAMES:
            rs[name] = _nan_fill(rec.reals(q, n_nodes))
            q += n_nodes
    c = rec.ints(counters_at, _N_COUNTERS)
    return HotStart(
        form="binary", format_version=version, imhs=imhs, time=time, iths=iths,
        n_nodes=n_nodes, n_elems=n_elems, eta1=arrays[0], eta2=arrays[1],
        eta_disc=arrays[2], uu2=arrays[3], vv2=arrays[4],
        ch1=arrays[5] if imhs == 10 else None, nodecode=nodecode, noff=noff,
        radiation_stress=rs, counters={k: int(c[i]) for k, i in _COUNTER_SLOTS.items()},
        harmonic=harmonic)


# --------------------------------------------------------------------------
# NetCDF form
# --------------------------------------------------------------------------
def _import_netcdf4():
    try:
        import netCDF4
    except ImportError as exc:
        raise ImportError(
            "reading a NetCDF hot start file needs netCDF4; install the optional "
            "extra: pip install 'chilmesh[netcdf]'") from exc
    return netCDF4


def _nc_harmonic(d, n_nodes: int) -> Optional[HotStartHarmonic]:
    v = d.variables
    if "icha" not in v:
        return None

    def scalar(name):
        return int(np.asarray(v[name][...]).ravel()[0])

    def lv(name, flag):
        if not flag or name not in v:
            return None
        return _nan_fill(v[name][0])

    def lv2(a, b, flag):
        if not flag or a not in v or b not in v:
            return None
        return np.stack([_nan_fill(v[a][0]), _nan_fill(v[b][0])], axis=-1)

    h = {k: scalar(k) for k in _HA_INTS if k != "np"}
    if h["mm"] <= 0:  # variables defined, harmonic analysis not yet begun
        return None
    names = []
    for row in np.atleast_2d(np.ma.filled(v["namefr"][:], b" ")):
        names.append(b"".join(bytes(ch) for ch in row).decode("latin-1").strip("\x00 "))
    out = HotStartHarmonic(
        **h, names=names, frequencies=_nan_fill(v["hafreq"][:]),
        nodal_factors=_nan_fill(v["haff"][:]), equilibrium_args=_nan_fill(v["haface"][:]),
        timeud=float(np.asarray(v["timeud"][...]).ravel()[0]), itud=scalar("itud"),
        lhs=_nan_fill(v["ha"][:]).T,  # stored column-major by the Fortran writer
        station_elev_lv=lv("staelv", h["nhase"]),
        station_vel_lv=lv2("staulv", "stavlv", h["nhasv"]),
        global_elev_lv=lv("gloelv", h["nhage"]),
        global_vel_lv=lv2("gloulv", "glovlv", h["nhagv"]))
    if "ntsteps" in v:
        out.ntsteps = scalar("ntsteps")
        if "elav" in v and "elva" in v:
            out.elev_mean = _nan_fill(v["elav"][:]).reshape(-1)
            out.elev_variance = _nan_fill(v["elva"][:]).reshape(-1)
        if all(k in v for k in ("xvelav", "yvelav", "xvelva", "yvelva")):
            out.vel_mean = np.stack([_nan_fill(v[k][:]).reshape(-1)
                                     for k in ("xvelav", "yvelav")], axis=-1)
            out.vel_variance = np.stack([_nan_fill(v[k][:]).reshape(-1)
                                         for k in ("xvelva", "yvelva")], axis=-1)
    return out


def _read_netcdf(path, mesh) -> HotStart:
    nc4 = _import_netcdf4()
    with nc4.Dataset(str(path)) as d:
        v = d.variables
        if str(d.data_model).startswith("NETCDF3"):
            # The netCDF library reads the missing part of a cut classic file as
            # zeros without an error. The header is not counted, so a cut of a
            # few bytes at the very end is not seen.
            need = sum(int(x.size) * x.dtype.itemsize for x in v.values())
            have = os.path.getsize(path)
            if have < need:
                raise ValueError(f"{path}: file is truncated ({have} bytes, "
                                 f"its variables need at least {need})")
        required = ("time", "zeta1", "zeta2", "zetad", "u-vel", "v-vel",
                    "nodecode", "noff", "imhs", "iths")
        missing = [k for k in required if k not in v]
        if missing:
            raise ValueError(f"{path}: not an ADCIRC NetCDF hot start file; missing {missing}")
        imhs = int(np.asarray(v["imhs"][...]).ravel()[0])
        _check_imhs(imhs)
        n_nodes = v["zeta1"].shape[-1]
        n_elems = v["noff"].shape[-1]
        _check_mesh(n_nodes, n_elems, mesh)
        nt = len(v["time"])
        if nt != 1:
            raise ValueError(f"{path}: hot start file must hold one time record, found {nt}")

        def nodal(name):
            return _nan_fill(v[name][0]).reshape(-1)

        def ints(name):
            return np.asarray(np.ma.filled(v[name][0], 0), dtype=np.int64).reshape(-1)

        if imhs == 10 and "ch1" not in v:
            raise ValueError(f"{path}: IMHS is 10 but the file has no ch1 variable")
        rs = {k: nodal(k) for k in _RS_NAMES if k in v} or None
        return HotStart(
            form="netcdf", format_version=None, imhs=imhs,
            time=float(np.asarray(v["time"][:]).ravel()[0]),
            iths=int(np.asarray(v["iths"][...]).ravel()[0]),
            n_nodes=n_nodes, n_elems=n_elems, eta1=nodal("zeta1"), eta2=nodal("zeta2"),
            eta_disc=nodal("zetad"), uu2=nodal("u-vel"), vv2=nodal("v-vel"),
            ch1=nodal("ch1") if imhs == 10 else None,
            nodecode=ints("nodecode"), noff=ints("noff"), radiation_stress=rs,
            counters={k: int(np.asarray(v[k][...]).ravel()[0])
                      for k in _COUNTER_SLOTS if k in v},
            harmonic=_nc_harmonic(d, n_nodes))


def read_hotstart(path: str | os.PathLike, mesh=None) -> HotStart:
    """Read an ADCIRC hot start file (fort.67, fort.68, or the ``.nc`` form).

    The form is taken from the file's first bytes, not its name: a NetCDF
    classic or HDF5 signature selects the NetCDF reader (IHOT 367/368/567/568,
    needs the ``netcdf`` extra); anything else is read as the binary
    direct-access form (IHOT 67/68). Both return the same :class:`HotStart`.

    For a binary file the size must equal the size the header implies, with
    or without the wave radiation stress block and with or without a harmonic
    analysis block; any other size raises ``ValueError``. An unknown
    FileFmtVersion or IMHS raises ``ValueError``; a 3D IMHS raises
    ``NotImplementedError``. When ``mesh`` is given, its node and element
    counts must equal the file's NP and NE, or ``ValueError`` names both. The
    module docstring lists the layout, the ADCIRC source commit it was taken
    from, and which parts are experimental.

    Example:
        >>> import os, struct, tempfile
        >>> from chilmesh import read_hotstart
        >>> NP, NE = 3, 1
        >>> i = lambda v: struct.pack("<i4x", v)   # INTEGER in an 8-byte record
        >>> r = lambda v: struct.pack("<d", v)     # REAL(8)
        >>> b = i((1 << 20) | (2 << 10)) + i(0) + r(120.0) + i(4) + (i(NP) + i(NE)) * 2
        >>> for value in (0.1, 0.2, -99999.0, 0.0, 0.0):   # ETA1 ETA2 ETADisc UU2 VV2
        ...     b += r(value) * NP
        >>> b += i(1) * NP + i(1) * NE + i(0) * 18          # NODECODE NOFF counters
        >>> p = os.path.join(tempfile.mkdtemp(), "fort.67")
        >>> with open(p, "wb") as f:
        ...     _ = f.write(b)
        >>> hs = read_hotstart(p)
        >>> hs.format_version, hs.time, hs.iths, hs.n_nodes, hs.n_elems
        ((1, 2, 0), 120.0, 4, 3, 1)
        >>> hs.eta2.tolist(), hs.nodecode.tolist(), hs.radiation_stress
        ([0.2, 0.2, 0.2], [1, 1, 1], None)

    Tested by: tests/test_hotstart_io.py.
    """
    with open(path, "rb") as f:
        magic = f.read(8)
        if magic[:3] == b"CDF" or magic == b"\x89HDF\r\n\x1a\n":
            return _read_netcdf(path, mesh)
        data = magic + f.read()
    return _read_binary(path, data, mesh)
