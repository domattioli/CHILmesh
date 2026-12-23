"""ADCIRC hot start reader, fort.67/68 binary and NetCDF (issue #328).

Files here are synthetic, written from the layout in ``hotstart_io``. Real
ADCIRC files are checked only by ``scripts/check_adcirc_testsuite.py --stage B4``.
"""
import importlib.util
import subprocess
import sys
from pathlib import Path
from types import SimpleNamespace

import numpy as np
import pytest

sys.path.insert(0, str(Path(__file__).parent / "fixtures"))
import synthetic_adcirc as syn  # noqa: E402

from chilmesh import HotStart, read_hotstart  # noqa: E402
from chilmesh.hotstart_io import HotStartHarmonic  # noqa: E402

needs_nc = pytest.mark.skipif(importlib.util.find_spec("netCDF4") is None,
                              reason="netCDF4 (extra: netcdf) not installed")
N, NE = 7, 5
BASE_RECORDS = 8 + 5 * N + N + NE + 18
HA_ARRAYS = ("frequencies", "nodal_factors", "equilibrium_args", "lhs", "station_elev_lv",
             "station_vel_lv", "global_elev_lv", "global_vel_lv", "elev_mean",
             "elev_variance", "vel_mean", "vel_variance")
HA_SCALARS = ("icha", "nz", "nf", "mm", "nstae", "nstav", "nhase", "nhasv", "nhage",
              "nhagv", "icall", "nfreq", "names", "timeud", "itud", "ntsteps")


def _mesh(n=N, ne=NE):
    return SimpleNamespace(n_verts=n, n_elems=ne)


def _check_state(hs: HotStart, st: dict, *, counters=None):
    assert (hs.imhs, hs.time, hs.iths) == (st["imhs"], st["time"], st["iths"])
    assert (hs.n_nodes, hs.n_elems) == (st["n_nodes"], st["n_elems"])
    for k in ("eta1", "eta2", "uu2", "vv2"):
        np.testing.assert_array_equal(getattr(hs, k), st[k])
    assert np.isnan(hs.eta_disc).all()  # -99999 fill comes back as NaN
    np.testing.assert_array_equal(hs.nodecode, st["nodecode"])
    np.testing.assert_array_equal(hs.noff, st["noff"])
    assert hs.nodecode.dtype.kind == "i" and hs.noff.dtype.kind == "i"
    if st["imhs"] == 10:
        np.testing.assert_array_equal(hs.ch1, st["ch1"])
    else:
        assert hs.ch1 is None
    assert hs.counters == (st["counters"] if counters is None else counters)


def _check_harmonic(got: HotStartHarmonic, want: dict):
    for k in HA_SCALARS:
        assert getattr(got, k) == want.get(k), k
    for k in HA_ARRAYS:
        if want.get(k) is None:
            assert getattr(got, k) is None, k
        else:
            np.testing.assert_array_equal(getattr(got, k), want[k], err_msg=k)


@pytest.mark.parametrize("name", ["fort.67", "fort.68"])
@pytest.mark.parametrize("imhs", [0, 10, 111112, 513113])
def test_binary_round_trip(tmp_path, name, imhs):
    st = syn.hotstart_state(N, NE, imhs=imhs)
    p = syn.write_hotstart_binary(tmp_path / name, st)
    assert p.stat().st_size == (BASE_RECORDS + (N if imhs == 10 else 0)) * 8
    hs = read_hotstart(p, mesh=_mesh())
    assert hs.form == "binary" and hs.format_version == (1, 2, 0)
    assert hs.radiation_stress is None and hs.harmonic is None
    _check_state(hs, st)


def test_binary_revision_is_ignored_like_adcirc(tmp_path):
    st = syn.hotstart_state(N, NE)
    hs = read_hotstart(syn.write_hotstart_binary(tmp_path / "fort.67", st, version=(1, 2, 7)))
    assert hs.format_version == (1, 2, 7)


def test_binary_radiation_stress_block(tmp_path):
    st = syn.hotstart_state(N, NE)
    rs = {k: np.full(N, float(j + 1)) for j, k in enumerate(syn.HS_RS_NAMES)}
    p = syn.write_hotstart_binary(tmp_path / "fort.67", st, rs=rs)
    assert p.stat().st_size == (BASE_RECORDS + 8 * N) * 8
    hs = read_hotstart(p)
    _check_state(hs, st)
    assert list(hs.radiation_stress) == list(syn.HS_RS_NAMES)
    for k in syn.HS_RS_NAMES:
        np.testing.assert_array_equal(hs.radiation_stress[k], rs[k])


def test_binary_zero_padded_radiation_stress_block(tmp_path):
    st = syn.hotstart_state(N, NE, imhs=10)
    hs = read_hotstart(syn.write_hotstart_binary(tmp_path / "fort.68", st, rs="zeros"))
    _check_state(hs, st)
    assert all((hs.radiation_stress[k] == 0).all() for k in syn.HS_RS_NAMES)


@pytest.mark.parametrize("rs", [None, "zeros"])
@pytest.mark.parametrize("means", [False, True])
@pytest.mark.parametrize("flags", [(1, 1, 1, 1), (0, 0, 1, 0), (1, 0, 0, 1), (0, 0, 0, 0)])
def test_binary_harmonic_block(tmp_path, rs, means, flags):
    n = 9
    st = syn.hotstart_state(n, NE)
    ha = syn.hotstart_harmonic(n, flags=flags, means=means)
    hs = read_hotstart(syn.write_hotstart_binary(tmp_path / "fort.68", st, rs=rs, harmonic=ha))
    _check_state(hs, st)
    assert (hs.radiation_stress is None) == (rs is None)
    _check_harmonic(hs.harmonic, ha)


def test_ambiguous_size_raises(tmp_path):
    """A harmonic block of exactly 8 x NP records also fits as a radiation stress block."""
    st = syn.hotstart_state(N, NE)
    ha = syn.hotstart_harmonic(N, flags=(0, 0, 0, 0), means=True)  # 56 records = 8 * N
    p = syn.write_hotstart_binary(tmp_path / "fort.68", st, harmonic=ha)
    with pytest.raises(ValueError, match="refusing to guess"):
        read_hotstart(p)


def test_binary_harmonic_without_steady_constituent(tmp_path):
    st = syn.hotstart_state(N, NE)
    ha = syn.hotstart_harmonic(N, nfreq=1, nf=0, nstae=3, nstav=3)
    hs = read_hotstart(syn.write_hotstart_binary(tmp_path / "fort.68", st, harmonic=ha))
    assert hs.harmonic.names == ["M2"] and hs.harmonic.lhs.shape == (2, 2)
    _check_harmonic(hs.harmonic, ha)


def test_binary_big_endian(tmp_path):
    st = syn.hotstart_state(N, NE)
    hs = read_hotstart(syn.write_hotstart_binary(tmp_path / "fort.67", st, order=">"))
    _check_state(hs, st)


@pytest.mark.parametrize("delta", [8, 16, -8, 8 * N, 4])
def test_size_mismatch_raises(tmp_path, delta):
    st = syn.hotstart_state(N, NE)
    p = syn.write_hotstart_binary(tmp_path / "fort.67", st)
    data = p.read_bytes()
    p.write_bytes(data + bytes(delta) if delta > 0 else data[:delta])
    with pytest.raises(ValueError, match="does not match the size the header implies"):
        read_hotstart(p)


def test_truncated_file_raises(tmp_path):
    st = syn.hotstart_state(N, NE)
    p = syn.write_hotstart_binary(tmp_path / "fort.67", st, harmonic=syn.hotstart_harmonic(N))
    data = p.read_bytes()
    p.write_bytes(data[:-80])
    with pytest.raises(ValueError, match="does not match the size"):
        read_hotstart(p)
    p.write_bytes(data[:BASE_RECORDS * 8 // 2])
    with pytest.raises(ValueError, match=r"truncated\?"):
        read_hotstart(p)
    p.write_bytes(data[:40])
    with pytest.raises(ValueError, match="truncated hot start file"):
        read_hotstart(p)
    p.write_bytes(b"")
    with pytest.raises(ValueError, match="truncated hot start file"):
        read_hotstart(p)


@pytest.mark.parametrize("version", [(1, 3, 0), (2, 2, 0), (0, 0, 0), (1, 1, 0)])
def test_unknown_format_version_raises(tmp_path, version):
    st = syn.hotstart_state(N, NE)
    p = syn.write_hotstart_binary(tmp_path / "fort.67", st, version=version)
    with pytest.raises(ValueError, match="unknown FileFmtVersion"):
        read_hotstart(p)


def test_old_plan_layout_is_rejected(tmp_path):
    """version, time, iteration, NP, NE (the layout an earlier plan assumed) must not parse."""
    import struct
    b = struct.pack("<i4x", 1050624) + struct.pack("<d", 10.0) + struct.pack("<i4x", 3)
    b += struct.pack("<i4x", N) + struct.pack("<i4x", NE) + bytes(8 * (4 * N + N + NE))
    p = tmp_path / "fort.67"
    p.write_bytes(b)
    with pytest.raises(ValueError):
        read_hotstart(p)


@pytest.mark.parametrize("imhs", [3, 20, 30, -1, 100, 111110, 999999])
def test_unknown_imhs_raises(tmp_path, imhs):
    st = syn.hotstart_state(N, NE)
    st["imhs"] = imhs
    with pytest.raises(ValueError, match=f"unknown IMHS {imhs}"):
        read_hotstart(syn.write_hotstart_binary(tmp_path / "fort.67", st))


@pytest.mark.parametrize("imhs", [1, 2, 11, 21, 31, 611112, 711112])
def test_3d_imhs_not_implemented(tmp_path, imhs):
    st = syn.hotstart_state(N, NE)
    st["imhs"] = imhs
    with pytest.raises(NotImplementedError, match="3D"):
        read_hotstart(syn.write_hotstart_binary(tmp_path / "fort.67", st))


@pytest.mark.parametrize("mesh_counts", [(N + 1, NE), (N, NE + 2)])
def test_mesh_mismatch_names_both_counts(tmp_path, mesh_counts):
    st = syn.hotstart_state(N, NE)
    p = syn.write_hotstart_binary(tmp_path / "fort.67", st)
    with pytest.raises(ValueError) as exc:
        read_hotstart(p, mesh=_mesh(*mesh_counts))
    msg = str(exc.value)
    assert f"NP={N}" in msg and f"NE={NE}" in msg
    assert f"{mesh_counts[0]} nodes" in msg and f"{mesh_counts[1]} elements" in msg


def test_global_and_actual_counts_must_agree(tmp_path):
    st = syn.hotstart_state(N, NE)
    p = syn.write_hotstart_binary(tmp_path / "fort.67", st, actual_counts=(N - 1, NE))
    with pytest.raises(ValueError, match="NP_A"):
        read_hotstart(p)


def test_real_mesh_counts(tmp_path):
    from chilmesh import examples
    mesh = examples.annulus()
    st = syn.hotstart_state(mesh.n_verts, mesh.n_elems)
    hs = read_hotstart(syn.write_hotstart_binary(tmp_path / "fort.68", st), mesh=mesh)
    assert (hs.n_nodes, hs.n_elems) == (mesh.n_verts, mesh.n_elems)


# ------------------------------------------------------------------ NetCDF
def test_import_chilmesh_without_netcdf4():
    code = ("import sys; sys.modules['netCDF4'] = None; import chilmesh; "
            "f = chilmesh.read_hotstart; print('ok')")
    r = subprocess.run([sys.executable, "-c", code], capture_output=True, text=True)
    assert r.returncode == 0 and "ok" in r.stdout, r.stderr


def test_missing_netcdf4_names_extra(monkeypatch, tmp_path):
    p = tmp_path / "fort.67.nc"
    p.write_bytes(b"\x89HDF\r\n\x1a\n" + bytes(64))
    monkeypatch.setitem(sys.modules, "netCDF4", None)
    with pytest.raises(ImportError, match=r"chilmesh\[netcdf\]"):
        read_hotstart(p)


def _nc_counters(st):
    if st["imhs"] == 10:
        return st["counters"]
    return {k: v for k, v in st["counters"].items() if k not in ("nscouc", "nscougc")}


@needs_nc
@pytest.mark.parametrize("name", ["fort.67.nc", "fort.68.nc"])
@pytest.mark.parametrize("imhs", [0, 10, 513113])
def test_netcdf_round_trip(tmp_path, name, imhs):
    st = syn.hotstart_state(N, NE, imhs=imhs)
    hs = read_hotstart(syn.write_hotstart_nc(tmp_path / name, st), mesh=_mesh())
    assert hs.form == "netcdf" and hs.format_version is None
    assert hs.radiation_stress is None and hs.harmonic is None
    _check_state(hs, st, counters=_nc_counters(st))


@needs_nc
def test_netcdf_matches_binary(tmp_path):
    st = syn.hotstart_state(N, NE, imhs=10)
    rs = {k: np.full(N, float(j + 1)) for j, k in enumerate(syn.HS_RS_NAMES)}
    ha = syn.hotstart_harmonic(N, means=True)
    b = read_hotstart(syn.write_hotstart_binary(tmp_path / "fort.67", st, rs=rs, harmonic=ha))
    n = read_hotstart(syn.write_hotstart_nc(tmp_path / "fort.67.nc", st, rs=rs, harmonic=ha))
    _check_state(n, st)
    _check_harmonic(n.harmonic, ha)
    _check_harmonic(b.harmonic, ha)
    for k in syn.HS_RS_NAMES:
        np.testing.assert_array_equal(n.radiation_stress[k], b.radiation_stress[k])
    for k in ("eta1", "eta2", "uu2", "vv2", "ch1", "nodecode", "noff"):
        np.testing.assert_array_equal(getattr(n, k), getattr(b, k))


@needs_nc
def test_netcdf_harmonic_not_started_is_none(tmp_path):
    st = syn.hotstart_state(N, NE)
    p = syn.write_hotstart_nc(tmp_path / "fort.67.nc", st, harmonic_unstarted=True)
    assert read_hotstart(p).harmonic is None


@needs_nc
def test_netcdf_mesh_mismatch_names_both_counts(tmp_path):
    st = syn.hotstart_state(N, NE)
    p = syn.write_hotstart_nc(tmp_path / "fort.68.nc", st)
    with pytest.raises(ValueError, match=rf"NP={N}, NE={NE} but mesh has {N + 4} nodes, {NE} el"):
        read_hotstart(p, mesh=_mesh(N + 4, NE))


@needs_nc
@pytest.mark.parametrize("imhs,exc", [(3, ValueError), (21, NotImplementedError)])
def test_netcdf_bad_imhs(tmp_path, imhs, exc):
    st = syn.hotstart_state(N, NE)
    st["imhs"] = imhs
    with pytest.raises(exc):
        read_hotstart(syn.write_hotstart_nc(tmp_path / "fort.67.nc", st))


@needs_nc
def test_netcdf_output_file_is_not_a_hot_start(tmp_path):
    p = syn.write_output_nc(tmp_path / "fort.63.nc", [1.0], np.zeros((1, N)))
    with pytest.raises(ValueError, match="not an ADCIRC NetCDF hot start file"):
        read_hotstart(p)


@needs_nc
@pytest.mark.parametrize("keep", [0.5, 0.95])
def test_netcdf_truncated_classic_file_raises(tmp_path, keep):
    """The netCDF library itself reads the missing part as zeros."""
    import netCDF4
    st = syn.hotstart_state(400, 700, imhs=0)
    src = syn.write_hotstart_nc(tmp_path / "hdf5.nc", st)
    path = tmp_path / "fort.67.nc"
    with netCDF4.Dataset(str(src)) as a, netCDF4.Dataset(str(path), "w", format="NETCDF3_CLASSIC") as b:
        for name, dim in a.dimensions.items():
            b.createDimension(name, None if dim.isunlimited() else len(dim))
        for name, var in a.variables.items():
            b.createVariable(name, var.dtype, var.dimensions)[...] = var[...]
    _check_state(read_hotstart(path), st, counters=_nc_counters(st))
    data = path.read_bytes()
    path.write_bytes(data[:int(len(data) * keep)])
    with pytest.raises(ValueError, match="truncated"):
        read_hotstart(path)
