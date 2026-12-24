"""NetCDF mesh reader: UGRID 2D topologies and ADCIRC output files. Needs the optional extra ``netcdf``.

Read only. The layout is found from the file content, never from its name:

* UGRID 1.0: a variable with ``cf_role = "mesh_topology"`` and
  ``topology_dimension = 2`` (https://ugrid-conventions.github.io/ugrid-conventions/).
* ADCIRC output (fort.63.nc, maxele.63.nc and others): the variables ``x``,
  ``y``, ``element`` and ``depth``, and the boundary variables ``nvdll``,
  ``nbdv``, ``ibtypee``, ``nvell``, ``nbvv``, ``ibtype``. The names are those of
  ``defineMeshVariables`` in ``src/netcdfio.F90`` of adcirc/adcirc at commit
  452678a. ADCIRC marks this mesh as a UGRID topology too.
"""
from __future__ import annotations

import math
import os
from pathlib import Path
from typing import TYPE_CHECKING, List, Optional

import numpy as np

from .adcirc_netcdf_io import check_not_truncated
from .fort14_io import _IBTYPE_1SIDED_BARRIER, _IBTYPE_2SIDED_BARRIER

if TYPE_CHECKING:
    from .CHILmesh import CHILmesh

__all__ = ["read_netcdf_mesh"]

# standard_name values of the sea floor, by the direction in which they grow
_DOWN = {"depth", "depth_below_geoid"}  # and every sea_floor_depth_*; ADCIRC writes "depth below geoid"
_UP = {"altitude", "surface_altitude", "bedrock_altitude", "height_above_mean_sea_level",
       "height_above_reference_ellipsoid", "height_above_geopotential_datum"}
_AXES = {"projection_x_coordinate": ("plane", 0), "projection_y_coordinate": ("plane", 1),
         "longitude": ("globe", 0), "latitude": ("globe", 1)}
_BARRIER_VARS = ("barht", "barsp", "barsb", "ibconn", "pipeht", "pipecoef", "pipediam")


def _import_netcdf4():
    try:
        import netCDF4
    except ImportError as exc:
        raise ImportError(
            "reading a NetCDF mesh needs netCDF4; install the optional "
            "extra: pip install 'chilmesh[netcdf]'") from exc
    return netCDF4


def _text(obj, name: str) -> str:
    return str(getattr(obj, name, "")).strip()


def _list(names) -> str:
    return ", ".join(repr(n) for n in names) or "none"


def _classic_size(f) -> int:
    """Bytes that the variables of an open classic NetCDF file need, from its header; 0 for another format.

    Format: https://docs.unidata.ucar.edu/netcdf-c/current/file_format_specifications.html
    """
    magic = f.read(4)
    if magic[:3] != b"CDF" or magic[3:] not in (b"\x01", b"\x02", b"\x05"):
        return 0
    wide = 8 if magic[3] == 5 else 4  # counts; file offsets are 4 bytes only in the first version
    sizes = {1: 1, 2: 1, 3: 2, 4: 4, 5: 4, 6: 8, 7: 1, 8: 2, 9: 4, 10: 8, 11: 8}

    def number(width):
        data = f.read(width)
        if len(data) < width:
            raise EOFError
        return int.from_bytes(data, "big")

    def skip(size):
        if len(f.read(size + -size % 4)) < size:
            raise EOFError

    def entries():
        number(4)  # list tag
        return range(number(wide))

    def attributes():
        for _ in entries():
            skip(number(wide))
            kind = number(4)
            skip(number(wide) * sizes[kind])

    records = number(wide)
    dims = []
    for _ in entries():
        skip(number(wide))
        dims.append(number(wide))
    attributes()
    end, record_vars = 0, []
    for _ in entries():
        skip(number(wide))
        shape = [dims[number(wide)] for _ in range(number(wide))]
        attributes()
        size = sizes[number(4)]
        number(wide)  # vsize; it overflows for a large variable, so it is computed
        begin = number(4 if magic[3] == 1 else 8)
        size *= math.prod(shape[1:] if shape and not shape[0] else shape)
        if shape and not shape[0]:  # length 0 marks the record dimension
            record_vars.append((begin, size))
        elif size:
            end = max(end, begin + size)
    if records and records != 256 ** wide - 1:  # all ones: written as a stream, count unknown
        step = sum(s + -s % 4 for _, s in record_vars) if len(record_vars) > 1 else sum(s for _, s in record_vars)
        end = max([end] + [begin + (records - 1) * step + s for begin, s in record_vars if s])
    return end


def _check_classic_end(path) -> None:
    """Raise ``ValueError`` when a classic file ends before the last byte of a variable.

    The library reads the missing part as zeros. ``check_not_truncated`` leaves
    out the header, so it misses a cut that is shorter than the header.
    """
    with open(path, "rb") as f:
        try:
            need = _classic_size(f)
        except (EOFError, IndexError, KeyError):
            raise ValueError(f"{path}: file is truncated or damaged: its header is not complete") from None
        have = f.seek(0, os.SEEK_END)
    if have < need:
        raise ValueError(f"{path}: file is truncated ({have} bytes, its variables need {need})")


def _variable(ds, name: str, path):
    if name not in ds.variables:
        raise ValueError(f"{path}: the mesh names a variable {name!r}, which is not in the file")
    return ds.variables[name]


def _floats(var, path) -> np.ndarray:
    """Whole 1-D variable; missing values become NaN."""
    if var.ndim != 1 or var.dtype == str or var.dtype.kind not in "fiu":
        raise ValueError(f"{path}: variable {var.name!r} must be 1-D and numeric, not {var.dtype} with "
                         f"dimensions {var.dimensions}")
    a = var[:]
    return a.astype(np.float64).filled(np.nan) if np.ma.isMaskedArray(a) else a


def _coordinate_names(ds, names: List[str], path) -> tuple:
    """``(x name, y name, rest)`` of ``node_coordinates``; standard_name decides, else the order."""
    axes = [_AXES.get(_text(_variable(ds, n, path), "standard_name")) for n in names]
    for system in ("plane", "globe"):
        if (system, 0) in axes and (system, 1) in axes:
            x, y = names[axes.index((system, 0))], names[axes.index((system, 1))]
            break
    else:
        if len(names) < 2:
            raise ValueError(f"{path}: node_coordinates must name x and y, found {_list(names)}")
        x, y = names[:2]
    return x, y, [n for n, a in zip(names, axes) if n not in (x, y) and a is None]


def _depth_sign(var):
    """1 for a depth (down), -1 for an altitude (up), 0 for a contradiction, None for something else."""
    name = _text(var, "standard_name").lower().replace(" ", "_")
    by_positive = {"down": 1, "up": -1}.get(_text(var, "positive").lower())
    if not name:
        return by_positive
    by_name = 1 if name in _DOWN or name.startswith("sea_floor_depth") else -1 if name in _UP else None
    return 0 if by_name and by_positive and by_name != by_positive else by_name


def _ugrid_depth(ds, mesh: str, node_dim: str, skip: tuple, extra: list, path, notes: list):
    """``(variable, sign)`` of the one node depth or altitude, or None."""
    found = {}
    for name, var in ds.variables.items():
        if name in skip or node_dim not in var.dimensions or var.dtype == str:
            continue
        if _text(var, "location") not in ("", "node") or _text(var, "mesh") not in ("", mesh):
            continue
        sign = _depth_sign(var)
        if sign is not None or name in extra:
            found[name] = sign if var.ndim == 1 else 0
    if len(found) == 1 and all(found.values()):
        name, sign = found.popitem()
        return ds.variables[name], sign
    if found:
        notes.append(f"{path}: no depth was read, points[:, 2] is 0: {_list(found)} could hold it, and the "
                     "standard_name and positive attributes do not single out one constant depth or altitude")
    return None


def _faces(var, face_dim: str, n_nodes: int, start: int, pad_zero: bool, path, nc4) -> np.ndarray:
    """Zero-based int64 connectivity (n, 3) or (n, 4) of a connectivity variable, checked."""
    where = f"{path}: variable {var.name!r}"
    if var.ndim != 2 or var.dtype == str or var.dtype.kind not in "iuf":
        raise ValueError(f"{where} must be a 2-D table of node ids, not {var.dtype} with dimensions {var.dimensions}")
    if hasattr(var, "scale_factor") or hasattr(var, "add_offset"):
        raise ValueError(f"{where} holds packed values (scale_factor, add_offset), not node ids")
    if face_dim and face_dim not in var.dimensions:
        raise ValueError(f"{where} has dimensions {var.dimensions}, not the face_dimension {face_dim!r}")
    fills = [v for a in ("_FillValue", "missing_value") if hasattr(var, a)
             for v in np.atleast_1d(var.getncattr(a)).tolist()]
    if not hasattr(var, "_FillValue"):
        fills += [nc4.default_fillvals[var.dtype.str[1:]]] if var.dtype.str[1:] in nc4.default_fillvals else []
    fills += [0] if pad_zero else []

    var.set_auto_maskandscale(False)  # the mask of a masked array would cost memory and hide the fill value
    raw = var[:]
    if face_dim and var.dimensions[0] != face_dim:
        raw = raw.T
    n, width = raw.shape
    if not n:
        raise ValueError(f"{where} has no faces")
    if width < 3:
        raise ValueError(f"{where} has {width} nodes per face; 3 or 4 are needed")

    def missing(a):
        out = np.isnan(a) if a.dtype.kind == "f" else np.zeros(a.shape, dtype=bool)
        for v in fills:
            out |= a == v
        return out

    for v in fills:
        if start <= v < start + n_nodes and (raw == v).any():
            raise ValueError(f"{where}: the fill value {v} is also a valid node id, so triangles and quads "
                             "cannot be told apart")
    if width > 4:
        many = np.flatnonzero(~missing(raw[:, 4:]).all(axis=1))
        if many.size:
            hint = (" (or the table is transposed; then the mesh variable needs the attribute face_dimension)"
                    if n in (3, 4) and not face_dim else "")
            raise ValueError(f"{where}: {many.size} faces have more than 4 nodes, first at row {many[0]}{hint}; "
                             "only triangles and quads are supported")
    few = np.flatnonzero(missing(raw[:, :3]).any(axis=1))
    if few.size:
        raise ValueError(f"{where}: {few.size} faces have fewer than 3 nodes or a gap in the list, "
                         f"first at row {few[0]}")
    tri = missing(raw[:, 3]) if width > 3 else np.ones(n, dtype=bool)
    for k in range(min(width, 4)):
        col = raw[:, k] if k < 3 else raw[~tri, 3]
        if col.size and (col.dtype.kind == "f") and (col != np.rint(col)).any():
            raise ValueError(f"{where} has node ids that are not integers")
        if col.size and (col.min() < start or col.max() >= start + n_nodes):
            bad = int(col.min() if col.min() < start else col.max())
            raise ValueError(f"{where}: node id {bad} is out of range; the file has {n_nodes} nodes and its ids "
                             f"start at {start} (attribute start_index)")
    if width > 3:  # a triangle can also repeat a node
        tri |= (raw[:, 3] == raw[:, 2]) | (raw[:, 3] == raw[:, 0])
    k = 3 if tri.all() else 4
    if raw.dtype == np.int64 and raw.dtype.isnative and raw.shape[1] == k and raw.flags.c_contiguous \
            and raw.flags.writeable:
        conn = raw
    else:
        conn = np.empty((n, k), dtype=np.int64)
        conn[:, :3] = raw[:, :3]
        if k == 4:
            np.copyto(conn[:, 3], raw[:, 3], casting="unsafe", where=~tri)
    if k == 4:
        conn[tri, 3] = conn[tri, 0]
    conn -= start
    return conn


def _start_index(var, default: int, path) -> int:
    start = getattr(var, "start_index", default)
    try:
        if float(start) in (0.0, 1.0):
            return int(float(start))
    except (TypeError, ValueError):
        pass
    raise ValueError(f"{path}: variable {var.name!r} has start_index {start!r}; UGRID allows 0 or 1")


def _adcirc_segments(ds, n_nodes: int, path, notes: list) -> tuple:
    """``(boundary_segments, present)`` from the ADCIRC boundary variables."""
    segments: list = []
    present = False

    def ints(name):
        var = ds.variables[name]
        if var.ndim != 1 or var.dtype == str or var.dtype.kind not in "iu":
            raise ValueError(f"{path}: boundary variable {name!r} must be a 1-D integer list")
        var.set_auto_maskandscale(False)
        return var[:].astype(np.int64)

    for kind, count, nodes, types in (("open", "nvdll", "nbdv", "ibtypee"), ("flow", "nvell", "nbvv", "ibtype")):
        have = [v for v in (count, nodes) if v in ds.variables]
        if not have:
            continue
        if len(have) == 1:
            notes.append(f"{path}: {kind} boundary segments were not read: the file has {have[0]!r} but not "
                         f"{(set((count, nodes)) - set(have)).pop()!r}")
            continue
        present = True
        counts, ids = ints(count), ints(nodes)
        ibtypes = ints(types).tolist() if types in ds.variables else [-1] * len(counts)
        used = int(counts.sum())
        if (counts < 0).any() or used > len(ids) or len(ibtypes) != len(counts):
            raise ValueError(f"{path}: the boundary variables {count!r}, {nodes!r} and {types!r} do not fit together")
        # ADCIRC counts both sides of an internal barrier in the length; the unused end is 0.
        if ids[used:].any():
            notes.append(f"{path}: {np.count_nonzero(ids[used:])} node ids at the end of {nodes!r} belong to no "
                         "segment and were not read")
        ids = ids[:used]
        if used and (ids.min() < 1 or ids.max() > n_nodes):
            bad = int(ids.min() if ids.min() < 1 else ids.max())
            raise ValueError(f"{path}: {nodes!r} holds node id {bad}; the file has nodes 1 to {n_nodes}")
        for part, ibtype in zip(np.split(ids - 1, np.cumsum(counts)[:-1]) if len(counts) else [], ibtypes):
            # ADCIRC writes -99999 when fort.14 has no IBTYPEE
            segments.append({"kind": kind, "ibtype": ibtype if ibtype >= 0 else None, "nodes": part.astype(int)})
    barriers = sum(s["kind"] == "flow" and s["ibtype"] in _IBTYPE_1SIDED_BARRIER | _IBTYPE_2SIDED_BARRIER
                   for s in segments)
    lost = [v for v in _BARRIER_VARS if v in ds.variables]
    if barriers and lost:
        notes.append(f"{path}: {barriers} barrier segments keep only their front nodes and IBTYPE; "
                     f"{_list(lost)} were not read")
    return segments, present


def _choose_mesh(ds, mesh: Optional[str], path, notes: list) -> Optional[str]:
    """Name of the 2D ``mesh_topology`` variable to read; None for ADCIRC variables without one."""
    dims = {}
    for name, var in ds.variables.items():
        if _text(var, "cf_role") == "mesh_topology":
            dim = getattr(var, "topology_dimension", 2 if hasattr(var, "face_node_connectivity") else "unknown")
            dims[name] = int(dim) if str(dim).strip().isdigit() else dim
    flat = [n for n, d in dims.items() if d == 2]
    if mesh is not None:
        if mesh not in dims:
            raise ValueError(f"{path}: no mesh {mesh!r} in the file; it has {_list(dims)}")
        flat = [n for n in flat if n == mesh]
    if len(flat) > 1:
        raise ValueError(f"{path}: the file has several 2D meshes ({_list(flat)}); choose one with "
                         "CHILmesh.read_from_netcdf(..., mesh=name)")
    others = [f"{n!r} (topology_dimension {d})" for n, d in dims.items() if mesh in (None, n) and n not in flat]
    if not flat and dims:
        raise ValueError(f"{path}: no 2D mesh in the file, only {', '.join(others)}; "
                         "1D and 3D topologies are not supported")
    if flat:
        if others:
            notes.append(f"{path}: only the 2D mesh {flat[0]!r} was read, not {', '.join(others)}")
        return flat[0]
    if not {"x", "y", "element"} <= set(ds.variables):
        groups = f"; groups are not searched ({_list(ds.groups)})" if ds.groups else ""
        raise ValueError(f"{path}: no mesh in the file: it has no variable with cf_role 'mesh_topology' and not the "
                         f"ADCIRC variables 'x', 'y' and 'element'{groups}")
    return None


def _read(ds, mesh: Optional[str], path, notes: list, nc4) -> tuple:
    """``(points, connectivity, segments, boundaries present, grid name)`` of an open dataset."""
    ds.set_always_mask(False)
    name = _choose_mesh(ds, mesh, path, notes)
    adcirc = name is None or name == "adcirc_mesh" or _text(ds, "model") == "ADCIRC"
    if name is None:
        coords, face_name, face_dim = ["x", "y"], "element", ""
    else:
        topo = ds.variables[name]
        coords, face_name = _text(topo, "node_coordinates").split(), _text(topo, "face_node_connectivity")
        face_dim = _text(topo, "face_dimension")
        if not coords or not face_name:
            raise ValueError(f"{path}: mesh {name!r} needs the attributes node_coordinates and "
                             "face_node_connectivity")
        if _text(topo, "boundary_node_connectivity"):
            notes.append(f"{path}: the boundary edges of mesh {name!r} (boundary_node_connectivity) were not read")
    x_name, y_name, extra = _coordinate_names(ds, coords, path)
    x_var, y_var = _variable(ds, x_name, path), _variable(ds, y_name, path)
    if x_var.dimensions != y_var.dimensions:
        raise ValueError(f"{path}: {x_name!r} and {y_name!r} have different dimensions")

    x = _floats(x_var, path)
    points = np.zeros((len(x), 3))
    points[:, 0] = x
    del x
    points[:, 1] = _floats(y_var, path)
    bad = int(np.count_nonzero(~np.isfinite(points[:, :2]).all(axis=1)))
    if bad:
        raise ValueError(f"{path}: {bad} nodes have missing or non-finite coordinates in {x_name!r} or {y_name!r}")
    if adcirc and "depth" in ds.variables and ds.variables["depth"].dimensions == x_var.dimensions:
        depth = ds.variables["depth"], 1
    else:
        depth = _ugrid_depth(ds, name or "", x_var.dimensions[0], (x_name, y_name), extra, path, notes)
    if depth is not None:
        z = _floats(depth[0], path)
        points[:, 2] = z if depth[1] > 0 else 0.0 - z
        lost = int(np.count_nonzero(~np.isfinite(z)))
        if lost:
            notes.append(f"{path}: {lost} nodes have no finite value in {depth[0].name!r}; points[:, 2] is not "
                         "finite there")
        del z

    face_var = _variable(ds, face_name, path)
    start = _start_index(face_var, 1 if adcirc else 0, path)
    conn = _faces(face_var, face_dim, len(points), start, adcirc and start == 1, path, nc4)
    segments, present = _adcirc_segments(ds, len(points), path, notes) if adcirc else ([], False)
    return points, conn, segments, present, (_text(ds, "agrid") if adcirc else "") or Path(path).stem


def read_netcdf_mesh(filename, compute_layers: bool = True, compute_adjacencies: Optional[bool] = None, *,
                     mesh: Optional[str] = None, _stacklevel: int = 2) -> "CHILmesh":
    """Read a mesh from a NetCDF file; see :meth:`chilmesh.CHILmesh.read_from_netcdf`.

    Example:
        >>> import os, tempfile, netCDF4
        >>> from chilmesh import CHILmesh
        >>> p = os.path.join(tempfile.mkdtemp(), "mesh.nc")
        >>> with netCDF4.Dataset(p, "w") as d:
        ...     for name, size in (("node", 4), ("face", 2), ("three", 3)):
        ...         _ = d.createDimension(name, size)
        ...     d.createVariable("mesh2d", "i4").setncatts(dict(
        ...         cf_role="mesh_topology", topology_dimension=2,
        ...         node_coordinates="node_x node_y", face_node_connectivity="face_nodes"))
        ...     d.createVariable("node_x", "f8", ("node",))[:] = [0.0, 1.0, 1.0, 0.0]
        ...     d.createVariable("node_y", "f8", ("node",))[:] = [0.0, 0.0, 1.0, 1.0]
        ...     d.createVariable("face_nodes", "i4", ("face", "three"))[:] = [[0, 1, 2], [0, 2, 3]]
        >>> CHILmesh.read_from_netcdf(p).connectivity_list.tolist()
        [[0, 1, 2], [0, 2, 3]]

    Tested by: tests/test_netcdf_mesh.py.
    """
    import warnings

    from .CHILmesh import CHILmesh

    nc4 = _import_netcdf4()
    path = os.fspath(filename)
    notes: list = []
    try:
        with nc4.Dataset(path) as ds:
            check_not_truncated(ds, path)
            _check_classic_end(path)
            points, conn, segments, present, grid_name = _read(ds, mesh, path, notes, nc4)
    except (OSError, RuntimeError) as exc:
        if isinstance(exc, OSError) and (exc.errno or 0) > 0:
            raise  # missing file, no permission
        raise ValueError(f"{path}: the NetCDF library cannot read this file ({exc}); it is not NetCDF, "
                         "damaged or cut short") from exc
    for note in notes:
        warnings.warn(note, UserWarning, stacklevel=_stacklevel)

    out = CHILmesh(connectivity=conn, points=points, grid_name=grid_name, compute_layers=False,
                   compute_adjacencies=False, build_spatial_indices=False)  # built once below
    out.boundary_segments = segments
    out.boundaries_present = present
    if compute_layers or compute_adjacencies:
        out._build_adjacencies()
    if compute_layers:
        out._peel()
    out._defer_spatial_indices()
    return out
