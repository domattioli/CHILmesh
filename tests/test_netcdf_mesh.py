"""NetCDF mesh reader: UGRID 2D topologies and ADCIRC output files."""
import subprocess
import sys

import numpy as np
import pytest

from chilmesh import CHILmesh, examples

X = [0.0, 1.0, 2.0, 0.0, 1.0, 2.0]
Y = [0.0, 0.0, 0.0, 1.0, 1.0, 1.0]
QUAD_TRI = [[0, 1, 4, 3], [1, 2, 5, -1], [1, 5, 4, -1]]  # zero-based, -1 pads
TRIS = [[0, 1, 4], [0, 4, 3], [1, 2, 5], [1, 5, 4]]


def test_import_and_error_without_netcdf4(tmp_path):
    code = ("import sys; sys.modules['netCDF4'] = None; import chilmesh\n"
            "try: chilmesh.CHILmesh.load(sys.argv[1])\n"
            "except ImportError as e: print(e)")
    path = tmp_path / "m.nc"
    path.write_bytes(b"")
    r = subprocess.run([sys.executable, "-c", code, str(path)], capture_output=True, text=True)
    assert r.returncode == 0 and "chilmesh[netcdf]" in r.stdout, r.stderr


try:
    import netCDF4
except ImportError:
    netCDF4 = None
needs_nc = pytest.mark.skipif(netCDF4 is None, reason="netCDF4 (extra: netcdf) not installed")


def ugrid(path, faces=QUAD_TRI, *, x=X, y=Y, start=0, start_attr=True, dtype="i4", fill=-1, transpose=False,
          fmt="NETCDF4", node_vars=(), topo=None, name="mesh2d", conn_attrs=None, zlib=False, mode="w", xy_dtype="f8"):
    """Write one UGRID mesh; ``node_vars`` holds (name, values, attributes)."""
    faces = np.asarray(faces)
    ids = np.where(faces < 0, 0, faces + start)
    with netCDF4.Dataset(str(path), mode, format=fmt) as d:
        node, face, width = name + "_nNodes", name + "_nFaces", name + "_nMax"
        d.createDimension(node, len(x))
        d.createDimension(face, len(faces))
        d.createDimension(width, faces.shape[1])
        attrs = dict(cf_role="mesh_topology", topology_dimension=2, node_coordinates=f"{name}_x {name}_y",
                     face_node_connectivity=f"{name}_faces")
        if transpose:
            attrs["face_dimension"] = face
        attrs.update(topo or {})
        d.createVariable(name, "i4").setncatts({k: v for k, v in attrs.items() if v is not None})
        d.createVariable(f"{name}_x", xy_dtype, (node,), zlib=zlib)[:] = x
        d.createVariable(f"{name}_y", xy_dtype, (node,), zlib=zlib)[:] = y
        dims = (width, face) if transpose else (face, width)
        v = d.createVariable(f"{name}_faces", dtype, dims, fill_value=fill, zlib=zlib)
        if start_attr:
            v.start_index = np.int32(start)
        v.setncatts(conn_attrs or {})
        v.set_auto_mask(False)
        table = np.where(faces < 0, 0 if fill in (None, False) else fill, ids)
        v[:] = table.T if transpose else table
        for var, values, var_attrs in node_vars:
            nv = d.createVariable(var, "f8", (node,), fill_value=var_attrs.pop("_FillValue", None))
            nv.setncatts(var_attrs)
            nv[:] = values
    return path


def adcirc(path, mesh, *, fmt="NETCDF4_CLASSIC", topology=True, dtype="i4", barrier=False, skip=(), pad=0):
    """Write the mesh variables of ``defineMeshVariables`` in ADCIRC src/netcdfio.F90."""
    opens = [s for s in mesh.boundary_segments if s["kind"] == "open"]
    flows = [s for s in mesh.boundary_segments if s["kind"] == "flow"]
    with netCDF4.Dataset(str(path), "w", format=fmt) as d:
        d.setncatts(dict(model="ADCIRC", agrid=mesh.grid_name or "grid"))
        d.createDimension("time", None)
        conn = mesh.connectivity_list
        for name, size in (("node", mesh.n_verts), ("nfaces", mesh.n_elems), ("nvertex", conn.shape[1])):
            d.createDimension(name, size)

        def put(name, kind, dims, values, **attrs):
            if name not in skip:
                v = d.createVariable(name, kind, dims)
                v.setncatts(attrs)
                v[:] = values

        put("time", "f8", ("time",), [10.0])
        put("x", "f8", ("node",), mesh.points[:, 0])
        put("y", "f8", ("node",), mesh.points[:, 1])
        ids = conn + 1
        if conn.shape[1] == 4:
            ids = np.where((conn[:, 3] == conn[:, 0])[:, None] & (np.arange(4) == 3), 0, ids)
        put("element", dtype, ("nfaces", "nvertex"), ids, cf_role="face_node_connectivity", start_index=np.int32(1))
        if topology:
            d.createVariable("adcirc_mesh", "i4").setncatts(dict(
                cf_role="mesh_topology", topology_dimension=np.int32(2), node_coordinates="x y",
                face_node_connectivity="element"))
        for segs, dims, names in ((opens, ("nope", "neta"), ("nvdll", "ibtypee", "nbdv")),
                                  (flows, ("nbou", "nvel"), ("nvell", "ibtype", "nbvv"))):
            if not segs:
                continue
            nodes = np.concatenate([s["nodes"] for s in segs]) + 1
            d.createDimension(dims[0], len(segs))
            d.createDimension(dims[1], len(nodes) + pad)
            put(names[0], "i4", (dims[0],), [len(s["nodes"]) for s in segs])
            put(names[1], "i4", (dims[0],), [-99999 if s["ibtype"] is None else s["ibtype"] for s in segs])
            put(names[2], "i4", (dims[1],), np.concatenate([nodes, np.zeros(pad, dtype=int)]))
            if barrier and segs is flows:
                put("barht", "f8", (dims[1],), np.ones(len(nodes) + pad))
        put("depth", "f8", ("node",), mesh.points[:, 2], standard_name="depth below geoid")
        put("zeta_max", "f8", ("node",), np.zeros(mesh.n_verts))
    return path


def load(path, **kw):
    return CHILmesh.read_from_netcdf(path, compute_layers=False, **kw)


def with_depth(mesh):
    mesh.points[:, 2] = np.linspace(-5.0, 100.0, mesh.n_verts)
    return mesh


# --- UGRID -----------------------------------------------------------------
@needs_nc
@pytest.mark.parametrize("fmt, dtype", [("NETCDF4", "i4"), ("NETCDF4", "i8"), ("NETCDF4", "u4"), ("NETCDF4", "f8"),
                                        ("NETCDF3_CLASSIC", "i4"), ("NETCDF3_64BIT_OFFSET", "i4"),
                                        ("NETCDF3_64BIT_DATA", "i8")])
@pytest.mark.parametrize("start", [0, 1])
@pytest.mark.parametrize("transpose", [False, True])
def test_mixed_mesh(tmp_path, fmt, dtype, start, transpose):
    m = load(ugrid(tmp_path / "m.nc", fmt=fmt, dtype=dtype, start=start, transpose=transpose,
                   fill=99999 if dtype == "u4" else -1, zlib=fmt == "NETCDF4"))
    assert m.connectivity_list.tolist() == [[0, 1, 4, 3], [1, 2, 5, 1], [1, 5, 4, 1]]
    assert m.connectivity_list.dtype == np.int64 and m.type == "Mixed-Element" and m.grid_name == "m"
    assert m.points.tolist() == [[a, b, 0.0] for a, b in zip(X, Y)]


@needs_nc
@pytest.mark.parametrize("dtype", ["i4", "i8"])
def test_triangles_and_padded_triangles_give_three_columns(tmp_path, dtype):
    m = load(ugrid(tmp_path / "a.nc", TRIS, dtype=dtype, fill=None))
    wide = load(ugrid(tmp_path / "b.nc", [t + [-1, -1, -1] for t in TRIS], dtype=dtype))
    assert m.connectivity_list.tolist() == wide.connectivity_list.tolist() == TRIS


@needs_nc
def test_missing_start_index_is_zero(tmp_path):
    assert load(ugrid(tmp_path / "a.nc", start_attr=False)).connectivity_list[0].tolist() == [0, 1, 4, 3]
    with pytest.raises(ValueError, match="node id 6 is out of range.*start_index"):
        load(ugrid(tmp_path / "b.nc", start=1, start_attr=False))


@needs_nc
def test_default_fill_value_and_repeated_node_pad_a_triangle(tmp_path):
    p = ugrid(tmp_path / "a.nc", fill=None)
    with netCDF4.Dataset(p, "a") as d:
        d["mesh2d_faces"][1:, 3] = netCDF4.default_fillvals["i4"]
    assert load(p).connectivity_list[1:].tolist() == [[1, 2, 5, 1], [1, 5, 4, 1]]
    p = ugrid(tmp_path / "b.nc", [[0, 1, 4, 3], [1, 2, 5, 5], [1, 5, 4, 1]])
    assert load(p).connectivity_list[1:].tolist() == [[1, 2, 5, 1], [1, 5, 4, 1]]


@needs_nc
def test_clockwise_faces_turn(tmp_path):
    m = load(ugrid(tmp_path / "a.nc", [[0, 3, 4, 1], [1, 5, 2, -1]]))
    assert (m.signed_area() > 0).all() and m.connectivity_list[1, 3] == m.connectivity_list[1, 0]


@needs_nc
def test_x_and_y_follow_standard_name(tmp_path):
    p = ugrid(tmp_path / "a.nc", topo={"node_coordinates": "mesh2d_y mesh2d_x"})
    with netCDF4.Dataset(p, "a") as d:
        d["mesh2d_x"].standard_name, d["mesh2d_y"].standard_name = "longitude", "latitude"
    assert load(p).points[:, 0].tolist() == X


@needs_nc
@pytest.mark.parametrize("attrs, sign", [
    (dict(standard_name="sea_floor_depth_below_geoid"), 1), (dict(standard_name="depth", positive="down"), 1),
    (dict(standard_name="altitude"), -1), (dict(positive="up"), -1), (dict(positive="down"), 1),
    (dict(standard_name="sea_surface_height_above_geoid", positive="up"), 0), (dict(long_name="depth"), 0),
    (dict(standard_name="altitude", location="face"), 0), (dict(standard_name="altitude", mesh="other"), 0)])
def test_depth_sign(tmp_path, attrs, sign):
    z = np.arange(6.0)
    m = load(ugrid(tmp_path / "a.nc", node_vars=[("z", z, dict(attrs))]))
    assert m.points[:, 2].tolist() == (sign * z).tolist() and not np.signbit(m.points[0, 2])


@needs_nc
@pytest.mark.parametrize("node_vars", [
    [("a", X, dict(standard_name="depth")), ("b", X, dict(standard_name="altitude"))],
    [("a", X, dict(standard_name="depth", positive="up"))]])
def test_ambiguous_depth_warns(tmp_path, node_vars):
    p = ugrid(tmp_path / "a.nc", node_vars=[(n, v, dict(a)) for n, v, a in node_vars])
    with pytest.warns(UserWarning, match="no depth was read.*'a'") as rec:
        m = load(p)
    assert not m.points[:, 2].any() and rec[0].filename == __file__


@needs_nc
def test_missing_depth_is_nan_with_a_warning(tmp_path):
    p = ugrid(tmp_path / "a.nc", node_vars=[("z", [1, 2, -999, 4, 5, 6], dict(standard_name="depth", _FillValue=-999.0))])
    with pytest.warns(UserWarning, match="1 nodes have no finite value in 'z'"):
        assert np.isnan(load(p).points[2, 2])


@needs_nc
def test_several_meshes_need_a_choice(tmp_path):
    p = ugrid(tmp_path / "a.nc", name="one")
    ugrid(p, TRIS, name="two", mode="a")
    with pytest.raises(ValueError, match="several 2D meshes.*'one', 'two'"):
        CHILmesh.load(p)
    assert load(p, mesh="two").connectivity_list.tolist() == TRIS
    with pytest.raises(ValueError, match="no mesh 'three'"):
        load(p, mesh="three")


@needs_nc
def test_other_topologies(tmp_path):
    p = ugrid(tmp_path / "a.nc")
    with netCDF4.Dataset(p, "a") as d:
        d.createVariable("net", "i4").setncatts(dict(cf_role="mesh_topology", topology_dimension=1))
    with pytest.warns(UserWarning, match="only the 2D mesh 'mesh2d' was read, not 'net'"):
        assert load(p).n_elems == 3
    with pytest.raises(ValueError, match="1D and 3D"):
        load(p, mesh="net")
    for dim in (1, 3):
        with pytest.raises(ValueError, match=f"topology_dimension {dim}"):
            load(ugrid(tmp_path / f"{dim}.nc", topo={"topology_dimension": dim}))


@needs_nc
@pytest.mark.parametrize("kw, match", [
    (dict(faces=[[0, 1, 2, 5, 4], [0, 4, 3, -1, -1]]), "1 faces have more than 4 nodes, first at row 0"),
    (dict(faces=[[0, 1, 4, 3], [1, 2, -1, -1]]), "fewer than 3 nodes or a gap"),
    (dict(faces=[[0, 1, 4, 3], [1, -1, 2, 5]]), "fewer than 3 nodes or a gap"),
    (dict(faces=[[0, 1], [1, 2]]), "2 nodes per face"),
    (dict(faces=[[0, 1, 4], [0, 4, 6]]), "node id 6 is out of range"),
    (dict(faces=[[0, 1, 4, 3], [1, 2, 5, 77]]), "node id 77 is out of range"),
    (dict(faces=np.zeros((0, 3), int)), "no faces"),
    (dict(fill=0), "fill value 0 is also a valid node id"),
    (dict(faces=[[0, 1, 4, 3], [1, 2, 5, 4]], start=1, conn_attrs={"start_index": 2}), "start_index"),
    (dict(faces=np.array(TRIS).T.tolist() * 1 + [[0, 0, 0, 0]], fill=None, topo={"face_dimension": "nope"}),
     "face_dimension 'nope'"),
    (dict(conn_attrs={"scale_factor": 2.0}), "packed"),
    (dict(x=[0, 1, np.nan, 0, 1, 2]), "1 nodes have missing or non-finite"),
    (dict(y=[0, 1, np.inf, 0, 1, 2]), "1 nodes have missing or non-finite"),
    (dict(x=[0, 1, netCDF4.default_fillvals["f8"] if netCDF4 else 0, 0, 1, 2]), "1 nodes have missing"),
    (dict(topo={"face_node_connectivity": None}), "needs the attributes"),
    (dict(topo={"face_node_connectivity": "gone"}), "'gone', which is not in the file"),
    (dict(topo={"node_coordinates": "mesh2d_x"}), "x and y"),
])
def test_refused(tmp_path, kw, match):
    with pytest.raises(ValueError, match=match):
        load(ugrid(tmp_path / "a.nc", **kw))


@needs_nc
def test_non_integer_ids_and_transposed_table_without_face_dimension(tmp_path):
    p = ugrid(tmp_path / "a.nc", TRIS, dtype="f8")
    with netCDF4.Dataset(p, "a") as d:
        d["mesh2d_faces"][0, 1] = 1.5
    with pytest.raises(ValueError, match="not integers"):
        load(p)
    p = ugrid(tmp_path / "b.nc", TRIS + [[0, 1, 5]], transpose=True, topo={"face_dimension": None})
    with pytest.raises(ValueError, match="face_dimension"):
        load(p)


# --- date line and longitude range -------------------------------------------
@needs_nc
@pytest.mark.parametrize("lon", [[178, 180, 182] * 2, [178, 180, -178] * 2, [359, 1, 3] * 2])
def test_longitudes(tmp_path, lon):
    tris = [[0, 1, 4], [0, 4, 3], [1, 2, 5], [1, 5, 4]]
    m = load(ugrid(tmp_path / "a.nc", tris, x=lon, y=[0, 0, 0, 1, 1, 1], xy_dtype="f4"))
    assert m.points[:, 0].tolist() == lon and m.connectivity_list.tolist() == tris
    assert np.allclose(m.signed_area(), 1.0)


# --- ADCIRC --------------------------------------------------------------------
@needs_nc
@pytest.mark.parametrize("kw", [{}, dict(topology=False), dict(fmt="NETCDF3_CLASSIC"), dict(pad=3),
                                dict(fmt="NETCDF4", dtype="i8")])
@pytest.mark.parametrize("name", ["donut", "block_o", "structured"])
def test_adcirc_equals_fort14(tmp_path, name, kw):
    mesh = with_depth(getattr(examples, name)())
    if not mesh.boundary_segments:
        ring = np.array([0, 1, 2])
        mesh.boundary_segments = [{"kind": "open", "ibtype": None, "nodes": ring},
                                  {"kind": "flow", "ibtype": 20, "nodes": ring + 1},
                                  {"kind": "flow", "ibtype": 1, "nodes": ring + 3}]
    f14 = tmp_path / "fort.14"
    mesh.write_to_fort14(str(f14))
    a = CHILmesh.read_from_fort14(f14)
    b = CHILmesh.load(adcirc(tmp_path / "fort.63.nc", a, **kw))
    assert np.array_equal(a.points, b.points) and np.array_equal(a.connectivity_list, b.connectivity_list)
    assert a.connectivity_list.dtype == b.connectivity_list.dtype and a.type == b.type
    assert a.grid_name == b.grid_name and b.boundaries_present and a.n_layers == b.n_layers > 0
    assert len(a.boundary_segments) == len(b.boundary_segments)
    for s, t in zip(a.boundary_segments, b.boundary_segments):
        assert (s["kind"], s["ibtype"], s["nodes"].tolist()) == (t["kind"], t["ibtype"], t["nodes"].tolist())


def small():
    m = CHILmesh(np.array(TRIS), np.column_stack([X, Y, X]), "g", compute_layers=False)
    m.boundary_segments = [{"kind": "flow", "ibtype": 24, "nodes": np.array([0, 1])},
                           {"kind": "flow", "ibtype": 0, "nodes": np.array([4, 5])}]
    return m


@needs_nc
def test_adcirc_losses_warn(tmp_path):
    with pytest.warns(UserWarning, match="1 barrier segments keep only.*'barht'"):
        assert len(load(adcirc(tmp_path / "a.nc", small(), barrier=True)).boundary_segments) == 2
    with pytest.warns(UserWarning, match="flow boundary segments were not read.*'nvell'"):
        m = load(adcirc(tmp_path / "b.nc", small(), skip=("nvell",)))
    assert m.boundary_segments == [] and not m.boundaries_present
    p = adcirc(tmp_path / "c.nc", small(), pad=2)
    with netCDF4.Dataset(p, "a") as d:
        d["nbvv"][-1] = 3
    with pytest.warns(UserWarning, match="belong to no segment"):
        load(p)


@needs_nc
@pytest.mark.parametrize("var, value, match", [("nbvv", 7, "holds node id 7"), ("nbvv", 0, "holds node id 0"),
                                               ("nvell", 9, "do not fit"), ("element", 0, "fewer than 3|out of range")])
def test_adcirc_bad_values(tmp_path, var, value, match):
    p = adcirc(tmp_path / "a.nc", small())
    with netCDF4.Dataset(p, "a") as d:
        d[var][(0,) * d[var].ndim] = value
    with pytest.raises(ValueError, match=match):
        load(p)


# --- files without a readable mesh ----------------------------------------------
@needs_nc
def test_no_mesh_and_unreadable_files(tmp_path):
    p = tmp_path / "fort.61.nc"
    with netCDF4.Dataset(p, "w") as d:
        d.createDimension("station", 2)
        d.createVariable("x", "f8", ("station",))[:] = 0
    with pytest.raises(ValueError, match="no mesh in the file"):
        CHILmesh.load(p)
    p.write_text("version https://git-lfs.github.com/spec/v1\n")
    with pytest.raises(ValueError, match="cannot read this file"):
        CHILmesh.load(p)
    with pytest.raises(FileNotFoundError):
        CHILmesh.read_from_netcdf(tmp_path / "none.nc")


@needs_nc
@pytest.mark.parametrize("fmt", ["NETCDF3_CLASSIC", "NETCDF3_64BIT_OFFSET", "NETCDF3_64BIT_DATA", "NETCDF4"])
def test_cut_file_is_refused(tmp_path, fmt):
    p = tmp_path / "a.nc"
    whole = ugrid(p, fmt=fmt, node_vars=[("z", np.arange(6.0) + 1, dict(standard_name="depth"))]).read_bytes()
    assert load(p).n_elems == 3
    for size in [len(whole) - 1, len(whole) - 9, len(whole) - 60, len(whole) // 2, 40, 4]:
        p.write_bytes(whole[:size])
        with pytest.raises(ValueError):
            load(p)


@needs_nc
@pytest.mark.parametrize("fmt", ["NETCDF3_CLASSIC", "NETCDF3_64BIT_OFFSET", "NETCDF3_64BIT_DATA"])
def test_classic_size_counts_records(tmp_path, fmt):
    from chilmesh.adcirc_netcdf_io import _classic_size

    p = tmp_path / "a.nc"
    for kinds in (["f8"], ["i2"], ["f8", "i2", "f4"]):  # one record variable is not padded
        with netCDF4.Dataset(p, "w", format=fmt) as d:
            d.title = "abc"
            d.createDimension("time", None)
            d.createDimension("n", 3)
            d.createVariable("fixed", "f8", ("n",))[:] = 1
            for i, kind in enumerate(kinds):
                d.createVariable(f"v{i}", kind, ("time", "n"))[:] = np.ones((5, 3))
        with open(p, "rb") as f:
            need = _classic_size(f)
        assert p.stat().st_size - 3 <= need <= p.stat().st_size
