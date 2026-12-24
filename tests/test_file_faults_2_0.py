"""Damaged files are refused, and nothing in a mesh file is lost without a warning."""
import dataclasses
import warnings

import numpy as np
import pytest

from chilmesh import CHILmesh
from chilmesh.fort14_io import (
    FlowBoundary, Fort14ParseError, TruncatedBoundaryWarning, read_fort14_raw, write_fort14_raw,
)
from chilmesh.gr3_io import Gr3ParseError

NODES = ["1 0 0 1", "2 1 0 1", "3 1 1 1", "4 0 1 1"]
ELEMS = ["1 3 1 2 3", "2 3 1 3 4"]
WEIR = ["0", "0", "1", "2", "2 24", "1 3 1.5 1.0 0.9", "2 4 1.5 1.0 0.9"]


def put(tmp_path, tail=(), nodes=NODES, elems=ELEMS, name="m.14"):
    p = tmp_path / name
    p.write_text("\n".join(["g", f"{len(elems)} {len(nodes)}", *nodes, *elems, *tail]) + "\n")
    return p


def mesh_of(p, **kw):
    return CHILmesh.read_from_fort14(p, compute_layers=False, **kw)


def gr3_of(p):
    return CHILmesh.read_from_gr3(p, compute_layers=False)


READERS = [pytest.param(mesh_of, id="mesh"), pytest.param(read_fort14_raw, id="raw"), pytest.param(gr3_of, id="gr3")]
FORT14 = READERS[:2]


def caught(call, *a, **kw):
    with warnings.catch_warnings(record=True) as rec:
        warnings.simplefilter("always")
        out = call(*a, **kw)
    return out, rec


# --- ids -----------------------------------------------------------------------
def test_permuted_element_ids_are_kept(tmp_path):
    p = put(tmp_path, elems=["2 3 1 3 4", "1 3 1 2 3"])
    mesh = mesh_of(p, report=True)
    assert mesh.connectivity_list.tolist() == [[0, 2, 3], [0, 1, 2]]
    assert mesh.source_element_ids.tolist() == [2, 1]
    text = mesh.last_fort14_report.by_block("elements")[0].detail
    assert "file order" in text and "source_element_ids" in text and "not kept" not in text
    assert mesh.copy().source_element_ids.tolist() == [2, 1]
    assert mesh.write_to_gr3(tmp_path / "m.gr3")["element_id_map"] == {2: 1, 1: 2}
    mesh.write_to_fort14(tmp_path / "o.14", report=True)
    assert mesh.last_fort14_write_report.by_block("elements")[0].status == "dropped"
    assert not hasattr(mesh_of(tmp_path / "o.14"), "source_element_ids")


def test_permuted_element_ids_in_2dm(tmp_path):
    p = tmp_path / "m.2dm"
    p.write_text("MESH2D\nE3T 2 1 3 4 1\nE3T 1 1 2 3 1\nND 1 0 0 1\nND 2 1 0 1\nND 3 1 1 1\nND 4 0 1 1\n")
    mesh = CHILmesh.read_from_2dm(p, compute_layers=False)
    assert mesh.source_element_ids.tolist() == [2, 1]
    assert mesh.connectivity_list[0].tolist() == [0, 2, 3]


def test_ids_in_order_leave_no_source_ids(tmp_path):
    mesh = mesh_of(put(tmp_path))
    assert getattr(mesh, "source_element_ids", None) is None
    assert getattr(mesh, "source_node_ids", None) is None


def test_permuted_node_ids_go_to_id_order(tmp_path):
    mesh = mesh_of(put(tmp_path, nodes=[NODES[1], NODES[0], *NODES[2:]]))
    assert mesh.points[:2, 0].tolist() == [0, 1]  # row k is node k + 1, so no id is lost
    assert getattr(mesh, "source_node_ids", None) is None


# --- raw writer --------------------------------------------------------------------
@pytest.mark.parametrize("b, rows", [
    (FlowBoundary(24, [1, 2], [3, 4], [1.5, 2.0], [[1.0, 0.9], [1.0, 0.8]]), ["1 3 1.5 1.0 0.9", "2 4 2.0 1.0 0.8"]),
    (FlowBoundary(23, [1, 2], None, [1.5, 2.0], [[1.0], [0.9]]), ["1 1.5 1.0", "2 2.0 0.9"]),
    (FlowBoundary(24, [1], [3], [1.5], [[1.0]], [["3", "1.50", "1.0", "!c"]]), ["1 3 1.50 1.0 !c"]),
    (FlowBoundary(0, [1, 2]), ["1", "2"]),
])
def test_flow_boundary_built_in_code_is_written(tmp_path, b, rows):
    raw = dataclasses.replace(read_fort14_raw(put(tmp_path)), flow_boundaries=[b])
    write_fort14_raw(raw, tmp_path / "o.14")
    assert (tmp_path / "o.14").read_text().splitlines()[-len(rows):] == rows
    back = read_fort14_raw(tmp_path / "o.14").flow_boundaries[0]
    assert (back.nodes, back.back_nodes, back.heights, back.coeffs) == (b.nodes, b.back_nodes, b.heights, b.coeffs)
    write_fort14_raw(read_fort14_raw(tmp_path / "o.14"), tmp_path / "o2.14")
    assert (tmp_path / "o.14").read_bytes() == (tmp_path / "o2.14").read_bytes()


@pytest.mark.parametrize("b, why", [
    (FlowBoundary(24, [1, 2], None, [1.5, 2.0]), "heights needs back_nodes"),
    (FlowBoundary(24, [1, 2], [3]), "back_nodes has 1 rows for 2 nodes"),
    (FlowBoundary(3, [1], [3], [1.5]), "no back nodes"),
    (FlowBoundary(3, [1], None, [np.nan]), "not finite"),
])
def test_flow_boundary_that_does_not_fit_is_refused(tmp_path, b, why):
    raw = dataclasses.replace(read_fort14_raw(put(tmp_path)), flow_boundaries=[b])
    with pytest.raises(ValueError, match=why):
        write_fort14_raw(raw, tmp_path / "o.14")
    assert not (tmp_path / "o.14").exists()


# --- 2dm --------------------------------------------------------------------------
def test_2dm_string_with_one_node_is_kept(tmp_path):
    p = tmp_path / "m.2dm"
    p.write_text("MESH2D\nE3T 1 1 2 3 1\nND 1 0 0 0\nND 2 1 0 0\nND 3 0 1 0\nNS 1 -2\nNS -3\n")
    for path in (p, tmp_path / "o.2dm"):
        mesh = CHILmesh.read_from_2dm(path, compute_layers=False)
        assert [s["nodes"].tolist() for s in mesh.boundary_segments] == [[0, 1], [2]]
        mesh.write_to_2dm(tmp_path / "o.2dm")


# --- gr3 islands ------------------------------------------------------------------
def test_gr3_island_ring_is_written_once_and_read_closed(tmp_path):
    ring, land = ["4 1", "1", "2", "3", "1"], ["4 0", "1", "3", "4", "1"]
    mesh = mesh_of(put(tmp_path, ["0", "0", "2", "8", *ring, *land]))
    mesh.write_to_gr3(tmp_path / "o.gr3")
    text = [r.split(" =")[0] for r in (tmp_path / "o.gr3").read_text().splitlines()]
    assert text[-11:] == ["2", "7", "3 1", "1", "2", "3", *land]
    back, rec = caught(gr3_of, tmp_path / "o.gr3")
    assert rec == []
    assert [s["nodes"].tolist() for s in back.boundary_segments] == [[0, 1, 2, 0], [0, 2, 3, 0]]



def test_msh41_has_entities(tmp_path):
    mesh = CHILmesh(np.array([[0, 1, 2, 0], [0, 2, 3, 0]]), np.array([[0, 0, 5], [1, 0, 6], [1, 1, 7], [0, 1, 8.]]))
    mesh.write_to_msh(tmp_path / "m.msh")
    rows = (tmp_path / "m.msh").read_text().splitlines()
    k = rows.index("$Entities")
    assert rows[k + 1] == "0 0 1 0"
    assert [float(v) for v in rows[k + 2].split()] == [1, 0, 0, 5, 1, 1, 8, 0, 0]
    assert rows[rows.index("$Nodes") + 2] == "2 1 0 4" and "$EndNodes" in rows
    assert rows[rows.index("$Elements") + 2] == "2 1 2 2"
