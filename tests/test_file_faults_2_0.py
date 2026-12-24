"""Damaged files are refused, and nothing in a mesh file is lost without a warning."""
import dataclasses
import warnings

import numpy as np
import pytest

from chilmesh import CHILmesh
from chilmesh.fort14_io import (
    FlowBoundary, Fort14ParseError, read_fort14_raw, write_fort14_raw,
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


# --- barriers --------------------------------------------------------------------
@pytest.mark.parametrize("ibtype, extra", [
    *[(t, "1.5 1.0") for t in (3, 13, 23)],
    *[(t, "3 1.5 1.0 0.9") for t in (4, 24, 64)],
    *[(t, "3 1.5 1.0 0.9 0.5 1.0 0.3") for t in (5, 25)],
])
@pytest.mark.parametrize("load", [mesh_of, lambda p: CHILmesh.load(p, compute_layers=False)])
def test_lost_barrier_data_warns_once_at_the_caller(tmp_path, ibtype, extra, load):
    p = put(tmp_path, ["0", "0", "1", "1", f"1 {ibtype}", f"1 {extra}"])
    _, rec = caught(load, p)
    assert len(rec) == 1 and rec[0].filename == __file__
    text = str(rec[0].message)
    assert "1 barrier or periodic segment(s)" in text and str(ibtype) in text and "read_fort14_raw" in text


def test_barrier_warning_covers_report_and_chil(tmp_path):
    from chilmesh import chil_io
    p = put(tmp_path, WEIR)
    assert len(caught(mesh_of, p, report=True)[1]) == 1
    assert caught(read_fort14_raw, p)[1] == []
    chil_io.pack(tmp_path / "m.chil", p, crs="unknown")
    for load in (chil_io.load_chil, CHILmesh.load):
        _, rec = caught(load, tmp_path / "m.chil", compute_layers=False)
        assert [r.filename for r in rec] == [__file__]


def test_barrier_without_extra_columns_loses_nothing(tmp_path):
    assert caught(mesh_of, put(tmp_path, ["0", "0", "1", "2", "2 24", "1", "2 ! c"]))[1] == []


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


# --- depth -----------------------------------------------------------------------
@pytest.mark.parametrize("read", READERS)
def test_row_without_depth(tmp_path, read):
    p = put(tmp_path, nodes=[NODES[0], "2 1 0", *NODES[2:]])
    with pytest.raises((Fort14ParseError, Gr3ParseError), match="line 4: node row has no depth"):
        read(p)
    _, rec = caught(read, put(tmp_path, nodes=[r[:-2] for r in NODES]))
    assert len(rec) == 1 and rec[0].filename == __file__ and "no depth" in str(rec[0].message)


@pytest.mark.parametrize("read", FORT14)
def test_row_without_depth_lenient(tmp_path, read):
    _, rec = caught(read, put(tmp_path, nodes=[NODES[0], "2 1 0", *NODES[2:]]), strict=False)
    assert len(rec) == 1 and "line 4: node row has no depth" in str(rec[0].message)


@pytest.mark.parametrize("value", [np.nan, np.inf])
@pytest.mark.parametrize("ext", ["14", "2dm", "gr3", "chil"])
def test_depth_that_is_not_finite_is_not_written(tmp_path, value, ext):
    mesh = mesh_of(put(tmp_path))
    mesh.points[2, 2] = value
    with pytest.raises(ValueError, match="node 3 has a coordinate or depth that is NaN or infinite"):
        mesh.save(tmp_path / f"o.{ext}")
    assert not (tmp_path / f"o.{ext}").exists()


def test_raw_depth_that_is_not_finite_is_not_written(tmp_path):
    raw = read_fort14_raw(put(tmp_path, nodes=["10 0 0 1", "20 1 0 nan", "30 1 1 1"], elems=["1 3 10 20 30"]))
    with pytest.raises(ValueError, match="node 20 "):
        write_fort14_raw(raw, tmp_path / "o.14")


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


# --- boundary counts (#346) ----------------------------------------------------------
@pytest.mark.parametrize("read", READERS)
@pytest.mark.parametrize("tail, why", [
    (["-1", "0", "0", "0"], "line 9: the NOPE count is negative"),
    (["0", "0", "-1", "0"], "line 11: the NBOU count is negative"),
    (["1", "2", "-2", "0", "0"], "line 11: the node count of NOPE segment 1 is negative"),
    (["0", "0", "1", "2", "-2 0", "1", "2"], "line 13: the node count of NBOU segment 1 is negative"),
    # a header that declares one node too few or too many
    (["0", "0", "2", "5", "2 0", "1", "2", "3", "2 0", "3", "4"], "line 16: expected the header of NBOU segment 2"),
    (["0", "0", "2", "4", "3 0", "1", "2", "2 0", "3", "4"], "line 17: expected the header of NBOU segment 2"),
    (["0", "0", "2", "4", "1 24", "1 3 1.5 1 1", "2 4 1.5 1 1", "2 0", "3", "4"], "line 15: expected the header"),
    (["1", "2", "3", "1", "2", "1", "2", "2 0", "3", "4"], "line 17: expected the header of NBOU segment 1"),
    (["1", "3", "2", "1", "2", "3", "1", "2", "2 0", "3", "4"], "expected the header of NBOU segment 1"),
])
def test_wrong_counts_are_refused(tmp_path, read, tail, why):
    with pytest.raises((Fort14ParseError, Gr3ParseError), match=why):
        read(put(tmp_path, tail))


def test_negative_count_is_refused_in_chil(tmp_path):
    from chilmesh import chil_io
    with pytest.raises(chil_io.ChilFormatError, match="negative count in the land boundary block"):
        chil_io.pack(tmp_path / "m.chil", put(tmp_path, ["0", "0", "1", "2", "-2 0", "1", "2"]), crs="unknown")


@pytest.mark.parametrize("read", READERS)
@pytest.mark.parametrize("tail, why", [
    (["1", "3", "2", "1", "2", "1", "9", "2 0", "3", "4"], "NETA is 3, but the segments hold 2 nodes; NVEL is 9"),
    (["0", "0", "0"], "NBOU total-node count line is missing"),
    (["0"], "NOPE total-node count line is missing"),
])
def test_wrong_totals_warn_once(tmp_path, read, tail, why):
    _, rec = caught(read, put(tmp_path, tail))
    assert len(rec) == 1 and rec[0].filename == __file__ and why in str(rec[0].message)


@pytest.mark.parametrize("nvel", [2, 4])
def test_nvel_may_count_the_back_nodes(tmp_path, nvel):
    assert caught(read_fort14_raw, put(tmp_path, [*WEIR[:3], str(nvel), *WEIR[4:]]))[1] == []


@pytest.mark.parametrize("read", READERS)
@pytest.mark.parametrize("tail", [
    [],
    ["0", "0", "2", "4", "2 0", "1", "2", "2", "3", "4"],  # a header without a type
    ["2", "4", "2 0", "1", "2", "2 = open boundary 2", "3", "4", "0", "0"],
])
def test_good_blocks_load_without_a_warning(tmp_path, read, tail):
    assert caught(read, put(tmp_path, tail))[1] == []


@pytest.mark.parametrize("read", READERS)
def test_short_last_segment_is_refused(tmp_path, read):
    with pytest.raises((Fort14ParseError, Gr3ParseError), match="declares 4 node rows, found 2"):
        read(put(tmp_path, ["0", "0", "1", "4", "4 0", "1", "2"]))


# --- files cut short -------------------------------------------------------------------
@pytest.mark.parametrize("read", FORT14)
def test_fort14_cut_in_the_tables(tmp_path, read):
    text = put(tmp_path).read_text()
    end = len(text) - len(ELEMS[1]) - 1
    for cut in range(len(text.splitlines(True)[0]), end + 1):
        p = tmp_path / "cut.14"
        p.write_text(text[:cut])
        with pytest.raises(Fort14ParseError, match=r"line \d|too short|NE/NP"):
            read(p)
    p.write_text(text[:end])
    with pytest.raises(Fort14ParseError, match="ends at line 7, inside the element table: 2 rows declared, 1 found"):
        read(p)
    p.write_text("\n".join(text.splitlines()[:4]) + "\n\n\n")
    with pytest.raises(Fort14ParseError, match="ends at line 4, inside the node table: 4 rows declared, 2 found"):
        read(p)


@pytest.mark.parametrize("read", FORT14)
@pytest.mark.parametrize("row, why", [("2 3", "too few values"), ("2 x 0 1", "could not convert"), ("", "too few values")])
def test_damaged_node_row_names_the_line(tmp_path, read, row, why):
    with pytest.raises(Fort14ParseError, match=f"line 4: .*{why}|line 4.*{why}"):
        read(put(tmp_path, nodes=[NODES[0], row, *NODES[2:]]))


def test_msh41_has_entities(tmp_path):
    mesh = CHILmesh(np.array([[0, 1, 2, 0], [0, 2, 3, 0]]), np.array([[0, 0, 5], [1, 0, 6], [1, 1, 7], [0, 1, 8.]]))
    mesh.write_to_msh(tmp_path / "m.msh")
    rows = (tmp_path / "m.msh").read_text().splitlines()
    k = rows.index("$Entities")
    assert rows[k + 1] == "0 0 1 0"
    assert [float(v) for v in rows[k + 2].split()] == [1, 0, 0, 5, 1, 1, 8, 0, 0]
    assert rows[rows.index("$Nodes") + 2] == "2 1 0 4" and "$EndNodes" in rows
    assert rows[rows.index("$Elements") + 2] == "2 1 2 2"


@pytest.mark.parametrize("read", [mesh_of, read_fort14_raw, gr3_of])
@pytest.mark.parametrize("tail, line", [
    (["0", "0", "0", "0", "1", "generic boundaries", "3 7 9.5"], 13),
    (["0", "0", "1", "2", "2 0", "1", "2", "", "2 ! generic boundaries", "4 5"], 17)])
def test_rows_after_the_boundary_lists_warn(tmp_path, read, tail, line):
    _, got = caught(read, put(tmp_path, tail))
    assert len(got) == 1 and f"from line {line}, were not read" in str(got[0].message)
    assert got[0].filename == __file__


@pytest.mark.parametrize("read", [mesh_of, read_fort14_raw, gr3_of])
def test_words_after_the_boundary_lists_do_not_warn(tmp_path, read):
    assert not caught(read, put(tmp_path, ["0", "0", "0", "0", "made by hand"]))[1]


def test_lost_periodic_pairs_warn(tmp_path):
    _, got = caught(mesh_of, put(tmp_path, ["0", "0", "1", "2", "2 94", "1 3", "2 4"]))
    assert len(got) == 1 and "ibtype 94" in str(got[0].message)


@pytest.mark.parametrize("line", [9, 10, 11, 12, 14, 15, 16, 17])
def test_boundary_row_that_is_not_a_number_is_refused_by_every_reader(tmp_path, line):
    rows = ("t\n2 4\n1 0 0 1\n2 1 0 1\n3 1 1 1\n4 0 1 1\n1 3 1 2 3\n2 3 1 3 4\n"
            "1\n2\n2\n1\n2\n1\n3\n3 0\n2\n3\n4\n").splitlines()
    rows[line - 1] = "abc"
    for suffix, read in ((".14", CHILmesh.read_from_fort14), (".14", read_fort14_raw), (".gr3", CHILmesh.read_from_gr3)):
        p = tmp_path / f"m{suffix}"
        p.write_text("\n".join(rows) + "\n")
        with pytest.raises(ValueError, match="abc|not a number"):
            read(p)
