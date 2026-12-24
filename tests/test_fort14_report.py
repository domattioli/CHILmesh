"""Opt-in fort.14 field report (#311)."""
import textwrap

from chilmesh import CHILmesh
from chilmesh.fort14_io import read_fort14_raw, write_fort14_raw

WITH_IBTYPEE = """
    with ibtypee
    1 3
    1 0.0 0.0 1.0
    2 1.0 0.0 1.0
    3 0.0 1.0 1.0
    1 3 1 2 3
    1
    2
    2 0
    1
    2
    0
    0
"""
WITHOUT_IBTYPEE = """
    no ibtypee
    1 3
    1 0.0 0.0
    2 1.0 0.0
    3 0.0 1.0
    1 3 1 2 3
    1
    2
    2
    1
    2
    0
    0
"""


def _write(tmp_path, text, name="m.14"):
    p = tmp_path / name
    p.write_text(textwrap.dedent(text).strip() + "\n", encoding="utf-8")
    return p


def test_raw_report_with_ibtypee_is_clean(tmp_path):
    raw = read_fort14_raw(_write(tmp_path, WITH_IBTYPEE), report=True)
    assert raw.report is not None
    assert not raw.report
    assert raw.report.entries == []


def test_raw_report_without_ibtypee(tmp_path):
    raw = read_fort14_raw(_write(tmp_path, WITHOUT_IBTYPEE), report=True)
    entries = raw.report.entries
    assert entries[0].field == "IBTYPEE"
    assert entries[0].block == "open_boundaries"
    assert entries[0].status == "missing"
    assert entries[0].index == [0]
    dp = raw.report.by_block("nodes")[0]
    assert (dp.field, dp.status, dp.count) == ("DP", "defaulted", 3)


def test_default_off_is_unchanged(tmp_path):
    src = _write(tmp_path, WITHOUT_IBTYPEE)
    a = read_fort14_raw(src)
    b = read_fort14_raw(src, report=True)
    assert a.report is None
    assert a == b  # report is excluded from equality
    out_a, out_b = tmp_path / "a.14", tmp_path / "b.14"
    write_fort14_raw(a, out_a)
    write_fort14_raw(b, out_b)
    assert out_a.read_bytes() == out_b.read_bytes()


def test_mesh_level_report(tmp_path):
    src = _write(tmp_path, WITHOUT_IBTYPEE)
    plain = CHILmesh.read_from_fort14(src)
    assert plain.last_fort14_report is None
    mesh = CHILmesh.read_from_fort14(src, report=True)
    assert isinstance(mesh, CHILmesh)
    assert mesh.last_fort14_report.entries[0].field == "IBTYPEE"
    assert (mesh.points == plain.points).all()


def test_mesh_level_reports_dropped_ids(tmp_path):
    text = WITH_IBTYPEE.replace("2 1.0 0.0 1.0\n    3 0.0 1.0 1.0", "3 0.0 1.0 1.0\n    2 1.0 0.0 1.0")
    mesh = CHILmesh.read_from_fort14(_write(tmp_path, text), report=True)
    fields = [e.field for e in mesh.last_fort14_report.entries]
    assert "node_id" in fields


TRUNCATED_NOPE = """
    truncated
    1 3
    1 0.0 0.0 1.0
    2 1.0 0.0 1.0
    3 0.0 1.0 1.0
    1 3 1 2 3
    1
"""
TRUNCATED_SEGMENT = """
    truncated segment
    1 3
    1 0.0 0.0 1.0
    2 1.0 0.0 1.0
    3 0.0 1.0 1.0
    1 3 1 2 3
    1
    3
    3 0
    1
"""


def test_truncated_boundary_block_reports(tmp_path):
    src = _write(tmp_path, TRUNCATED_NOPE)
    mesh = CHILmesh.read_from_fort14(src, report=True, strict=False)
    es = mesh.last_fort14_report.by_block("open_boundaries")
    assert es and es[0].field == "NOPE" and es[0].status == "missing"
    assert read_fort14_raw(src, report=True, strict=False).report.by_block("open_boundaries")


def test_truncated_segment_reports(tmp_path):
    src = _write(tmp_path, TRUNCATED_SEGMENT)
    rep = CHILmesh.read_from_fort14(src, report=True, strict=False).last_fort14_report
    es = [e for e in rep.by_block("open_boundaries") if e.field == "nodes"]
    assert es and es[0].index == [0]


def test_report_failure_never_fails_load(tmp_path, monkeypatch):
    import chilmesh.fort14_io as f14

    def boom(*a, **k):
        raise RuntimeError("boom")

    monkeypatch.setattr(f14, "_build_report", boom)
    mesh = CHILmesh.read_from_fort14(_write(tmp_path, WITH_IBTYPEE), report=True)
    (e,) = mesh.last_fort14_report.entries
    assert "RuntimeError" in e.detail and "boom" in e.detail


def test_last_report_initialised_none():
    import numpy as np
    m = CHILmesh(np.array([[0, 1, 2]]), np.array([[0., 0, 0], [1, 0, 0], [0, 1, 0]]))
    assert m.last_fort14_report is None


# ---------------------------------------------------------------- write side (#311)

import warnings

import numpy as np

from chilmesh.CHILmesh import write_fort14


def _mesh(segments=(), name="m"):
    pts = np.array([[0, 0, 1], [1, 0, 1], [0, 1, 1]], float)
    m = CHILmesh(np.array([[0, 1, 2]]), pts, grid_name=name, compute_layers=False)
    m.boundary_segments = [dict(s, nodes=np.array(s["nodes"])) for s in segments]
    return m


def _by_field(rep):
    return {e.field: e for e in rep.entries}


def test_write_report_default_off_and_same_bytes(tmp_path):
    m = _mesh([{"kind": "open", "ibtype": None, "nodes": [0, 1]}])
    assert m.last_fort14_write_report is None
    m.write_to_fort14(tmp_path / "a.14")
    assert m.last_fort14_write_report is None
    assert m.write_to_fort14(tmp_path / "b.14", report=True) is True
    assert (tmp_path / "a.14").read_bytes() == (tmp_path / "b.14").read_bytes()
    rep = m.last_fort14_write_report
    assert [(e.block, e.field, e.status, e.index) for e in rep.entries] == [
        ("open_boundaries", "IBTYPEE", "missing", [0])]


def test_write_report_clean_mesh_is_empty(tmp_path):
    m = _mesh([{"kind": "open", "ibtype": 0, "nodes": [0, 1]},
               {"kind": "flow", "ibtype": 20, "nodes": [1, 2]}])
    write_fort14(m, tmp_path / "m.14", report=True)
    assert not m.last_fort14_write_report


def test_write_report_lists_every_loss(tmp_path):
    m = _mesh([{"kind": "flow", "ibtype": None, "nodes": [0, 1]},
               {"kind": "flow", "ibtype": 24, "nodes": [1, 2]},
               {"kind": "nodestring", "ibtype": None, "nodes": [0, 2]}], name="")
    m.source_node_ids = np.array([10, 20, 30])
    m.source_element_ids = np.array([7])
    with warnings.catch_warnings():
        warnings.simplefilter("ignore")
        m.write_to_fort14(tmp_path / "m.14", report=True)
    got = _by_field(m.last_fort14_write_report)
    assert {k: (e.status, e.count, e.index) for k, e in got.items()} == {
        "AGRID": ("defaulted", 1, []),
        "node_id": ("dropped", 3, []),
        "element_id": ("dropped", 1, []),
        "IBTYPE": ("missing", 1, [0]),
        "node_extra_columns": ("dropped", 1, [1]),
        "nodestring": ("dropped", 1, [2]),
    }


def test_write_report_no_boundaries_defaulted(tmp_path):
    m = _mesh()
    m.write_to_fort14(tmp_path / "m.14", grid_name="other", report=True)
    (e,) = m.last_fort14_write_report.entries
    assert (e.block, e.field, e.status) == ("boundaries", "NOPE/NBOU", "defaulted")
    assert m.grid_name == "m"


def test_write_report_strict_failure_leaves_report_unset(tmp_path):
    import pytest
    m = _mesh([{"kind": "nodestring", "ibtype": None, "nodes": [0, 2]}])
    with pytest.raises(ValueError):
        m.write_to_fort14(tmp_path / "m.14", strict=True, report=True)
    assert m.last_fort14_write_report is None
