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
    mesh = CHILmesh.read_from_fort14(src, report=True)
    es = mesh.last_fort14_report.by_block("open_boundaries")
    assert es and es[0].field == "NOPE" and es[0].status == "missing"
    assert read_fort14_raw(src, report=True).report.by_block("open_boundaries")


def test_truncated_segment_reports(tmp_path):
    src = _write(tmp_path, TRUNCATED_SEGMENT)
    rep = CHILmesh.read_from_fort14(src, report=True).last_fort14_report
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
