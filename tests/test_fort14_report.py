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
    assert not hasattr(plain, "last_fort14_report")
    mesh = CHILmesh.read_from_fort14(src, report=True)
    assert isinstance(mesh, CHILmesh)
    assert mesh.last_fort14_report.entries[0].field == "IBTYPEE"
    assert (mesh.points == plain.points).all()


def test_mesh_level_reports_dropped_ids(tmp_path):
    text = WITH_IBTYPEE.replace("2 1.0 0.0 1.0\n    3 0.0 1.0 1.0", "3 0.0 1.0 1.0\n    2 1.0 0.0 1.0")
    mesh = CHILmesh.read_from_fort14(_write(tmp_path, text), report=True)
    fields = [e.field for e in mesh.last_fort14_report.entries]
    assert "node_id" in fields
