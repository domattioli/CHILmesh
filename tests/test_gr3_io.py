"""SCHISM hgrid.gr3 writer and reader (round trips checked by CHILmesh's own reader only)."""
from __future__ import annotations

import numpy as np

from chilmesh.CHILmesh import CHILmesh

# Mixed mesh: 2 triangles + 1 quad, non-sequential node and element ids,
# positive and negative depths.
MIXED = """mixed
3 6
10 0.0 0.0 5.5
20 1.0 0.0 -2.25
30 2.0 0.0 0.0
40 0.0 1.0 3.0
50 1.0 1.0 -0.5
60 2.0 1.0 12.0
7 4 10 20 50 40
8 3 20 30 60
9 3 20 60 50
"""

BOUNDED = """bounded
2 4
1 0.0 0.0 1.0
2 1.0 0.0 2.0
3 1.0 1.0 3.0
4 0.0 1.0 4.0
1 3 1 2 3
2 3 1 3 4
1 = Number of open boundaries
2 = Total number of open boundary nodes
2 = Number of nodes for open boundary 1
1
2
2 = Number of land boundaries
4 = Total number of land boundary nodes
2 0 = Number of nodes for land boundary 1
2
3
2 1 = Number of nodes for land boundary 2
3
4
"""


def _load(tmp_path, text, name="in.gr3", **kw):
    p = tmp_path / name
    p.write_text(text)
    return CHILmesh.load(str(p), compute_layers=False, **kw)


def test_mixed_roundtrip_nonsequential_ids(tmp_path):
    m = _load(tmp_path, MIXED)
    assert m.n_verts == 6 and m.n_elems == 3
    assert list(m.source_node_ids) == [10, 20, 30, 40, 50, 60]
    out = tmp_path / "out.gr3"
    rep = m.write_to_gr3(str(out))
    assert rep is m.last_gr3_report
    assert rep["renumbered_nodes"] is True
    assert rep["node_id_map"] == {10: 1, 20: 2, 30: 3, 40: 4, 50: 5, 60: 6}
    assert rep["renumbered_elements"] is True
    assert rep["element_id_map"] == {7: 1, 8: 2, 9: 3}
    lines = out.read_text().splitlines()
    assert lines[1] == "3 6"
    assert lines[2].split()[0] == "1"
    assert lines[2 + 6].startswith("1 4 1 2 5 4")
    back = CHILmesh.read_from_gr3(out, compute_layers=False)
    assert back.n_elems == 3 and back.n_verts == 6
    np.testing.assert_allclose(back.points, m.points)  # depth unchanged, both signs
    assert back.points[1, 2] == -2.25 and back.points[5, 2] == 12.0
    assert back.connectivity_list.shape[1] == 4
    assert [int(v) for v in back.connectivity_list[0]] == [0, 1, 4, 3]
    assert [int(v) for v in back.connectivity_list[1]][:3] == [1, 2, 5]
    # second write is sequential
    rep2 = back.write_to_gr3(str(tmp_path / "out2.gr3"))
    assert rep2["renumbered_nodes"] is False and rep2["node_id_map"] == {}
    assert rep2["renumbered_elements"] is False and rep2["element_id_map"] == {}


def test_open_land_island_boundaries(tmp_path):
    m = _load(tmp_path, BOUNDED)
    kinds = [(s["kind"], s["ibtype"]) for s in m.boundary_segments]
    assert kinds == [("open", None), ("flow", 0), ("flow", 1)]
    out = tmp_path / "out.gr3"
    rep = m.write_to_gr3(str(out), title="my title")
    assert out.read_text().splitlines()[0] == "my title"
    assert [r["gr3_kind"] for r in rep["boundary_type_map"]] == ["open", "land", "land"]
    assert [r["gr3_flag"] for r in rep["boundary_type_map"]] == [None, 0, 1]
    assert rep["dropped"] == []
    back = CHILmesh.read_from_gr3(out, compute_layers=False)
    assert len(back.boundary_segments) == 3
    for a, b in zip(m.boundary_segments, back.boundary_segments):
        assert (a["kind"], a["ibtype"]) == (b["kind"], b["ibtype"])
        assert list(a["nodes"]) == list(b["nodes"])
    text = out.read_text()
    assert "1 = Number of open boundaries" in text
    assert "2 1 = Number of nodes for land boundary 2" in text


def test_boundaries_false_and_fort14_islands(tmp_path):
    m = _load(tmp_path, BOUNDED)
    out = tmp_path / "nb.gr3"
    rep = m.write_to_gr3(str(out), boundaries=False)
    assert rep["boundary_type_map"] == [] and rep["dropped"] == []
    assert "Number of" not in out.read_text()
    assert CHILmesh.read_from_gr3(out, compute_layers=False).boundary_segments == []


def test_weir_barrier_drop_report(tmp_path):
    m = _load(tmp_path, BOUNDED)
    m.boundary_segments = [
        {"kind": "flow", "ibtype": 24, "nodes": np.array([0, 1])},
        {"kind": "flow", "ibtype": 3, "nodes": np.array([2, 3])},
        {"kind": "flow", "ibtype": 21, "nodes": np.array([1, 2])},
    ]
    out = tmp_path / "weir.gr3"
    rep = m.write_to_gr3(str(out))
    tm = rep["boundary_type_map"]
    assert [(r["segment"], r["ibtype"], r["gr3_kind"], r["gr3_flag"]) for r in tm] == [
        (0, 24, "land", 0), (1, 3, "land", 0), (2, 21, "land", 1)]
    drops = [(d["segment"], d["ibtype"], d["what"].split(" (")[0]) for d in rep["dropped"]]
    assert drops == [
        (0, 24, "paired back-node column"),
        (0, 24, "barrier attribute columns"),
        (1, 3, "barrier attribute columns"),
    ]
    assert all(d["reason"] for d in rep["dropped"])
    back = CHILmesh.read_from_gr3(out, compute_layers=False)
    assert [(s["ibtype"], list(s["nodes"])) for s in back.boundary_segments] == [
        (0, [0, 1]), (0, [2, 3]), (1, [1, 2])]


def test_load_save_dispatch(tmp_path):
    m = _load(tmp_path, BOUNDED)
    p = tmp_path / "d.gr3"
    m.save(str(p))
    back = CHILmesh.load(str(p), compute_layers=False)
    assert back.n_elems == 2 and len(back.boundary_segments) == 3


def test_read_builds_spatial_indices_once(tmp_path, monkeypatch):
    """#345: at most one KD-tree build per read, and none before a query needs it."""
    from chilmesh import examples
    p = tmp_path / "m.gr3"
    examples.annulus().write_to_gr3(p)
    calls = []
    orig = CHILmesh._build_spatial_indices
    monkeypatch.setattr(CHILmesh, "_build_spatial_indices",
                        lambda self: (calls.append(1), orig(self))[1])
    m = CHILmesh.read_from_gr3(p, compute_layers=False)
    assert calls == []
    assert m.find_element(m.centroids[0][:2]) == 0
    assert m.find_element(m.centroids[1][:2]) == 1
    assert calls == [1]
