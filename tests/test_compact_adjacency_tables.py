"""Compact Vert2Edge, Vert2Elem and EdgeMap storage (#380)."""
import copy
import json
import pickle
import threading

import numpy as np
import pytest

from chilmesh import CHILmesh, examples
from chilmesh._compact_tables import CompactSetDict
from chilmesh.mesh_topology import EdgeMap
from chilmesh.mutations import MutableMesh

TABLES = ("Vert2Edge", "Vert2Elem")


def grid(n=12, **kw):
    x, y = np.meshgrid(np.arange(n, dtype=float), np.arange(n, dtype=float))
    pts = np.c_[x.ravel(), y.ravel(), np.zeros(n * n)]
    i = (np.arange(n - 1)[:, None] * n + np.arange(n - 1)).ravel()
    tris = np.r_[np.c_[i, i + 1, i + n + 1], np.c_[i, i + n + 1, i + n]]
    return CHILmesh(connectivity=tris, points=pts, **kw)


def table():
    """{0: {5, 7}, 2: {5}, 1: set()}: vertex 1 has no entries."""
    return CompactSetDict.from_pairs(np.array([2, 0, 0]), np.array([5, 7, 5]), 3)


PLAIN = {0: {5, 7}, 2: {5}, 1: set()}


@pytest.mark.parametrize("make", [examples.donut, examples.annulus, grid])
def test_tables_match_plain_construction(make):
    mesh = make()
    adj = mesh.adjacencies
    v2e = {v: set() for v in range(mesh.n_verts)}
    for e, (a, b) in enumerate(adj["Edge2Vert"].tolist()):
        v2e[a].add(e)
        v2e[b].add(e)
    v2m = {v: set() for v in range(mesh.n_verts)}
    for m, row in enumerate(mesh.connectivity_list.tolist()):
        for v in row:
            if v >= 0:
                v2m[v].add(m)
    assert adj["Vert2Edge"] == v2e and v2e == adj["Vert2Edge"]
    assert dict(adj["Vert2Elem"]) == v2m
    np.testing.assert_array_equal(adj["EdgeMap"].to_array(), adj["Edge2Vert"])
    for e, (a, b) in enumerate(adj["Edge2Vert"].tolist()):
        assert adj["EdgeMap"].find_edge(b, a) == e


def test_build_and_internal_readers_do_not_expand():
    mesh = grid(compute_layers=True, compute_adjacencies=True)
    from chilmesh.coloring import color_elements

    mesh._validate_adjacencies()
    mesh.get_vertex_edges(5)
    mesh.get_vertex_elements(5)
    mesh.ccw_edges_around_vert(5)
    color_elements(mesh)
    mesh.smooth(n_iter=1)
    mesh.angle_based_smoother(n_iter=1)
    for name in TABLES:
        assert mesh.adjacencies[name].is_compact and mesh.adjacencies[name].n_built == 1
    assert not mesh.adjacencies["EdgeMap"]._edits


def test_reads_like_a_dict():
    t = table()
    assert isinstance(t, dict) and len(t) == 3 and t
    assert list(t) == list(PLAIN) and list(reversed(t)) == list(reversed(PLAIN))
    assert t.keys() == PLAIN.keys()
    assert np.int64(2) in t and 2.0 in t and 3 not in t and -1 not in t and "a" not in t
    assert t.get(9) is None and t.get(9, 1) == 1 and t.get(0) == {5, 7}
    for bad in (3, -1, "a", 0.5):
        with pytest.raises(KeyError):
            t[bad]
        with pytest.raises(KeyError):
            t.peek(bad)
    assert t.is_compact
    assert t == PLAIN and PLAIN == t and not t != PLAIN and t != {0: {5}}
    assert t != {**PLAIN, 0: {5}} and t != 3


def test_edits_last_and_peek_does_not_store():
    t = table()
    t.peek(1).add(99)
    assert t.n_built == 1 and t[1] == set() and t[0] == {5, 7}
    assert t[0] is t[np.int64(0)] is t.get(0) is t.setdefault(0, None)
    t[0].add(8)
    t[1] = {4}
    assert t.is_compact and t == {0: {5, 7, 8}, 1: {4}, 2: {5}}
    assert t.peek(0) is t[0]


@pytest.mark.parametrize("op", [
    lambda d: list(d.items()), lambda d: list(d.values()), repr, dict,
    lambda d: {**d}, lambda d: d.copy(), copy.copy, copy.deepcopy,
    lambda d: pickle.loads(pickle.dumps(d)), lambda d: d | {9: {1}}, lambda d: {9: {1}} | d,
    lambda d: (d.pop(0), d), lambda d: (d.pop(9, None), d), lambda d: (d.popitem(), d),
    lambda d: (d.__delitem__(2), d), lambda d: (d.__setitem__(9, {1}), d),
    lambda d: (d.update({0: {1}}), d), lambda d: (d.setdefault(9, {1}), d),
    lambda d: d.__ior__({9: {1}}), lambda d: (d.clear(), len(d), list(d), 0 in d),
])
def test_whole_table_operations_match_dict(op):
    t = table()
    t[2]  # one row already built, out of order
    assert op(t) == op(copy.deepcopy(PLAIN))


def test_shallow_copy_shares_sets_and_deepcopy_stays_compact():
    t = table()
    t[0].add(8)
    deep = copy.deepcopy(t)
    assert deep.is_compact and deep.n_built == 1
    deep[0].add(1)
    assert t[0] == {5, 7, 8}
    shallow = copy.copy(t)
    assert shallow[2] is t[2]


def test_edge_map_edits_match_reference():
    mesh = grid(6)
    em, ref = mesh.adjacencies["EdgeMap"], EdgeMap()
    for a, b in mesh.adjacencies["Edge2Vert"].tolist():
        ref.add_edge(a, b)
    rng = np.random.default_rng(1)
    for _ in range(600):
        a, b = (int(v) for v in rng.integers(0, 40, 2))  # 36 vertices: some are new
        if rng.random() < 0.5:
            assert em.add_edge(a, b) == ref.add_edge(a, b)
        else:
            assert em.remove_edge(a, b) == ref.remove_edge(a, b)
        assert em.find_edge(b, a) == ref.find_edge(a, b)
        assert len(em) == len(ref) and ((a, b) in em) == ((a, b) in ref)
    assert em.to_list() == ref.to_list()
    np.testing.assert_array_equal(em.to_array(), ref.to_array())
    assert pickle.loads(pickle.dumps(em)).to_list() == ref.to_list()


def test_edge_map_empty_and_old_pickle_state():
    assert EdgeMap().to_list() == [] and EdgeMap().to_array().shape == (0, 2)
    em = EdgeMap.__new__(EdgeMap)
    em.__setstate__({"_map": {(0, 1): 0, (1, 2): 1}, "_next_id": 2})
    assert len(em) == 2 and em.find_edge(2, 1) == 1 and em.add_edge(0, 2) == 2


def test_private_map_is_a_live_dict():
    em = grid(4).adjacencies["EdgeMap"]
    n = len(em)
    em.remove_edge(0, 1)
    em._map[(0, 15)] = 77
    del em._map[(1, 2)]
    assert len(em) == n - 1 and em.find_edge(15, 0) == 77
    assert em.find_edge(0, 1) is None and em.find_edge(1, 2) is None


def test_swaps_keep_tables_equal_to_a_rebuild():
    mesh = grid(8)
    mut = MutableMesh(mesh)
    done = 0
    for e in range(0, mesh.n_edges, 5):
        try:
            mut.swap_edge(e)
            done += 1
        except ValueError:
            continue
    assert done > 5
    adj = mesh.adjacencies
    pairs = adj["Edge2Vert"].tolist()
    for e, (a, b) in enumerate(pairs):
        assert adj["EdgeMap"].find_edge(a, b) == e
        assert e in adj["Vert2Edge"][a] and e in adj["Vert2Edge"][b]
    mesh._validate_adjacencies()
    fresh = CHILmesh(connectivity=mesh.connectivity_list.copy(), points=mesh.points.copy())
    assert adj["Vert2Elem"] == fresh.adjacencies["Vert2Elem"]


@pytest.mark.parametrize("indent", [None, 1])
def test_json_writes_every_row(indent):
    text = json.dumps(table(), default=sorted, indent=indent)
    assert json.loads(text) == {"0": [5, 7], "1": [], "2": [5]}


def test_threads_that_only_read_never_miss_a_row():
    n = 60_000
    errors = []

    def read(t, start):
        start.wait()
        try:
            for v in range(0, n, 7):
                assert t[v] == {v} and v in t and t.peek(v) == {v}
        except Exception as exc:  # reported below, in the test thread
            errors.append(repr(exc))

    def expand(t, start):
        start.wait()
        try:
            assert len(list(t.items())) == n
        except Exception as exc:
            errors.append(repr(exc))

    ids = np.arange(n)
    for _ in range(15):
        t = CompactSetDict.from_pairs(ids, ids, n)
        start = threading.Barrier(3)
        threads = [threading.Thread(target=f, args=(t, start)) for f in (read, read, expand)]
        for th in threads:
            th.start()
        for th in threads:
            th.join()
    assert errors == []
