"""element_quality (#335, #344): vectorised result equals the reference loop."""
from __future__ import annotations

import warnings
from pathlib import Path

import numpy as np
import pytest

import chilmesh
import _reference_1_10 as ref110
from _fixture_names import FIXTURE_NAMES, _load
from chilmesh import CHILmesh

METRICS = ["aspect_ratio", "min_angle", "max_angle"]
GOLDEN = Path(__file__).parent / "_golden"


def _check(mesh, metric, elem_ids=None):
    with warnings.catch_warnings():
        warnings.simplefilter("error")
        new = mesh.element_quality(metric, elem_ids)
    old = ref110.element_quality(mesh, metric, elem_ids)
    assert new.dtype == np.float64
    assert new.shape == old.shape
    np.testing.assert_allclose(new, old, rtol=1e-12, atol=0)
    zero = old == 0.0
    assert np.array_equal(new[zero], old[zero])
    return new


@pytest.mark.parametrize("metric", METRICS)
@pytest.mark.parametrize("name", FIXTURE_NAMES)
def test_bundled_vs_legacy(name, metric):
    _check(_load(name), metric)


@pytest.mark.parametrize("metric", METRICS)
def test_big_vs_legacy(big_mesh, metric):
    _check(big_mesh, metric)


@pytest.mark.parametrize("metric", METRICS)
@pytest.mark.parametrize("gname", ["quad", "mixed"])
def test_quad_and_mixed_golden(gname, metric):
    p = GOLDEN / f"{gname}.fort14"
    if not p.is_file():
        pytest.skip("golden missing")
    m = CHILmesh.read_from_fort14(p, compute_layers=False)
    _check(m, metric)


def test_quad_uses_fourth_vertex():
    """#344: quads that differ only in v3 score differently."""
    pts = np.array([[0, 0, 0], [2, 0, 0], [2, 2, 0], [0, 2, 0], [0.5, 1.8, 0]], float)
    m = CHILmesh(np.array([[0, 1, 2, 3], [0, 1, 2, 4]]), pts, compute_layers=False)
    lo, hi = m.element_quality("min_angle"), m.element_quality("max_angle")
    np.testing.assert_allclose([lo[0], hi[0]], [np.pi / 2] * 2, rtol=1e-12)
    assert lo[1] < lo[0] and hi[1] > hi[0]
    ar = m.element_quality()
    assert ar[1] < ar[0]


@pytest.mark.parametrize("metric", METRICS)
@pytest.mark.parametrize("gname", ["quad", "mixed"])
def test_quads_match_standalone(gname, metric):
    """#344: the method and ``chilmesh.element_quality`` agree on quads."""
    m = CHILmesh.read_from_fort14(GOLDEN / f"{gname}.fort14", compute_layers=False)
    want = chilmesh.element_quality(m.points, m.connectivity_list, metric)
    np.testing.assert_allclose(m.element_quality(metric), want, rtol=1e-12)


def _degenerate_mesh():
    pts = np.array([
        [0, 0, 0], [1, 0, 0], [2, 0, 0],      # collinear
        [0, 1, 0], [0, 0, 0], [3, 3, 0],      # v0 == v1 (repeated)
        [5, 5, 0], [6, 5, 0], [5, 6, 0],      # ok
    ], float)
    conn = np.array([[0, 1, 2], [4, 0, 5], [6, 7, 8], [0, 0, 0]])
    m = CHILmesh.__new__(CHILmesh)
    m.points = pts
    m.connectivity_list = conn
    m.n_elems = len(conn)
    return m


@pytest.mark.parametrize("metric", METRICS)
def test_degenerate(metric):
    m = _degenerate_mesh()
    new = _check(m, metric)
    if metric == "aspect_ratio":
        assert new[0] == 0.0 and new[1] == 0.0 and new[3] == 0.0
    if metric != "aspect_ratio":
        assert np.isfinite(new).all()


@pytest.mark.parametrize("metric", METRICS)
def test_subset_scalar_empty_negative(metric):
    m = _load("annulus")
    n = m.n_elems
    for ids in ([3, 1, 4, 1], np.array([0, n - 1]), 5, np.int64(7), [-1, -2],
                [], np.array([], dtype=int), range(0)):
        if isinstance(ids, range):
            ids = list(ids)
        _check(m, metric, ids)
    assert m.element_quality(metric, []).shape == (0,)
    assert m.element_quality(metric, 5).shape == (1,)
    np.testing.assert_array_equal(m.element_quality(metric, [-1]),
                                  m.element_quality(metric, [n - 1]))


def test_errors():
    m = _load("annulus")
    with pytest.raises(ValueError, match="Unknown metric: 'bogus'"):
        m.element_quality("bogus", [10 ** 9])
    with pytest.raises(IndexError):
        m.element_quality("aspect_ratio", [m.n_elems])
    with pytest.raises(IndexError):
        m.element_quality("min_angle", [-m.n_elems - 1])
