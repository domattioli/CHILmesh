"""``interior_angles`` regression tests (B5).

For triangles, the three interior angles sum to 180 deg. For quads, the
four interior angles sum to 360 deg. Degenerate quads (e.g. concave or
near-collinear) must not emit NaN — they must produce real numbers so
``elem_quality``'s "<= 359.99 -> zero out" guard does its job.
"""
from __future__ import annotations

import numpy as np
import pytest

import chilmesh
from chilmesh import CHILmesh
from _fixture_names import TRI_FIXTURE_NAMES as FIXTURES


@pytest.mark.parametrize("name", FIXTURES)
def test_triangle_angles_sum_to_180(name):
    mesh = getattr(chilmesh.examples, name)()
    angles = mesh.interior_angles()
    # All shipped fixtures are pure-triangle.
    sums = angles[:, :3].sum(axis=1)
    assert not np.isnan(sums).any(), f"{name}: NaN in interior_angles"
    np.testing.assert_allclose(sums, 180.0, atol=1e-6)


def test_quad_angles_sum_to_360_unit_square():
    pts = np.array([[0.0, 0.0], [1.0, 0.0], [1.0, 1.0], [0.0, 1.0]])
    conn = np.array([[0, 1, 2, 3]])
    mesh = CHILmesh(connectivity=conn, points=pts, grid_name="unit_square")
    angles = mesh.interior_angles()
    np.testing.assert_allclose(angles.sum(axis=1), 360.0, atol=1e-9)
    np.testing.assert_allclose(angles[0], [90.0, 90.0, 90.0, 90.0], atol=1e-9)


def test_quad_angles_no_nan_on_degenerate_quad():
    """B5: a degenerate quad with a zero-length edge must not produce NaN
    angles. Returning NaN bypasses ``elem_quality``'s ``<= 359.99`` zero-out
    because every NaN comparison is False."""
    pts = np.array([[0.0, 0.0], [1.0, 0.0], [1.0, 0.0], [0.0, 1.0]])
    conn = np.array([[0, 1, 2, 3]])
    mesh = CHILmesh(connectivity=conn, points=pts, grid_name="zero_edge_quad")
    angles = mesh.interior_angles()
    assert not np.isnan(angles).any(), f"angles contain NaN: {angles}"

    # And the quality computation must still zero this element out.
    quality, _, _ = mesh.elem_quality()
    assert quality[0] == 0.0, f"elem_quality should reject degenerate quad, got {quality[0]}"


# ---- #322: atan2 precision near 180 deg and opt-in reflex corners ----------

def _quad_mesh(pts):
    pts = np.asarray(pts, dtype=float)
    pts = np.column_stack([pts, np.zeros(len(pts))]) if pts.shape[1] == 2 else pts
    return CHILmesh(np.array([[0, 1, 2, 3]]), pts, compute_layers=False, validate=False)


def test_near_180_corner_keeps_precision():
    eps = 1e-9
    mesh = _quad_mesh([(0, 0), (1, 0), (2, eps), (1, 1)])
    ang = mesh.interior_angles()[0]
    # Corner 1 sits between (-1, 0) and (1, eps): 180 deg minus eps radians.
    deficit = 180.0 - ang[1]
    assert deficit == pytest.approx(np.degrees(eps), rel=1e-6)
    assert deficit > 0


def test_reflex_quad_default_stays_unsigned():
    mesh = _quad_mesh([(0, 0), (2, 0), (0.5, 0.5), (0, 2)])
    ang = mesh.interior_angles()[0]
    assert ang.max() <= 180.0
    # The reflex corner is reported by its unsigned edge angle, as before.
    assert ang[2] == pytest.approx(np.degrees(np.arccos(-0.6)))


@pytest.mark.parametrize("flip", [False, True])
def test_reflex_quad_reports_above_180(flip):
    pts = [(0, 0), (2, 0), (0.5, 0.5), (0, 2)]
    mesh = _quad_mesh(pts[::-1] if flip else pts)
    ang = mesh.interior_angles(reflex=True)[0]
    assert ang.sum() == pytest.approx(360.0)
    assert (ang > 180.0).sum() == 1
    # Corner (0.5, 0.5): the edge angle is acos(-0.6); the interior side is 360 minus it.
    assert ang.max() == pytest.approx(360.0 - np.degrees(np.arccos(-0.6)))


def test_reflex_matches_default_on_convex_and_triangles():
    for name in FIXTURES:
        mesh = getattr(chilmesh.examples, name)()
        np.testing.assert_allclose(
            mesh.interior_angles(reflex=True), mesh.interior_angles(), atol=1e-9
        )
    quad = _quad_mesh([(0, 0), (2, 0), (2, 1), (0, 1)])
    np.testing.assert_allclose(quad.interior_angles(reflex=True), 90.0)
    np.testing.assert_allclose(quad.interior_angles(), 90.0)


def test_zero_length_edge_corner_angles_read_zero():
    """Repeated vertex: corners at a zero-length edge read 0, not 90 (old epsilon)."""
    from chilmesh.CHILmesh import CHILmesh
    from chilmesh.quality import _quad_quality

    quad = [(0, 0), (1, 0), (1, 0), (0, 1)]
    xy = np.array(quad, dtype=float)[None]
    np.testing.assert_allclose(CHILmesh._corner_angles(xy)[0], [90, 0, 0, 45], atol=1e-9)
    v = [np.array(p, dtype=float) for p in quad]
    assert _quad_quality(*v, "min_angle") == 0.0
