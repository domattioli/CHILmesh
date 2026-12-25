"""An element that crosses itself, is inverted, has no area or repeats a corner scores 0."""
import numpy as np
import pytest

import chilmesh
from chilmesh import CHILmesh
from chilmesh.scoresheet import score_mesh

METRICS = ["aspect_ratio", "min_angle", "max_angle", "skew"]
SQUARE = [[0, 0], [1, 0], [1, 1], [0, 1]]
CONCAVE = [[0, 0], [2, 0], [0.8, 0.5], [0, 2]]
BROKEN = {
    "bowtie": [[0, 0], [1, 1], [1, 0], [0, 1]],
    "bowtie with positive area": [[0, 0], [3, 0], [0, 3], [1, -1]],
    "clockwise": SQUARE[::-1],
    "clockwise concave": CONCAVE[::-1],
    "on a line": [[0, 0], [1, 0], [2, 0], [3, 0]],
    "corner twice in one place": [[0, 0], [1, 0], [1, 0], [0, 1]],
    "edge folded back": [[0, 0], [2, 0], [1, 0], [0, 1]],
    "clockwise triangle": [[0, 0], [0, 1], [1, 0]],
    "triangle on a line": [[0, 0], [0.1, 0.1], [0.3, 0.3]],
}
VALID = {"square": SQUARE, "concave": CONCAVE, "straight corner": [[0, 0], [1, 0], [2, 0], [0, 2]],
         "triangle": [[0, 0], [1, 0], [0, 1]]}


def _turns(xy):
    return [np.roll(np.array(xy, float), k, axis=0) for k in range(len(xy))]


def _bare(xy):
    """A mesh with these corners in this order: the constructor would turn a clockwise one."""
    m = CHILmesh(np.arange(len(xy))[None], np.array([[0, 0], [1, 0], [1, 1], [0, 1.0]])[:len(xy)], compute_layers=False)
    m.change_points(np.asarray(xy, float), acknowledge_change=True)
    return m


@pytest.mark.parametrize("move", [0.0, 5e5])
@pytest.mark.parametrize("name", BROKEN)
def test_broken_scores_zero(name, move):
    for xy in _turns(BROKEN[name]):
        xy = xy + move
        conn = [list(range(len(xy)))]
        for metric in METRICS:
            assert chilmesh.element_quality(xy, conn, metric)[0] == 0.0, metric
        assert chilmesh.element_quality(xy, conn, "eas")[0] == 1.0  # the worst value of this one
        m = _bare(xy)
        for metric in METRICS[:3]:
            assert m.element_quality(metric)[0] == 0.0, metric
        assert m.elem_quality()[0][0] == 0.0
        sheet = score_mesh(xy, conn)
        measures = sheet.element_measures[0]
        assert measures["scaled_jacobian"] == 0.0
        if len(xy) == 4:
            assert measures["edge_angle_quality"] == measures["stretch"] == 0.0
        assert sheet.defects["inverted"]["ids"] == [0] and sheet.defects["nonconvex"]["ids"] == []
        assert not sheet.clean


@pytest.mark.parametrize("name", VALID)
def test_valid_elements_keep_their_value(name):
    for xy in _turns(VALID[name]):
        conn = [list(range(len(xy)))]
        m = _bare(xy)
        for metric in METRICS[:3]:
            value = chilmesh.element_quality(xy, conn, metric)[0]
            assert value > 0 or (name == "straight corner" and metric == "aspect_ratio")
            np.testing.assert_allclose(m.element_quality(metric)[0], value, rtol=1e-12)
        assert score_mesh(xy, conn).defects["inverted"]["ids"] == []
    assert score_mesh(np.array(CONCAVE, float), [[0, 1, 2, 3]]).defects["nonconvex"]["ids"] == [0]


def test_padding_and_repeated_corners_in_raw_rows():
    pts = np.array(SQUARE, float)
    want = chilmesh.element_quality(pts, [[0, 1, 2]])[0]
    rows = [[0, 1, 2, -1], [0, 1, 2, 2], [0, 0, 1, 2], [0, 1, 1, 2], [0, 1, 2, 0]]
    np.testing.assert_allclose(chilmesh.element_quality(pts, np.array(rows)), want)
    assert chilmesh.element_quality(pts, [[0, 1, 1], [0, 0, 1, 1], [0, 1], [-1, -1, -1, -1]]).tolist() == [0.0] * 4
