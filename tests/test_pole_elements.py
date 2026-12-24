"""Elements that enclose a pole or touch it have no right shape in longitude and latitude."""
import warnings

import matplotlib.pyplot as plt
import numpy as np
import pytest

import chilmesh
from chilmesh import CHILmesh, _date_line
from chilmesh import chilplotting as cp
from chilmesh.mutations import MutableMesh
from chilmesh.scoresheet import score_mesh


def _cap(kind, n, south=False, first=-180.0, rings=(85.0, 75.0, 65.0)):
    """Rings of ``n`` nodes round a pole; the middle is a fan or, for n = 3 or 4, one element."""
    lon = first + 360.0 * np.arange(n) / n
    pts = [[x, y] for y in rings for x in lon]
    conn = []
    for r in range(len(rings) - 1):
        for i in range(n):
            j = (i + 1) % n
            a, b, c, d = r * n + i, (r + 1) * n + i, (r + 1) * n + j, r * n + j
            conn += [[a, b, c, a], [a, c, d, a]]
    if kind == "fan":
        pts.append([0.0, 90.0])
        conn += [[len(pts) - 1, i, (i + 1) % n, len(pts) - 1] for i in range(n)]
    else:
        conn.append(list(range(n)) if n == 4 else [0, 1, 2, 0])
    pts, conn = np.array(pts), np.array(conn)
    if south:
        pts[:, 1] *= -1
    return pts, conn if n == 4 and kind != "fan" else conn[:, :3]


CAPS = [("fan", 6), ("fan", 12), ("fan", 36), ("one", 3), ("one", 4)]


@pytest.mark.parametrize("first", [-180.0, 0.0])
@pytest.mark.parametrize("south", [False, True])
@pytest.mark.parametrize("kind,n", CAPS)
def test_one_warning_names_the_elements(kind, n, south, first):
    pts, conn = _cap(kind, n, south, first)
    with pytest.warns(UserWarning) as seen:
        m = CHILmesh(conn, pts)
    assert ["enclose or touch a pole" in str(w.message) for w in seen] == [True]
    assert seen[0].filename == __file__
    ids = m._find_pole_elements()
    if kind == "fan":
        # Longitude 0 of the pole itself is as good as any for a narrow triangle next to it.
        lon = pts[conn[-n:, 1:3], 0]
        away = np.abs((lon + 180) % 360 - 180).max(axis=1)
        assert set(len(conn) - n + np.flatnonzero(away > 45)) <= set(ids.tolist())
    else:
        assert len(conn) - 1 in ids
    assert m.n_layers >= 1 and np.isfinite(m.element_quality()).all()
    with warnings.catch_warnings():
        warnings.simplefilter("error")
        m.signed_area(), m.elem_quality(), m.find_element(np.array([10.0, 70.0 * (-1 if south else 1)]))
    with pytest.warns(UserWarning, match="enclose or touch a pole"):
        chilmesh.element_quality(pts, conn)


@pytest.mark.parametrize("kind,n", CAPS)
def test_edits_scores_and_smoothing_refuse(kind, n):
    pts, conn = _cap(kind, n)
    with pytest.warns(UserWarning, match="pole"):
        m = CHILmesh(conn, pts)
    for call in (lambda: MutableMesh(m).split_triangle(0), lambda: m.smooth(1), lambda: score_mesh(m)):
        with pytest.raises(ValueError, match="date line|pole"):
            call()


@pytest.mark.parametrize("kind,n", CAPS)
def test_nothing_is_drawn_across_the_map(kind, n):
    pts, conn = _cap(kind, n)
    with warnings.catch_warnings():
        warnings.simplefilter("ignore")
        m = CHILmesh(conn, pts)
    for draw in (lambda: m.plot(), lambda: m.plot(elem_color="b"), lambda: m.plot_quality(), lambda: m.plot_label(label="all"),
                 lambda: cp.plot_mesh(pts, conn), lambda: cp.plot_filled(pts, conn, values=np.arange(len(conn)))):
        fig, ax = draw()
        fig.canvas.draw()
        for c in ax.collections:
            for path in c.get_paths():
                x = path.vertices[:, 0]
                assert not len(x) or np.isnan(x).all() or np.ptp(x) <= 180.0
        plt.close("all")


@pytest.mark.parametrize("pts,conn", [
    ([[0, 0], [90, 0], [90, 90], [0, 90]], [[0, 1, 2], [0, 2, 3]]),
    ([[0, 80], [120, 85], [240, 82]], [[0, 1, 2]]),
    ([[-180, -90], [0, -90], [180, -90], [180, 90], [0, 90], [-180, 90]], [[0, 1, 4, 5], [1, 2, 3, 4]]),
    ([[0, 0], [200, 0], [200, 90], [0, 90], [360, 45]], [[0, 1, 2, 3], [1, 4, 2, 1]]),
])
def test_plane_meshes_do_not_warn(pts, conn):
    pts, conn = np.array(pts, float), np.array(conn)
    with warnings.catch_warnings():
        warnings.simplefilter("error")
        m = CHILmesh(conn, pts)
        chilmesh.element_quality(pts, conn)
    assert not m._on_globe()
    m.smooth(1)
    far = CHILmesh(conn, pts + [0.0, 1000.0])
    np.testing.assert_allclose(m.signed_area(), far.signed_area())


def test_stofs_like_wide_element_near_the_pole():
    """Not at 90 degrees and not cut there, but still too wide to unwrap."""
    pts, conn = _cap("one", 3, rings=(89.8, 89.0, 80.0))
    with pytest.warns(UserWarning, match="ids"):
        m = CHILmesh(conn, pts)
    assert len(conn) - 1 in m._find_pole_elements()
    assert _date_line.on_globe(pts, conn)
