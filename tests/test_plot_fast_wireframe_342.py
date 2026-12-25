"""plot(fast=True): wireframe as chunked compound paths (#342)."""
import io
from pathlib import Path

import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt
import numpy as np
import pytest
from matplotlib.collections import LineCollection
from matplotlib.colors import to_rgba
from matplotlib.patches import PathPatch
from matplotlib.path import Path as MplPath

from chilmesh import CHILmesh, chilplotting, examples

GOLDEN = Path(__file__).parent / "_golden"

MESHES = {
    "tri": examples.annulus,
    "quad": examples.quad_2x2,
    "structured": examples.structured,
    "mixed": lambda: CHILmesh.read_from_fort14(GOLDEN / "mixed.fort14"),
}


def _key(a, b):
    return tuple(sorted((tuple(map(float, a)), tuple(map(float, b)))))


def _default_segments(mesh, **kw):
    fig, ax = mesh.plot(**kw)
    lcs = [c for c in ax.collections if isinstance(c, LineCollection)]
    assert len(lcs) == 1 and not ax.patches
    segs = [_key(s[0], s[1]) for s in lcs[0].get_segments()]
    plt.close(fig)
    return segs


def _fast_segments(ax):
    """Every (MOVETO, LINETO) pair of every compound path on ``ax``."""
    segs = []
    for patch in ax.patches:
        assert isinstance(patch, PathPatch)
        path = patch.get_path()
        v, c = path.vertices, path.codes
        assert len(v) % 2 == 0
        assert (c[0::2] == MplPath.MOVETO).all()
        assert (c[1::2] == MplPath.LINETO).all()
        segs.extend(_key(a, b) for a, b in zip(v[0::2], v[1::2]))
    return segs


def test_signature_is_additive():
    import inspect
    for fn in (chilplotting.plot, CHILmesh.plot):
        params = inspect.signature(fn).parameters
        names = [n for n in params if n not in ("mesh", "self")]
        assert names == ["elem_ids", "elem_color", "edge_color", "linewidth",
                         "linestyle", "ax", "fast"]
        assert params["fast"].kind is inspect.Parameter.KEYWORD_ONLY
        assert params["fast"].default is False


@pytest.mark.parametrize("kw", [{}, {"fast": False}])
def test_default_path_unchanged(kw):
    mesh = examples.annulus()
    fig, ax = mesh.plot(**kw)
    assert not ax.patches
    assert len(ax.collections) == 1
    lc = ax.collections[0]
    assert isinstance(lc, LineCollection)
    edges = np.unique(mesh.elem2edge(np.arange(mesh.n_elems)))
    assert len(lc.get_segments()) == len(edges[edges >= 0])
    plt.close(fig)


@pytest.mark.parametrize("name", list(MESHES))
@pytest.mark.parametrize("subset", [False, True])
def test_fast_draws_same_edges(name, subset):
    mesh = MESHES[name]()
    ids = np.arange(0, mesh.n_elems, 2) if subset else None
    expected = _default_segments(mesh, elem_ids=ids)
    fig, ax = mesh.plot(elem_ids=ids, fast=True)
    assert not ax.collections
    got = _fast_segments(ax)
    assert len(got) == len(expected) == len(set(got))  # each edge once
    assert set(got) == set(expected)
    plt.close(fig)


def test_fast_scalar_elem():
    mesh = examples.annulus()
    fig, ax = mesh.plot(elem_ids=3, fast=True)
    assert set(_fast_segments(ax)) == set(_default_segments(mesh, elem_ids=3))
    assert len(_fast_segments(ax)) == 3
    plt.close(fig)


def test_fast_empty_selection_draws_nothing():
    mesh = examples.annulus()
    fig, ax = mesh.plot(elem_ids=np.array([], dtype=int), fast=True)
    assert not ax.patches and not ax.collections
    plt.close(fig)


def test_fast_respects_style_and_ax():
    mesh = examples.annulus()
    fig0, ax0 = plt.subplots()
    fig, ax = mesh.plot(fast=True, edge_color="r", linewidth=2.5,
                        linestyle="--", ax=ax0)
    assert fig is fig0 and ax is ax0
    assert len(ax.patches) == 1
    patch = ax.patches[0]
    assert patch.get_edgecolor() == to_rgba("r")
    assert patch.get_linewidth() == 2.5
    assert patch.get_linestyle() in ("--", "dashed")
    assert not patch.get_fill()
    plt.close(fig)


def test_fast_limits_match_default():
    mesh = examples.annulus()
    f0, a0 = mesh.plot()
    f1, a1 = mesh.plot(fast=True)
    assert a0.get_xlim() == a1.get_xlim() and a0.get_ylim() == a1.get_ylim()
    plt.close(f0)
    plt.close(f1)


@pytest.mark.parametrize("name", ["tri", "mixed"])
def test_chunking(monkeypatch, name):
    mesh = MESHES[name]()
    expected = _default_segments(mesh)
    monkeypatch.setattr(chilplotting, "_FAST_WIREFRAME_CHUNK", 7)
    fig, ax = mesh.plot(fast=True)
    assert len(ax.patches) == -(-len(expected) // 7) > 1
    assert all(len(p.get_path().vertices) <= 14 for p in ax.patches)
    got = _fast_segments(ax)
    assert len(got) == len(expected)
    assert set(got) == set(expected)
    fig.savefig(io.BytesIO(), format="png")
    plt.close(fig)


def test_savefig_block_o_dpi_300(tmp_path):
    mesh = examples.block_o()
    fig, ax = mesh.plot(fast=True)
    assert set(_fast_segments(ax)) == set(_default_segments(mesh))
    out = tmp_path / "block_o.png"
    fig.savefig(out, dpi=300)
    plt.close(fig)
    assert out.stat().st_size > 0
    img = plt.imread(out)
    assert (img[..., :3] < 0.5).any()  # edges were rasterised


@pytest.mark.parametrize("fmt", ["svg", "pdf"])
def test_vector_output(fmt):
    mesh = examples.annulus()
    fig, _ = mesh.plot(fast=True)
    buf = io.BytesIO()
    fig.savefig(buf, format=fmt)
    plt.close(fig)
    assert buf.getbuffer().nbytes > 0


@pytest.mark.parametrize("color", ["b", (0.1, 0.2, 0.3)])
def test_fast_with_filled_plot_raises(color):
    mesh = examples.annulus()
    before = plt.get_fignums()
    with pytest.raises(ValueError, match="elem_color='none'"):
        mesh.plot(elem_color=color, fast=True)
    assert plt.get_fignums() == before  # no figure leaked by the refusal
