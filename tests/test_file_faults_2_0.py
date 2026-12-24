"""Damaged files are refused, and nothing in a mesh file is lost without a warning."""
import dataclasses
import warnings

import numpy as np
import pytest

from chilmesh import CHILmesh
from chilmesh.fort14_io import (
    FlowBoundary, Fort14ParseError, TruncatedBoundaryWarning, read_fort14_raw, write_fort14_raw,
)
from chilmesh.gr3_io import Gr3ParseError

NODES = ["1 0 0 1", "2 1 0 1", "3 1 1 1", "4 0 1 1"]
ELEMS = ["1 3 1 2 3", "2 3 1 3 4"]
WEIR = ["0", "0", "1", "2", "2 24", "1 3 1.5 1.0 0.9", "2 4 1.5 1.0 0.9"]


def put(tmp_path, tail=(), nodes=NODES, elems=ELEMS, name="m.14"):
    p = tmp_path / name
    p.write_text("\n".join(["g", f"{len(elems)} {len(nodes)}", *nodes, *elems, *tail]) + "\n")
    return p


def mesh_of(p, **kw):
    return CHILmesh.read_from_fort14(p, compute_layers=False, **kw)


def gr3_of(p):
    return CHILmesh.read_from_gr3(p, compute_layers=False)


READERS = [pytest.param(mesh_of, id="mesh"), pytest.param(read_fort14_raw, id="raw"), pytest.param(gr3_of, id="gr3")]
FORT14 = READERS[:2]


def caught(call, *a, **kw):
    with warnings.catch_warnings(record=True) as rec:
        warnings.simplefilter("always")
        out = call(*a, **kw)
    return out, rec



def test_msh41_has_entities(tmp_path):
    mesh = CHILmesh(np.array([[0, 1, 2, 0], [0, 2, 3, 0]]), np.array([[0, 0, 5], [1, 0, 6], [1, 1, 7], [0, 1, 8.]]))
    mesh.write_to_msh(tmp_path / "m.msh")
    rows = (tmp_path / "m.msh").read_text().splitlines()
    k = rows.index("$Entities")
    assert rows[k + 1] == "0 0 1 0"
    assert [float(v) for v in rows[k + 2].split()] == [1, 0, 0, 5, 1, 1, 8, 0, 0]
    assert rows[rows.index("$Nodes") + 2] == "2 1 0 4" and "$EndNodes" in rows
    assert rows[rows.index("$Elements") + 2] == "2 1 2 2"
