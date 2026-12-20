"""#364: fort.13 and ADCIRC output readers reject non-integer ids.

Both readers parsed ids with ``int(float(tok))``, so ``1.9`` read as node 1.
They now raise an error naming the file and line. Integer-valued float forms
(``3.0``, ``1e0``) are still accepted and valid files read as before.
"""
from __future__ import annotations

import numpy as np
import pytest

from chilmesh import read_adcirc_output, read_fort13
from chilmesh.fort13_io import Fort13ParseError

# ----------------------------------------------------------------- fort.13

_F13_HEAD = ["grid", "5", "1", "ManningN", "m", "1", "0.02", "", "ManningN"]


def _f13(tmp_path, rows):
    p = tmp_path / "t.13"
    p.write_text("\n".join(_F13_HEAD + [str(len(rows))] + rows) + "\n")
    return p


def test_fort13_valid_file_unchanged(tmp_path):
    f = read_fort13(_f13(tmp_path, ["1 0.1", "3 0.2"]))
    assert sorted(f.attributes[0].nondefault) == [0, 2]


def test_fort13_integer_valued_float_id_accepted(tmp_path):
    f = read_fort13(_f13(tmp_path, ["3.0 0.2", "1e0 0.1"]))
    assert sorted(f.attributes[0].nondefault) == [0, 2]


@pytest.mark.parametrize("tok", ["1.9", "2.5", "nan", "inf", "x"])
def test_fort13_non_integer_id_rejected(tmp_path, tok):
    p = _f13(tmp_path, ["1 0.1", f"{tok} 0.2"])
    # file line 12: name, nodes, attrs, 3 meta lines, defaults, blank, data name, count, row 1, row 2
    with pytest.raises(Fort13ParseError,
                       match=rf"{p.name} line 12: non-integer node id '{tok}'"):
        read_fort13(p)


def test_fort13_out_of_range_still_reported(tmp_path):
    with pytest.raises(Fort13ParseError, match=r"Node ID 9 out of range \[1, 5\]"):
        read_fort13(_f13(tmp_path, ["9 0.1"]))


# ------------------------------------------------------------ ADCIRC output

def _out(tmp_path, set_head, rows, name="fort.63"):
    p = tmp_path / name
    p.write_text("\n".join(["title", " 1 3 10.0 1 1", set_head, *rows]) + "\n")
    return p


def test_output_valid_file_unchanged(tmp_path):
    s = read_adcirc_output(_out(tmp_path, " 10.0 1", [" 1 0.5", " 2 0.6", " 3 0.7"]))
    np.testing.assert_allclose(s.values, [[0.5, 0.6, 0.7]])
    assert s.iterations.tolist() == [1]


def test_output_integer_valued_float_forms_accepted(tmp_path):
    s = read_adcirc_output(_out(tmp_path, " 10.0 1.0", [" 1.0 0.5", " 2 0.6", " 3e0 0.7"]))
    np.testing.assert_allclose(s.values, [[0.5, 0.6, 0.7]])
    assert s.iterations.tolist() == [1]


@pytest.mark.parametrize("tok", ["2.5", "1.9"])
def test_output_non_integer_node_id_rejected(tmp_path, tok):
    p = _out(tmp_path, " 10.0 1", [" 1 0.5", f" {tok} 0.6", " 3 0.7"])
    with pytest.raises(ValueError, match=rf"{p.name} line 5: non-integer node id '{tok}'"):
        read_adcirc_output(p)


def test_output_non_integer_node_id_in_second_set(tmp_path):
    p = tmp_path / "fort.63"
    p.write_text("\n".join(["title", " 2 2 10.0 1 1",
                            " 10.0 1", " 1 0.5", " 2 0.6",
                            " 20.0 2", " 1 0.5", " 1.5 0.6"]) + "\n")
    with pytest.raises(ValueError, match=rf"{p.name} line 8: non-integer node id '1.5'"):
        read_adcirc_output(p)


def test_output_non_integer_iteration_rejected(tmp_path):
    p = _out(tmp_path, " 10.0 1.5", [" 1 0.5", " 2 0.6", " 3 0.7"])
    with pytest.raises(ValueError, match=rf"{p.name} line 3: non-integer iteration number '1.5'"):
        read_adcirc_output(p)
