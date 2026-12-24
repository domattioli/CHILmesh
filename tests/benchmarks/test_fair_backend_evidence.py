"""The fair adjacency cells count only when the requested backend really built the mesh."""
import io
import json
import types

import pytest

import chilmesh
from benchmarks.competitors import protocol
from benchmarks.competitors.reference import build_reference
from benchmarks.competitors.w2 import measures, run

QUAD = "q\n2 4\n1 0 0 1\n2 1 0 1\n3 1 1 1\n4 0 1 1\n1 3 1 2 3\n2 3 1 3 4\n0\n0\n0\n0\n"
# Three elements share edge 1-2, which the C++ build declines.
NON_MANIFOLD = "n\n3 5\n1 0 0 1\n2 1 0 1\n3 0 1 1\n4 1 1 1\n5 0.5 2 1\n1 3 1 2 3\n2 3 1 2 4\n3 3 1 2 5\n0\n0\n0\n0\n"


def _worker(monkeypatch, tmp_path, operation, backend, text):
    """Run the real worker in-process and return its result."""
    path = tmp_path / "m.14"
    path.write_text(text)
    incoming = io.StringIO("".join(json.dumps(dict(protocol_version=1, repeat_id="r", event=event, monotonic_s=stamp,
        clock="perf_counter", clock_metadata=protocol.clock_metadata())) + "\n" for event, stamp in [("GO", 1.), ("ACK", 4.)]))
    results = io.StringIO()
    child = protocol.ChildProtocol("r", incoming, io.StringIO(), results, clock=iter([0., 2., 3.]).__next__)
    monkeypatch.setattr(protocol, "protocol_from_environment", lambda: child)
    monkeypatch.setattr(measures.importlib.metadata, "version", lambda name: "1")
    monkeypatch.setenv("CHILMESH_BACKEND", backend)
    assert measures.fair_main(types.SimpleNamespace(op=operation, mesh=str(path), n_queries=1, aux_dir=None,
                                                    stations=None, output=None)) == 0
    return json.loads(results.getvalue())


def _judge(tmp_path, operation, result, text=QUAD):
    """(outcome, reason) of the record when every other piece of evidence is good."""
    path = tmp_path / "m.14"
    path.write_text(text)
    reference = build_reference(path, tmp_path / "reference")
    valid = {k: {"valid": True} for k in ("time", "memory", "cache", "load", "runtime")}
    summary = run.fair_evidence("chilmesh", operation, reference, {**result, "new_modules": [], "measurement_validity": valid})
    return summary["outcome"], summary["reason"]


def _has_cpp():
    return "cpp" in chilmesh.backend_info()["available"]


def test_python_cell_reports_python(monkeypatch, tmp_path):
    result = _worker(monkeypatch, tmp_path, "adjacency-python", "python", QUAD)
    actual = result["actual_backend"]
    assert (actual["adjacency"], actual["peel"]) == ("python", "python")
    assert actual["operation_implementation"] == "python edge numbering, python layer peel"
    assert _judge(tmp_path, "adjacency-python", result) == ("ok", "")


def test_cpp_cell_reports_cpp(monkeypatch, tmp_path):
    if not _has_cpp():
        pytest.skip("chilmesh_cpp not installed")
    result = _worker(monkeypatch, tmp_path, "adjacency-cpp", "cpp", QUAD)
    actual = result["actual_backend"]
    assert (actual["adjacency"], actual["peel"]) == ("cpp", "cpp")
    assert actual["operation_implementation"] == "cpp edge numbering, cpp layer peel"
    assert _judge(tmp_path, "adjacency-cpp", result) == ("ok", "")


def test_cpp_cell_that_fell_back_is_invalid(monkeypatch, tmp_path):
    """Without the package, and with it on a mesh it declines, Python does the work."""
    text = NON_MANIFOLD if _has_cpp() else QUAD
    result = _worker(monkeypatch, tmp_path, "adjacency-cpp", "cpp", text)
    assert _judge(tmp_path, "adjacency-cpp", result, text) == (
        "invalid", "adjacency ran on python, not on cpp; peel ran on python, not on cpp")


@pytest.mark.parametrize("actual, outcome", [
    (dict(selected="cpp", adjacency="cpp", peel="cpp"), "ok"),
    (dict(selected="cpp", adjacency="cpp", peel="python"), "invalid"),
    (dict(selected="cpp", adjacency="python", peel="cpp"), "invalid"),
    (dict(selected="cpp"), "invalid"),  # an old worker that only says what was selected
])
def test_both_parts_must_match(monkeypatch, tmp_path, actual, outcome):
    result = _worker(monkeypatch, tmp_path, "adjacency-python", "python", QUAD)
    assert _judge(tmp_path, "adjacency-cpp", {**result, "actual_backend": actual})[0] == outcome
