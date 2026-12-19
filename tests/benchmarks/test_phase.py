"""MODE=phase: phase order, fixture/hash checks, attempt rejection, fits."""
from __future__ import annotations

import json
import os
import subprocess
import sys
from types import SimpleNamespace

import numpy as np
import pytest

from benchmarks.competitors import protocol
from benchmarks.competitors.phase import canonical, report, runner, synth
from benchmarks.competitors.protocol import PhaseRecorder, ProtocolError, validate_phase_record


class Clock:
    def __init__(self):
        self.t = 0

    def __call__(self):
        self.t += 10
        return self.t


def recorder():
    return PhaseRecorder("t", clock=Clock(), reset_peak=lambda: False)


def full_record(phases=("P1", "P2", "P3", "P4")):
    rec = recorder()
    rec.ready()
    rec.start()
    for p in phases:
        with rec.phase(p):
            pass
    rec.end()
    return rec.record()


# ---------------------------------------------------------------- phase order

def test_phase_record_in_order_validates():
    out = full_record(("P1", "P2", "P3", "P4", "P5", "P5q", "P6", "P7"))
    assert [p["phase"] for p in out["phases"]] == list(protocol.PHASES)
    assert out["region_ns"] >= sum(p["wall_ns"] for p in out["phases"])
    assert out["overhead_ns"] >= 0
    assert validate_phase_record(out)


@pytest.mark.parametrize("steps", [("P2", "P1"), ("P1", "P1"), ("P1", "P3", "P2")])
def test_out_of_order_or_repeated_phase_rejected(steps):
    rec = recorder()
    rec.ready()
    rec.start()
    with pytest.raises(ProtocolError):
        for p in steps:
            with rec.phase(p):
                pass


def test_events_must_be_ready_start_end():
    rec = recorder()
    with pytest.raises(ProtocolError):
        rec.start()  # READY first
    rec.ready()
    with pytest.raises(ProtocolError):
        with rec.phase("P1"):  # before START
            pass
    rec.start()
    with pytest.raises(ProtocolError):
        with rec.phase("P1"):
            rec.end()  # END inside an open phase
    with pytest.raises(ProtocolError):
        rec.mark("outside")


def test_overlapping_phases_rejected():
    rec = recorder()
    rec.ready()
    rec.start()
    with pytest.raises(ProtocolError):
        with rec.phase("P1"):
            with rec.phase("P2"):
                pass


def test_missing_data_ready_phase_rejected_unless_fused():
    with pytest.raises(ProtocolError, match="data-ready"):
        full_record(("P1", "P2", "P4"))
    rec = recorder()
    rec.ready()
    rec.start()
    with rec.phase("P1", fused=("P1", "P2", "P3", "P4")):
        rec.mark("inside")
    rec.end()
    out = rec.record()
    assert out["phases"][0]["fused"] == ["P1", "P2", "P3", "P4"]
    assert out["phases"][0]["marks"][0]["label"] == "inside"


def test_tampered_windows_rejected():
    out = full_record()
    bad = json.loads(json.dumps(out))
    bad["phases"][1]["t0_ns"] = bad["phases"][0]["t0_ns"]  # overlaps P1
    bad["phases"][1]["wall_ns"] = bad["phases"][1]["t1_ns"] - bad["phases"][1]["t0_ns"]
    with pytest.raises(ProtocolError):
        validate_phase_record(bad)
    bad = json.loads(json.dumps(out))
    bad["phases"][2]["wall_ns"] += 1
    with pytest.raises(ProtocolError, match="wall_ns"):
        validate_phase_record(bad)


def test_resource_snapshot_fields_present():
    snap = protocol.resource_snapshot()
    for key in ("user_s", "sys_s", "minflt", "majflt", "nvcsw", "nivcsw", "gc"):
        assert key in snap
    rec = PhaseRecorder("t")
    rec.ready()
    rec.start()
    with rec.phase("P1"):
        np.ones(1 << 16).sum()
    for p in ("P2", "P3", "P4"):
        with rec.phase(p):
            pass
    rec.end()
    p1 = rec.record()["phases"][0]
    for key in ("wall_ns", "user_s", "sys_s", "rss_baseline_kb", "rss_peak_kb", "rss_growth_kb", "minflt",
                "majflt", "rchar", "read_bytes", "nvcsw", "nivcsw", "gc_collections"):
        assert key in p1


# ------------------------------------------------------- fixtures and hashes

@pytest.fixture(scope="module")
def fx(tmp_path_factory):
    d = tmp_path_factory.mktemp("phase-fx")
    return {name: synth.write(synth.BY_NAME[name], d) for name in ("uniform_1k", "bseg2_3k", "bseg64_3k")}


def test_fixtures_match_committed_expected_hashes(fx):
    committed = synth.committed_expected()
    assert set(committed) == {s.name for s in synth.SPECS}
    for name, entry in fx.items():
        assert committed[name]["file_sha256"] == entry["file_sha256"]
        assert committed[name]["expected"] == entry["expected"]


def test_irregular_fixture_shape():
    text, exp = synth.build(synth.Spec("irr", 12, family="irregular", seed=7))
    lines = text.splitlines()
    n_elems, n_nodes = map(int, lines[1].split())
    ids = [int(l.split()[0]) for l in lines[2:2 + n_nodes]]
    assert ids != list(range(1, n_nodes + 1)) and len(set(ids)) == n_nodes and max(ids) > n_nodes
    arities = {int(l.split()[1]) for l in lines[2 + n_nodes:2 + n_nodes + n_elems]}
    assert arities == {3, 4}
    assert (exp["elements"][:, 3] == -1).any() and (exp["elements"][:, 3] >= 0).any()


def test_boundary_segmentation_varies(fx):
    a = fx["bseg2_3k"]["expected"]["boundaries"]
    b = fx["bseg64_3k"]["expected"]["boundaries"]
    assert a != b and fx["bseg64_3k"]["n_segments"] == 64


def test_canonical_land_segments_grouped_by_ibtype_stably():
    arr = canonical.boundary_array([[0, 1]], [(20, [5, 6]), (0, [2, 3]), (20, [7, 8]), (0, [3, 4])])
    assert arr.tolist() == [0, -1, 2, 0, 1, 1, 0, 2, 2, 3, 1, 0, 2, 3, 4, 1, 20, 2, 5, 6, 1, 20, 2, 7, 8]


def test_hash_is_dtype_and_shape_sensitive():
    a = np.arange(12, dtype=np.int64).reshape(3, 4)
    assert canonical.array_sha256(a) != canonical.array_sha256(a.astype(np.int32))
    assert canonical.array_sha256(a) != canonical.array_sha256(a.reshape(4, 3))
    with pytest.raises(TypeError):
        canonical.check_types(np.zeros((2, 3), np.float32), np.zeros((1, 4), np.int64), np.zeros(1, np.int64))


@pytest.mark.parametrize("field", ["nodes", "elements", "boundaries", "queries"])
def test_hash_mismatch_detected(fx, field):
    mesh = fx["uniform_1k"]
    hashes = dict(mesh["expected"])
    assert runner.check_hashes({"hashes": hashes}, mesh) == (True, [])
    hashes[field] = "0" * 64
    ok, bad = runner.check_hashes({"hashes": hashes}, mesh)
    assert not ok and bad == [field]


def _fake_runner(result):
    def run(cmd, **kw):
        return SimpleNamespace(returncode=0, stdout=json.dumps(result) + "\n", stderr="")
    return run


def _ok_result(mesh, **over):
    rec = full_record()
    out = dict(status="ok", record=rec, hashes=dict(mesh["expected"]), extra={})
    out.update(over)
    return out


def test_attempt_rejected_on_hash_mismatch(fx, monkeypatch):
    mesh = fx["uniform_1k"]
    monkeypatch.setattr(runner, "sentinel_ns", lambda reps=15, inner=400: 1000)
    row = runner.run_attempt("chilmesh-cpp", mesh, 1, 0, core=None, timeout=5, runner=_fake_runner(_ok_result(mesh)))
    assert row["status"] == "ok"
    bad = _ok_result(mesh, hashes=dict(mesh["expected"], elements="f" * 64))
    row = runner.run_attempt("chilmesh-cpp", mesh, 1, 0, core=None, timeout=5, runner=_fake_runner(bad))
    assert row["status"] == "rejected-hash" and "elements" in row["reason"]


def test_attempt_rejected_on_sentinel_drift(fx, monkeypatch):
    mesh = fx["uniform_1k"]
    vals = iter([1000, 1040])
    monkeypatch.setattr(runner, "sentinel_ns", lambda reps=15, inner=400: next(vals))
    row = runner.run_attempt("adcircpy", mesh, 1, 0, core=None, timeout=5, runner=_fake_runner(_ok_result(mesh)))
    assert row["status"] == "rejected-drift"


def test_failed_child_recorded(fx, monkeypatch):
    mesh = fx["uniform_1k"]
    monkeypatch.setattr(runner, "sentinel_ns", lambda reps=15, inner=400: 1000)
    res = dict(status="failed", error=dict(phase="P3", type="ValueError", message="ids"))
    row = runner.run_attempt("chilmesh-cpp", mesh, 1, 0, core=None, timeout=5, runner=_fake_runner(res))
    assert row["status"] == "failed" and row["reason"].startswith("P3")


def test_schedule_shuffles_every_block_and_covers_cells(fx):
    manifest = dict(meshes=list(fx.values()), tools=["adcircpy", "chilmesh-cpp"], blocks=7, seed=3)
    plan = runner.schedule(manifest)
    cells = sorted((t, m["name"]) for m in manifest["meshes"] for t in manifest["tools"])
    assert len(plan) == 7 and all(sorted(b) == cells for b in plan)
    assert len({tuple(b) for b in plan}) > 1
    assert plan == runner.schedule(manifest)


def test_prepare_writes_phase_manifest(tmp_path):
    manifest, path = runner.prepare(tmp_path / "c", meshes=["uniform_1k"], tools=["chilmesh-cpp"], staging=tmp_path / "s")
    assert json.loads(path.read_text())["mode"] == "phase"
    assert manifest["meshes"][0]["expected"] == synth.committed_expected()["uniform_1k"]["expected"]
    with pytest.raises(runner.PhaseCampaignError):
        runner.prepare(tmp_path / "d", meshes=["uniform_1k"], blocks=5, warmup=1, timed=5, staging=tmp_path / "s")


# ------------------------------------------------------------ child adapter

def _chilmesh_variant():
    try:
        import chilmesh
    except ImportError:
        return None
    return "cpp" if chilmesh.backend_info()["selected"] == "cpp" else "python"


def test_chilmesh_phase_adapter_end_to_end(fx):
    variant = _chilmesh_variant()
    if variant is None:
        pytest.skip("chilmesh not importable")
    mesh = fx["bseg2_3k"]
    tool = f"chilmesh-{variant}"
    proc = subprocess.run(runner.child_command(tool, mesh, sys.executable), env=runner.child_env(tool),
                          capture_output=True, text=True, timeout=300)
    result = json.loads(proc.stdout.strip().splitlines()[-1])
    assert result["status"] == "ok", result.get("error")
    assert runner.check_hashes(result, mesh) == (True, [])
    phases = [p["phase"] for p in result["record"]["phases"]]
    assert phases == list(protocol.PHASES)
    assert result["extra"]["adjacency_backend"] == variant
    # imports happen before READY: none appear inside START..END
    assert not any(m.startswith(("chilmesh", "scipy", "numpy")) for m in result["record"]["new_modules"])


# --------------------------------------------------------------- summarise

def test_fit_recovers_line():
    pts = [(n, 0.25 + 2e-6 * n) for n in (1000, 3000, 10000, 50000, 100000)]
    f = report.fit_linear(pts)
    assert f["a_s"] == pytest.approx(0.25) and f["b_s_per_node"] == pytest.approx(2e-6) and f["r2"] == pytest.approx(1.0)
    assert report.fit_linear(pts[:2]) is None


def test_summarise_discards_warmup_and_uses_first_timed(fx):
    mesh = fx["uniform_1k"]
    manifest = dict(meshes=[dict(mesh, family="uniform")], tools=["chilmesh-cpp"], blocks=4, warmup=1, timed=2, seed=1)
    rows = []
    for block in range(4):
        rec = full_record()
        rows.append(dict(tool="chilmesh-cpp", mesh=mesh["name"], block=block, order_index=0, warmup=block == 0,
                         status="rejected-drift" if block == 1 else "ok", process_wall_ns=1, sentinel_drift=0.0,
                         result=dict(record=rec, extra={})))
    out = report.summarise(rows, manifest)
    cell = out["cells"][f"chilmesh-cpp|{mesh['name']}"]
    assert cell["n"] == 2 and cell["status"] == "ok"
    assert cell["attempt_status_counts"] == {"warmup": 1, "rejected-drift": 1, "ok": 2}
    assert cell["totals"]["query_ready_ns"] == "no equivalent"
    assert isinstance(cell["totals"]["data_ready_ns"], dict)


def test_detail_uses_direct_intervals():
    phase = dict(t0_ns=0, t1_ns=100, marks=[dict(label="f#1 enter", t_ns=10), dict(label="f#1 exit", t_ns=30),
                                           dict(label="f#2 enter", t_ns=40), dict(label="f#2 exit", t_ns=45),
                                           dict(label="parsed", t_ns=60)])
    d = report.detail(phase)
    assert d["f_total_ns"] == 25 and d["f#1_ns"] == 20
    assert d["start -> parsed_ns"] == 60 and d["parsed -> end_ns"] == 40


def test_committed_fixture_is_generator_output(tmp_path):
    from pathlib import Path
    committed = Path(synth.__file__).with_name("fixtures")
    entry = synth.write(synth.BY_NAME["uniform_1k"], tmp_path)
    assert (committed / "uniform_1k.14").read_bytes() == Path(entry["path"]).read_bytes()
    assert np.array_equal(np.load(committed / "uniform_1k.queries.npy"), np.load(entry["queries_path"]))


def test_drift_dropped_attempt_is_retried(fx, monkeypatch, tmp_path):
    mesh = fx["uniform_1k"]
    manifest = dict(meshes=[mesh], tools=["chilmesh-cpp"], blocks=2, warmup=1, timed=1, seed=1, core=None,
                    campaign_id="t", drift_limit=0.03, drift_retries=2, staging=str(tmp_path))
    monkeypatch.setattr(runner, "preflight", lambda m, e=None: (True, {"reasons": []}))
    monkeypatch.setattr(runner, "pin", lambda core: None)
    statuses = iter(["ok", "rejected-drift", "rejected-drift", "ok"])
    monkeypatch.setattr(runner, "run_attempt", lambda tool, m, block, index, **k: dict(block=block, status=next(statuses), process_wall_ns=1, sentinel_drift=0.0))
    path = runner.run(manifest, tmp_path / "out", log=lambda *a: None)
    rows = runner.load_attempts(path)
    assert [(r["block"], r["retry"], r["status"]) for r in rows] == [(0, 0, "ok"), (1, 0, "rejected-drift"), (1, 1, "rejected-drift"), (1, 2, "ok")]
