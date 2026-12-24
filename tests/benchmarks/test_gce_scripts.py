"""Google Compute request, early mesh check and summary; no network, no machine, no real benchmark."""
import json
import subprocess
from pathlib import Path

import pytest

from benchmarks.competitors import campaign, valence
from benchmarks.competitors.scripts import check_mesh
from benchmarks.competitors.scripts.gce import make_vm, summary
from benchmarks.competitors.w2 import run

SHA = "a" * 40


def _script(body):
    return next(i["value"] for i in body["metadata"]["items"] if i["key"] == "startup-script")


@pytest.mark.parametrize("meshes", [("stofs2d",), ("stofs2d", "enpac2003", "ec2015")])
def test_request_fills_every_placeholder_and_is_valid_shell(tmp_path, meshes):
    body = make_vm.request("some-project", "a@b", SHA, "x1", meshes=meshes)
    script = _script(body)
    for name in ("PROJECT", "SHA", "LABEL", "MESHES", "STOP_S", "MAX_RUN_S"):
        assert f"@{name}@" not in script
    listed = script.split("MESHES='")[1].split("'")[0].splitlines()
    assert [line.split()[0] for line in listed] == list(meshes)
    path = tmp_path / "startup.sh"
    path.write_text(script)
    assert subprocess.run(["bash", "-n", str(path)]).returncode == 0
    inner = tmp_path / "bench.sh"
    inner.write_text(script.split("<<'IN'\n")[1].split("\nIN\n")[0])
    assert subprocess.run(["bash", "-n", str(inner)]).returncode == 0


def test_time_limit_is_an_input_and_always_ends_with_a_delete():
    body = make_vm.request("p", "a@b", SHA, "x", max_run_s=9000)
    assert body["scheduling"]["maxRunDuration"] == {"seconds": "9000"}
    assert body["scheduling"]["instanceTerminationAction"] == "DELETE"
    assert f"STOP=$((T0+{9000 - make_vm.STOP_MARGIN_S}))" in _script(body)
    assert "-X DELETE" in _script(body)


@pytest.mark.parametrize("change", [dict(sha="abc"), dict(label="A b"), dict(meshes=()), dict(meshes=("nope",)),
                                    dict(meshes=("ec2015", "ec2015")), dict(max_run_s=60)])
def test_bad_inputs_are_refused(change):
    args = dict(project="p", account="a@b", sha=SHA, label="x")
    args.update(change)
    with pytest.raises(ValueError):
        make_vm.request(**args)


def test_template_holds_no_project_and_checks_before_any_timed_run():
    text = Path(make_vm.__file__).with_name("startup.sh.in").read_text()
    assert "P=@PROJECT@" in text and "Bearer ey" not in text
    order = [text.index(s) for s in ('do check $m', 'do prep $m', 'do run ${m')]
    assert order == sorted(order)


def _runner(backend, **extra):
    def run_(cmd, **kw):
        run_.calls.append((cmd, kw))
        return dict(status="ok", wall_s=1., peak_rss_bytes=1, stderr_tail="", adapter_result=dict(
            actual_backend=dict(adjacency=backend, peel=backend), output=dict(n_nodes=3, n_elems=1)), **extra)
    run_.calls = []
    return run_


def test_early_check_needs_the_cpp_backend_under_the_real_limits(tmp_path):
    mesh = tmp_path / "m.14"
    mesh.write_text("x")
    ram = campaign.LIMITS["stofs"]["rss_bytes"] + 1
    good = _runner("cpp")
    assert check_mesh.check_mesh("STOFS2D", mesh, tmp_path, "py", runner=good, ram=ram)[0] == []
    cmd, kw = good.calls[0]
    assert "adjacency-cpp" in cmd and kw["env"]["CHILMESH_BACKEND"] == "cpp"
    assert (kw["timeout_s"], kw["rss_limit_bytes"]) == tuple(campaign.LIMITS["stofs"][k] for k in ("wall_s", "rss_bytes"))
    declined = check_mesh.check_mesh("STOFS2D", mesh, tmp_path, "py", runner=_runner("python"), ram=ram)[0]
    assert len(declined) == 1 and "declined this mesh: adjacency ran on python, peel ran on python" in declined[0]


def test_early_check_refuses_a_small_machine_without_a_run(tmp_path):
    mesh = tmp_path / "m.14"
    mesh.write_text("x" * 100)
    never = _runner("cpp")
    ram = campaign.LIMITS["stofs"]["rss_bytes"]
    assert "memory" in check_mesh.check_mesh("stofs", mesh, tmp_path, "py", runner=never, ram=ram)[0][0]
    assert "disk" in check_mesh.check_mesh("stofs", mesh, tmp_path, "py", runner=never, ram=2 * ram, free=10)[0][0]
    assert never.calls == []


def test_early_check_reports_a_failed_read(tmp_path):
    mesh = tmp_path / "m.14"
    mesh.write_text("x")
    def failed(cmd, **kw): return dict(status="failed", reason="timeout after 1800 s", stderr_tail="a\nlast line")
    reasons, _ = check_mesh.check_mesh("small", mesh, tmp_path, "py", runner=failed, ram=2**40)
    assert reasons == ["CHILmesh cannot do one untimed run: timeout after 1800 s; last line"]


def test_prepared_campaign_must_cover_every_cell():
    manifest = campaign.make_manifest("c", ["M"], ["parse", "parse-netcdf"], ["chilmesh", "xarray"])
    ref = dict(verification_state="verified", file_order_ids_sequential=dict(nodes=True, elements=True))
    commands = {e["repeat_id"]: ["x"] for e in manifest["schedule"]}
    prepared = dict(references={"M": ref}, commands=commands, notes={})
    assert check_mesh.prepared_reasons(manifest, prepared) == []
    netcdf = {e["repeat_id"] for e in manifest["schedule"] if e["operation"] == "parse-netcdf"}
    broken = dict(prepared, commands={k: v for k, v in commands.items() if k not in netcdf})
    assert check_mesh.prepared_reasons(manifest, broken) == ["M: no command for xarray parse-netcdf (NetCDF conversion failed)"]
    bad_ref = dict(ref, verification_state="incomplete", file_order_ids_sequential=dict(nodes=False, elements=True))
    assert len(check_mesh.prepared_reasons(manifest, dict(prepared, references={"M": bad_ref}))) == 2


def test_finished_download_is_used_again_only_when_the_registry_hash_matches(tmp_path):
    import hashlib
    import io
    from types import SimpleNamespace
    payload = b"mesh"
    reg = SimpleNamespace(_check_name=lambda n: n, fetch_hash=lambda n: hashlib.sha256(payload).hexdigest(),
                          _config=lambda: ("https://x", "t"), **{k: type(k, (Exception,), {}) for k in (
                              "RegistryAuthError", "RegistryNotFoundError", "RegistryUnavailableError", "RegistryError")})
    calls = []
    def opener(req, timeout):
        calls.append(req)
        return io.BytesIO(payload)
    first = valence.fetch_mesh_file("a", tmp_path, registry=reg, opener=opener)
    assert valence.fetch_mesh_file("a", tmp_path, registry=reg, opener=opener) == first and len(calls) == 1
    (tmp_path / "a.14").write_bytes(b"cut")
    assert valence.fetch_mesh_file("a", tmp_path, registry=reg, opener=opener) == first and len(calls) == 2


def test_finished_record_names_the_file_with_the_mesh_lists(tmp_path):
    result = dict(actual_backend=dict(adjacency="cpp"), output=dict(n_nodes=1, coordinates=[[0., 0., 0.]], node_ids=None))
    rec = dict(adapter_result=result, adapter_result_sha256="f" * 64)
    assert run.without_bulk_output(rec, tmp_path) is rec  # no result.json: keep the only copy
    (tmp_path / "result.json").write_text(json.dumps(result))
    out = run.without_bulk_output(rec, tmp_path)
    assert "coordinates" not in out["adapter_result"]["output"] and out["adapter_result"]["output"]["n_nodes"] == 1
    assert out["adapter_result"]["output"]["bulk_output"]["fields"] == ["coordinates"]
    assert out["adapter_result"]["actual_backend"] == dict(adjacency="cpp") and "coordinates" in result["output"]


def test_summary_skips_not_comparable_and_names_the_reason(tmp_path):
    attempts = tmp_path / "k" / "run" / "attempts"
    attempts.mkdir(parents=True)
    for i, outcome in enumerate(("ok", "ok", "failed", "not-comparable")):
        (attempts / f"{i}.json").write_text(json.dumps(dict(
            tool="t", operation="parse", outcome=outcome, reason="why", termination=dict(trigger="timeout"),
            load=dict(reasons=[]), measurement=dict(operation_elapsed_s=1. + i, rss_whole_process_peak_bytes=2**30))))
    got = list(summary.lines(tmp_path, "k"))
    assert len(got) == 2 and "failed why | timeout" in got[0] and "2 t parse ok" in got[1] and "median_s 1.5" in got[1]


def test_rss_is_sampled_during_a_slow_process_scan(tmp_path, monkeypatch):
    """The load scan runs in the sampling loop; it must leave no gap, and no collection may start there."""
    import gc
    import sys
    import time
    from benchmarks.competitors import machine, measure

    seen = []
    scan = machine.read_process_cpu
    monkeypatch.setattr(machine, "read_process_cpu", lambda *a: (time.sleep(.002), seen.append(gc.isenabled()), scan(*a))[2])
    ticks = []
    reader = machine.SnapshotReader()
    real = machine.load_snapshot
    monkeypatch.setattr(machine, "load_snapshot", lambda **k: (ticks.append(k["tick"]), real(**k))[1])
    sampled = []

    def sample(pid):
        sampled.append(time.perf_counter())
        return measure.read_rss_sample(pid)

    result = measure.run_measured([sys.executable, "-c", "import time; time.sleep(.4)"], timeout_s=30, artifact_dir=tmp_path / "a",
                                  load_observer=machine.LoadObserver(reader=reader), sample_reader=sample)
    assert result["status"] == "ok" and seen and not any(seen)
    assert gc.isenabled() and reader.tick is None
    assert callable(ticks[0]) and ticks[-1] is None  # the last observation comes after the child is gone
    scans = len(ticks)
    assert len(sampled) > scans + 5  # far more samples than scans: the scans did not hold them up
