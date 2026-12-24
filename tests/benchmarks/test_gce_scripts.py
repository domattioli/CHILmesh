"""Google Compute request, early mesh check and summary; no network, no machine, no real benchmark."""
import json
import shutil
import subprocess
import sys
from pathlib import Path

import pytest

from benchmarks.competitors import campaign, valence
from benchmarks.competitors.scripts import check_mesh
from benchmarks.competitors.scripts.gce import make_vm, summary
from benchmarks.competitors.w2 import run

SHA = "a" * 40


def _script(body):
    return next(i["value"] for i in body["metadata"]["items"] if i["key"] == "startup-script")


def _shell_accepts(path, text):
    """True when bash can parse ``text``. On Windows, ``bash`` can be a Linux subsystem without a system in it."""
    bash = "bash"
    if sys.platform == "win32":
        git = Path(shutil.which("git"))
        bash = next(p / "bin" / "bash.exe" for p in git.parents if (p / "bin" / "bash.exe").exists())
    path.write_bytes(text.encode())
    return subprocess.run([str(bash), "-n", path.as_posix()]).returncode == 0


EC = dict(ec2015_sha256="1" * 64)
ORDER = ["enpac2003", "stofs2d", "ec2015"]


@pytest.mark.parametrize("meshes", [("stofs2d",), ("stofs2d", "ec2015", "enpac2003")])
def test_request_fills_every_placeholder_and_is_valid_shell(tmp_path, meshes):
    body = make_vm.request("some-project", "a@b", SHA, "x1", meshes=meshes, **(EC if "ec2015" in meshes else {}))
    script = _script(body)
    for name in ("PROJECT", "SHA", "LABEL", "MESHES", "STOP_S", "MAX_RUN_S", "REPLACES", "RATIONALE"):
        assert f"@{name}@" not in script
    listed = script.split("MESHES='")[1].split("'")[0].splitlines()
    assert [line.split()[0] for line in listed] == [m for m in ORDER if m in meshes]
    assert all(len(line.split()) == 4 for line in listed)
    assert _shell_accepts(tmp_path / "startup.sh", script)
    assert _shell_accepts(tmp_path / "bench.sh", script.split("<<'IN'\n")[1].split("\nIN\n")[0])
    assert not _shell_accepts(tmp_path / "bad.sh", "if true; then")


def test_time_limit_is_an_input_and_always_ends_with_a_delete():
    body = make_vm.request("p", "a@b", SHA, "x", max_run_s=9000)
    assert body["scheduling"]["maxRunDuration"] == {"seconds": "9000"}
    assert body["scheduling"]["instanceTerminationAction"] == "DELETE"
    assert f"STOP=$((T0+{9000 - make_vm.STOP_MARGIN_S}))" in _script(body)
    assert "-X DELETE" in _script(body)


@pytest.mark.parametrize("change", [dict(sha="abc"), dict(label="A b"), dict(meshes=()), dict(meshes=("nope",)),
                                    dict(meshes=("ec2015", "ec2015")), dict(max_run_s=60),
                                    dict(meshes=("ec2015",)), dict(meshes=("ec2015",), ec2015_sha256="abc"), dict(ec2015_sha256="1" * 64),
                                    dict(meshes=("ec2015",), ec2015_from="valence:a b", **EC), dict(replaces="a/original"),
                                    dict(replaces="fair-stofs2d-x/original", rationale="the disk was busy"),
                                    dict(replaces="a/original", rationale="it's $(bad) here"),
                                    dict(meshes=("enpac2003", "stofs2d"), replaces="a/original", rationale="the disk was busy")])
def test_bad_inputs_are_refused(change):
    args = dict(project="p", account="a@b", sha=SHA, label="x")
    args.update(change)
    with pytest.raises(ValueError):
        make_vm.request(**args)


def test_template_holds_no_project_and_checks_before_any_timed_run():
    text = Path(make_vm.__file__).with_name("startup.sh.in").read_text()
    assert "P=@PROJECT@" in text and "Bearer ey" not in text
    order = [text.index(s) for s in ('do check $m', 'do prep $m', '  run ${m')]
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


def test_every_mesh_comes_through_valence_unless_the_bucket_is_named():
    def listed(**kw):
        return _script(make_vm.request("p", "a@b", SHA, "x", meshes=ORDER, **EC, **kw)).split("MESHES='")[1].split("'")[0].splitlines()
    assert [line.split()[1] for line in listed()] == ["valence"] * 3
    assert listed()[2] == "ec2015 valence EC2015 " + "1" * 64
    assert listed(ec2015_from="valence:other.14")[2].split()[1:3] == ["valence", "other.14"]
    assert listed(ec2015_from="bucket")[2].split()[1:3] == ["bucket", "input/ec2015.14"]


def test_early_check_compares_the_mesh_with_the_given_hash(tmp_path, monkeypatch, capsys):
    import hashlib
    mesh = tmp_path / "m.14"
    mesh.write_text("x")
    monkeypatch.setattr(check_mesh, "check_mesh", lambda *a, **k: ([], ""))
    args = ["mesh", "--out-dir", str(tmp_path / "o"), "--name", "EC2015", "--path", str(mesh), "--sha256"]
    assert check_mesh.main(args + [hashlib.sha256(b"x").hexdigest()]) == 0
    assert check_mesh.main(args + ["0" * 64]) == 1
    assert "expected SHA-256" in capsys.readouterr().out


def test_mesh_lists_are_never_uploaded():
    import re
    text = Path(make_vm.__file__).with_name("startup.sh.in").read_text()
    pattern = re.compile(text.split("NOT_UPLOADED='")[1].split("'\n")[0])  # gsutil matches from the start, like re.match
    assert '-x "$NOT_UPLOADED"' in text
    for path in ("ec2015/run/raw/0ab/result.json", "ec2015/meshes/EC2015.14", "ec2015/references/x-elements.txt",
                 "ec2015/check-ab12/raw/result.json", "ec2015/run/evidence-archive.tar.gz"):
        assert pattern.match(path), path
    for path in ("ec2015/run/raw/0ab/samples.json", "ec2015/run/raw/0ab/controller.json", "ec2015/run/attempts/0ab.json",
                 "ec2015/run/evidence/references.json", "ec2015/gate.txt", "vm.log"):
        assert not pattern.match(path), path


@pytest.mark.skipif(sys.platform == "win32", reason="the machine runs Linux")
@pytest.mark.parametrize("bad, code, started", [(None, 0, ORDER), ("enpac2003", 10, ORDER[:1]), ("stofs2d", 1, ORDER)])
def test_a_bad_first_mesh_stops_the_machine_and_a_later_one_only_itself(tmp_path, bad, code, started):
    """The real bench script with stubs for the harness commands. ``bad`` ends early on its first run."""
    script = _script(make_vm.request("p", "a@b", SHA, "x", meshes=ORDER, **EC))
    script = script.split("<<'IN'\n")[1].split("\nIN\n")[0]
    for name in ("workspace", "out", "mesh"):
        (tmp_path / name).mkdir()
    for old, new in (("cd /workspace;", f"cd {tmp_path}/workspace;"), ("/out", f"{tmp_path}/out"), ("/mesh/", f"{tmp_path}/mesh/")):
        script = script.replace(old, new)
    (tmp_path / "mesh/list").write_text("".join(f"{m} valence {m}.14 {'1' * 64 if m == 'ec2015' else '-'}\n" for m in ORDER))
    wrapper = tmp_path / "workspace/benchmarks/competitors/scripts/run_fair_codespace.sh"
    wrapper.parent.mkdir(parents=True)
    wrapper.write_text(f"""echo "$*" >> {tmp_path}/calls
case "$*" in --run*/out/{bad}/*) exit 3;; esac
""")
    bins = tmp_path / "bin"
    bins.mkdir()
    (bins / "python3.11").write_text(f"""#!/bin/bash
echo "$*" >> {tmp_path}/calls
case "$*" in
  -) cat > /dev/null;;
  *fair-gate*/out/{bad}/*) echo "GATE PROBLEM x: first run invalid"; echo "GATE FAILED"; exit 1;;
  *fair-gate*) echo "GATE OK";;
esac
""")
    (bins / "python3.11").chmod(0o755)
    import os
    import time
    done = subprocess.run(["bash", "-c", script], capture_output=True, text=True, cwd=tmp_path,
                          env={**os.environ, "PATH": f"{bins}:{os.environ['PATH']}", "STOP": str(int(time.time()) + 9999)})
    calls = (tmp_path / "calls").read_text().splitlines()
    runs = [c for c in calls if c.startswith("--run")]
    assert done.returncode == code, done.stdout + done.stderr
    assert [m for c in runs for m in ORDER if f"/out/{m}/run" in c] == started
    assert all("--stop-early --no-archive" in c for c in runs)
    assert all("--skip-netcdf" in c for c in calls if c.startswith("--prepare"))
    gates = [c for c in calls if "fair-gate" in c]
    assert len(gates) == len(started) and all(f"--commit {SHA}" in c for c in gates)
    assert all(("--mesh-sha256 " + "1" * 64 in c) == ("/ec2015/" in c) for c in gates)
    assert any("scripts.gce.summary" in c for c in calls)
    reason = tmp_path / "out/stop-reason.txt"
    assert reason.exists() == (bad == ORDER[0])
    if reason.exists():
        assert "FIRST MESH not accepted" in reason.read_text() and "first run invalid" in reason.read_text()
