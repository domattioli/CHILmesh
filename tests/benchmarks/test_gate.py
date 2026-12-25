"""The campaign gate and the early stop, on synthetic records; no benchmark run."""
import contextlib
import copy
import hashlib
import shutil
from argparse import Namespace

import pytest

from _fair_saved import persist
from _grids import FAIR_FORT14
from benchmarks.competitors import campaign, cli, gate, machine, records
from benchmarks.competitors.scripts import prepare_fair_campaign as prep
from benchmarks.competitors.w2.tools import operation_contract
from test_prepare_fair_campaign import HEAD, _host, _locks, _runtime
from test_records import fair_data, successful_fair_data


def _observations(host, allocation):
    zero = dict(cpu_s=0., io_read_bytes=0, io_write_bytes=0)
    return [dict(monotonic_s=.9 + i / 10, complete=True, host_id=host, allocation=allocation, loadavg="0", processes={},
                 cgroup_cpu_s=0., cgroup_io_read_bytes=0, cgroup_io_write_bytes=0, scope_path="/sys/fs/cgroup",
                 buckets=dict(child=dict(path="/fake", **zero), harness=dict(path="/h", **zero))) for i in range(13)]


def _rows(manifest, refs):
    rows = []
    for entry in manifest["schedule"]:
        contract = operation_contract(entry["tool"], entry["operation"])
        ref = refs[entry["mesh"]]
        row = successful_fair_data() if contract["equivalence"] != "not-comparable" else fair_data()
        row.update(schema_version=2, **{k: entry[k] for k in ("cell_id", "series_id", "repeat_id", "repeat_index", "execution_order", "tool", "operation", "backend")})
        row.update(campaign_id=manifest["campaign_id"], manifest_sha256=manifest["manifest_sha256"], reference_id=ref["reference_id"],
                   contract_id=contract["contract_id"], equivalence=contract["equivalence"], chilmesh_git_sha=HEAD, host_id=manifest["host_id"])
        if contract["equivalence"] == "not-comparable":
            row.update(outcome="not-comparable", reason=contract["reason"], verification="not-applicable")
        else:
            row["load"].update(host_id=row["host_id"], observations=_observations(row["host_id"], row["host_allocation"]))
            seen = {name: ref[key] for name, key in gate.CONTENT.items()}
            row["output_verification"].update(seen, expected=dict(seen))
            if entry["operation"].startswith("adjacency-"):
                row["adapter_result"] = dict(actual_backend=dict(adjacency=entry["backend"], peel=entry["backend"]),
                                             operation_output=dict(topology_sha256="7" * 64))
        rows.append(row)
    return rows


@pytest.fixture
def campaign_parts(tmp_path, monkeypatch):
    """(manifest, rows, references) of a complete good campaign, built by the real prepare step."""
    monkeypatch.setattr(prep.machine, "chilmesh_git_sha", lambda: HEAD)
    mesh = tmp_path / "BIG.14"
    mesh.write_text(FAIR_FORT14)
    _, envs = _locks(tmp_path)
    python = str(tmp_path / "python3.11")  # an absolute path on every system
    runtime = dict(_runtime(), executable=python, realpath=python)
    manifest_of = prep.environment_manifest
    monkeypatch.setattr(prep, "environment_manifest", lambda *a, **k: manifest_of(*a, **k, root=str(tmp_path / "opt")))

    def make(**extra):
        args = dict(out_dir=str(tmp_path / f"out{len(list(tmp_path.iterdir()))}"), campaign_id="c1", locks_dir=str(tmp_path / "locks"),
                    mesh=["BIG"], valence_meta=None, extra_mesh=None, extra_sha256=None, extra_note="", skip_netcdf=True)
        native = type("R", (), dict(returncode=0, stdout='{"glibc": "2.36"}'))()
        manifest, prepared = prep.build(
            Namespace(**{**args, **extra}), host=_host(), runtime=runtime, environments=envs, runner=lambda *a, **k: native,
            fetch=lambda name, work: dict(status="ok", path=str(mesh), sha256=hashlib.sha256(mesh.read_bytes()).hexdigest(),
                                          bytes=mesh.stat().st_size))
        refs = prepared["references"]
        return manifest, _rows(manifest, refs), {r["reference_id"]: r for r in refs.values()}
    return make


def _save(path, parts, change=None, pick=lambda r: r["tool"] == "ocsmesh" and r["repeat_index"] == 1):
    manifest, rows, refs = copy.deepcopy(parts)
    if change:
        change(next(r for r in rows if pick(r)))
    persist(path, manifest, rows, refs)
    return path


def _limit(row, trigger="timeout", **protocol):
    """Turn a good row into a tool that was stopped by a limit during its read."""
    wall = 600.5 if trigger == "timeout" else 5.
    row.update(outcome="failed", reason=trigger, verification="incomplete")
    row["output_verification"] = fair_data()["output_verification"]
    row["protocol"].update(end_s=None, ack_s=None, **protocol)
    row["protocol"]["missing"] = {k: "stopped" for k in ("end_s", "ack_s") if row["protocol"][k] is None}
    row["measurement"].update(process_wall_s=wall)
    row["termination"].update(trigger=trigger, returncode=-9, signal=9, exit_s=row["termination"]["launch_s"] + wall)
    row["termination"]["missing"].pop("signal")
    for key in ("time", "memory", "runtime"):
        row["measurement_validity"][key] = dict(valid=False, reason="stopped")
    if trigger == "rss-limit":
        row["measurement"]["samples"][-1]["rss_bytes"] = row["termination"]["limits"]["rss_bytes"] + 1


def test_good_campaign_passes_here_and_as_a_copy_elsewhere(tmp_path, campaign_parts, capsys):
    good = _save(tmp_path / "run", campaign_parts())
    assert cli.main(["fair-gate", "--campaign", str(good), "--commit", HEAD]) == 0
    assert "GATE OK: 25 accepted runs in 1 campaigns" in capsys.readouterr().out
    copied = shutil.move(good, tmp_path / "download")
    assert cli.main(["fair-gate", "--campaign", str(copied), "--commit", HEAD]) == 0
    assert cli.main(["fair-gate", "--campaign", str(copied), "--campaign", str(tmp_path / "absent"), "--commit", HEAD]) == 1


def test_gate_compares_commit_and_mesh_file(tmp_path, campaign_parts):
    good = _save(tmp_path / "run", campaign_parts())
    digest = hashlib.sha256((tmp_path / "BIG.14").read_bytes()).hexdigest()
    assert gate.check_campaign(good, HEAD, digest)[0] == []
    assert "SHA-256" in gate.check_campaign(good, HEAD, "0" * 64)[0][0]
    problems = gate.check_campaign(good, "d" * 40)[0]
    assert any("campaign commit" in p for p in problems) and any("installed CHILmesh" in p for p in problems)


def _wrong_backend(row): row["adapter_result"]["actual_backend"]["peel"] = "python"
def _load_gap(row): row["load"]["observations"][5:7] = []
def _late_start(row): row["termination"]["spawn_s"] = 1.9; row["termination"]["launch_s"] = row["cache"]["launch_s"] = 1.9; row["measurement"]["process_wall_s"] = 2.03 - 1.9
def _other_commit(row): row["chilmesh_git_sha"] = "e" * 40
def _crash(row): _limit(row, "nonzero-exit")
def _early_timeout(row): _limit(row); row["termination"]["exit_s"] = 9.; row["measurement"]["process_wall_s"] = 9.
def _limit_in_check(row): _limit(row); row["protocol"].update(end_s=2.01, missing={"ack_s": "stopped"})


def _wrong_output(row):
    for part in (row["output_verification"], row["output_verification"]["expected"]):
        part["element_sha256"] = "9" * 64


@pytest.mark.parametrize("change, message", [
    (_load_gap, "load cadence gap"), (_late_start, "memory samples do not cover the start"), (_other_commit, "measured commit"),
    (_wrong_output, "differs from the independent reference"), (_crash, "not by a limit"),
    (_early_timeout, "ended before the time limit"), (_limit_in_check, "the limit was hit in the output check"),
])
def test_one_bad_run_fails_the_gate(tmp_path, campaign_parts, change, message):
    problems, _, accepted = gate.check_campaign(_save(tmp_path / "run", campaign_parts(), change), HEAD)
    assert accepted == 24 and len(problems) == 1 and message in problems[0]


def test_other_backend_than_named_fails(tmp_path, campaign_parts):
    bad = _save(tmp_path / "run", campaign_parts(), _wrong_backend, lambda r: r["operation"] == "adjacency-cpp")
    assert "peel ran on python, not on cpp" in gate.check_campaign(bad, HEAD)[0][0]


def test_all_runs_must_give_the_same_edges_and_layers(tmp_path, campaign_parts):
    def python_run(row): return row["operation"] == "adjacency-python" and row["repeat_index"] == 3
    def other(row): row["adapter_result"]["operation_output"]["topology_sha256"] = "8" * 64
    problems = gate.check_campaign(_save(tmp_path / "a", campaign_parts(), other, python_run), HEAD)[0]
    assert problems == ["BIG: the runs do not all give the same edges and layers"]
    def none(row): del row["adapter_result"]["operation_output"]
    problems = gate.check_campaign(_save(tmp_path / "b", campaign_parts(), none, python_run), HEAD)[0]
    assert len(problems) == 1 and problems[0].endswith("no hash of the edges and layers")


@pytest.mark.parametrize("trigger", ["timeout", "rss-limit"])
def test_competitor_at_its_limit_is_a_result_but_chilmesh_is_not(tmp_path, campaign_parts, trigger):
    parts = campaign_parts()
    for repeat in range(5):
        for row in parts[1]:
            if row["tool"] == "ocsmesh" and row["operation"] == "parse" and row["repeat_index"] == repeat:
                _limit(row, trigger)
                assert gate.stop_reason(row) is None
    problems, notes, accepted = gate.check_campaign(_save(tmp_path / "run", parts), HEAD)
    assert problems == [] and accepted == 25 and any("hit its limit in 5 of 5 runs" in n for n in notes)
    own = next(r for r in parts[1] if r["tool"] == "chilmesh")
    _limit(own, trigger)
    assert "CHILmesh did not finish" in gate.stop_reason(own)


def test_damaged_or_missing_files_fail(tmp_path, campaign_parts):
    parts = campaign_parts()
    flipped = _save(tmp_path / "a", parts)
    file = next(f for f in (flipped / "raw").glob("*/samples.json") if b"150" in f.read_bytes())
    file.write_bytes(file.read_bytes().replace(b"150", b"151", 1))
    assert "samples file differs" in gate.check_campaign(flipped, HEAD)[0][0]
    edited = _save(tmp_path / "b", parts)
    file = next(f for f in (edited / "attempts").glob("*.json") if '"rss_bytes": 150' in f.read_text())
    file.write_text(file.read_text().replace('"rss_bytes": 150', '"rss_bytes": 151'))
    assert "record unusable" in gate.check_campaign(edited, HEAD)[0][0]
    lost = _save(tmp_path / "c", parts)
    next((lost / "attempts").glob("*.json")).unlink()
    assert "record unusable" in gate.check_campaign(lost, HEAD)[0][0]
    (lost / "evidence" / "references.json").write_text("{}")
    assert any("references.json" in p for p in gate.check_campaign(lost, HEAD)[0])


def test_absolute_paths_are_refused(tmp_path, campaign_parts):
    run = tmp_path / "run"
    parts = campaign_parts()
    persist(run, *parts)
    row = next(r for r in parts[1] if r["outcome"] == "ok")
    row["termination"]["stdout_path"] = str(run / row["termination"]["stdout_path"])
    assert list(gate._sidecar_reasons(run, row)) == ["stdout path is not relative to the campaign"]


def test_a_campaign_without_a_required_cell_fails(tmp_path, campaign_parts, monkeypatch):
    monkeypatch.setattr(prep, "TOOLS", tuple(t for t in prep.TOOLS if t != "ocsmesh"))
    problems = gate.check_campaign(_save(tmp_path / "run", campaign_parts()), HEAD)[0]
    assert problems == ["BIG: ocsmesh parse is scheduled 0 times, not 5"]


def test_rerun_names_the_series_it_replaces(tmp_path, campaign_parts):
    parts = campaign_parts(campaign_id="c2", replaces="c1/original", rationale="the disk was busy")
    assert (parts[0]["series_id"], parts[0]["previous_campaign_id"], parts[0]["previous_series_id"]) == ("c2", "c1", "original")
    problems, notes, _ = gate.check_campaign(_save(tmp_path / "run", parts), HEAD)
    assert problems == [] and "replaces c1/original: the disk was busy" in notes


@pytest.mark.parametrize("extra", [dict(replaces="c1/original"), dict(rationale="why"), dict(replaces="c1", rationale="why"),
                                   dict(replaces="c1/original", rationale="why", campaign_id="c1")])
def test_incomplete_rerun_is_refused(campaign_parts, extra):
    with pytest.raises(SystemExit):
        campaign_parts(**extra)


def test_rerun_covers_one_whole_mesh():
    with pytest.raises(SystemExit, match="one whole mesh"):
        prep.replacement("c1/original", "why", "c2", 2)


@pytest.fixture
def no_host_lock(monkeypatch):
    """The early stop does not depend on the lock between campaigns, and Windows has no fcntl for it."""
    monkeypatch.setattr(machine, "host_lock", lambda path: contextlib.nullcontext())


def _run_schedule(tmp_path, name, parts, change=None):
    """The real controller loop with prepared rows instead of processes; returns the saved rows and the launches."""
    manifest, rows, _ = copy.deepcopy(parts)
    by_id, launched = {r["repeat_id"]: r for r in rows}, []
    if change:
        change([r for r in rows if r["outcome"] == "ok"][0])

    def execute(entry):
        launched.append((entry["tool"], entry["operation"]))
        return by_id[entry["repeat_id"]]
    out = campaign.execute_schedule(manifest, tmp_path / name, execute=execute, host_manifest=manifest["host_manifest"],
                                    runtime_manifest=manifest["runtime_manifest"], lock_check=lambda e: True,
                                    lock_path=tmp_path / "lock", cgroup_check=lambda p: dict(memory_events=dict(oom_kill=0)),
                                    stop_check=gate.stop_reason)
    return out, launched


def _invalid(row):
    row.update(outcome="invalid", reason="measurement evidence incomplete")
    row["measurement_validity"]["load"] = dict(valid=False, reason="contaminated")


def test_bad_first_run_on_the_second_mesh_ends_only_that_mesh(tmp_path, campaign_parts, no_host_lock):
    parts = campaign_parts()
    first, launched = _run_schedule(tmp_path, "first", parts)
    assert len(launched) == len(parts[0]["schedule"]) and not any(r["outcome"] == "not-run" for r in first)
    second, launched = _run_schedule(tmp_path, "second", parts, _invalid)
    assert launched == [("chilmesh", "parse")]
    left = [r for r in second[1:] if r["outcome"] != "not-comparable"]
    assert len(left) == 24 and all(r["outcome"] == "not-run" and campaign.STOPPED_EARLY in r["reason"] for r in left)
    assert len(records.read_record_hashes(tmp_path / "second" / "evidence" / "record-hashes.json")) == len(second)


def test_competitor_limit_does_not_stop_the_mesh(tmp_path, campaign_parts, no_host_lock):
    parts = campaign_parts()
    _limit(next(r for r in parts[1] if r["tool"] == "adcircpy" and r["outcome"] == "ok"))
    rows, launched = _run_schedule(tmp_path, "run", parts)
    assert len(launched) == len(rows)
