"""Preflight refuses a setup whose load check cannot see the disk (#310)."""
import json
import os

import pytest

from benchmarks.competitors import campaign as C
from benchmarks.competitors import cgroups, machine


def _preflight(monkeypatch, device, **kw):
    class Reader:
        io_device = None
        io_evidence = None

        def resolve(self):
            self.io_device = device
            self.io_evidence = {"reason": "work directory device 0:55 is not an io.stat row"}

    for name in ("validate_manifest", "validate_lock_files", "validate_continuation"):
        monkeypatch.setattr(C, name, lambda *a, **k: True)
    monkeypatch.setattr(C, "runtime_identity", lambda: {})
    monkeypatch.setattr(machine, "host_identity", lambda: {})
    monkeypatch.setattr(machine, "cgroup_snapshot", lambda p: {"memory_events": {"oom_kill": 0}})
    monkeypatch.setattr(machine, "load_scope_path", lambda h: "/")
    monkeypatch.setattr(machine, "SnapshotReader", Reader)
    monkeypatch.setattr(cgroups, "layout_status", lambda p: {"ready": True})
    monkeypatch.setattr(C.os, "access", lambda *a: True)
    return C.execution_preflight({"host_manifest": {"cgroup_mount": "/"}, "environment_manifests": [],
                                   "runtime_manifest": {"executable": "/bin/sh", "realpath": "", "sha256": ""}}, **kw)


@pytest.mark.parametrize("device", [None, "8:0"])
def test_preflight_needs_the_disk_of_the_repo_folder(monkeypatch, device):
    out = _preflight(monkeypatch, device)
    seen = any("cannot see the disk" in r for r in out["reasons"])
    assert seen is (device is None)
    assert device is not None or out["ready"] is False


posix_only = pytest.mark.skipif(not hasattr(os, "makedev"), reason="needs POSIX device numbers")
IO_STAT = "8:0 rbytes=1 wbytes=1 rios=1 wios=1 dbytes=0 dios=0\n8:16 rbytes=1 wbytes=1 rios=1 wios=1 dbytes=0 dios=0\n"


def _disks(tmp_path, parts=("8:1", "8:2", "8:17")):
    """A scope that counts two disks, and a sysfs in which 8:1 and 8:2 are partitions of 8:0, 8:17 of 8:16."""
    (tmp_path / "self").mkdir()
    (tmp_path / "self/mountinfo").write_text("")
    (tmp_path / "io.stat").write_text(IO_STAT)
    links = tmp_path / "sys/dev/block"
    links.mkdir(parents=True)
    for part in parts:
        disk = "8:0" if part in ("8:1", "8:2") else "8:16"
        node = tmp_path / "sys/devices" / disk / part
        node.mkdir(parents=True)
        (node / "partition").write_text("1")
        (node.parent / "dev").write_text(disk + "\n")
        (links / part).symlink_to(node)
    return dict(scope=tmp_path, proc_root=tmp_path, sys_root=tmp_path / "sys", repo_path="/workspace")


@posix_only
@pytest.mark.parametrize("mesh_dev, io_device, ok", [
    ((8, 1), "8:0", True),   # three bind mounts of one host disk
    ((8, 1), None, True),    # an idle disk has no counter row yet; preflight judges that on its own
    ((8, 2), "8:0", True),   # another partition of the counted disk
    ((8, 17), "8:0", False), # another disk
    ((0, 55), "8:0", False), # overlay or tmpfs
    ((8, 17), None, False),
])
def test_inputs_must_be_on_the_counted_disk(tmp_path, mesh_dev, io_device, ok):
    devices = {"/workspace": os.makedev(8, 1), "/out/converted/a.nc": os.makedev(8, 1), "/mesh/a.14": os.makedev(*mesh_dev)}
    reasons = machine.foreign_disk_reasons(["/mesh/a.14", "/out/converted/a.nc"], io_device,
                                           stat_dev=devices.__getitem__, **_disks(tmp_path))
    assert (reasons == []) is ok
    assert ok or (len(reasons) == 1 and "/mesh/a.14" in reasons[0])


@posix_only
def test_missing_input_is_a_reason(tmp_path):
    kw = {**_disks(tmp_path), "repo_path": tmp_path}
    assert "unreadable" in machine.foreign_disk_reasons([tmp_path / "gone.14"], "8:0", **kw)[0]


def test_preflight_refuses_input_on_another_disk(monkeypatch):
    monkeypatch.setattr(machine, "foreign_disk_reasons", lambda paths, dev, **k: [f"{p} not on {dev}" for p in paths], raising=False)
    out = _preflight(monkeypatch, "8:0", input_paths=["/mesh/a.14"])
    assert out["ready"] is False and "/mesh/a.14 not on 8:0" in out["reasons"]


def test_cli_preflight_checks_every_prepared_input(monkeypatch, tmp_path):
    from benchmarks.competitors import cli
    seen = []
    monkeypatch.setattr(C, "validate_manifest", lambda m, **k: m)
    monkeypatch.setattr(C, "execution_preflight",
                        lambda m, input_paths=(): seen.append(input_paths) or dict(ready=True, reasons=[]))
    monkeypatch.setattr(machine, "host_identity", lambda: {})
    monkeypatch.setattr(machine, "load_scope_path", lambda h: None)
    (tmp_path / "campaign.json").write_text("{}")
    (tmp_path / "evidence").mkdir()
    commands = {"a": ["py", "x", "--mesh", "/mesh/a.14", "--fair"], "b": ["py", "y", "--mesh", "/out/a.nc", "--fair"],
                "c": ["py", "x", "--mesh", "/mesh/a.14", "--fair"]}
    (tmp_path / "evidence/prepared.json").write_text(json.dumps({"commands": commands}))
    assert cli.main(["fair-preflight", "--manifest", str(tmp_path / "campaign.json"), "--out", str(tmp_path / "run")]) == 0
    assert seen == [["/mesh/a.14", "/out/a.nc"]]
