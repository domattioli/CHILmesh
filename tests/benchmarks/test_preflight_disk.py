"""Preflight refuses a setup whose load check cannot see the disk (#310)."""
import pytest

from benchmarks.competitors import campaign as C
from benchmarks.competitors import cgroups, machine


@pytest.mark.parametrize("device", [None, "8:0"])
def test_preflight_needs_the_disk_of_the_repo_folder(monkeypatch, device):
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
    out = C.execution_preflight({"host_manifest": {"cgroup_mount": "/"}, "environment_manifests": [],
                                 "runtime_manifest": {"executable": "/bin/sh", "realpath": "", "sha256": ""}})
    seen = any("cannot see the disk" in r for r in out["reasons"])
    assert seen is (device is None)
    assert device is not None or out["ready"] is False
