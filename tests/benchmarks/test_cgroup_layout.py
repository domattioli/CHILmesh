"""Fake cgroup trees: layout status, child creation and removal, allocation mount."""
import os

import pytest

from benchmarks.competitors import cgroups
from benchmarks.competitors.machine import allocation_mount, host_identity


def make_root(tmp_path, *, procs='', controllers='io memory cpu', sub='io memory', one='0::/init\n', me='0::/chilmesh-harness\n'):
    root = tmp_path / 'cg'
    (root / 'chilmesh-harness').mkdir(parents=True)
    (root / 'cgroup.procs').write_text(procs)
    (root / 'cgroup.controllers').write_text(controllers)
    (root / 'cgroup.subtree_control').write_text(sub)
    for f in ('io.stat', 'cpu.stat', 'memory.events'):
        (root / 'chilmesh-harness' / f).write_text('')
    proc = tmp_path / 'proc'
    for pid, text in (('1', one), ('self', me)):
        (proc / pid).mkdir(parents=True, exist_ok=True)
        (proc / pid / 'cgroup').write_text(text)
    return root, proc


def test_layout_ready(tmp_path):
    root, proc = make_root(tmp_path)
    st = cgroups.layout_status(root, proc_root=proc)
    assert st['ready'] is True and st['reasons'] == [] and st['harness'].endswith('chilmesh-harness')


@pytest.mark.parametrize('kw,reason', [
    (dict(procs='12\n'), 'root cgroup holds processes'),
    (dict(sub='memory'), 'controller io not enabled in subtree_control'),
    (dict(me='0::/init\n'), 'controller is not in the harness cgroup'),
    (dict(one='0::/chilmesh-harness\n'), 'PID 1 is in the harness cgroup'),
    (dict(controllers='memory', sub='memory'), 'controller io not available'),
])
def test_layout_not_ready_with_reason(tmp_path, kw, reason):
    root, proc = make_root(tmp_path, **kw)
    st = cgroups.layout_status(root, proc_root=proc)
    assert st['ready'] is False and reason in st['reasons']


def test_create_child_names_by_repeat_id(tmp_path):
    root, _ = make_root(tmp_path)
    path = cgroups.create_child(root, 'a' * 40)
    assert os.path.basename(path) == 'chilmesh-child-' + 'a' * 16 and os.path.isdir(path)
    with pytest.raises(FileExistsError):
        cgroups.create_child(root, 'a' * 40)


def test_remove_child(tmp_path):
    root, _ = make_root(tmp_path)
    path = cgroups.create_child(root, 'r1')
    assert cgroups.remove_child(path) == dict(removed=True, error=None)
    gone = cgroups.remove_child(path)
    assert gone['removed'] is False and gone['error']
    busy = cgroups.create_child(root, 'r2')
    open(os.path.join(busy, 'cgroup.kill'), 'w').close()
    open(os.path.join(busy, 'cgroup.procs'), 'w').close()  # a plain file makes rmdir fail
    r = cgroups.remove_child(busy)
    assert r['removed'] is False and r['error'] and open(os.path.join(busy, 'cgroup.kill')).read() == '1'


def test_allocation_mount_and_host_identity(tmp_path):
    assert allocation_mount('/cg/chilmesh-harness', '/cg') == '/cg'
    assert allocation_mount('/cg/other', '/cg') == '/cg/other'
    assert allocation_mount('/cg', '/cg') == '/cg' and allocation_mount(None, '/cg') is None
    root, proc = make_root(tmp_path)
    for f, t in (('cpu.max', 'max 100000'), ('cpuset.cpus.effective', '0-3'), ('memory.max', 'max'), ('memory.high', 'max')):
        (root / f).write_text(t + '\n')
    (proc / 'sys/kernel/random').mkdir(parents=True)
    (proc / 'sys/kernel/random/boot_id').write_text('boot')
    (proc / 'cpuinfo').write_text('model name : x\n')
    (proc / 'meminfo').write_text('MemTotal: 1 kB\n')
    (proc / 'self/mountinfo').write_text(f'1 2 0:3 / {root} rw - cgroup2 cgroup rw\n')
    host = host_identity(proc_root=proc)
    assert host['missing'] == {} and host['cpu_quota'] == {'raw': 'max 100000'} and host['cpuset'] == '0-3'
