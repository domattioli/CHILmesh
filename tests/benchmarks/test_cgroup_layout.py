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


def _teardown_tree(tmp_path, child_pid=''):
    root = tmp_path / 'td'
    for name, pid in (('init', '11'), ('chilmesh-harness', '22'), ('chilmesh-child-x', child_pid)):
        (root / name).mkdir(parents=True)
        (root / name / 'cgroup.procs').write_text(pid)
    (root / 'cgroup.procs').write_text('')
    (root / 'cgroup.subtree_control').write_text('io memory')
    return root


def _fake_kernel(monkeypatch, root, log, *, busy_controllers=False):
    """write_text logs; a procs write moves the pid out of its source; rmdir tolerates fake files."""
    real_write = type(root).write_text
    real_rmdir = type(root).rmdir

    def write_text(self, text, *a, **kw):
        log.append((self.name, self.parent.name, text))
        if self.name == 'cgroup.subtree_control' and busy_controllers:
            raise OSError(16, 'busy')
        if self == root / 'cgroup.procs':
            for d in root.iterdir():
                f = d / 'cgroup.procs'
                if d.is_dir() and f.exists() and text in f.read_text().split():
                    real_write(f, '')
        return real_write(self, text, *a, **kw)

    def rmdir(self):
        log.append(('rmdir', self.name, ''))
        for f in self.iterdir():
            f.unlink()
        real_rmdir(self)

    monkeypatch.setattr(type(root), 'write_text', write_text)
    monkeypatch.setattr(type(root), 'rmdir', rmdir)


def test_teardown_disables_controllers_before_moving(tmp_path, monkeypatch):
    root = _teardown_tree(tmp_path)
    log = []
    _fake_kernel(monkeypatch, root, log)
    out = cgroups.teardown(root)
    assert out['done'] is True, out
    names = [(n, p) for n, p, _ in log]
    ctl = names.index(('cgroup.subtree_control', 'td'))
    moves = [i for i, (n, p) in enumerate(names) if (n, p) == ('cgroup.procs', 'td')]
    assert moves and ctl < moves[0]
    rm = [i for i, (n, p) in enumerate(names) if n == 'rmdir' and p in ('init', 'chilmesh-harness')]
    assert len(rm) == 2 and min(rm) > moves[-1]


def test_teardown_reports_stage_on_busy(tmp_path, monkeypatch):
    root = _teardown_tree(tmp_path)
    log = []
    _fake_kernel(monkeypatch, root, log, busy_controllers=True)
    out = cgroups.teardown(root)
    assert out['done'] is False and out['reason'].startswith('controllers:')
    assert not [1 for n, p, _ in log if (n, p) == ('cgroup.procs', 'td')]


def test_teardown_refuses_populated_child(tmp_path, monkeypatch):
    root = _teardown_tree(tmp_path, child_pid='33')
    log = []
    _fake_kernel(monkeypatch, root, log)
    real_rmdir = type(root).rmdir

    def rmdir(self):
        if self.name.startswith('chilmesh-child-'):
            raise OSError(16, 'busy')
        real_rmdir(self)
    monkeypatch.setattr(type(root), 'rmdir', rmdir)
    out = cgroups.teardown(root)
    assert out['done'] is False and out['reason'].startswith('children:')


def test_move_all_raises_when_source_stays_populated(tmp_path, monkeypatch):
    src, dst = tmp_path / 'a', tmp_path / 'b'
    for d in (src, dst):
        d.mkdir()
    (src / 'cgroup.procs').write_text('5')
    monkeypatch.setattr(cgroups.time, 'sleep', lambda s: None, raising=False)
    with pytest.raises(OSError) as ei:
        cgroups._move_all(src, dst)
    assert ei.value.errno == 16
