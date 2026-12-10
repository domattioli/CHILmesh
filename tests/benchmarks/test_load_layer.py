"""Operator ruling 2026-12-04: one block layer, schedstat CPU, baseline strictly over one second."""
import sys

import pytest

from test_cgroup_load import KW, child, series

STACKED = ('7:3 rbytes=3733569536 wbytes=12697600 rios=1 wios=1\n'
           '7:4 rbytes=2601955328 wbytes=43130880 rios=1 wios=1\n8:16 rbytes=237568 wbytes=490336256\n')
HOST = dict(host_id='h', affinity=[0], cpu_quota=None, cpuset=None, memory_limits=None, missing={}, raw_evidence={})


@pytest.mark.skipif(sys.platform == 'win32', reason='mountinfo and sysfs fakes are POSIX paths; dev/block/MAJ:MIN names hold a colon, invalid on Windows')
def test_io_layer_resolves_from_st_dev_then_mountinfo_never_hardcoded():
    from benchmarks.competitors.machine import resolve_io_device
    dev, ev = resolve_io_device('/work', '', STACKED, stat_dev='7:4')
    assert dev == '7:4' and ev['source'] == 'st_dev' and ev['candidates'] == ['7:3', '7:4', '8:16']
    mi = ('1 0 0:50 / / rw - overlay overlay rw\n2 1 7:3 / /work rw - ext4 /dev/loop3 rw\n'
          '3 1 7:4 /sub /work/sub rw - ext4 /dev/loop4 rw')
    dev, ev = resolve_io_device('/work/sub/x', mi, STACKED, stat_dev='0:99')
    assert dev == '7:4' and ev['source'] == 'mountinfo' and '/work/sub' in ev['mountinfo_line']
    assert resolve_io_device('/work/y', mi, STACKED, stat_dev='0:99')[0] == '7:3'


def test_io_layer_ambiguous_is_none_and_load_unknown(tmp_path):
    from benchmarks.competitors.machine import cgroup_load_counters, evaluate_load, resolve_io_device
    dev, ev = resolve_io_device('/elsewhere', '1 0 0:50 / / rw - overlay overlay rw', STACKED, stat_dev='0:99')
    assert dev is None and 'reason' in ev
    (tmp_path / 'cpu.stat').write_text('usage_usec 1\n')
    (tmp_path / 'io.stat').write_text(STACKED)
    assert cgroup_load_counters(tmp_path, dev)['missing']
    data = series()
    data[4].update(cgroup_io_read_bytes=None, io_device=None, complete=False)
    assert evaluate_load(data, **KW)['verdict'] == 'unknown'


def test_double_layer_reads_do_not_contaminate_when_one_layer_counted():
    """The smoke showed the second stacked layer counting every read again (about 2.45x the child's read_bytes)."""
    from benchmarks.competitors.machine import evaluate_load, parse_io_stat
    data = series()
    for i in range(13):
        r = i * 5_000_000
        text = f'7:3 rbytes={int(r * 1.46)} wbytes=0\n7:4 rbytes={r} wbytes=0\n'
        data[i]['processes'] = {'1': child(read_bytes=r, io_bytes=r)}
        data[i]['buckets']['child'].update(io_read_bytes=r)
        data[i].update(cgroup_io_read_bytes=parse_io_stat(text)['7:4'][0], io_device='7:4', cgroup_io_stat=text)
    r = evaluate_load(data, allowed_pids=(1,), **KW)
    assert r['verdict'] == 'clean' and r['scope']['io_device'] == '7:4'
    assert 'one block layer' in r['scope']['io_statement']
    for o in data:  # counting both layers (the old behaviour) is what produced the residual
        rows = parse_io_stat(o['cgroup_io_stat'])
        o['cgroup_io_read_bytes'] = rows['7:3'][0] + rows['7:4'][0]
    assert evaluate_load(data, allowed_pids=(1,), **KW)['verdict'] == 'contaminated'


def test_io_layer_change_between_observations_is_unknown():
    from benchmarks.competitors.machine import evaluate_load
    data = series()
    for i, o in enumerate(data):
        o['io_device'] = '7:4' if i < 6 else '7:3'
    r = evaluate_load(data, **KW)
    assert r['verdict'] == 'unknown' and 'I/O block layer changed' in r['reasons']


def _proc_with(tmp_path, ticks, schedstat_ns, threads=1):
    proc = tmp_path / 'proc'
    p = proc / '7'
    (p / 'task').mkdir(parents=True)
    (proc / 'stat').write_text('cpu 1 0 1 0 0 0 0 0\n')
    (proc / 'loadavg').write_text('0 0 0 1/1 1\n')
    (proc / 'diskstats').write_text('')
    tail = ['S'] + ['0'] * 35
    tail[11], tail[12], tail[17], tail[19] = str(ticks), '0', str(threads), '5'
    (p / 'stat').write_text('7 (x) ' + ' '.join(tail) + '\n')
    (p / 'io').write_text('read_bytes: 0\nwrite_bytes: 0\n')
    if schedstat_ns is not None:
        (p / 'schedstat').write_text(f'{schedstat_ns} 0 1\n')
    return proc


@pytest.mark.skipif(sys.platform == 'win32', reason='schedstat load snapshot calls os.sysconf(SC_CLK_TCK); no Windows equivalent')
def test_schedstat_cpu_has_sub_tick_precision(tmp_path):
    from benchmarks.competitors.machine import load_snapshot
    proc = _proc_with(tmp_path, ticks=1, schedstat_ns=12_345_678)  # a tick is 10 ms: stat would say 0.01
    pr = load_snapshot(proc_root=proc, host_probe=lambda: HOST, cgroup_root=tmp_path)['processes']['7']
    assert pr['cpu_source'] == 'schedstat' and pr['cpu_s'] == pytest.approx(0.012345678)


@pytest.mark.skipif(sys.platform == 'win32', reason='schedstat load snapshot calls os.sysconf(SC_CLK_TCK); no Windows equivalent')
def test_schedstat_sums_threads_and_falls_back_to_stat(tmp_path):
    from benchmarks.competitors.machine import load_snapshot
    proc = _proc_with(tmp_path, ticks=2, schedstat_ns=None, threads=2)
    for tid, ns in (('7', 3_000_000), ('8', 4_000_000)):
        (proc / '7' / 'task' / tid).mkdir()
        (proc / '7' / 'task' / tid / 'schedstat').write_text(f'{ns} 0 1\n')
    pr = load_snapshot(proc_root=proc, host_probe=lambda: HOST, cgroup_root=tmp_path)['processes']['7']
    assert pr['cpu_source'] == 'schedstat' and pr['cpu_s'] == pytest.approx(0.007)
    (proc / '7' / 'task' / '8' / 'schedstat').write_text('garbage')
    pr = load_snapshot(proc_root=proc, host_probe=lambda: HOST, cgroup_root=tmp_path)['processes']['7']
    assert pr['cpu_source'] == 'stat' and pr['cpu_s'] == pytest.approx(0.02)


def test_sub_tick_cpu_is_measured_not_rounded():
    """4.5 ms/interval of child CPU matches the cgroup exactly."""
    from benchmarks.competitors.machine import evaluate_load
    data = series(cgroup_cpu_s=lambda i: i * .0045)
    for i, o in enumerate(data):
        o['buckets']['child']['cpu_s'] = i * .0045
        o['processes'] = {'1': dict(child(), cpu_s=i * .0045, cpu_source='schedstat')}
    assert evaluate_load(data, allowed_pids=(1,), **KW)['verdict'] == 'clean'


def test_baseline_waits_strictly_over_one_second_from_first_observation():
    from benchmarks.competitors.machine import LoadObserver
    now = [0.]

    def sleep(dt):
        now[0] += dt

    def reader():
        now[0] += .0004  # stamped late, as load_snapshot is
        return dict(monotonic_s=now[0])
    observer = LoadObserver(reader=reader, clock=lambda: now[0], sleep=sleep)
    stamps = [o['monotonic_s'] for o in observer.baseline()]
    assert 1.0 < stamps[-1] - stamps[0] < 1.25
    assert max(b - a for a, b in zip(stamps, stamps[1:])) <= .1 + 1e-6


def test_observer_catches_up_after_a_late_poll():
    from benchmarks.competitors.machine import LoadObserver
    now = [0.]
    observer = LoadObserver(reader=lambda: dict(monotonic_s=now[0]), clock=lambda: now[0], sleep=lambda d: None)
    observer.poll()
    now[0] = .160
    observer.poll()
    now[0] = .210
    observer.poll()
    assert [o['monotonic_s'] for o in observer.observations] == [0., .16, .21]


def test_cached_host_probe_rereads_only_volatile_files(tmp_path):
    from benchmarks.competitors.machine import CachedHostProbe
    root = tmp_path / 'proc'
    cg = tmp_path / 'cg'
    cg.mkdir()
    for name, value in [('cpu.max', '200000 100000'), ('cpuset.cpus.effective', '0-3'), ('memory.max', 'max'), ('memory.high', 'max')]:
        (cg / name).write_text(value)
    (root / 'self').mkdir(parents=True)
    (root / 'sys/kernel/random').mkdir(parents=True)
    (root / 'sys/kernel/random/boot_id').write_text('boot')
    (root / 'self/cgroup').write_text('0::/job\n')
    (root / 'self/mountinfo').write_text(f'29 23 0:26 /job {cg} rw - cgroup2 cgroup rw\n')
    (root / 'cpuinfo').write_text('model name: x\n')
    (root / 'meminfo').write_text('MemTotal: 1 kB\n')
    probe = CachedHostProbe(proc_root=root)
    first = probe()
    (root / 'cpuinfo').unlink()  # stable file no longer read
    (cg / 'cpu.max').write_text('100000 100000')
    second = probe()
    assert second['host_id'] == first['host_id'] and second['cpu_quota'] == {'raw': '100000 100000'}
    assert second['cpu_model'] == first['cpu_model']


def test_final_observation_is_unconditional_and_closes():
    from benchmarks.competitors.machine import LoadObserver
    now = [0.]
    observer = LoadObserver(reader=lambda: dict(monotonic_s=now[0]), clock=lambda: now[0], sleep=lambda d: None)
    observer.poll()
    now[0] = .01
    observer.final()
    assert len(observer.observations) == 2
    now[0] = 5.
    observer.poll()
    observer.final()
    assert len(observer.observations) == 2


def _sysfs(root, disk='259:0', part='259:1'):
    d = root / 'devices' / 'nvme0n1'
    (d / 'nvme0n1p1').mkdir(parents=True)
    (d / 'dev').write_text(disk + '\n')
    (d / 'nvme0n1p1' / 'dev').write_text(part + '\n')
    (d / 'nvme0n1p1' / 'partition').write_text('1\n')
    blk = root / 'dev' / 'block'
    blk.mkdir(parents=True)
    (blk / disk).symlink_to(d)
    (blk / part).symlink_to(d / 'nvme0n1p1')


NVME = '259:0 rbytes=1 wbytes=2\n'


@pytest.mark.skipif(sys.platform == 'win32', reason='mountinfo and sysfs fakes are POSIX paths; dev/block/MAJ:MIN names hold a colon, invalid on Windows')
def test_io_layer_partition_maps_to_parent_disk(tmp_path):
    from benchmarks.competitors.machine import resolve_io_device
    _sysfs(tmp_path)
    mi = '1 0 259:1 / /work rw - ext4 /dev/nvme0n1p1 rw'
    dev, ev = resolve_io_device('/work/x', mi, NVME, stat_dev='0:54', sys_root=tmp_path)
    assert dev == '259:0' and ev['source'] == 'parent-disk' and ev['partition'] == '259:1'
    dev, ev = resolve_io_device('/elsewhere', '', NVME, stat_dev='259:1', sys_root=tmp_path)
    assert dev == '259:0' and ev['partition'] == '259:1'


@pytest.mark.skipif(sys.platform == 'win32', reason='mountinfo and sysfs fakes are POSIX paths; dev/block/MAJ:MIN names hold a colon, invalid on Windows')
def test_io_layer_non_partition_stays_none(tmp_path):
    from benchmarks.competitors.machine import resolve_io_device
    _sysfs(tmp_path)
    dev, ev = resolve_io_device('/w', '', NVME, stat_dev='259:0x', sys_root=tmp_path)
    assert dev is None and 'reason' in ev
    dev, ev = resolve_io_device('/w', '1 0 0:54 / / rw - overlay overlay rw', '8:0 rbytes=1 wbytes=1\n', stat_dev='0:54', sys_root=tmp_path)
    assert dev is None and 'reason' in ev


@pytest.mark.skipif(sys.platform == 'win32', reason='mountinfo and sysfs fakes are POSIX paths; dev/block/MAJ:MIN names hold a colon, invalid on Windows')
def test_io_layer_st_dev_hit_unchanged_with_sysfs(tmp_path):
    from benchmarks.competitors.machine import resolve_io_device
    _sysfs(tmp_path)
    dev, ev = resolve_io_device('/w', '', NVME, stat_dev='259:0', sys_root=tmp_path)
    assert dev == '259:0' and ev['source'] == 'st_dev'
