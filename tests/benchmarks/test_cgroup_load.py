import sys

import pytest

from test_machine_evidence import observation

KW = dict(launch_s=1., host_id='host', allocation={'memory': '8G'})


def series(n=13, **per):
    """n observations 0.1 s apart without processes; per[key] computes a field from the index."""
    out = []
    for i in range(n):
        o = observation(i / 10)
        o['processes'] = {}
        for k, f in per.items():
            o[k] = f(i)
        out.append(o)
    return out


def child(**kw):
    d = dict(starttime=3, name='child', cpu_s=0, io_bytes=0, read_bytes=0, write_bytes=0)
    d.update(kw)
    return d


def test_cgroup_load_counters_parse(tmp_path):
    from benchmarks.competitors.machine import cgroup_load_counters
    (tmp_path / 'cpu.stat').write_text('usage_usec 1500000\nuser_usec 1\n')
    (tmp_path / 'io.stat').write_text('8:0 rbytes=10 wbytes=5 rios=1\n8:16 rbytes=1 wbytes=2\n9:0\n')
    c = cgroup_load_counters(tmp_path, '8:0')
    assert (c['cgroup_cpu_s'], c['cgroup_io_read_bytes'], c['cgroup_io_write_bytes'], c['missing']) == (1.5, 10, 5, [])
    assert cgroup_load_counters(tmp_path, '8:16')['cgroup_io_read_bytes'] == 1
    c = cgroup_load_counters(tmp_path)
    assert c['cgroup_io_read_bytes'] is None and c['missing']
    (tmp_path / 'io.stat').write_text('')
    c = cgroup_load_counters(tmp_path, '8:0')
    assert (c['cgroup_io_read_bytes'], c['cgroup_io_write_bytes']) == (0, 0)
    (tmp_path / 'io.stat').unlink()
    c = cgroup_load_counters(tmp_path, '8:0')
    assert c['cgroup_io_read_bytes'] is None and c['cgroup_io_write_bytes'] is None and c['missing']
    (tmp_path / 'cpu.stat').unlink()
    c = cgroup_load_counters(tmp_path)
    assert c['cgroup_cpu_s'] is None and len(c['missing']) == 2


@pytest.mark.skipif(sys.platform == 'win32', reason='load snapshot calls os.sysconf(SC_CLK_TCK); no Windows equivalent (Linux-only feature)')
def test_load_snapshot_reads_scope(tmp_path):
    from benchmarks.competitors.machine import load_snapshot
    proc = tmp_path / 'proc'
    proc.mkdir()
    cg = tmp_path / 'cg'
    cg.mkdir()
    (proc / 'stat').write_text('cpu 1 0 1 0 0 0 0 0\n')
    (proc / 'loadavg').write_text('0 0 0 1/1 1\n')
    (proc / 'diskstats').write_text('')
    p = proc / '7'
    p.mkdir()
    (p / 'stat').write_text('7 (x) S ' + ' '.join(['0'] * 11 + ['3', '4'] + ['0'] * 6 + ['5'] + ['0'] * 10) + '\n')
    (p / 'io').write_text('rchar: 0\nread_bytes: 11\nwrite_bytes: 22\n')
    (cg / 'cpu.stat').write_text('usage_usec 2000000\n')
    (cg / 'io.stat').write_text('8:0 rbytes=100 wbytes=50\n')
    host = dict(host_id='h', affinity=[0], cpu_quota=None, cpuset=None, memory_limits=None, missing={}, raw_evidence={})
    snap = load_snapshot(proc_root=proc, host_probe=lambda: host, cgroup_root=cg, io_device='8:0')
    assert (snap['scope_path'], snap['cgroup_cpu_s'], snap['cgroup_io_read_bytes'], snap['cgroup_io_write_bytes']) == (str(cg), 2.0, 100, 50)
    pr = snap['processes']['7']
    assert (pr['read_bytes'], pr['write_bytes'], pr['io_bytes']) == (11, 22, 33)
    assert pr['cpu_source'] == 'stat' and pr['cpu_s'] == 0.03  # no schedstat file: tick fallback, recorded
    (cg / 'io.stat').unlink()
    snap = load_snapshot(proc_root=proc, host_probe=lambda: host, cgroup_root=cg)
    assert snap['complete'] is False


def test_load_scope_path_prefers_namespace_root():
    from benchmarks.competitors.machine import load_scope_path
    mi = ('1 2 0:30 /parent/job /sys/fs/cgroup/job rw - cgroup2 cgroup rw\n'
          '1 2 0:31 / /sys/fs/cgroup rw - cgroup2 cgroup rw')
    assert load_scope_path(dict(raw_evidence={'mountinfo': mi}, cgroup_mount='/x')) == '/sys/fs/cgroup'
    assert load_scope_path(dict(raw_evidence={'mountinfo': ''}, cgroup_mount='/x')) == '/x'


def test_vm_noise_outside_cgroup_is_not_contamination():
    from benchmarks.competitors.machine import evaluate_load
    r = evaluate_load(series(system_cpu_s=lambda i: i * .2, system_io_bytes=lambda i: i * 30e6), **KW)
    assert r['verdict'] == 'clean' and r['vm_context']['gating'] is False
    assert r['vm_context']['cpu_cores_outside_scope_max'] == pytest.approx(2.)


def test_in_cgroup_cpu_without_visible_process_contaminates():
    from benchmarks.competitors.machine import evaluate_load
    r = evaluate_load(series(cgroup_cpu_s=lambda i: i * .01), **KW)
    assert r['verdict'] == 'contaminated' and 'foreign cgroup CPU' in r['reasons']


def probe_series(read_delta, cpu_delta=.02):
    data = series()
    data[11]['processes'] = {'500': dict(starttime=9, name='ps', cpu_s=0, io_bytes=0, read_bytes=0, write_bytes=0)}
    for i in (11, 12):
        data[i]['cgroup_cpu_s'] = cpu_delta
        data[i]['cgroup_io_read_bytes'] = read_delta
    return data


def test_probe_within_budget_is_clean_and_recorded():
    from benchmarks.competitors.machine import evaluate_load
    r = evaluate_load(probe_series(200_000), **KW)
    assert r['verdict'] == 'clean'
    assert sorted(e['kind'] for e in r['foreign_process_events']) == ['exited', 'new']
    assert not any('disappeared' in x or 'new foreign' in x for x in r['reasons'])










def test_negative_cgroup_delta_is_unknown():
    from benchmarks.competitors.machine import evaluate_load
    r = evaluate_load(series(cgroup_cpu_s=lambda i: 1. - i * .001), **KW)
    assert r['verdict'] == 'unknown' and 'accounting counter reset' in r['reasons']


def test_missing_io_counters_is_unknown():
    from benchmarks.competitors.machine import evaluate_load
    data = series()
    data[5].update(cgroup_io_read_bytes=None, complete=False)
    assert evaluate_load(data, **KW)['verdict'] == 'unknown'


def bseries(n=13, root=None, child=None, harness=None, system=None):
    """Observations 0.1 s apart; each argument maps the index to (cpu_s, read_bytes, write_bytes)."""
    zero = lambda i: (0., 0, 0)
    root, child, harness, system = root or zero, child or zero, harness or zero, system or zero
    out = series(n)
    for i, o in enumerate(out):
        o.update(cgroup_cpu_s=root(i)[0], cgroup_io_read_bytes=root(i)[1], cgroup_io_write_bytes=root(i)[2])
        o['buckets'] = {name: dict(path=f'/cg/{name}', cpu_s=f(i)[0], io_read_bytes=f(i)[1], io_write_bytes=f(i)[2], missing=[])
                        for name, f in (('child', child), ('harness', harness), ('system', system))}
    return out


KWB = dict(KW, child_cgroup='/cg/child', require_child_cgroup=True)


@pytest.mark.skipif(sys.platform == 'win32', reason='load snapshot calls os.sysconf(SC_CLK_TCK); no Windows equivalent (Linux-only feature)')
def test_snapshot_reader_reads_buckets(tmp_path):
    from benchmarks.competitors.machine import SnapshotReader
    proc = tmp_path / 'proc'
    proc.mkdir()
    for f, t in (('stat', 'cpu 1 0 1 0 0 0 0 0\n'), ('loadavg', '0 0 0 1/1 1\n'), ('diskstats', '')):
        (proc / f).write_text(t)
    paths = {}
    for name, (cpu, rb) in dict(root=(5, 9), child=(1, 4), harness=(2, 3), system=(3, 2)).items():
        d = tmp_path / name
        d.mkdir()
        (d / 'cpu.stat').write_text(f'usage_usec {cpu * 1000000}\n')
        (d / 'io.stat').write_text(f'7:4 rbytes={rb} wbytes=1\n')
        paths[name] = d
    host = dict(host_id='h', affinity=[0], cpu_quota=None, cpuset=None, memory_limits=None, missing={},
                raw_evidence={'mountinfo': f'1 2 0:3 / {paths["root"]} rw - cgroup2 cgroup rw'}, cgroup_mount=str(paths['root']))
    reader = SnapshotReader(proc_root=proc, host_probe=lambda: host, buckets={k: str(paths[k]) for k in ('child', 'harness', 'system')})
    reader.io_device, reader.io_evidence = '7:4', {}
    snap = reader()
    assert snap['buckets']['child']['cpu_s'] == 1 and snap['buckets']['harness']['io_read_bytes'] == 3 and snap['buckets']['system']['io_write_bytes'] == 1
    (paths['child'] / 'io.stat').unlink()
    assert reader()['complete'] is False


def test_child_reads_matching_root_is_clean_with_zero_foreign():
    from benchmarks.competitors.machine import evaluate_load
    f = lambda i: (0., i * 8_000_000, 0)
    r = evaluate_load(bseries(root=f, child=f), allowed_pids=(1,), **KWB)
    a = r['scope']['attribution']
    assert r['verdict'] == 'clean' and a['mode'] == 'nested-cgroup' and a['foreign_io_bytes_per_s_max'] == pytest.approx(0, abs=1)
    assert a['child_total']['io_read_bytes'] == 12 * 8_000_000 and 'io_attribution' not in r['scope']


def test_startup_residual_the_proc_counters_missed_is_clean():
    from benchmarks.competitors.machine import evaluate_load
    step = lambda i: (0., 4_000_000 if i >= 11 else 0, 0)
    data = bseries(root=step, child=step)
    for o in data:
        o['processes'] = {'1': child(read_bytes=0, io_bytes=0)}  # /proc/pid/io shows nothing
    assert evaluate_load(data, allowed_pids=(1,), **KWB)['verdict'] == 'clean'


def test_foreign_io_beside_busy_child_is_contaminated():
    from benchmarks.competitors.machine import evaluate_load
    r = evaluate_load(bseries(root=lambda i: (0., i * 10_500_000, 0), child=lambda i: (0., i * 10_000_000, 0)), **KWB)
    assert r['verdict'] == 'contaminated' and 'foreign cgroup I/O' in r['reasons']


def test_foreign_cpu_boundary_in_system_bucket():
    from benchmarks.competitors.machine import evaluate_load
    for rate, verdict in ((.06, 'contaminated'), (.05, 'clean')):
        f = lambda i: (i * .1 * rate, 0, 0)
        assert evaluate_load(bseries(root=f, system=f), **KWB)['verdict'] == verdict  # system is evidence, not subtracted


def test_reap_interval_is_judged():
    from benchmarks.competitors.machine import evaluate_load
    f = lambda i: (i * .01, i * 1_000_000, 0)
    data = bseries(root=f, child=f)
    for i in range(12):
        data[i]['processes'] = {'1': child()}
    r = evaluate_load(data, allowed_pids=(1,), **KWB)
    assert r['verdict'] == 'clean' and r['unjudged_intervals'] == 0


def test_bucket_failures_are_unknown():
    import copy
    from benchmarks.competitors.machine import evaluate_load
    base = bseries()
    d = copy.deepcopy(base); del d[5]['buckets']['child']
    assert evaluate_load(d, **KWB)['verdict'] == 'unknown'
    d = copy.deepcopy(base); d[6]['buckets']['child']['path'] = '/cg/other'
    assert 'cgroup bucket path changed' in evaluate_load(d, **KWB)['reasons']
    for cg in ('/cg/other', None):
        r = evaluate_load(base, **dict(KWB, child_cgroup=cg))
        assert r['verdict'] == 'unknown' and 'measured child not in its cgroup' in r['reasons']


def test_child_bucket_above_scope_total_is_unknown():
    from benchmarks.competitors.machine import evaluate_load
    r = evaluate_load(bseries(child=lambda i: (0., i * 5_000_000, 0)), **KWB)
    assert r['verdict'] == 'unknown' and 'bucket counters exceed scope total' in r['reasons']


def test_counter_skew_cancels():
    from benchmarks.competitors.machine import evaluate_load
    skew = lambda i: 10_000 if i % 2 else 0
    base = lambda i: i * 8_000_000
    r = evaluate_load(bseries(root=lambda i: (0., base(i), 0), child=lambda i: (0., base(i) + skew(i), 0)), **KWB)
    assert r['verdict'] == 'clean'


def test_policy_and_attribution_shape():
    from benchmarks.competitors.machine import evaluate_load
    r = evaluate_load(bseries(), **KWB)
    assert r['detector_policy'] == {'cpu_percentage_points': 5, 'io_bytes_per_s': 1048576}
    assert r['scope']['attribution']['mode'] == 'nested-cgroup' and 'io_attribution' not in r['scope']


def test_per_pid_spike_within_bucket_budget_is_clean_and_recorded():
    from benchmarks.competitors.machine import evaluate_load
    data = bseries(root=lambda i: (0., 2_300_000 if i >= 11 else 0, 0), system=lambda i: (0., 2_300_000 if i >= 11 else 0, 0))
    # 2.3 MB lands in one 0.1 s interval (23 MB/s) but the trailing second stays under 1 MiB/s only if spread; use a small spike
    data = bseries(root=lambda i: (0., 900_000 if i >= 11 else 0, 0), system=lambda i: (0., 900_000 if i >= 11 else 0, 0))
    data[11]['processes'] = {'500': dict(starttime=9, name='cat', cpu_s=0, io_bytes=0, read_bytes=0, write_bytes=0)}
    data[12]['processes'] = {'500': dict(starttime=9, name='cat', cpu_s=.01, io_bytes=900_000, read_bytes=900_000, write_bytes=0)}
    r = evaluate_load(data, **KW)
    hits = r['scope']['attribution']['per_pid_hits']
    assert r['verdict'] == 'clean' and hits['gating'] is False and hits['count'] == 1 and hits['events'][0]['name'] == 'cat'


def test_bucket_over_budget_is_contaminated_regardless_of_pid_rule():
    from benchmarks.competitors.machine import evaluate_load
    f = lambda i: (0., i * 300_000, 0)
    r = evaluate_load(bseries(root=f, system=f), **KW)
    assert r['verdict'] == 'contaminated' and r['reasons'] == ['foreign cgroup I/O']


def _fake_host_tree(tmp_path, pids=('7',)):
    proc = tmp_path / 'proc'
    proc.mkdir()
    for f, t in (('stat', 'cpu 1 0 1 0 0 0 0 0\n'), ('loadavg', '0 0 0 1/1 1\n'), ('diskstats', '')):
        (proc / f).write_text(t)
    for pid in pids:
        p = proc / pid
        p.mkdir()
        (p / 'stat').write_text(f'{pid} (x) S ' + ' '.join(['0'] * 11 + ['3', '4'] + ['0'] * 6 + ['5'] + ['0'] * 10) + '\n')
        (p / 'io').write_text('rchar: 0\nread_bytes: 1\nwrite_bytes: 2\n')
    paths = {}
    for name in ('root', 'child', 'harness', 'system'):
        d = tmp_path / name
        d.mkdir()
        (d / 'cpu.stat').write_text('usage_usec 1000000\n')
        (d / 'io.stat').write_text('7:4 rbytes=1 wbytes=1\n')
        paths[name] = d
    host = dict(host_id='h', affinity=[0], cpu_quota=None, cpuset=None, memory_limits=None, missing={}, raw_evidence={})
    return proc, paths, host


@pytest.mark.skipif(sys.platform == 'win32', reason='load snapshot calls os.sysconf(SC_CLK_TCK); no Windows equivalent (Linux-only feature)')
def test_counters_read_back_to_back(tmp_path, monkeypatch):
    from pathlib import Path
    from benchmarks.competitors.machine import load_snapshot
    proc, paths, host = _fake_host_tree(tmp_path)
    log = []
    real = Path.read_text
    monkeypatch.setattr(Path, 'read_text', lambda self, *a, **k: (log.append(str(self)), real(self, *a, **k))[1])
    snap = load_snapshot(proc_root=proc, host_probe=lambda: host, cgroup_root=paths['root'], io_device='7:4',
                         buckets={n: str(paths[n]) for n in ('child', 'harness', 'system')})
    order = [p for p in log if str(tmp_path / 'proc' / '7') + '/' not in p and p.startswith(str(tmp_path)) and '/proc/' not in p]
    assert [Path(p).parent.name + '/' + Path(p).name for p in order[:9]] == \
        [f'{n}/io.stat' for n in ('root', 'child', 'harness', 'system', 'root')] + [f'{n}/cpu.stat' for n in ('root', 'child', 'harness', 'system')]
    first_pid = next(i for i, p in enumerate(log) if p.startswith(str(proc / '7')))
    assert all(log.index(p) < first_pid for p in order[:9])
    assert isinstance(snap['counter_read_span_s'], float) and snap['complete']


def test_bucket_lag_bound():
    from benchmarks.competitors.machine import evaluate_load
    rate = 50_000_000
    lag = lambda i: 50_000 if i % 2 else 0
    r = evaluate_load(bseries(root=lambda i: (0., i * rate, 0), child=lambda i: (0., i * rate + lag(i), 0)), **KWB)
    assert r['verdict'] == 'clean'


@pytest.mark.skipif(sys.platform == 'win32', reason='load snapshot calls os.sysconf(SC_CLK_TCK); no Windows equivalent (Linux-only feature)')
def test_inventory_race_is_evidence(tmp_path):
    from benchmarks.competitors.machine import evaluate_load, load_snapshot
    proc, paths, host = _fake_host_tree(tmp_path, pids=('7', '8'))
    (proc / '8' / 'io').unlink()
    snap = load_snapshot(proc_root=proc, host_probe=lambda: host, cgroup_root=paths['root'], io_device='7:4')
    assert snap['complete'] is True and snap['inventory_races'] == ['8']
    data = bseries()
    data[5]['inventory_races'] = ['8']
    r = evaluate_load(data, **KWB)
    assert r['verdict'] == 'clean' and r['scope']['attribution']['inventory_races'] == 1


def test_same_pid_failing_twice_is_unknown():
    from benchmarks.competitors.machine import evaluate_load
    data = bseries()
    data[5]['inventory_races'] = ['8']
    data[6]['inventory_races'] = ['8']
    r = evaluate_load(data, **KWB)
    assert r['verdict'] == 'unknown' and 'process accounting unavailable' in r['reasons']


def test_unattributed_total():
    from benchmarks.competitors.machine import evaluate_load
    r = evaluate_load(bseries(root=lambda i: (0., 0, 1_000_000 if i == 12 else 0)), **KWB)
    assert r['scope']['attribution']['unattributed_total']['io_write_bytes'] == 1_000_000
    assert evaluate_load(bseries(), **KWB)['scope']['attribution']['unattributed_total']['io_read_bytes'] == 0


def test_settle_reads_only_counter_files(tmp_path, monkeypatch):
    from pathlib import Path
    from benchmarks.competitors.machine import settle
    proc, paths, host = _fake_host_tree(tmp_path)
    log = []
    real = Path.read_text
    monkeypatch.setattr(Path, 'read_text', lambda self, *a, **k: (log.append(str(self)), real(self, *a, **k))[1])
    now = [0.]

    def sleep(dt):
        now[0] += dt
        if abs(now[0] - .3) < 1e-9:
            (paths['root'] / 'io.stat').write_text('7:4 rbytes=5000 wbytes=1\n')

    r = settle(1.5, paths['root'], {n: paths[n] for n in ('harness', 'system')}, '7:4', clock=lambda: now[0], sleep=sleep)
    assert log and all(Path(p).name in ('io.stat', 'cpu.stat') and Path(p).parent in set(paths.values()) for p in log)
    assert r['end_s'] - r['start_s'] >= 1.5 and r['required_s'] == 1.5 and r['polls'] >= 15
    assert r['foreign_io_bytes'] == 4999 and len(r['bursts']) == 1
    assert settle(0, paths['root'], {}, '7:4') is None


def _launch_gap_series(gap, n=25):
    """Observations 0.1 s apart except the interval from t=1.0 to 1.0+gap (process creation sits inside it)."""
    data = bseries(n)
    for i, o in enumerate(data):
        o['monotonic_s'] = i / 10 if i <= 10 else 1.0 + gap + (i - 11) * .1
    return data


def test_launch_interval_spans_process_creation():
    from benchmarks.competitors.machine import evaluate_load
    kw = dict(KWB, launch_s=1.02)
    data = _launch_gap_series(.25)
    assert 'load cadence gap' in evaluate_load(data, **kw)['reasons']
    r = evaluate_load(data, spawn_s=1.25, **kw)
    assert r['verdict'] == 'clean' and r['scope']['attribution']['launch_blocked_s'] == pytest.approx(.23)
    assert r['scope']['attribution']['launch_interval_s'] == pytest.approx(.25)


def test_mid_run_gap_and_oversized_block_still_fail():
    from benchmarks.competitors.machine import evaluate_load
    # the long interval does not contain launch..spawn (they sit earlier)
    r = evaluate_load(_launch_gap_series(.25), spawn_s=.6, **dict(KWB, launch_s=.5))
    assert 'load cadence gap' in r['reasons']
    # blocked 0.6 s: the limit is capped at 0.5 s, so a 0.6 s interval is still a gap
    r = evaluate_load(_launch_gap_series(.65), spawn_s=1.62, **dict(KWB, launch_s=1.02))
    assert 'load cadence gap' in r['reasons']
    r = evaluate_load(_launch_gap_series(.45), spawn_s=1.4, **dict(KWB, launch_s=1.02))
    assert r['verdict'] == 'clean'
