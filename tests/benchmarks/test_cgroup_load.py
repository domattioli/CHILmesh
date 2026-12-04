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


def test_probe_over_io_budget_is_unknown():
    from benchmarks.competitors.machine import evaluate_load
    r = evaluate_load(probe_series(2_300_000), **KW)
    assert r['verdict'] == 'unknown' and 'unattributed cgroup I/O' in r['reasons']


def test_child_dirtying_does_not_mask_foreign_reads():
    from benchmarks.competitors.machine import evaluate_load
    data = series()
    for i in range(13):
        w = 5_000_000 if i >= 11 else 0
        data[i]['processes'] = {'1': child(write_bytes=w, io_bytes=w)}
    for i in (11, 12):
        data[i]['cgroup_io_read_bytes'] = 3_000_000
    assert evaluate_load(data, allowed_pids=(1,), **KW)['verdict'] == 'unknown'


def test_allowed_child_exit_interval_is_unjudged():
    from benchmarks.competitors.machine import evaluate_load
    data = series()
    for i in range(12):
        data[i]['processes'] = {'1': child()}
    data[12]['cgroup_io_read_bytes'] = 200_000_000
    data[12]['cgroup_cpu_s'] = 1.
    r = evaluate_load(data, allowed_pids=(1,), **KW)
    assert r['verdict'] == 'clean' and r['unjudged_intervals'] == 1


def test_child_outside_scope_is_unknown():
    from benchmarks.competitors.machine import evaluate_load
    data = series()
    for cg, verdict in (('/other', 'unknown'), (None, 'unknown'), ('/cg', 'clean'), ('/cg/job', 'clean')):
        assert evaluate_load(data, child_cgroup=cg, require_child_cgroup=True, **KW)['verdict'] == verdict


def test_negative_cgroup_delta_is_unknown():
    from benchmarks.competitors.machine import evaluate_load
    r = evaluate_load(series(cgroup_cpu_s=lambda i: 1. - i * .001), **KW)
    assert r['verdict'] == 'unknown' and 'accounting counter reset' in r['reasons']


def test_missing_io_counters_is_unknown():
    from benchmarks.competitors.machine import evaluate_load
    data = series()
    data[5].update(cgroup_io_read_bytes=None, complete=False)
    assert evaluate_load(data, **KW)['verdict'] == 'unknown'


def test_evaluate_load_reports_scope():
    from benchmarks.competitors.machine import evaluate_load
    r = evaluate_load(series(), **KW)
    assert r['scope']['source'] == 'cgroup-v2' and r['scope']['path'] == '/cg' and r['scope']['hierarchical'] is True
    assert r['detector_policy'] == {'cpu_percentage_points': 5, 'io_bytes_per_s': 1048576, 'io_child_fraction': 0.05}


def heavy_child_series(cgroup_factor, child_rate=10_000_000):
    """Child reads child_rate bytes per 0.1 s throughout; the cgroup charges cgroup_factor times that."""
    data = series(cgroup_io_read_bytes=lambda i: int(i * child_rate * cgroup_factor))
    for i, o in enumerate(data):
        o['processes'] = {'1': child(read_bytes=i * child_rate, io_bytes=i * child_rate)}
    return data


def test_child_heavy_window_passes_within_fraction():
    from benchmarks.competitors.machine import evaluate_load
    r = evaluate_load(heavy_child_series(1.04), allowed_pids=(1,), **KW)  # 4 MiB/s-class residual, 4% of 100 MB/s
    assert r['verdict'] == 'clean'
    a = r['scope']['io_attribution']
    assert a['fraction'] == 0.05 and a['floor_bytes_per_s'] == 1048576 and a['windows'] > 0
    assert a['residual_bytes_per_s_max'] > a['floor_bytes_per_s']  # only the relative allowance admits it
    assert a['window_allowance_bytes_per_s_max'] == pytest.approx(0.05 * 100_000_000, rel=.01)
    assert a['worst_window']['residual_bytes_per_s'] <= a['worst_window']['allowance_bytes_per_s']


def test_child_heavy_window_over_fraction_is_unknown():
    from benchmarks.competitors.machine import evaluate_load
    r = evaluate_load(heavy_child_series(1.07), allowed_pids=(1,), **KW)
    assert r['verdict'] == 'unknown' and 'unattributed cgroup I/O' in r['reasons']


def test_foreign_io_with_idle_child_is_not_forgiven():
    from benchmarks.competitors.machine import evaluate_load
    data = series(cgroup_io_read_bytes=lambda i: i * 300_000)  # 3 MB/s charged to the cgroup
    for o in data:
        o['processes'] = {'1': child()}
    r = evaluate_load(data, allowed_pids=(1,), **KW)
    assert r['verdict'] == 'unknown' and 'unattributed cgroup I/O' in r['reasons']
    assert r['scope']['io_attribution']['window_allowance_bytes_per_s_max'] == 1048576


def test_io_floor_still_applies_beside_small_child():
    from benchmarks.competitors.machine import evaluate_load
    data = series(cgroup_io_read_bytes=lambda i: i * 90_000 + i * 1_000)  # ~0.9 MiB/s, child reads 10 KB/s
    for i, o in enumerate(data):
        o['processes'] = {'1': child(read_bytes=i * 1_000, io_bytes=i * 1_000)}
    assert evaluate_load(data, allowed_pids=(1,), **KW)['verdict'] == 'clean'
