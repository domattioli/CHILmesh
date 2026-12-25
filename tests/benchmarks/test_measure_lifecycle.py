"""Bounded child lifecycle; no benchmark or external tool needed."""
import os
import statistics
import sys
import time
import pytest
from benchmarks.competitors import measure as M


def test_limits_strict_exceeds():
    assert M.limit_trigger(10, 100, wall_s=10, rss_bytes=100) is None
    assert M.limit_trigger(10.001, 100, wall_s=10, rss_bytes=100) == 'timeout'
    assert M.limit_trigger(10, 101, wall_s=10, rss_bytes=100) == 'rss-limit'


@pytest.mark.parametrize('code', ['pass', 'raise SystemExit(3)'])
def test_missing_protocol_early_exit_is_bounded(code, tmp_path):
    r = M.run_measured([sys.executable,'-c',code], timeout_s=2, repeat_id='r', artifact_dir=tmp_path)
    assert r['status'] == 'failed' and 'protocol' in r['reason']
    assert r['termination']['reap_diagnostics']['reaped']
    assert r['protocol']['process_group_id'] == r['protocol']['pid']


def test_protocol_result_not_stdout_tail_and_verification_outside_region(tmp_path):
    code = '''from benchmarks.competitors.protocol import protocol_from_environment
import time
p=protocol_from_environment(); p.ready()
with p.region(): time.sleep(.06)
time.sleep(.03)
p.result(dict(payload='x'*20000, materialization=True))
'''
    r=M.run_measured([sys.executable,'-c',code],timeout_s=3,repeat_id='r',artifact_dir=tmp_path,tail_bytes=10)
    assert r['status']=='ok', r
    assert len(r['adapter_result']['payload'])==20000
    assert r['measurement']['operation_elapsed_s'] < r['wall_s']
    assert r['termination']['reap_diagnostics']['reaped']
    t=r['termination']
    assert t['spawn_s'] is not None and t['launch_s'] <= t['spawn_s']
    if r['measurement']['samples']:
        first=r['measurement']['samples'][0]['monotonic_s']
        assert first >= t['spawn_s'] and first-t['spawn_s'] < .020


@pytest.mark.skipif(sys.platform != 'linux', reason='Linux procfs lifecycle')
@pytest.mark.parametrize('trigger',['timeout','rss-limit','abort'])
def test_group_kill_reaps_child_and_kills_descendant(tmp_path, trigger):
    pidfile=tmp_path/'pid'
    code="import subprocess,time,os; p=subprocess.Popen(['sleep','10']); open(%r,'w').write(str(p.pid)); time.sleep(10)" % str(pidfile)
    def ready():
        # File exists before the child's unclosed write is flushed.
        return pidfile.exists() and pidfile.read_text().strip()!=''
    def sample(pid, **kw):
        # Child startup can outlast timeout_s on a loaded runner; hold the
        # sampler until the descendant exists so every trigger sees it.
        deadline=time.monotonic()+20
        while not ready() and time.monotonic()<deadline: time.sleep(.01)
        s=M.read_rss_sample(pid, **kw)
        if trigger=='abort' and ready(): raise KeyboardInterrupt
        if trigger=='rss-limit' and ready(): s['rss_bytes']=101
        return s
    if trigger=='abort':
        with pytest.raises(KeyboardInterrupt):
            M.run_measured([sys.executable,'-c',code],timeout_s=.3,sample_reader=sample,artifact_dir=tmp_path)
    else:
        r=M.run_measured([sys.executable,'-c',code],timeout_s=.3,rss_limit_bytes=100 if trigger=='rss-limit' else None,sample_reader=sample,artifact_dir=tmp_path)
        assert r['termination']['trigger']==trigger
        assert r['termination']['reap_diagnostics']['reaped'] and r['measurement']['samples']
    child=int(pidfile.read_text())
    status='/proc/%s/status'%child
    # SIGKILL delivery to the reparented descendant is asynchronous; wait for it.
    def gone():
        try:
            with open(status) as fh: return '\nState:\tZ' in fh.read()
        except FileNotFoundError: return True
    deadline=time.monotonic()+5
    while not gone() and time.monotonic()<deadline: time.sleep(.02)
    assert gone()


def test_launch_error_has_explicit_partial_evidence(tmp_path):
    r=M.run_measured(['/nonexistent/us2-binary'],timeout_s=1,repeat_id='r',artifact_dir=tmp_path)
    assert r['termination']['trigger']=='launch-error'
    assert r['measurement']['rss_growth_bytes'] is None
    assert r['measurement']['missing']['rss_growth_bytes']


def test_malformed_protocol_kills_and_reaps(tmp_path):
    code="import os,time; os.write(int(os.environ['CHILMESH_CONTROL_OUT_FD']),b'not-json\\n'); time.sleep(5)"
    r=M.run_measured([sys.executable,'-c',code],timeout_s=2,repeat_id='r',artifact_dir=tmp_path)
    assert r['status']=='failed' and 'protocol' in r['reason']
    assert r['termination']['reap_diagnostics']['reaped'] and r['termination']['kill_diagnostics']


def test_controller_abort_closes_inherited_descriptors_and_reaps(tmp_path, monkeypatch):
    captured={};original=M.subprocess.Popen
    def popen(*args,**kwargs):
        proc=original(*args,**kwargs);captured.update(proc=proc,fds=list(kwargs['pass_fds']))
        assert kwargs['start_new_session'] is True
        return proc
    monkeypatch.setattr(M.subprocess,'Popen',popen)
    def abort(pid): raise KeyboardInterrupt
    with pytest.raises(KeyboardInterrupt):
        M.run_measured([sys.executable,'-c','import time;time.sleep(5)'],timeout_s=2,repeat_id='r',sample_reader=abort,artifact_dir=tmp_path)
    assert captured['proc'].returncode is not None
    for fd in captured['fds']:
        with pytest.raises(OSError): os.fstat(fd)


@pytest.mark.parametrize('delta,attributable,expected',[(0,True,'signal-unknown'),(1,False,'signal-unknown'),(1,True,'kernel-oom')])
def test_cgroup_counters_integrate_termination(tmp_path,delta,attributable,expected):
    def counters(pid,previous=None):
        return dict(cgroup='/fake',memory_events={'oom_kill':delta if previous else 0},memory_peak_bytes=123,memory_peak_scope='shared cgroup lifetime')
    code='import os,signal;os.kill(os.getpid(),signal.SIGKILL)'
    r=M.run_measured([sys.executable,'-c',code],timeout_s=2,artifact_dir=tmp_path,cgroup_reader=counters,oom_attributable=attributable)
    assert r['termination']['trigger']==expected
    assert r['termination']['memory_events_delta']=={'oom_kill':delta}
    assert r['termination']['memory_peak_scope']=='shared cgroup lifetime'


def test_child_cgroup_without_procs_file_fails_to_start(tmp_path):
    from benchmarks.competitors.measure import run_measured
    r = run_measured([sys.executable, '-c', 'pass'], timeout_s=10, artifact_dir=tmp_path / 'a', child_cgroup=str(tmp_path / 'nothing'))
    assert r['status'] == 'failed' and r['reason'].startswith('could not start command')


@pytest.mark.skipif(sys.platform != 'linux', reason='needs /proc/<pid>/cgroup')
def test_child_cgroup_unconfirmed_placement_is_none(tmp_path):
    from benchmarks.competitors.measure import run_measured
    cg = tmp_path / 'chilmesh-child-x'
    cg.mkdir()
    (cg / 'cgroup.procs').write_text('')
    r = run_measured([sys.executable, '-c', 'pass'], timeout_s=10, artifact_dir=tmp_path / 'a', child_cgroup=str(cg))
    assert (cg / 'cgroup.procs').read_text() == '0' and r['termination']['cgroup'] is None


def test_child_starts_without_fork(tmp_path, monkeypatch):
    """A preexec_fn forces fork(), whose cost grows with the controller's memory (load cadence gaps)."""
    from benchmarks.competitors.measure import run_measured
    cg = tmp_path / 'chilmesh-child-x'
    cg.mkdir()
    (cg / 'cgroup.procs').write_text('')
    seen, real = [], M.subprocess.Popen

    def popen(cmd, **kw):
        seen.append((cmd, kw))
        return real(cmd, **kw)

    monkeypatch.setattr(M.subprocess, 'Popen', popen)
    out = tmp_path / 'a b.txt'
    code = 'import sys; open(sys.argv[1], "w").write(sys.argv[2])'
    r = run_measured([sys.executable, '-c', code, str(out), "x '$0' y"], timeout_s=10, artifact_dir=tmp_path / 'a', child_cgroup=str(cg))
    assert r['status'] == 'ok' and out.read_text() == "x '$0' y"
    assert r['argv'][0] == sys.executable
    assert len(seen) == 1 and seen[0][1].get('preexec_fn') is None


def test_child_cgroup_missing_program_fails_to_start(tmp_path):
    from benchmarks.competitors.measure import run_measured
    cg = tmp_path / 'chilmesh-child-x'
    cg.mkdir()
    (cg / 'cgroup.procs').write_text('')
    r = run_measured([str(tmp_path / 'nope')], timeout_s=10, artifact_dir=tmp_path / 'a', child_cgroup=str(cg))
    assert r['status'] == 'failed' and r['reason'].startswith('could not start command')


def test_live_child_cgroup_attribution(tmp_path):
    """Runs only on a Codespace after `python -m benchmarks.competitors.cgroups setup`."""
    from benchmarks.competitors import cgroups
    from benchmarks.competitors.machine import host_identity, load_scope_path
    scope = load_scope_path(host_identity()) if sys.platform == 'linux' else None
    if not scope or not cgroups.layout_status(scope)['ready']:
        pytest.skip('cgroup layout not set up')
    from benchmarks.competitors.measure import run_measured
    cg = cgroups.create_child(scope, 'live-test-' + str(os.getpid()))
    try:
        r = run_measured([sys.executable, '-c', 'import json'], timeout_s=30, artifact_dir=tmp_path / 'a', child_cgroup=cg)
        assert r['termination']['cgroup'] == cg and r['termination']['memory_events_delta'] is not None
        assert 'rbytes' in open(os.path.join(cg, 'io.stat')).read()
    finally:
        assert cgroups.remove_child(cg)['removed'] is True


def test_final_observation_taken_at_reap_before_controller_json(tmp_path):
    calls = []

    class Fake:
        def poll(self): calls.append('poll')
        def final(self): calls.append(('final', (tmp_path / 'controller.json').exists()))

    M.run_measured([sys.executable, '-c', 'pass'], timeout_s=2, repeat_id='r', artifact_dir=tmp_path, load_observer=Fake())
    assert calls.count(('final', False)) == 1 and sum(1 for c in calls if c != 'poll') == 1


def _sleeper_run(tmp_path, observer, log):
    def sample(pid, **kw):
        result = M.read_rss_sample(pid, **kw)
        log.append(('s', time.perf_counter()))  # stamp at return: the gap measures the harness, not the read
        return result
    return M.run_measured([sys.executable, '-c', 'import time;time.sleep(.3)'], timeout_s=5, repeat_id='r',
                          sample_reader=sample, artifact_dir=tmp_path, load_observer=observer)


def test_load_poll_follows_an_rss_sample(tmp_path):
    log = []

    class Obs:
        def poll(self): log.append(('o', time.perf_counter()))

    _sleeper_run(tmp_path, Obs(), log)
    polls = [i for i, e in enumerate(log) if e[0] == 'o']
    assert polls
    assert all(i > 0 and log[i - 1][0] == 's' for i in polls)
    # The harness does not wait between the two, so the usual gap is short. A busy machine can stretch single ones.
    assert statistics.median(log[i][1] - log[i - 1][1] for i in polls) < 0.003


@pytest.mark.skipif(not sys.platform.startswith('linux'), reason='needs procfs RSS samples')
def test_slow_observation_keeps_rss_gaps_under_limit(tmp_path):
    log, n = [], [0]

    class Obs:
        def poll(self):
            n[0] += 1
            if n[0] % 10 == 0: time.sleep(.012)

    _sleeper_run(tmp_path, Obs(), log)
    times = [t for k, t in log if k == 's']
    assert max(b - a for a, b in zip(times, times[1:])) <= 0.020


def test_sampler_policy_version():
    from benchmarks.competitors import campaign
    assert campaign.SAMPLER_POLICY['version'] == 'procfs-v2'
    assert campaign.SAMPLER_POLICY['marker_samples'] == ['READY', 'START']
    import inspect
    assert "policy_version='procfs-v2'" in inspect.getsource(M)


@pytest.mark.skipif(sys.platform != 'linux', reason='Linux procfs lifecycle')
def test_start_marker_sample_gives_short_region_a_sample(tmp_path, monkeypatch):
    """Without any timed sample, the START marker alone puts one in the region.

    The region stays open until that sample is taken, so the host may stop this
    process at any point.
    """
    monkeypatch.setattr(M, '_POLL_S', 60.)
    code = '''from benchmarks.competitors.protocol import protocol_from_environment
import sys, time
from pathlib import Path
p=protocol_from_environment(); p.ready()
with p.region():
    end = time.perf_counter() + 20
    while not Path(sys.argv[1]).exists() and time.perf_counter() < end: time.sleep(.0005)
p.result(dict(materialization=True))
'''
    taken = []

    def reader(pid):
        taken.append(M.read_rss_sample(pid))
        if len(taken) == 3:  # after the ones at launch and at READY
            (tmp_path / 'seen').touch()
        return taken[-1]
    r = M.run_measured([sys.executable, '-c', code, str(tmp_path / 'seen')], timeout_s=60, repeat_id='r',
                       artifact_dir=tmp_path / 'run', sample_reader=reader)
    m = r['measurement']
    assert r['status'] == 'ok', r['reason']
    inside = [s for s in m['samples'] if r['protocol']['start_s'] <= s['monotonic_s'] <= r['protocol']['end_s']]
    assert len(m['samples']) == 3 and len(inside) == 1
    assert not {'missing baseline sample', 'missing in-region sample'} & set(m['coverage_reasons'])


@pytest.mark.skipif(sys.platform != 'linux', reason='Linux procfs lifecycle')
def test_short_region_is_covered_or_refused(tmp_path):
    """A 3 ms region is covered at the 10 ms cadence; a run that the host disturbed is refused, never passed."""
    code = '''from benchmarks.competitors.protocol import protocol_from_environment
import time
p=protocol_from_environment(); p.ready()
with p.region(): time.sleep(.003)
p.result(dict(materialization=True))
'''
    disturbed = {'missing in-region sample', 'sample gap exceeds 20ms or out of order', 'uncovered boundary'}
    covered = 0
    for i in range(200):
        r = M.run_measured([sys.executable, '-c', code], timeout_s=60, repeat_id='r%d' % i, artifact_dir=tmp_path / str(i))
        m = r['measurement']
        assert r['status'] == 'ok', r['reason']
        gaps = [b['monotonic_s'] - a['monotonic_s'] for a, b in zip(m['samples'], m['samples'][1:])]
        assert m['coverage'] is False or all(0 <= g <= .020 for g in gaps)
        assert m['coverage'] or set(m['coverage_reasons']) <= disturbed, m['coverage_reasons']
        covered += m['coverage']
        if covered == 5:
            break
    assert covered == 5
