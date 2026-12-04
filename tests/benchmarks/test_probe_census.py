import sys
import pytest


def test_burst_grouping():
    from benchmarks.competitors.scripts.probe_census import group_bursts, summarise
    s = [(.1, 0, 0), (.2, 1000, 0), (.3, 0, .01), (.4, 0, 0), (.5, 0, 0), (.6, 500, 0), (.7, 0, 0)]
    b = group_bursts(s)
    assert [(x['start_s'], x['end_s'], x['io_bytes']) for x in b] == [(.2, .3, 1000), (.6, .6, 500)]
    assert summarise(s)['burst_start_gaps_s'] == pytest.approx([.4])


def test_worst_window_needs_full_second():
    from benchmarks.competitors.scripts.probe_census import worst_window
    s = [(i / 10, 100_000 if i == 3 else 0, 0.) for i in range(1, 25)]
    io, _ = worst_window(s)
    assert io == pytest.approx(100_000, rel=.01)


@pytest.mark.skipif(sys.platform != 'linux', reason='mincore is Linux only')
def test_resident_pages_of_fresh_file(tmp_path):
    from benchmarks.competitors.scripts.probe_census import resident_pages
    f = tmp_path / 'x'
    f.write_bytes(b'a' * 10000)
    res, total = resident_pages(str(f))
    assert total == 3 and 0 <= res <= total


def test_recheck_delta_between_root_reads(tmp_path, monkeypatch):
    from pathlib import Path
    from benchmarks.competitors import machine
    (tmp_path / 'cpu.stat').write_text('usage_usec 1000\n')
    (tmp_path / 'io.stat').write_text('7:4 rbytes=1000 wbytes=0\n')
    reads = []
    real = Path.read_text

    def read_text(self, *a, **kw):
        if self == tmp_path / 'io.stat':
            reads.append(1)
            if len(reads) == 2: return '7:4 rbytes=1000 wbytes=131072\n'
        return real(self, *a, **kw)
    monkeypatch.setattr(Path, 'read_text', read_text)
    root, _, _ = machine.read_counter_set(tmp_path, {}, '7:4')
    assert root['root_io_recheck_delta_bytes'] == 131072
    assert root['cgroup_io_read_bytes'] == 1000 and root['cgroup_io_write_bytes'] == 0  # judgement uses the first read


def test_census_burst_carries_system_io():
    from benchmarks.competitors.scripts.probe_census import observe, summarise
    rows = iter([(0, 0, 0, 0, 0, 0), (5000, .01, 0, 0, 5000, .01), (5000, .01, 0, 0, 5000, .01)])
    extra = []
    clock = iter(i * .1 for i in range(10))
    s = observe(.15, lambda: next(rows), clock=lambda: next(clock), sleep=lambda x: None, extra=extra)
    b = summarise(s, extra)['bursts']
    assert len(b) == 1 and b[0]['system_io_bytes'] == 5000 and b[0]['comms'] == []


@pytest.mark.skipif(sys.platform != 'linux', reason='--names reads /proc on Linux')
def test_init_comms_reads_own_process(tmp_path):
    import os
    from benchmarks.competitors.scripts.probe_census import init_comms
    (tmp_path / 'cgroup.procs').write_text(str(os.getpid()))
    assert str(os.getpid()) in init_comms(tmp_path)
