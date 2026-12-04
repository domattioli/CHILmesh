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
