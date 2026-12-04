"""Host diagnostic: census of the host agent's periodic probe bursts, read-only except the optional reset.

Polls the root cgroup counters and the harness cgroup counters every 0.1 s (foreign = root - harness) and
reports bursts, gaps between burst starts and the largest 1 s foreign I/O rate and CPU. --reset --settle S
clears the page cache first and reports the settle and the later observation separately. --check-cold FILE...
(with --reset) maps each file and asks mincore() how many pages are resident; that OPENS the file, so it is a
host diagnostic only and never part of the campaign path. Not imported by the campaign.
"""
import argparse, ctypes, json, mmap, os, sys, time
from pathlib import Path

from benchmarks.competitors import cgroups, machine
from benchmarks.competitors.cache import reset_cache

CPU_BURST_S = .002


def group_bursts(samples):
    """samples: [(t_s, foreign_io_bytes, foreign_cpu_s)] per interval -> list of bursts (maximal active runs)."""
    bursts, cur = [], None
    for t, io, cpu in samples:
        if io > 0 or cpu > CPU_BURST_S:
            if cur is None: cur = dict(start_s=t, end_s=t, io_bytes=0, cpu_s=0.)
            cur['end_s'] = t; cur['io_bytes'] += io; cur['cpu_s'] += cpu
        elif cur is not None: bursts.append(cur); cur = None
    if cur is not None: bursts.append(cur)
    return bursts


def worst_window(samples, width=1.0):
    """Largest foreign I/O rate (bytes/s) and CPU (cores) over trailing windows of at least width seconds."""
    io_max = cpu_max = 0.
    for i in range(len(samples)):
        j = i
        while j > 0 and samples[i][0] - samples[j][0] < width - 1e-9: j -= 1
        span = samples[i][0] - samples[j][0]
        if span >= width - 1e-9:
            io_max = max(io_max, sum(s[1] for s in samples[j + 1:i + 1]) / span)
            cpu_max = max(cpu_max, sum(s[2] for s in samples[j + 1:i + 1]) / span)
    return io_max, cpu_max


def summarise(samples):
    bursts = group_bursts(samples); starts = [b['start_s'] for b in bursts]
    io_max, cpu_max = worst_window(samples)
    return dict(bursts=bursts, burst_start_gaps_s=[b - a for a, b in zip(starts, starts[1:])],
                max_1s_io_bytes_per_s=io_max, max_1s_cpu_cores=cpu_max)


def observe(seconds, read, clock=time.perf_counter, sleep=time.sleep):
    """read() -> (root_io, root_cpu, harness_io, harness_cpu); returns per-interval foreign samples."""
    start = clock(); prev = read(); samples = []
    while clock() - start < seconds:
        sleep(.1); cur = read(); t = clock() - start
        samples.append((t, (cur[0] - prev[0]) - (cur[2] - prev[2]), (cur[1] - prev[1]) - (cur[3] - prev[3]))); prev = cur
    return samples


def make_reader():
    scope = machine.load_scope_path(machine.host_identity()); layout = cgroups.layout_status(scope)
    dev, _ = machine.resolve_io_device(machine.REPO_ROOT, Path('/proc/self/mountinfo').read_text(), (Path(scope) / 'io.stat').read_text())
    def read():
        root, b, _ = machine.read_counter_set(scope, dict(harness=layout['harness'], system=layout['system']), dev)
        h = b['harness']
        return (root['cgroup_io_read_bytes'] + root['cgroup_io_write_bytes'], root['cgroup_cpu_s'],
                h['io_read_bytes'] + h['io_write_bytes'], h['cpu_s'])
    return read


def resident_pages(path):
    """Pages of path resident in the page cache (Linux mincore). Opens the file."""
    size = os.path.getsize(path)
    if size == 0: return 0, 0
    page = mmap.PAGESIZE; pages = -(-size // page)
    libc = ctypes.CDLL(None, use_errno=True); libc.mmap.restype = ctypes.c_void_p
    libc.mmap.argtypes = [ctypes.c_void_p, ctypes.c_size_t, ctypes.c_int, ctypes.c_int, ctypes.c_int, ctypes.c_long]
    libc.mincore.argtypes = [ctypes.c_void_p, ctypes.c_size_t, ctypes.c_void_p]
    with open(path, 'rb') as f:
        addr = libc.mmap(None, size, mmap.PROT_READ, mmap.MAP_SHARED, f.fileno(), 0)
        if addr in (None, ctypes.c_void_p(-1).value): raise OSError(ctypes.get_errno(), 'mmap failed')
        vec = (ctypes.c_ubyte * pages)()
        rc = libc.mincore(ctypes.c_void_p(addr), size, vec)
        libc.munmap.argtypes = [ctypes.c_void_p, ctypes.c_size_t]; libc.munmap(ctypes.c_void_p(addr), size)
        if rc != 0: raise OSError(ctypes.get_errno(), 'mincore failed')
    return sum(v & 1 for v in vec), pages


def main(argv=None):
    ap = argparse.ArgumentParser(description=__doc__.splitlines()[0])
    ap.add_argument('--seconds', type=float, default=120); ap.add_argument('--reset', action='store_true')
    ap.add_argument('--settle', type=float, default=0); ap.add_argument('--check-cold', nargs='*', default=[])
    args = ap.parse_args(argv)
    if sys.platform != 'linux': sys.exit('probe_census needs Linux cgroup v2')
    if args.check_cold and not args.reset: sys.exit('--check-cold needs --reset')
    read = make_reader(); out = {}
    if args.reset:
        out['reset'] = reset_cache(); out['settle'] = summarise(observe(args.settle, read)) if args.settle > 0 else None
        if args.check_cold: out['resident_pages'] = {f: dict(zip(('resident', 'total'), resident_pages(f))) for f in args.check_cold}
    out['observation'] = summarise(observe(args.seconds, read))
    print(json.dumps(out, indent=1, default=str))


if __name__ == '__main__': main()
