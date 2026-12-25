"""Machine and environment description recorded with every run (FR-009)."""
from __future__ import annotations

import os
import platform
import subprocess
import sys
from pathlib import Path
from typing import Optional

REPO_ROOT = Path(__file__).resolve().parents[2]


def _ram_bytes() -> Optional[int]:
    try:
        return os.sysconf("SC_PAGE_SIZE") * os.sysconf("SC_PHYS_PAGES")
    except (ValueError, OSError, AttributeError):
        return None


def _git_sha() -> str:
    try:
        # A checkout owned by another user (bind mount, container root) is refused without safe.directory.
        out = subprocess.run(["git", "-c", f"safe.directory={REPO_ROOT}", "rev-parse", "HEAD"], cwd=REPO_ROOT, capture_output=True,
                             text=True, timeout=10, check=False)
        return out.stdout.strip() or "unknown"
    except (OSError, subprocess.SubprocessError):
        return "unknown"


def chilmesh_git_sha() -> str:
    return _git_sha()


def describe_machine(tool_versions: Optional[dict] = None) -> dict:
    return {
        "cpu": platform.processor() or platform.machine(),
        "cpu_count": os.cpu_count(),
        "ram_bytes": _ram_bytes(),
        "os": f"{platform.system()} {platform.release()}",
        "python": sys.version.split()[0],
        "git_sha": _git_sha(),
        "tool_versions": dict(tool_versions or {}),
    }


# Frozen campaign evidence. No privileged operation occurs in this module.
import hashlib
import time
from contextlib import contextmanager

# Operator ruling 2026-12-04: the measured child runs in its own sub-cgroup and the controller in another; foreign
# load is the container total minus those two. No allowance proportional to the child's own I/O.
IO_FLOOR_BYTES_PER_S = 1048576
DETECTOR_POLICY = {'cpu_percentage_points': 5, 'io_bytes_per_s': IO_FLOOR_BYTES_PER_S}
HARNESS_CGROUP = 'chilmesh-harness'
IDLE_SERVICE_ALLOWLIST = ()


def resolve_cgroup(cgroup_text, mountinfo):
    """Resolve cgroup v2 using the mount root (including delegated subtrees)."""
    path = next((s.split(':',2)[2] for s in cgroup_text.splitlines() if s.startswith('0::')), None)
    if path is None: raise ValueError('unavailable cgroup v2 membership')
    for line in mountinfo.splitlines():
        left, sep, right = line.partition(' - ')
        fields = left.split()
        if sep and right.split()[0] == 'cgroup2':
            root, mount = fields[3:5]
            if path == root or path.startswith(root.rstrip('/')+'/'):
                suffix = path[len(root):].lstrip('/')
                return path, str(Path(mount)/suffix)
    raise ValueError('unresolved cgroup mount')


def cgroup_snapshot(path):
    path = Path(path)
    result = dict(cgroup=str(path), memory_events=None, memory_peak_bytes=None, memory_peak_scope=None, missing={})
    try:
        result['memory_events'] = {k:int(v) for k,v in (line.split() for line in (path/'memory.events').read_text().splitlines())}
        if 'oom_kill' not in result['memory_events']: raise ValueError('oom_kill unavailable')
    except (OSError,ValueError) as exc:
        result['memory_events']=None;result['missing']['memory_events']=str(exc)
    try:
        result['memory_peak_bytes']=int((path/'memory.peak').read_text())
        result['memory_peak_scope']='cgroup lifetime; potentially shared, not child-only'
    except (OSError,ValueError) as exc:
        result['missing']['memory_peak_bytes']=str(exc)
        result['missing']['memory_peak_scope']='memory.peak unavailable'
    return result


def child_cgroup_snapshot(pid, *, previous=None, proc_root='/proc'):
    if previous and previous.get('cgroup'): return cgroup_snapshot(previous['cgroup'])
    try:
        root=Path(proc_root)/str(pid)
        _, mount=resolve_cgroup((root/'cgroup').read_text(),(root/'mountinfo').read_text())
        return cgroup_snapshot(mount)
    except (OSError,ValueError) as exc:
        return dict(cgroup=None,memory_events=None,memory_peak_bytes=None,memory_peak_scope=None,missing={'cgroup':str(exc)})


def allocation_mount(mount, scope):
    """The container's limits live on the scope cgroup; a harness leaf made by cgroups.setup has none of its own."""
    if mount and scope and Path(mount).name==HARNESS_CGROUP and Path(mount).parent==Path(scope): return scope
    return mount


def _scope_of(raw_mountinfo, mount):
    return load_scope_path(dict(raw_evidence={'mountinfo':raw_mountinfo},cgroup_mount=mount))


def host_identity(*, proc_root='/proc'):
    """Retain raw allocation facts; unavailable fields remain explicit nulls."""
    root=Path(proc_root);raw={};missing={}
    paths={'boot':root/'sys/kernel/random/boot_id','container':root/'self/cgroup','mountinfo':root/'self/mountinfo',
           'cpuinfo':root/'cpuinfo','meminfo':root/'meminfo'}
    for key,path in paths.items():
        try: raw[key]=path.read_text()
        except OSError as exc: raw[key]=None;missing[key]=str(exc)
    # Retain stable host facts only; free memory and CPU MHz change each run.
    if raw['cpuinfo'] is not None:
        raw['cpuinfo']='\n'.join(line for line in raw['cpuinfo'].splitlines() if line.startswith(('model name', 'Hardware', 'CPU architecture', 'CPU implementer', 'CPU part')))
    if raw['meminfo'] is not None:
        raw['meminfo']='\n'.join(line for line in raw['meminfo'].splitlines() if line.startswith('MemTotal:'))
    host_id=hashlib.sha256((raw['boot']+'\n'+raw['container']).encode()).hexdigest() if raw['boot'] and raw['container'] else None
    try: cgroup_path,mount=resolve_cgroup(raw['container'] or '', raw['mountinfo'] or '')
    except ValueError: cgroup_path=mount=None
    alloc=allocation_mount(mount,_scope_of(raw['mountinfo'],mount))
    # Keep only the cgroup mount lines: other mounts (overlay snapshots, bind mounts) change while a container
    # runs and are not part of the CPU/memory allocation.
    if raw['mountinfo'] is not None:
        raw['mountinfo']='\n'.join(line for line in raw['mountinfo'].splitlines() if ' - cgroup' in line)
    for key in ('cpu.max','cpuset.cpus.effective','memory.max','memory.high'):
        try: raw[key]=(Path(alloc)/key).read_text().strip() if alloc else None
        except OSError: raw[key]=None
        if raw[key] is None: missing[key]='allocation counter unavailable'
    try: affinity=sorted(os.sched_getaffinity(0))
    except AttributeError: affinity=None
    quota=raw['cpu.max'];available=None
    if affinity is not None and quota:
        q,period=quota.split();available=min(len(affinity),float(q)/float(period)) if q!='max' else len(affinity)
    model=next((line.split(':',1)[1].strip() for line in (raw['cpuinfo'] or '').splitlines() if line.startswith('model name')),None)
    if model is None:
        # arm64 /proc/cpuinfo has no "model name"; identify the core by implementer and part.
        ids={k:next((line.split(':',1)[1].strip() for line in (raw['cpuinfo'] or '').splitlines() if line.startswith(k)),None)
             for k in ('CPU implementer','CPU part')}
        if all(ids.values()): model=f"{platform.machine()} implementer {ids['CPU implementer']} part {ids['CPU part']}"
    ram=next((int(line.split()[1])*1024 for line in (raw['meminfo'] or '').splitlines() if line.startswith('MemTotal:')),None)
    return dict(host_id=host_id,cpu_model=model,logical_count=os.cpu_count(),affinity=affinity,available_cores=available,
                physical_ram_bytes=ram,kernel=platform.release(),os=platform.system(),cgroup_path=cgroup_path,cgroup_mount=mount,
                cpu_quota={'raw':quota} if quota else None,cpuset=raw['cpuset.cpus.effective'],
                memory_limits={'max':raw['memory.max'],'high':raw['memory.high']} if raw['memory.max'] else None,
                raw_evidence=raw,missing=missing)


@contextmanager
def host_lock(path):
    """An advisory host lock; all campaign controllers must share this path."""
    import fcntl
    path=Path(path);path.parent.mkdir(parents=True,exist_ok=True)
    with path.open('a+') as stream:
        try: fcntl.flock(stream,fcntl.LOCK_EX|fcntl.LOCK_NB)
        except BlockingIOError as exc: raise RuntimeError('overlapping benchmark campaign') from exc
        try: yield
        finally: fcntl.flock(stream,fcntl.LOCK_UN)


def load_scope_path(host):
    """Mount point of the cgroup2 mount whose root field is '/'; else the controller's own cgroup mount."""
    for line in ((host.get('raw_evidence') or {}).get('mountinfo') or '').splitlines():
        left, sep, right = line.partition(' - ')
        fields = left.split()
        if sep and right.split()[:1] == ['cgroup2'] and len(fields) > 4 and fields[3] == '/': return fields[4]
    return host.get('cgroup_mount')


def parse_io_stat(text):
    """io.stat text to {'maj:min': (rbytes, wbytes)}; absent keys count as zero."""
    out={}
    for line in text.splitlines():
        fields=line.split()
        if not fields: continue
        kv=dict(t.split('=',1) for t in fields[1:] if '=' in t)
        out[fields[0]]=(int(kv.get('rbytes',0)),int(kv.get('wbytes',0)))
    return out


def _parent_disk(dev, sys_root='/sys'):
    """MAJ:MIN of the whole disk holding partition `dev`, or None when `dev` is not a partition."""
    try:
        node=(Path(sys_root)/'dev'/'block'/dev).resolve()
        if not (node/'partition').exists(): return None
        return (node.parent/'dev').read_text().strip()
    except OSError: return None


def resolve_io_device(work_path, mountinfo, io_stat, *, stat_dev=None, sys_root='/sys'):
    """Pick the ONE block layer whose io.stat row is counted: the device under the measured work directory.

    Stacked block devices (a loop device on a loop device, as on Codespaces) each count the same read in
    io.stat, so summing rows overstates I/O. The device that holds the filesystem of the work directory is the
    layer whose bytes match the processes' own /proc/<pid>/io. Resolution order: the directory's st_dev, then
    the major:minor of the longest mount point that contains it, then (for a partition) its parent whole disk
    through sysfs, since io.stat lists only whole disks. Returns (device, evidence); device is None
    when the result is not a row of io.stat (ambiguous), and the load verdict is then unknown.
    """
    rows=parse_io_stat(io_stat or '')
    path=os.path.realpath(work_path);evidence=dict(work_path=path,candidates=sorted(rows),source=None,mountinfo_line=None)
    if stat_dev is None:
        try: dev=os.stat(path).st_dev;stat_dev=f'{os.major(dev)}:{os.minor(dev)}'
        except OSError: stat_dev=None
    if stat_dev in rows: evidence['source']='st_dev';return stat_dev,evidence
    best=None
    for line in (mountinfo or '').splitlines():
        fields=line.split(' - ')[0].split()
        if len(fields)<5: continue
        mount=fields[4]
        if path==mount or path.startswith(mount.rstrip('/')+'/'):
            if best is None or len(mount)>=len(best[0]): best=(mount,fields[2],line)
    if best and best[1] in rows:
        evidence.update(source='mountinfo',mountinfo_line=best[2]);return best[1],evidence
    for cand in (stat_dev, best and best[1]):
        parent=_parent_disk(cand,sys_root) if cand else None
        if parent and parent in rows:
            evidence.update(source='parent-disk',partition=cand,mountinfo_line=best[2] if best else None);return parent,evidence
    evidence['reason']=f'work directory device {stat_dev or best and best[1]} is not an io.stat row'
    return None,evidence


def foreign_disk_reasons(paths, io_device, *, scope=None, repo_path=REPO_ROOT, proc_root='/proc', sys_root='/sys',
                         stat_dev=lambda path: os.stat(path).st_dev):
    """Say why each path is not on the disk that the load check counts; empty when all of them are.

    The load check counts one device: the one under the repo folder. A path passes when it has the same
    st_dev as the repo folder (bind mounts of one host disk do), or when it resolves to the counted device
    (another partition of the same disk). Anything else could be read by a neighbour without being seen.
    """
    repo=stat_dev(repo_path);reasons=[]
    try: mountinfo=(Path(proc_root)/'self/mountinfo').read_text()
    except OSError: mountinfo=''
    try: io_stat=(Path(scope)/'io.stat').read_text() if scope else ''
    except OSError: io_stat=''
    for path in sorted({str(p) for p in paths}):
        try: dev=stat_dev(path)
        except OSError as exc: reasons.append(f'measured input unreadable: {exc}');continue
        if dev==repo: continue
        name=f'{os.major(dev)}:{os.minor(dev)}'
        found,_=resolve_io_device(path,mountinfo,io_stat,stat_dev=name,sys_root=sys_root)
        if io_device is None or found!=io_device:
            reasons.append(f'{path} is on device {name}, but the load check counts only the disk of the repo folder '
                           f'({io_device or f"{os.major(repo)}:{os.minor(repo)}"}); put both on one disk')
    return reasons


def _io_counters(path, io_device=None):
    """io.stat of one cgroup: (read_bytes, write_bytes, raw_text, missing)."""
    rb=wb=text=None;missing=[]
    try:
        text=(Path(path)/'io.stat').read_text()
        if io_device is None: missing.append('io.stat: block layer unresolved')
        else:
            # An idle device may be absent from io.stat until its first I/O: that is zero, not unknown.
            rb,wb=parse_io_stat(text).get(io_device,(0,0))
    except (OSError,ValueError) as exc: missing.append(f'io.stat: {exc!r}')
    return rb,wb,text,missing


def _cpu_counters(path):
    """cpu.stat of one cgroup: (cpu_s, raw_text, missing)."""
    cpu=text=None;missing=[]
    try:
        text=(Path(path)/'cpu.stat').read_text()
        cpu=int(next(l.split()[1] for l in text.splitlines() if l.startswith('usage_usec')))/1e6
    except (OSError,ValueError,StopIteration,IndexError) as exc: cpu=None;missing.append(f'cpu.stat: {exc!r}')
    return cpu,text,missing


def read_counter_set(scope, buckets, io_device=None, clock=time.perf_counter):
    """Read root and bucket counters back to back: every io.stat, then every cpu.stat, nothing else.

    Returns (root_counters, {name: bucket_counters}, span_s). The child counter is then read microseconds
    after the root counter, not after a /proc scan, so the child-versus-root skew is bounded by rate x span_s.
    """
    buckets=dict(buckets or {});start=clock()
    io={None:_io_counters(scope,io_device)};io.update({n:_io_counters(p,io_device) for n,p in buckets.items()})
    # Evidence only: a second root read bounds the read lag. Every judgement uses the first root read.
    r2=_io_counters(scope,io_device)
    recheck=None if None in (r2[0],r2[1],io[None][0],io[None][1]) else (r2[0]+r2[1])-(io[None][0]+io[None][1])
    cpu={None:_cpu_counters(scope)};cpu.update({n:_cpu_counters(p) for n,p in buckets.items()})
    span=clock()-start
    def merged(name):
        rb,wb,itext,imiss=io[name];c,ctext,cmiss=cpu[name]
        return rb,wb,itext,c,ctext,cmiss+imiss
    rb,wb,itext,c,ctext,missing=merged(None)
    root=dict(cgroup_cpu_s=c,cgroup_io_read_bytes=rb,cgroup_io_write_bytes=wb,cgroup_cpu_stat=ctext,cgroup_io_stat=itext,io_device=io_device,root_io_recheck_delta_bytes=recheck,missing=missing)
    out={}
    for n,p in buckets.items():
        rb,wb,_,c,_,missing=merged(n)
        out[n]=dict(path=str(p),cpu_s=c,io_read_bytes=rb,io_write_bytes=wb,missing=missing)
    return root,out,span


def cgroup_load_counters(path, io_device=None):
    """Container-cgroup CPU total and ONE block layer's I/O (hierarchical, include exited processes)."""
    return read_counter_set(path,None,io_device)[0]


def bucket_counters(path, io_device=None):
    """One sub-cgroup's CPU and I/O totals (the same single block layer as the root)."""
    c=cgroup_load_counters(path,io_device)
    return dict(path=str(path),cpu_s=c['cgroup_cpu_s'],io_read_bytes=c['cgroup_io_read_bytes'],io_write_bytes=c['cgroup_io_write_bytes'],missing=c['missing'])


class SnapshotReader:
    """load_snapshot with the I/O layer resolved once, a host probe that re-reads only volatile files.

    buckets: {'child': path, 'harness': path, 'system': path}; read after the root, in that fixed order.
    """
    tick=None  # called between two processes of the scan, so that the caller can keep its own schedule

    def __init__(self, *, work_path=REPO_ROOT, proc_root='/proc', host_probe=None, buckets=None):
        self.work_path,self.proc_root=work_path,Path(proc_root);self.io_device=None;self.io_evidence=None;self.buckets=buckets
        self.host_probe=host_probe or CachedHostProbe(proc_root=proc_root)

    def resolve(self):
        """Resolve the load scope and the one counted block layer once; returns (host, scope)."""
        host=self.host_probe();scope=load_scope_path(host)
        if self.io_evidence is None and scope:
            try:
                mountinfo=(self.proc_root/'self/mountinfo').read_text();io_stat=(Path(scope)/'io.stat').read_text()
                self.io_device,self.io_evidence=resolve_io_device(self.work_path,mountinfo,io_stat)
            except OSError as exc: self.io_evidence=dict(reason=repr(exc))
        return host,scope

    def __call__(self):
        t0=time.perf_counter()
        host,scope=self.resolve()
        snap=load_snapshot(proc_root=self.proc_root,host_probe=lambda:host,io_device=self.io_device,buckets=self.buckets,tick=self.tick)
        snap['io_device_evidence']=self.io_evidence
        snap['observation_span_s']=time.perf_counter()-t0
        return snap


class CachedHostProbe:
    """host_identity once; later calls re-read only boot id, cgroup membership and the allocation files."""
    VOLATILE=('cpu.max','cpuset.cpus.effective','memory.max','memory.high')

    def __init__(self, *, proc_root='/proc'):
        self.proc_root=Path(proc_root);self.base=None

    def __call__(self):
        if self.base is None: self.base=host_identity(proc_root=self.proc_root);return self.base
        host=dict(self.base);raw=dict(host['raw_evidence']);root=self.proc_root
        for key,path in (('boot',root/'sys/kernel/random/boot_id'),('container',root/'self/cgroup')):
            try: raw[key]=path.read_text()
            except OSError: raw[key]=None
        mount=host['cgroup_mount']
        # Cached from the first call: raw mountinfo there keeps the cgroup2 lines needed to find the scope.
        mount=allocation_mount(mount,load_scope_path(host))
        for key in self.VOLATILE:
            try: raw[key]=(Path(mount)/key).read_text().strip() if mount else None
            except OSError: raw[key]=None
        host['raw_evidence']=raw
        host['host_id']=hashlib.sha256((raw['boot']+'\n'+raw['container']).encode()).hexdigest() if raw['boot'] and raw['container'] else None
        quota=raw['cpu.max'];host['cpu_quota']={'raw':quota} if quota else None;host['cpuset']=raw['cpuset.cpus.effective']
        host['memory_limits']={'max':raw['memory.max'],'high':raw['memory.high']} if raw['memory.max'] else None
        return host


def read_process_cpu(entry, tail, hz):
    """Whole-process CPU seconds and its source: schedstat run time (ns), else tick-rounded stat."""
    try:
        if int(tail[17])==1: ns=int((entry/'schedstat').read_text().split()[0])
        else: ns=sum(int((t/'schedstat').read_text().split()[0]) for t in (entry/'task').iterdir())
        return ns/1e9,'schedstat'
    except (OSError,ValueError,IndexError): return (int(tail[11])+int(tail[12]))/hz,'stat'


def load_snapshot(*, proc_root='/proc', host_probe=host_identity, clock=time.perf_counter, cgroup_root=None, io_device=None, buckets=None, tick=None):
    root=Path(proc_root);host=host_probe();missing=[]
    result=dict(monotonic_s=clock(),host_id=host['host_id'],allocation={k:host[k] for k in ('affinity','cpu_quota','cpuset','memory_limits')},
                processes={},inventory_races=[],buckets={},counter_read_span_s=None,complete=True,missing=missing)
    scope=cgroup_root or load_scope_path(host);result['scope_path']=str(scope) if scope else None
    if scope:
        # Counters first and back to back, before the /proc scan (which takes milliseconds).
        counters,bucket_set,span=read_counter_set(scope,buckets,io_device,clock)
        missing.extend(counters.pop('missing'));result.update(counters);result.update(buckets=bucket_set,counter_read_span_s=span)
        for name,b in bucket_set.items(): missing.extend(f'{name} bucket {m}' for m in b['missing'])
    else:
        result.update(cgroup_cpu_s=None,cgroup_io_read_bytes=None,cgroup_io_write_bytes=None,io_device=io_device);missing.append('load scope cgroup unresolved')
    for key,file in (('proc_stat','stat'),('loadavg','loadavg'),('diskstats','diskstats')):
        try: result[key]=(root/file).read_text()
        except OSError as exc: result[key]=None;missing.append(str(exc))
    hz=os.sysconf('SC_CLK_TCK')
    try:
        values=list(map(int,result['proc_stat'].splitlines()[0].split()[1:9]))
        result['system_cpu_s']=sum(values[i] for i in (0,1,2,5,6,7))/hz
        # Keep raw diskstats. Per-process accounting below is the attribution
        # source; aggregate disk evidence is checked for unexplained activity.
        rows=[f for f in (line.split() for line in result['diskstats'].splitlines()) if len(f)>=14]
        names={f[2] for f in rows}
        # Whole devices only: a partition row repeats the sectors of its parent device.
        def partition(name):
            base=name.rstrip('0123456789')
            return base!=name and (base in names or (base.endswith('p') and base[:-1] in names))
        result['system_io_bytes']=sum((int(f[5])+int(f[9]))*512 for f in rows if not partition(f[2]))
    except (TypeError,ValueError,IndexError): missing.append('unreadable system accounting')
    try: entries=list(root.iterdir())
    except OSError: entries=[];missing.append('process inventory unavailable')
    for entry in entries:
        if not entry.name.isdigit(): continue
        if tick is not None: tick()
        try:
            stat=(entry/'stat').read_text();tail=stat[stat.rfind(')')+2:].split()
            io={k:int(v) for k,v in (line.split(':') for line in (entry/'io').read_text().splitlines())}
            cpu_s,cpu_source=read_process_cpu(entry,tail,hz)
            result['processes'][entry.name]=dict(name=stat[stat.find('(')+1:stat.rfind(')')],starttime=int(tail[19]),
                                                cpu_s=cpu_s,cpu_source=cpu_source,io_bytes=io['read_bytes']+io['write_bytes'],
                                                read_bytes=io['read_bytes'],write_bytes=io['write_bytes'])
        except (FileNotFoundError,ProcessLookupError): result['inventory_races'].append(entry.name)
        except (OSError,ValueError,IndexError,KeyError) as exc: missing.append(f'process {entry.name}: {exc}')
    result['complete']=not missing and host['host_id'] is not None and not host.get('missing')
    return result


CPU_BURST_S=.002


def group_bursts(samples):
    """samples: [(t_s, foreign_io_bytes, foreign_cpu_s)] per interval -> maximal active runs."""
    bursts,cur=[],None
    for t,io,cpu in samples:
        if io>0 or cpu>CPU_BURST_S:
            if cur is None: cur=dict(start_s=t,end_s=t,io_bytes=0,cpu_s=0.)
            cur['end_s']=t;cur['io_bytes']+=io;cur['cpu_s']+=cpu
        elif cur is not None: bursts.append(cur);cur=None
    if cur is not None: bursts.append(cur)
    return bursts


def settle(seconds, scope, buckets, io_device, *, clock=time.perf_counter, sleep=time.sleep):
    """Wait `seconds` after a cache reset, reading only the root and bucket io.stat / cpu.stat files.

    buckets needs 'harness' and 'system'. foreign = root - harness. Returns None when seconds <= 0.
    """
    if seconds<=0: return None
    use=dict(harness=buckets['harness'],system=buckets['system'])
    def read():
        root,b,_=read_counter_set(scope,use,io_device,clock)
        tot=lambda r,w: (r or 0)+(w or 0)
        return (tot(root['cgroup_io_read_bytes'],root['cgroup_io_write_bytes']),root['cgroup_cpu_s'] or 0.,
                tot(b['harness']['io_read_bytes'],b['harness']['io_write_bytes']),b['harness']['cpu_s'] or 0.,
                tot(b['system']['io_read_bytes'],b['system']['io_write_bytes']))
    start=clock();prev=read();samples=[];polls=1;sys0=prev[4]
    while clock()-start<seconds:
        sleep(max(0,min(.100,seconds-(clock()-start))));cur=read();polls+=1
        samples.append((clock()-start,(cur[0]-prev[0])-(cur[2]-prev[2]),(cur[1]-prev[1])-(cur[3]-prev[3])));prev=cur
    io_max=cpu_max=0.
    for i,(t,_,_) in enumerate(samples):
        j=i
        while j>0 and t-samples[j][0]<1-1e-9: j-=1
        span=t-samples[j][0]
        if span>=1-1e-9:
            io_max=max(io_max,sum(x[1] for x in samples[j+1:i+1])/span);cpu_max=max(cpu_max,sum(x[2] for x in samples[j+1:i+1])/span)
    return dict(required_s=seconds,start_s=start,end_s=clock(),polls=polls,foreign_io_bytes=sum(x[1] for x in samples),
                foreign_cpu_s=sum(x[2] for x in samples),system_io_bytes=prev[4]-sys0,max_1s_io_bytes_per_s=io_max,
                max_1s_cpu_cores=cpu_max,bursts=group_bursts(samples))


# Nominal interval is 0.100 s; a real sleep overshoots by a few ms. Operator ruling 2026-11-12.
LOAD_CADENCE_TOLERANCE_S=.150


def _bucket_total(first, last, name):
    a,b=((o.get('buckets') or {}).get(name) for o in (first,last))
    keys=('cpu_s','io_read_bytes','io_write_bytes')
    if not a or not b or any(a.get(k) is None or b.get(k) is None for k in keys): return None
    return {k:b[k]-a[k] for k in keys}


def evaluate_load(observations, *, launch_s, host_id, allocation, allowlist=IDLE_SERVICE_ALLOWLIST,
                  allowed_pids=(), child_cgroup=None, require_child_cgroup=False, layout=None, spawn_s=None):
    """Judge load charged to the container cgroup: foreign = scope total - harness cgroup - child cgroup.

    VM-wide counters are recorded as non-gating context. Per-process spikes are non-gating evidence (operator ruling 2026-12-04).
    """
    observations=list(observations);unknown=[];contaminated=[]
    before=[o for o in observations if o['monotonic_s']<=launch_s]
    if not before or launch_s-before[0]['monotonic_s'] < 1-1e-9: unknown.append('missing one-second baseline')
    if not observations: unknown.append('missing observations')
    for o in observations:
        if not o.get('complete') or not all(o.get(k) is not None for k in ('loadavg','processes','cgroup_cpu_s','cgroup_io_read_bytes','cgroup_io_write_bytes','scope_path')): unknown.append('unavailable load accounting')
        if o.get('host_id')!=host_id or o.get('allocation')!=allocation: contaminated.append('host/allocation drift')
    scopes={o.get('scope_path') for o in observations}
    scope_path=next(iter(scopes)) if len(scopes)==1 else None
    if len(scopes)>1: unknown.append('load scope changed')
    if require_child_cgroup:
        if not child_cgroup or not observations or any(((o.get('buckets') or {}).get('child') or {}).get('path')!=child_cgroup for o in observations):
            unknown.append('measured child not in its cgroup')
    devices={o.get('io_device') for o in observations}
    if len(devices)>1: unknown.append('I/O block layer changed')
    io_device=next(iter(devices)) if len(devices)==1 else None
    io_evidence=next((o['io_device_evidence'] for o in observations if o.get('io_device_evidence')),None)
    sources=sorted({p.get('cpu_source') or 'stat' for o in observations for p in o['processes'].values()})
    allowed={str(i) for i in allowed_pids};window=[];events=[];pid_hits=[];vm_cpu=vm_io=None
    io_windows=0;cpu_max=io_max=0.;io_worst=None;launch_interval=None
    for a,b in zip(observations,observations[1:]):
        # A PID that fails inventory in two consecutive observations is not an exit race.
        if set(a.get('inventory_races') or ()) & set(b.get('inventory_races') or ()): unknown.append('process accounting unavailable')
        dt=b['monotonic_s']-a['monotonic_s']
        limit=LOAD_CADENCE_TOLERANCE_S
        # The one interval holding process creation: the controller is blocked in Popen (operator ruling 2026-12-04).
        if spawn_s is not None and a['monotonic_s']<=launch_s and b['monotonic_s']>=spawn_s and spawn_s>=launch_s:
            limit=min(.500,limit+(spawn_s-launch_s));launch_interval=dt
        if dt<=0 or dt>limit+1e-8: unknown.append('load cadence gap');continue
        def event(pid,p,kind): events.append(dict(pid=pid,name=p['name'],kind=kind,monotonic_s=b['monotonic_s'],cpu_s=p['cpu_s'],read_bytes=p.get('read_bytes'),write_bytes=p.get('write_bytes')))
        for pid,p in b['processes'].items():
            if pid in allowed: continue
            old=a['processes'].get(pid)
            if not old or old['starttime']!=p['starttime']: event(pid,p,'new');continue
            if old.get('cpu_source')!=p.get('cpu_source'): unknown.append('cpu source changed');continue
            cpu=p['cpu_s']-old['cpu_s'];io=p['io_bytes']-old['io_bytes']
            if cpu<0 or io<0: unknown.append('accounting counter reset');continue
            if p['name'] in allowlist: continue
            if cpu/dt > .05+1e-9 or io/dt > 1048576+1e-6: pid_hits.append(dict(pid=pid,name=p['name'],monotonic_s=b['monotonic_s'],cpu_cores=cpu/dt,io_bytes_per_s=io/dt))
        for pid in set(a['processes'])-set(b['processes']):
            if pid not in allowed: event(pid,a['processes'][pid],'exited')
        keys=('cgroup_cpu_s','cgroup_io_read_bytes','cgroup_io_write_bytes')
        if any(o.get(k) is None for o in (a,b) for k in keys): continue
        ba,bb=a.get('buckets') or {},b.get('buckets') or {}
        sub=('cpu_s','io_read_bytes','io_write_bytes')
        if not all(n in ba and n in bb and all(x[n].get(k) is not None for x in (ba,bb) for k in sub) for n in ('child','harness')):
            unknown.append('cgroup bucket accounting unavailable');continue
        if any(ba[n].get('path')!=bb[n].get('path') for n in ('child','harness')):
            unknown.append('cgroup bucket path changed');continue
        dc=b['cgroup_cpu_s']-a['cgroup_cpu_s'];dr=b['cgroup_io_read_bytes']-a['cgroup_io_read_bytes'];dw=b['cgroup_io_write_bytes']-a['cgroup_io_write_bytes']
        d={n:[bb[n][k]-ba[n][k] for k in sub] for n in ('child','harness')}
        if min([dc,dr,dw]+d['child']+d['harness'])<0: unknown.append('accounting counter reset');continue
        f_cpu=dc-d['harness'][0]-d['child'][0]
        f_io=(dr-d['harness'][1]-d['child'][1])+(dw-d['harness'][2]-d['child'][2])
        window.append((dt,f_cpu,f_io))
        while sum(w[0] for w in window[1:])>=1: window.pop(0)
        span=sum(w[0] for w in window)
        if span>=1-1e-9:
            cpu_rate=sum(w[1] for w in window)/span;io_rate=sum(w[2] for w in window)/span
            io_windows+=1;cpu_max=max(cpu_max,cpu_rate);io_max=max(io_max,io_rate)
            if io_worst is None or io_rate>io_worst['foreign_bytes_per_s']: io_worst=dict(foreign_bytes_per_s=io_rate,monotonic_s=b['monotonic_s'])
            if cpu_rate > .05+1e-9: contaminated.append('foreign cgroup CPU')
            if io_rate > IO_FLOOR_BYTES_PER_S+1e-6: contaminated.append('foreign cgroup I/O')
            if cpu_rate < -.05 or io_rate < -IO_FLOOR_BYTES_PER_S: unknown.append('bucket counters exceed scope total')
        if all(o.get(k) is not None for o in (a,b) for k in ('system_cpu_s','system_io_bytes')):
            c=(b['system_cpu_s']-a['system_cpu_s']-dc)/dt;i=(b['system_io_bytes']-a['system_io_bytes']-dr-dw)/dt
            vm_cpu=c if vm_cpu is None else max(vm_cpu,c);vm_io=i if vm_io is None else max(vm_io,i)
    first,last=(observations[0],observations[-1]) if observations else ({},{})
    first_buckets=first.get('buckets') or {}
    def path_of(name): return (first_buckets.get(name) or {}).get('path')
    spans=[o['counter_read_span_s'] for o in observations if o.get('counter_read_span_s') is not None]
    totals=[_bucket_total(first,last,n) for n in ('child','harness','system')]
    root_total=None if any(first.get(k) is None or last.get(k) is None for k in ('cgroup_cpu_s','cgroup_io_read_bytes','cgroup_io_write_bytes')) else dict(
        cpu_s=last['cgroup_cpu_s']-first['cgroup_cpu_s'],io_read_bytes=last['cgroup_io_read_bytes']-first['cgroup_io_read_bytes'],io_write_bytes=last['cgroup_io_write_bytes']-first['cgroup_io_write_bytes'])
    unattributed=None if root_total is None or any(t is None for t in totals) else {k:root_total[k]-sum(t[k] for t in totals) for k in root_total}
    obs_spans=[o['observation_span_s'] for o in observations if o.get('observation_span_s') is not None]
    rechecks=[o['root_io_recheck_delta_bytes'] for o in observations if o.get('root_io_recheck_delta_bytes') is not None]
    attribution=dict(mode='nested-cgroup',root_io_recheck_delta_bytes_max=max(rechecks) if rechecks else None,observation_span_s_max=max(obs_spans) if obs_spans else None,rule='foreign = scope total - harness cgroup - child cgroup, trailing 1 s',
                     child=path_of('child'),harness=path_of('harness'),system=path_of('system'),controllers=['io','memory'],
                     reused_existing_layout=(layout or {}).get('reused_existing'),
                     foreign_cpu_cores_max=cpu_max,foreign_io_bytes_per_s_max=io_max,worst_io_window=io_worst,
                     child_total=_bucket_total(first,last,'child'),system_total=_bucket_total(first,last,'system'),
                     harness_total=_bucket_total(first,last,'harness'),windows=io_windows,
                     launch_interval_s=launch_interval,launch_blocked_s=None if spawn_s is None else spawn_s-launch_s,
                     inventory_races=sum(len(o.get('inventory_races') or ()) for o in observations),
                     counter_read_span_s_max=max(spans,default=None),unattributed_total=unattributed,
                     per_pid_hits=dict(gating=False,rule='one foreign PID above 0.05 core or 1 MiB/s in one 0.1 s interval',count=len(pid_hits),
                                       max_cpu_cores=max([h['cpu_cores'] for h in pid_hits],default=0.),max_io_bytes_per_s=max([h['io_bytes_per_s'] for h in pid_hits],default=0.),events=pid_hits))
    return dict(pre_run_s=launch_s-before[0]['monotonic_s'] if before else 0,interval_s=.100,observations=observations,
                allowlist=list(allowlist),detector_policy=dict(DETECTOR_POLICY),host_id=host_id,allocation=allocation,
                scope=dict(source='cgroup-v2',path=scope_path,hierarchical=True,statement='container cgroup only; activity elsewhere on the VM is not evaluated',
                           io_device=io_device,io_device_evidence=io_evidence,cpu_sources=sources,attribution=attribution,
                           io_statement='I/O is counted on one block layer (the device under the work directory); stacked devices each count the same read'),
                unjudged_intervals=0,foreign_process_events=events,
                vm_context=dict(gating=False,cpu_cores_outside_scope_max=vm_cpu,io_bytes_per_s_outside_scope_max=vm_io,
                                note='VM-wide /proc/stat and /proc/diskstats; stacked devices are double-counted'),
                verdict='contaminated' if contaminated else ('unknown' if unknown else 'clean'),reasons=sorted(set(contaminated+unknown)))


class LoadObserver:
    def __init__(self, *, reader=None, clock=time.perf_counter, sleep=time.sleep):
        self.reader,self.clock,self.sleep=reader or SnapshotReader(),clock,sleep
        self.observations=[];self.next_s=None;self.closed=False

    def final(self):
        """One unconditional observation, taken right after the child is reaped; later polls do nothing."""
        if self.closed: return
        self.observations.append(self.reader());self.closed=True

    def poll(self):
        if self.closed: return
        now=self.clock()
        if self.next_s is None or now>=self.next_s-1e-9:
            self.observations.append(self.reader())
            # Anchored schedule: a late poll shortens the next interval instead of shifting every later one.
            self.next_s=now+.100 if self.next_s is None else max(self.next_s+.100,now+.050)

    def baseline(self):
        """Poll every 0.1 s until the span from the first observation is strictly more than 1 s, plus one more poll."""
        self.poll();first=self.observations[-1]['monotonic_s']
        while self.clock()-first <= 1:
            self.sleep(max(0,min(.100,self.next_s-self.clock())) or .001);self.poll()
        self.sleep(max(0,self.next_s-self.clock()));self.poll()
        return self.observations
