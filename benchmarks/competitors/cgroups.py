"""Privileged cgroup v2 layout for child attribution: harness, system and per-child sub-cgroups.

Only `python -m benchmarks.competitors.cgroups setup|teardown` writes; status and layout_status are read-only.
"""
from __future__ import annotations

import errno
import json
import os
import sys
import time
from pathlib import Path

SYSTEM = 'init'
HARNESS = 'chilmesh-harness'
CHILD_PREFIX = 'chilmesh-child-'
CONTROLLERS = ('io', 'memory')


def _read(path):
    try: return Path(path).read_text()
    except OSError: return None


def _pids(path):
    return (_read(path) or '').split()


def _own(proc_root, which):
    text=_read(Path(proc_root)/which/'cgroup') or ''
    return next((l.split(':',2)[2] for l in text.splitlines() if l.startswith('0::')),None)


def layout_status(root, *, proc_root='/proc') -> dict:
    root=Path(root);reasons=[]
    controllers=(_read(root/'cgroup.controllers') or '').split()
    sub=(_read(root/'cgroup.subtree_control') or '').split()
    for c in CONTROLLERS:
        if c not in controllers: reasons.append(f'controller {c} not available')
        if c not in sub: reasons.append(f'controller {c} not enabled in subtree_control')
    procs=_pids(root/'cgroup.procs')
    if procs: reasons.append('root cgroup holds processes')
    one,me=_own(proc_root,'1'),_own(proc_root,'self')
    if one=='/'+HARNESS: reasons.append('PID 1 is in the harness cgroup')
    if me!='/'+HARNESS: reasons.append('controller is not in the harness cgroup')
    harness=root/HARNESS
    for f in ('io.stat','cpu.stat','memory.events'):
        if _read(harness/f) is None: reasons.append(f'harness {f} unreadable')
    if not os.access(root,os.W_OK): reasons.append('root not writable')
    return dict(root=str(root),ready=not reasons,reasons=reasons,controllers_available=controllers,subtree_control=sub,
                root_process_count=len(procs),system=str(root/SYSTEM),harness=str(harness),self_cgroup=me,reused_existing=None)


def _move_all(src, dst):
    for _ in range(20):
        pids=_pids(src/'cgroup.procs')
        if not pids: return
        for pid in pids:
            try: (dst/'cgroup.procs').write_text(pid)
            except ProcessLookupError: pass
            except OSError as exc:
                if exc.errno not in (errno.ESRCH,): raise
    left=_pids(src/'cgroup.procs')
    if left: raise OSError(errno.EBUSY,f'{src} still holds {len(left)} processes')


def setup(root, *, proc_root='/proc') -> dict:
    root=Path(root)
    controllers=(_read(root/'cgroup.controllers') or '').split()
    missing=[c for c in CONTROLLERS if c not in controllers]
    if missing:
        st=layout_status(root,proc_root=proc_root);st['ready']=False;return st
    reused=False
    sub=(_read(root/'cgroup.subtree_control') or '').split()
    if all(c in sub for c in CONTROLLERS) and not _pids(root/'cgroup.procs'): reused=True
    else:
        (root/SYSTEM).mkdir(exist_ok=True)
        _move_all(root,root/SYSTEM)
        for _ in range(5):
            try: (root/'cgroup.subtree_control').write_text('+io +memory');break
            except OSError as exc:
                if exc.errno!=errno.EBUSY:
                    st=layout_status(root,proc_root=proc_root);st['reasons'].append(f'subtree_control: {exc}');st['ready']=False;return st
                _move_all(root,root/SYSTEM)
    (root/HARNESS).mkdir(exist_ok=True)
    for d in root.glob(CHILD_PREFIX+'*'):
        if not _pids(d/'cgroup.procs'):
            try: d.rmdir()
            except OSError: pass
    enter_harness(root)
    st=layout_status(root,proc_root=proc_root);st['reused_existing']=reused
    return st


def enter_harness(root) -> None:
    """Move this process into the harness cgroup; silent when the layout does not exist."""
    try: (Path(root)/HARNESS/'cgroup.procs').write_text(str(os.getpid()))
    except OSError: pass


def create_child(root, repeat_id) -> str:
    path=Path(root)/(CHILD_PREFIX+str(repeat_id)[:16])
    path.mkdir()
    return str(path)


def remove_child(path) -> dict:
    path=Path(path);error=None
    try:
        try:  # no O_CREAT: on a real cgroup the file exists (kernel 5.14+); elsewhere skip
            fd=os.open(path/'cgroup.kill',os.O_WRONLY)
            try: os.write(fd,b'1')
            finally: os.close(fd)
        except OSError: pass
        for _ in range(10):
            try: path.rmdir();return dict(removed=True,error=None)
            except OSError as exc:
                error=repr(exc)
                if exc.errno!=errno.EBUSY: break
                time.sleep(.01)
    except Exception as exc: error=repr(exc)
    return dict(removed=False,error=error)


def teardown(root) -> dict:
    root=Path(root)
    if not (root/SYSTEM).exists(): return dict(done=False,reason='layout was not ours (no init cgroup)')
    for d in root.glob(CHILD_PREFIX+'*'):
        try: d.rmdir()
        except OSError as exc: return dict(done=False,reason=f'children: {d.name}: {exc!r}')
    # A cgroup with controllers in subtree_control cannot hold processes, so the controllers go first.
    try: (root/'cgroup.subtree_control').write_text('-io -memory')
    except OSError as exc:
        busy=[p.name for p in root.iterdir() if p.is_dir() and (_read(p/'cgroup.subtree_control') or '').strip()]
        return dict(done=False,reason=f'controllers: {exc!r}; sub-cgroups with controllers: {busy}')
    try:
        for name in (SYSTEM,HARNESS):
            if (root/name).exists(): _move_all(root/name,root)
    except OSError as exc: return dict(done=False,reason=f'move: {exc!r}')
    for name in (HARNESS,SYSTEM):
        try: (root/name).rmdir()
        except FileNotFoundError: pass
        except OSError as exc: return dict(done=False,reason=f'remove: {name}: {exc!r}; pids {_pids(root/name/"cgroup.procs")}')
    return dict(done=True,reason='')


def main(argv=None):
    from .machine import host_identity, load_scope_path
    argv=list(sys.argv[1:] if argv is None else argv)
    if not argv or argv[0] not in ('setup','status','teardown'):
        print('usage: python -m benchmarks.competitors.cgroups setup|status|teardown',file=sys.stderr);return 2
    root=load_scope_path(host_identity())
    if not root: print('load scope unresolved',file=sys.stderr);return 1
    if argv[0]=='setup': out=setup(root);print('ready:',str(out['ready']).lower());print(json.dumps(out,sort_keys=True));return 0 if out['ready'] else 1
    if argv[0]=='status': out=layout_status(root);print(json.dumps(out,sort_keys=True));return 0 if out['ready'] else 1
    out=teardown(root);print(json.dumps(out));return 0 if out['done'] else 1


if __name__=='__main__':
    sys.exit(main())
