"""MODE=phase campaign: prepare fixtures, run fresh-process blocks, summarise.

Noise control
-------------
* Parent and children pinned to one core (``--core``, default the last allowed
  core); OMP/OPENBLAS/MKL/NUMEXPR threads = 1; PYTHONHASHSEED=0.
* A numpy-loop sentinel (cache-resident, min of 15 x ~0.1 ms loops) runs in the
  parent on the pinned core right before and after every attempt; drift over
  ``drift_limit`` (default 3%) drops the attempt, which is retried at once up to
  ``drift_retries`` times (default 2). Every attempt, dropped or not, is logged.
* Steal jiffies (whole machine and pinned core, /proc/stat) are logged per attempt.
* ``blocks`` fresh-process blocks per cell (default 7). Block 0 is a warm-up
  and is discarded; of blocks 1.., the first ``timed`` (default 5) accepted
  attempts per cell are used, so block 6 is a reserve for one dropped attempt.
* Cell order is reshuffled every block (seeded).
* Fixtures are staged on tmpfs (/dev/shm) when present: both tools read from
  memory-backed pages, so I/O is equal and not a disk measurement.
* A hash mismatch against the generator's expected hashes rejects the attempt;
  a cell with no accepted attempt is rejected.
"""
from __future__ import annotations

import hashlib
import json
import os
import platform
import random
import shutil
import subprocess
import sys
import time
from pathlib import Path

from . import synth

REPO = Path(__file__).resolve().parents[3]
ADAPTERS = REPO / "benchmarks" / "competitors" / "adapters"
THREADS = dict(OMP_NUM_THREADS="1", OPENBLAS_NUM_THREADS="1", MKL_NUM_THREADS="1", NUMEXPR_NUM_THREADS="1")
DRIFT_LIMIT = 0.03
IQR_LIMIT = 0.03

# tool id -> (interpreter env var, adapter, extra args, extra env)
TOOLS = {
    "adcircpy": ("CHILMESH_BENCH_PY_ADCIRCPY", "adcircpy_read.py", ["--phase", "--variant", "crs-none"], {}),
    "adcircpy-nocrs": ("CHILMESH_BENCH_PY_ADCIRCPY", "adcircpy_read.py", ["--phase", "--variant", "crs-false"], {}),
    "chilmesh-cpp": ("CHILMESH_PHASE_PY_CHILMESH", "chilmesh_phase.py", ["--variant", "cpp"], {"CHILMESH_BACKEND": "cpp"}),
    "chilmesh-python": ("CHILMESH_PHASE_PY_CHILMESH", "chilmesh_phase.py", ["--variant", "python"], {"CHILMESH_BACKEND": "python"}),
    "chilmesh-legacy": ("CHILMESH_PHASE_PY_CHILMESH", "chilmesh_phase.py", ["--variant", "legacy"], {"CHILMESH_BACKEND": "cpp"}),
}
DEFAULT_TOOLS = tuple(TOOLS)


class PhaseCampaignError(RuntimeError):
    pass


# ---------------------------------------------------------------- prepare ----

def default_staging():
    return Path("/dev/shm/chilmesh-phase") if Path("/dev/shm").is_dir() else None


def prepare(out_dir, *, meshes=None, tools=DEFAULT_TOOLS, staging=None, blocks=7, warmup=1, timed=5,
            seed=20261219, campaign_id=None, core=None, drift_limit=DRIFT_LIMIT, drift_retries=2):
    """Generate fixtures into ``staging`` (tmpfs by default), check them against
    the committed expected hashes and write ``campaign.json`` (mode=phase)."""
    out_dir = Path(out_dir)
    out_dir.mkdir(parents=True, exist_ok=True)
    staging = Path(staging) if staging else (default_staging() or out_dir / "fixtures")
    names = list(meshes) if meshes else [s.name for s in synth.SPECS]
    committed = synth.committed_expected()
    entries = []
    for name in names:
        entry = synth.write(synth.BY_NAME[name], staging)
        ref = committed.get(name)
        if ref is None or ref["file_sha256"] != entry["file_sha256"] or ref["expected"] != entry["expected"]:
            raise PhaseCampaignError(f"fixture {name} differs from committed fixtures_expected.json")
        entries.append(entry)
    unknown = [t for t in tools if t not in TOOLS]
    if unknown:
        raise PhaseCampaignError(f"unknown tools {unknown}")
    if not (blocks > warmup >= 0 and timed >= 1 and blocks - warmup >= timed):
        raise PhaseCampaignError("need blocks > warmup and blocks - warmup >= timed")
    manifest = dict(mode="phase", schema_version=1, campaign_id=campaign_id or f"phase-{time.strftime('%Y%m%d')}",
                    created_at=time.strftime("%Y-%m-%dT%H:%M:%SZ", time.gmtime()), tools=list(tools), meshes=entries,
                    blocks=blocks, warmup=warmup, timed=timed, seed=seed, core=core,
                    staging=str(staging), staging_fs=_fs_type(staging), drift_limit=drift_limit, drift_retries=drift_retries, iqr_limit=IQR_LIMIT,
                    thread_environment=THREADS, chilmesh_git_sha=_git_sha())
    path = out_dir / "campaign.json"
    path.write_text(json.dumps(manifest, indent=1, sort_keys=True))
    return manifest, path


def _fs_type(path):
    try:
        best = ("", "unknown")
        real = os.path.realpath(path)
        with open("/proc/mounts") as stream:
            for line in stream:
                parts = line.split()
                if real.startswith(parts[1]) and len(parts[1]) > len(best[0]):
                    best = (parts[1], parts[2])
        return best[1]
    except OSError:
        return "unknown"


def _git_sha():
    try:
        return subprocess.run(["git", "-C", str(REPO), "rev-parse", "HEAD"], capture_output=True, text=True).stdout.strip() or None
    except OSError:
        return None


# ------------------------------------------------------------ noise tools ----

_SENTINEL = []


def sentinel_ns(reps=15, inner=400):
    """Fixed numpy loop on a 128 KiB array (no allocation); min of ``reps`` (ns)."""
    import numpy as np
    if not _SENTINEL:
        _SENTINEL.append(np.arange(1 << 14, dtype=np.float64))
    a = _SENTINEL[0]
    best = None
    for _ in range(reps):
        t0 = time.perf_counter_ns()
        for _ in range(inner):
            a.sum()
        dt = time.perf_counter_ns() - t0
        best = dt if best is None else min(best, dt)
    return best


def steal_jiffies(core=None):
    """(total steal, pinned-core steal) from /proc/stat; None when unreadable."""
    try:
        total = per = None
        with open("/proc/stat") as stream:
            for line in stream:
                parts = line.split()
                if parts[0] == "cpu":
                    total = int(parts[8])
                elif core is not None and parts[0] == f"cpu{core}":
                    per = int(parts[8])
        return total, per
    except (OSError, IndexError, ValueError):
        return None, None


def pin(core):
    if core is None or not hasattr(os, "sched_setaffinity"):
        return None
    os.sched_setaffinity(0, {core})
    return core


def choose_core():
    if not hasattr(os, "sched_getaffinity"):
        return None
    return max(os.sched_getaffinity(0))


# ------------------------------------------------------------------- run ----

def interpreter(tool, environ=None):
    environ = os.environ if environ is None else environ
    var = TOOLS[tool][0]
    value = environ.get(var)
    if not value and var == "CHILMESH_PHASE_PY_CHILMESH":
        value = sys.executable
    return value


def child_command(tool, mesh, python):
    _, script, extra, _ = TOOLS[tool]
    return [python, str(ADAPTERS / script), "--mesh", mesh["path"], "--queries", mesh["queries_path"], *extra]


def child_env(tool, environ=None):
    env = dict(os.environ if environ is None else environ)
    env.update(THREADS)
    env.update(TOOLS[tool][3])
    env["PYTHONHASHSEED"] = "0"
    env["PYTHONPATH"] = str(REPO) + (os.pathsep + env["PYTHONPATH"] if env.get("PYTHONPATH") else "")
    if "CHILMESH_BACKEND" not in TOOLS[tool][3]:
        env.pop("CHILMESH_BACKEND", None)
    return env


def check_hashes(result, mesh):
    """Return (ok, mismatches). Queries are checked only when the tool produced them."""
    got = result.get("hashes") or {}
    want = mesh["expected"]
    bad = [k for k in ("nodes", "elements", "boundaries") if got.get(k) != want[k]]
    if "queries" in got and got["queries"] != want["queries"]:
        bad.append("queries")
    return not bad, bad


def schedule(manifest):
    """Per block, a seeded shuffle of every (tool, mesh) cell."""
    cells = [(t, m["name"]) for m in manifest["meshes"] for t in manifest["tools"]]
    out = []
    for block in range(manifest["blocks"]):
        order = list(cells)
        random.Random(manifest["seed"] * 1000 + block).shuffle(order)
        out.append(order)
    return out


def run_attempt(tool, mesh, block, index, *, core, timeout, environ=None, runner=subprocess.run, drift_limit=DRIFT_LIMIT):
    python = interpreter(tool, environ)
    cmd = child_command(tool, mesh, python)
    s0 = sentinel_ns()
    st0 = steal_jiffies(core)
    t0 = time.perf_counter_ns()
    try:
        proc = runner(cmd, env=child_env(tool, environ), capture_output=True, text=True, timeout=timeout, cwd=str(REPO))
        timed_out = False
    except subprocess.TimeoutExpired as exc:
        proc, timed_out = exc, True
    wall = time.perf_counter_ns() - t0
    st1 = steal_jiffies(core)
    s1 = sentinel_ns()
    drift = abs(s1 - s0) / s0 if s0 else None
    row = dict(tool=tool, mesh=mesh["name"], block=block, order_index=index, warmup=None, command=cmd,
               process_wall_ns=wall, sentinel_before_ns=s0, sentinel_after_ns=s1, sentinel_drift=drift,
               steal_jiffies=[(b - a) if a is not None and b is not None else None for a, b in zip(st0, st1)])
    if timed_out:
        row.update(status="timeout", reason=f"timeout after {timeout} s")
        return row
    row["returncode"] = proc.returncode
    row["stderr_tail"] = (proc.stderr or "")[-1500:]
    try:
        result = json.loads((proc.stdout or "").strip().splitlines()[-1])
    except (ValueError, IndexError):
        row.update(status="failed", reason=f"no JSON result (exit {proc.returncode})")
        return row
    row["result"] = result
    if result.get("status") != "ok":
        err = result.get("error", {})
        row.update(status="failed", reason=f"{err.get('phase')}: {err.get('type')}: {err.get('message')}")
        return row
    ok, bad = check_hashes(result, mesh)
    if not ok:
        row.update(status="rejected-hash", reason=f"hash mismatch: {bad}")
    elif drift is not None and drift > drift_limit:
        row.update(status="rejected-drift", reason=f"sentinel drift {drift:.3%} > {drift_limit:.0%}")
    else:
        row.update(status="ok")
    return row


def preflight(manifest, environ=None):
    """Read-only checks; returns (ready, facts)."""
    environ = os.environ if environ is None else environ
    reasons, facts = [], {}
    for tool in manifest["tools"]:
        py = interpreter(tool, environ)
        if not py or not os.access(py, os.X_OK):
            reasons.append(f"{tool}: set {TOOLS[tool][0]} to an executable interpreter")
        facts[f"python_{tool}"] = py
    for mesh in manifest["meshes"]:
        try:
            with open(mesh["path"], "rb") as stream:
                digest = hashlib.file_digest(stream, "sha256").hexdigest()
        except OSError as exc:
            reasons.append(f"{mesh['name']}: {exc}")
            continue
        if digest != mesh["file_sha256"]:
            reasons.append(f"{mesh['name']}: staged file SHA-256 changed")
    facts.update(cpu_count=os.cpu_count(), affinity=sorted(os.sched_getaffinity(0)) if hasattr(os, "sched_getaffinity") else None,
                 machine=platform.machine(), kernel=platform.release(), clear_refs=os.access("/proc/self/clear_refs", os.W_OK),
                 staging_fs=_fs_type(manifest["staging"]))
    return not reasons, dict(reasons=reasons, **facts)


def run(manifest, out_dir, *, timeout=1800.0, environ=None, runner=subprocess.run, log=print):
    out_dir = Path(out_dir)
    out_dir.mkdir(parents=True, exist_ok=True)
    attempts_path = out_dir / "attempts.jsonl"
    if attempts_path.exists():
        raise PhaseCampaignError(f"{attempts_path} exists; use a new --out")
    ready, facts = preflight(manifest, environ)
    (out_dir / "preflight.json").write_text(json.dumps(facts, indent=1, sort_keys=True))
    if not ready:
        raise PhaseCampaignError("; ".join(facts["reasons"]))
    core = manifest.get("core")
    core = choose_core() if core is None else core
    pin(core)
    meshes = {m["name"]: m for m in manifest["meshes"]}
    plan = schedule(manifest)
    host = dict(core=core, steal_start=steal_jiffies(core), loadavg=os.getloadavg(), **facts)
    (out_dir / "host.json").write_text(json.dumps(host, indent=1, sort_keys=True))
    total = sum(len(b) for b in plan)
    done = 0
    with open(attempts_path, "w") as sink:
        for block, order in enumerate(plan):
            for index, (tool, name) in enumerate(order):
                done += 1
                for retry in range(manifest.get("drift_retries", 0) + 1):
                    row = run_attempt(tool, meshes[name], block, index, core=core, timeout=timeout, environ=environ,
                                      runner=runner, drift_limit=manifest.get("drift_limit", DRIFT_LIMIT))
                    row.update(warmup=block < manifest["warmup"], campaign_id=manifest["campaign_id"], retry=retry)
                    sink.write(json.dumps(row, allow_nan=False) + "\n")
                    sink.flush()
                    log(f"[{done}/{total}] block {block} {tool:16s} {name:16s} {row['status']:14s} "
                        f"{row['process_wall_ns'] / 1e9:8.3f}s drift={row['sentinel_drift'] or 0:.2%}"
                        + (f" retry {retry}" if retry else "") + (f"  {row.get('reason')}" if row['status'] != 'ok' else ""))
                    if row["status"] != "rejected-drift":
                        break
    return attempts_path


# ----------------------------------------------------------------- report ----

def load_attempts(path):
    with open(path) as stream:
        return [json.loads(line) for line in stream if line.strip()]
