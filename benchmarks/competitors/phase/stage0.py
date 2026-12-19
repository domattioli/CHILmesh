"""Stage 0: why adcircpy's open() time does not scale with mesh size.

Runs ``adapters/adcircpy_stage0.py`` in subprocesses (GPL isolation) on the
synthetic fixtures, pinned to one core with BLAS/OMP threads = 1:

E1  first open() vs opens 2-6 of the same mesh in one process (3 processes)
E2  fresh process (1 open each, 5 processes) vs warm (E1 opens 2-6)
E3  mesh order rotated in one process (3 rotations)
E4  cProfile of the first and a later open, top 15 by cumulative time
E5  forced materialisation (canonical arrays) after open, re-timed, then open again
E6  syscalls and read bytes inside exactly one open() (strace between markers),
    plus /proc/self/io deltas
E7  title-line token count (0..8 tokens) with crs=None vs crs=False
"""
from __future__ import annotations

import json
import os
import re
import shutil
import statistics
import subprocess
import tempfile
from collections import Counter
from pathlib import Path

from . import runner, synth

PROBE = runner.ADAPTERS / "adcircpy_stage0.py"


def _probe(python, args, *, core=None, strace_log=None, env=None):
    cmd = [python, "-W", "ignore", str(PROBE), *args]
    if strace_log:
        cmd = ["strace", "-f", "-qq", "-e", "trace=all", "-s", "64", "-o", str(strace_log), *cmd]
    e = dict(os.environ if env is None else env, **runner.THREADS, PYTHONHASHSEED="0")
    p = subprocess.run(cmd, capture_output=True, text=True, env=e)
    if p.returncode:
        raise RuntimeError(f"probe failed: {p.stderr[-800:]}")
    return json.loads(p.stdout.strip().splitlines()[-1])


def strace_window(log_path, k):
    """Count syscalls and read bytes strictly between the markers of open k."""
    start, end = f"STAGE0-OPEN-{k}-START", f"STAGE0-OPEN-{k}-END"
    inside, counts, read_bytes, opened = False, Counter(), 0, []
    for line in Path(log_path).read_text(errors="replace").splitlines():
        if start in line:
            inside = True
            continue
        if end in line:
            break
        if not inside:
            continue
        m = re.match(r"^\d+\s+(\w+)\((.*)\)\s+=\s+(-?\d+)", line)
        if not m:
            continue
        name, argstr, ret = m.group(1), m.group(2), int(m.group(3))
        counts[name] += 1
        if name in ("read", "pread64", "readv") and ret > 0:
            read_bytes += ret
        if name in ("openat", "open") and ret >= 0:
            opened.append(argstr.split(",")[1].strip() if "," in argstr else argstr)
    return dict(syscalls=dict(counts.most_common()), total=sum(counts.values()), read_bytes=read_bytes,
                files_opened=opened[:40], n_files_opened=len(opened))


def with_title(src, dst, title):
    data = Path(src).read_bytes()
    Path(dst).write_bytes(title.encode() + data[data.index(b"\n"):])
    return str(dst)


def run(fixtures_dir, out_dir, *, python, core=None, log=print):
    fixtures_dir, out_dir = Path(fixtures_dir), Path(out_dir)
    out_dir.mkdir(parents=True, exist_ok=True)
    if core is None:
        core = runner.choose_core()
    runner.pin(core)
    f = {n: str(fixtures_dir / f"{n}.14") for n in ("uniform_1k", "uniform_10k", "uniform_100k", "uniform_273k")}
    for name, path in f.items():
        if not Path(path).exists():
            synth.write(synth.BY_NAME[name], fixtures_dir)
    res = dict(core=core, python=python)

    log("E1 first vs later opens (same mesh, one process) ...")
    res["E1"] = {}
    for crs in ("none", "false"):
        for mesh in ("uniform_10k", "uniform_100k"):
            res["E1"][f"{mesh}|{crs}"] = [[o["open_ns"] for o in _probe(python, ["--mesh", f[mesh], "--repeat", "6", "--crs", crs])["opens"]]
                                          for _ in range(3)]
    log("E2 fresh processes ...")
    res["E2"] = {}
    for crs in ("none", "false"):
        res["E2"][f"uniform_100k|{crs}"] = [_probe(python, ["--mesh", f["uniform_100k"], "--crs", crs])["opens"][0]["open_ns"] for _ in range(5)]
    log("E3 rotated order ...")
    order = ["uniform_1k", "uniform_10k", "uniform_100k"]
    res["E3"] = []
    for r in range(3):
        rot = order[r:] + order[:r]
        out = _probe(python, [a for m in rot for a in ("--mesh", f[m])] + ["--crs", "none"])
        res["E3"].append([(o["mesh"], o["open_ns"], o["crs_total_ns"]) for o in out["opens"]])
    log("E4 cProfile first and third open ...")
    prof = _probe(python, ["--mesh", f["uniform_100k"], "--repeat", "3", "--crs", "none", "--profile", "0,2"])
    res["E4"] = {f"open{o['index']}": o.get("profile_top15") for o in prof["opens"] if o.get("profile_top15")}
    log("E5 materialisation ...")
    mat = _probe(python, ["--mesh", f["uniform_273k"], "--repeat", "3", "--crs", "none", "--materialize"])
    res["E5"] = [{k: o.get(k) for k in ("index", "open_ns", "materialise_ns", "rematerialise_ns", "crs_total_ns")} for o in mat["opens"]]
    res["E5_crs_false"] = [{k: o.get(k) for k in ("index", "open_ns", "materialise_ns", "rematerialise_ns")}
                           for o in _probe(python, ["--mesh", f["uniform_273k"], "--repeat", "3", "--crs", "false", "--materialize"])["opens"]]
    log("E6 syscalls ...")
    res["E6"] = {}
    if shutil.which("strace"):
        for crs in ("none", "false"):
            for mesh in ("uniform_10k", "uniform_100k"):
                with tempfile.TemporaryDirectory() as tmp:
                    logp = Path(tmp) / "strace.log"
                    out = _probe(python, ["--mesh", f[mesh], "--repeat", "2", "--crs", crs, "--marker"], strace_log=logp)
                    res["E6"][f"{mesh}|{crs}"] = dict(first=strace_window(logp, 0), second=strace_window(logp, 1),
                                                      proc_io=[o["io"] for o in out["opens"]],
                                                      open_ns_under_strace=[o["open_ns"] for o in out["opens"]])
    else:
        res["E6"]["note"] = "strace not installed; /proc/self/io only"
    res["E6_proc_io"] = {crs: [dict(io=o["io"], rusage=o["rusage"]) for o in _probe(python, ["--mesh", f["uniform_100k"], "--repeat", "2", "--crs", crs])["opens"]]
                         for crs in ("none", "false")}
    log("E7 title tokens ...")
    res["E7"] = {}
    titles = {0: "", 1: "alpha", 2: "alpha beta", 4: "alpha beta gamma delta",
              8: "alpha beta gamma delta epsilon zeta eta theta", "epsg-first": "EPSG:4326 alpha beta gamma"}
    with tempfile.TemporaryDirectory() as tmp:
        for key, title in titles.items():
            path = with_title(f["uniform_10k"], Path(tmp) / f"t{key}.14", title)
            for crs in ("none", "false"):
                out = _probe(python, ["--mesh", path, "--repeat", "3", "--crs", crs])
                res["E7"][f"{key}|{crs}"] = dict(open_ns=[o["open_ns"] for o in out["opens"]],
                                                 crs_calls=[[c["ns"] for c in o["crs_calls"]] for o in out["opens"]])
    res["versions"] = prof["versions"]
    res["import_ns"] = prof["import_ns"]
    (out_dir / "stage0.json").write_text(json.dumps(res, indent=1))
    md = markdown(res)
    (out_dir / "stage0.md").write_text(md)
    return res, md


def _ms(ns):
    return f"{ns / 1e6:.1f}"


def markdown(res):
    L = ["# Stage 0: adcircpy open() probe", "", f"Versions: {res['versions']}; pinned core {res['core']}; "
         f"import adcircpy {_ms(res['import_ns'])} ms (before any timer).", "",
         "## E1 first vs later open() in one process (ms; 3 processes each)", "",
         "| mesh / crs | open 1 | opens 2-6 median | per-process opens |", "|---|---:|---:|---|"]
    for key, runs in res["E1"].items():
        firsts = [r[0] for r in runs]
        later = [x for r in runs for x in r[1:]]
        L.append(f"| {key} | {_ms(statistics.median(firsts))} | {_ms(statistics.median(later))} | "
                 + "; ".join(",".join(_ms(x) for x in r) for r in runs) + " |")
    L += ["", "## E2 fresh process (1 open each) vs warm (E1 opens 2-6), ms", "", "| mesh / crs | fresh median | fresh all | warm median |", "|---|---:|---|---:|"]
    for key, vals in res["E2"].items():
        warm = [x for r in res["E1"].get(key, []) for x in r[1:]]
        L.append(f"| {key} | {_ms(statistics.median(vals))} | {', '.join(_ms(v) for v in vals)} | {_ms(statistics.median(warm)) if warm else '—'} |")
    L += ["", "## E3 rotated mesh order (crs=None), open ms (CRS-probe ms)", ""]
    for r, seq in enumerate(res["E3"]):
        L.append(f"- rotation {r}: " + " → ".join(f"{m} {_ms(t)} ({_ms(c)})" for m, t, c in seq))
    L += ["", "## E4 cProfile (uniform_100k, crs=None), top 15 by cumulative time", ""]
    for k, text in res["E4"].items():
        L += [f"### {k}", "", "```", "\n".join(l for l in text.splitlines() if l.strip())[:4000], "```", ""]
    L += ["## E5 forced materialisation (uniform_273k), ms", "", "| crs | open | open ms | materialise | re-materialise | CRS probe |", "|---|---:|---:|---:|---:|---:|"]
    for crs, rows in (("None", res["E5"]), ("False", res["E5_crs_false"])):
        for o in rows:
            L.append(f"| {crs} | {o['index'] + 1} | {_ms(o['open_ns'])} | {_ms(o['materialise_ns'])} | {_ms(o['rematerialise_ns'])} | "
                     f"{_ms(o['crs_total_ns']) if o.get('crs_total_ns') is not None else '—'} |")
    L += ["", "## E6 syscalls inside one open() (strace window between markers)", ""]
    if "note" in res["E6"]:
        L.append(res["E6"]["note"])
    else:
        L += ["| mesh / crs | open | syscalls | read() bytes | files opened | top syscalls |", "|---|---:|---:|---:|---:|---|"]
        for key, d in res["E6"].items():
            for which in ("first", "second"):
                w = d[which]
                top = ", ".join(f"{k} {v}" for k, v in list(w["syscalls"].items())[:6])
                L.append(f"| {key} | {which} | {w['total']} | {w['read_bytes']} | {w['n_files_opened']} | {top} |")
        sample = next(iter(res["E6"].values()))["first"]["files_opened"][:12]
        L += ["", f"Files opened during the first crs=None open (sample): {sample}"]
    L += ["", "/proc/self/io per open (uniform_100k):", ""]
    for crs, rows in res["E6_proc_io"].items():
        for i, r in enumerate(rows):
            L.append(f"- crs={crs} open {i + 1}: rchar {r['io'].get('rchar')}, syscr {r['io'].get('syscr')}, "
                     f"read_bytes {r['io'].get('read_bytes')}, minflt {r['rusage'].get('minflt')}, majflt {r['rusage'].get('majflt')}")
    L += ["", "## E7 title-line tokens (uniform_10k, 3 opens each), ms", "", "| title tokens | crs=None opens | CRS calls (ms each, open 1) | crs=False opens |", "|---|---|---|---|"]
    keys = sorted({k.split("|")[0] for k in res["E7"]}, key=str)
    for k in keys:
        n, fa = res["E7"][f"{k}|none"], res["E7"][f"{k}|false"]
        L.append(f"| {k} | {', '.join(_ms(x) for x in n['open_ns'])} | {', '.join(_ms(x) for x in n['crs_calls'][0]) or '—'} | "
                 f"{', '.join(_ms(x) for x in fa['open_ns'])} |")
    return "\n".join(L) + "\n"
