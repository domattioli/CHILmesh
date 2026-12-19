"""Summarise MODE=phase attempts: per-phase medians, IQR flags, t = a + b*N fits.

Data-ready = P1+P2+P3+P4 phase windows; query-ready = data-ready + P5 + P5q,
or "no equivalent" when a tool lacks P5/P5q. Fused phases are reported as
fused (their label and ``fused`` list); nothing is derived by subtraction.
Sub-phase detail comes from direct timestamp pairs recorded inside a phase.
"""
from __future__ import annotations

import json
import math
import statistics
from collections import defaultdict
from pathlib import Path

from benchmarks.competitors.protocol import DATA_READY, PHASES, QUERY_READY, validate_phase_record

METRICS = ("wall_ns", "user_s", "sys_s", "rss_baseline_kb", "rss_peak_kb", "rss_growth_kb", "minflt", "majflt",
           "rchar", "read_bytes", "syscr", "nvcsw", "nivcsw")


def quantiles(values):
    v = sorted(values)
    if not v:
        return None
    med = statistics.median(v)
    if len(v) >= 4:
        q1, _, q3 = statistics.quantiles(v, n=4, method="inclusive")
    else:
        q1, q3 = v[0], v[-1]
    return dict(n=len(v), median=med, q1=q1, q3=q3, iqr_rel=(q3 - q1) / med if med else None, min=v[0], max=v[-1])


def detail(phase):
    """Direct intervals from marks inside one phase (never subtracted totals).

    ``x#k enter``/``x#k exit`` pairs give each wrapped call and ``x_total_ns``
    (sum of its call intervals); plain marks split the phase window into
    consecutive spans ``a -> b``.
    """
    out = {}
    marks = phase.get("marks") or []
    pending = {}
    for m in marks:
        label = m["label"]
        if label.endswith(" enter"):
            pending[label[:-6]] = m["t_ns"]
        elif label.endswith(" exit") and label[:-5] in pending:
            call = label[:-5]
            span = m["t_ns"] - pending.pop(call)
            out[f"{call}_ns"] = span
            total = f"{call.split('#')[0]}_total_ns"
            out[total] = out.get(total, 0) + span
    plain = [(m["label"], m["t_ns"]) for m in marks if not m["label"].endswith((" enter", " exit"))]
    if plain:
        seq = [("start", phase["t0_ns"])] + plain + [("end", phase["t1_ns"])]
        for (a, ta), (b, tb) in zip(seq, seq[1:]):
            out[f"{a} -> {b}_ns"] = tb - ta
    return out


def select(attempts, manifest):
    """Per cell: first ``timed`` accepted non-warm-up attempts in block order."""
    cells = defaultdict(list)
    statuses = defaultdict(lambda: defaultdict(int))
    for row in sorted(attempts, key=lambda r: (r["block"], r["order_index"], r.get("retry", 0))):
        key = (row["tool"], row["mesh"])
        statuses[key]["warmup" if row["warmup"] else row["status"]] += 1
        if row["warmup"] or row["status"] != "ok":
            continue
        validate_phase_record(row["result"]["record"])
        if len(cells[key]) < manifest["timed"]:
            cells[key].append(row)
    return cells, statuses


def summarise_cell(rows):
    per_phase = defaultdict(lambda: defaultdict(list))
    labels, fused, unavailable, details = {}, {}, {}, defaultdict(lambda: defaultdict(list))
    totals = defaultdict(list)
    for row in rows:
        rec = row["result"]["record"]
        unavailable.update(rec.get("no_equivalent", {}))
        walls = {}
        for p in rec["phases"]:
            pid = p["phase"]
            walls[pid] = p["wall_ns"]
            labels[pid], fused[pid] = p["label"], p.get("fused")
            for m in METRICS:
                if p.get(m) is not None:
                    per_phase[pid][m].append(p[m])
            per_phase[pid]["gc_collections"].append(sum(p.get("gc_collections") or []))
            for k, v in detail(p).items():
                details[pid][k].append(v)
        totals["data_ready_ns"].append(sum(walls[p] for p in DATA_READY))
        if all(p in walls for p in QUERY_READY):
            totals["query_ready_ns"].append(sum(walls[p] for p in QUERY_READY))
        totals["region_ns"].append(rec["region_ns"])
        totals["probe_overhead_ns"].append(rec["overhead_ns"])
        totals["process_wall_ns"].append(row["process_wall_ns"])
        totals["sentinel_drift"].append(row["sentinel_drift"])
    phases = {}
    for pid in PHASES:
        if pid in per_phase:
            phases[pid] = dict(label=labels[pid], fused=fused[pid],
                               **{m: quantiles(v) for m, v in per_phase[pid].items()},
                               detail={k: quantiles(v) for k, v in details[pid].items()})
    out = dict(n=len(rows), phases=phases, no_equivalent=unavailable,
               totals={k: quantiles(v) for k, v in totals.items()})
    if "query_ready_ns" not in totals:
        out["totals"]["query_ready_ns"] = "no equivalent"
    out["flags"] = sorted(f"{pid} wall IQR/median {q['wall_ns']['iqr_rel']:.1%}" for pid, q in phases.items()
                          if q["wall_ns"]["iqr_rel"] is not None and q["wall_ns"]["iqr_rel"] > 0.03)
    dr = out["totals"]["data_ready_ns"]
    if dr and dr["iqr_rel"] is not None and dr["iqr_rel"] > 0.03:
        out["flags"].append(f"data-ready IQR/median {dr['iqr_rel']:.1%}")
    return out


def fit_linear(points):
    """OLS t = a + b*N on (N, t) pairs; returns a, b, standard errors and R^2."""
    n = len(points)
    if n < 3:
        return None
    xs, ys = [p[0] for p in points], [p[1] for p in points]
    mx, my = sum(xs) / n, sum(ys) / n
    sxx = sum((x - mx) ** 2 for x in xs)
    sxy = sum((x - mx) * (y - my) for x, y in zip(xs, ys))
    b = sxy / sxx
    a = my - b * mx
    resid = [y - (a + b * x) for x, y in zip(xs, ys)]
    sse = sum(r * r for r in resid)
    sst = sum((y - my) ** 2 for y in ys)
    s2 = sse / (n - 2) if n > 2 else float("nan")
    se_b = math.sqrt(s2 / sxx) if sxx else float("nan")
    se_a = math.sqrt(s2 * (1 / n + mx * mx / sxx)) if sxx else float("nan")
    loglog = None
    if all(x > 0 and y > 0 for x, y in points):
        lx, ly = [math.log(x) for x in xs], [math.log(y) for y in ys]
        mlx, mly = sum(lx) / n, sum(ly) / n
        loglog = sum((u - mlx) * (v - mly) for u, v in zip(lx, ly)) / sum((u - mlx) ** 2 for u in lx)
    return dict(n_points=n, a_s=a, b_s_per_node=b, se_a_s=se_a, se_b_s_per_node=se_b,
                r2=1 - sse / sst if sst else None, loglog_slope=loglog,
                n_range=[min(xs), max(xs)])


def fits(summary_cells, manifest):
    sizes = {m["name"]: m["n_nodes"] for m in manifest["meshes"] if m["family"] == "uniform"}
    series = defaultdict(lambda: defaultdict(list))
    for (tool, mesh), cell in summary_cells.items():
        if mesh not in sizes or not cell["n"]:
            continue
        for pid, q in cell["phases"].items():
            series[tool][pid].append((sizes[mesh], q["wall_ns"]["median"] / 1e9))
        for key in ("data_ready_ns", "query_ready_ns"):
            q = cell["totals"].get(key)
            if isinstance(q, dict):
                series[tool][key.replace("_ns", "")].append((sizes[mesh], q["median"] / 1e9))
    return {tool: {k: fit_linear(sorted(v)) for k, v in by.items()} for tool, by in series.items()}


def summarise(attempts, manifest):
    cells, statuses = select(attempts, manifest)
    summary = {}
    for m in manifest["meshes"]:
        for tool in manifest["tools"]:
            key = (tool, m["name"])
            rows = cells.get(key, [])
            cell = summarise_cell(rows) if rows else dict(n=0)
            counts = dict(statuses.get(key, {}))
            cell["attempt_status_counts"] = counts
            cell["status"] = ("ok" if cell["n"] >= manifest["timed"] else "short" if cell["n"] else "rejected")
            if not cell["n"]:
                reasons = sorted({r.get("reason") for r in attempts if (r["tool"], r["mesh"]) == key and r.get("reason")})
                cell["reasons"] = reasons
            summary[key] = cell
    adj = {}
    for m in manifest["meshes"]:
        got = {t: {r["result"]["extra"].get("edge2vert_sha256") for r in cells.get((t, m["name"]), [])}
               for t in ("chilmesh-cpp", "chilmesh-python")}
        if got["chilmesh-cpp"] and got["chilmesh-python"]:
            adj[m["name"]] = "equal" if got["chilmesh-cpp"] == got["chilmesh-python"] and len(got["chilmesh-cpp"]) == 1 else "DIFFERENT"
    return dict(cells={f"{t}|{m}": v for (t, m), v in summary.items()}, fits=fits(summary, manifest),
                adjacency_backend_equivalence=adj,
                drift_limit=manifest.get("drift_limit"), drift_retries=manifest.get("drift_retries"),
                attempts_by_status=dict(_count(r["status"] for r in attempts)),
                steal_jiffies_total=sum((r.get("steal_jiffies") or [0])[0] or 0 for r in attempts),
                selection=f"block 0..{manifest['warmup'] - 1} warm-up discarded; first {manifest['timed']} accepted of blocks "
                          f"{manifest['warmup']}..{manifest['blocks'] - 1}; sentinel drift limit "
                          f"{manifest.get('drift_limit', 0.03):.0%} with {manifest.get('drift_retries', 0)} immediate retries")


def _count(values):
    out = defaultdict(int)
    for v in values:
        out[v] += 1
    return out


def _ms(q):
    return "—" if not isinstance(q, dict) else f"{q['median'] / 1e6:.2f}"


def markdown(result, manifest):
    cells = {tuple(k.split("|")): v for k, v in result["cells"].items()}
    tools = manifest["tools"]
    lines = [f"# Phase campaign {manifest['campaign_id']}", "", result["selection"],
             f"Attempts by status: {result['attempts_by_status']}; steal jiffies over all attempts: {result['steal_jiffies_total']}.",
             f"Staging: {manifest['staging']} ({manifest['staging_fs']}).", ""]
    lines += ["## Data-ready (P1-P4) and query-ready (P1-P5q) medians, ms", "",
              "| mesh | N | " + " | ".join(f"{t} data" for t in tools) + " | " + " | ".join(f"{t} query" for t in tools) + " |",
              "|---|---:|" + "---:|" * (2 * len(tools))]
    for m in manifest["meshes"]:
        row = [m["name"], str(m["n_nodes"])]
        for kind in ("data_ready_ns", "query_ready_ns"):
            for t in tools:
                c = cells[(t, m["name"])]
                if c["status"] == "rejected":
                    row.append("rejected")
                    continue
                q = c["totals"].get(kind)
                row.append("no equivalent" if q == "no equivalent" else _ms(q) + ("*" if c["flags"] else ""))
        lines.append("| " + " | ".join(row) + " |")
    lines += ["", "`*` = a phase or data-ready IQR/median over 3%; `rejected` = no accepted attempt (see reasons).", ""]
    lines += ["## Per-phase wall medians, ms (fused phases marked f)", ""]
    for t in tools:
        lines += [f"### {t}", "", "| mesh | " + " | ".join(PHASES) + " | RSS growth P1..P7 (MB) |", "|---|" + "---:|" * (len(PHASES) + 1)]
        for m in manifest["meshes"]:
            c = cells[(t, m["name"])]
            if c["status"] == "rejected":
                lines.append(f"| {m['name']} | rejected: {'; '.join(c.get('reasons', []))[:200]} |")
                continue
            vals, growth = [], []
            for pid in PHASES:
                q = c["phases"].get(pid)
                if q is None:
                    vals.append("n/e" if pid in c["no_equivalent"] else "—")
                    continue
                vals.append(_ms(q["wall_ns"]) + (" f" if q["fused"] else ""))
                growth.append(f"{q['rss_growth_kb']['median'] / 1024:.1f}" if q.get("rss_growth_kb") else "?")
            lines.append(f"| {m['name']} | " + " | ".join(vals) + f" | {' / '.join(growth)} |")
        lines.append("")
    lines += ["## Fits t = a + b*N (uniform series, medians)", "", "| tool | phase | a (ms) | b (us/node) | R^2 | log-log slope |", "|---|---|---:|---:|---:|---:|"]
    for t, by in result["fits"].items():
        for k, f in sorted(by.items(), key=lambda kv: (kv[0] not in PHASES, PHASES.index(kv[0]) if kv[0] in PHASES else 0, kv[0])):
            if f:
                lines.append(f"| {t} | {k} | {f['a_s'] * 1e3:.1f} ± {f['se_a_s'] * 1e3:.1f} | {f['b_s_per_node'] * 1e6:.3f} ± {f['se_b_s_per_node'] * 1e6:.3f} | "
                             f"{f['r2']:.4f} | {f['loglog_slope'] if f['loglog_slope'] is None else round(f['loglog_slope'], 3)} |")
    lines += ["", f"Adjacency C++ vs Python Edge2Vert hash: {result['adjacency_backend_equivalence']}", ""]
    return "\n".join(lines)


def write_report(campaign_dir, manifest_path=None):
    campaign_dir = Path(campaign_dir)
    manifest = json.loads(Path(manifest_path or campaign_dir / "campaign.json").read_text())
    from .runner import load_attempts
    attempts = load_attempts(campaign_dir / "attempts.jsonl")
    result = summarise(attempts, manifest)
    (campaign_dir / "summary.json").write_text(json.dumps(result, indent=1, sort_keys=True, allow_nan=True))
    md = markdown(result, manifest)
    (campaign_dir / "summary.md").write_text(md)
    return result, md
