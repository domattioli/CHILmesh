"""Pass or fail for one finished fair campaign, on the bench machine or on a downloaded copy.

``run_verdict`` judges one run. The controller uses it to stop early, ``check_campaign`` uses it for the final gate,
so a run that ends a mesh early can never pass the gate. The gate reads saved files only. It does not need the mesh,
the raw result.json files or the machine. No sampling rule is defined here: the records and load modules own them.
"""
from __future__ import annotations

import collections
import hashlib
import json
from pathlib import Path

from . import campaign, machine, records
from .aggregate import METRICS, summarize_metric
from .w2.tools import operation_contract

# The five measured cells of the bench. A campaign may hold more; every measured cell in it must pass.
REQUIRED_CELLS = (("chilmesh", "parse"), ("adcircpy", "parse"), ("ocsmesh", "parse"),
                  ("chilmesh", "adjacency-cpp"), ("chilmesh", "adjacency-python"))
MAX_GAP_S = campaign.SAMPLER_POLICY["max_gap_s"] + 1e-12
CONTENT = {"n_nodes": "header_node_count", "n_elems": "header_element_count",
           "node_sha256": "canonical_node_sha256", "element_sha256": "canonical_element_sha256"}


def _limit_reasons(row):
    """Why a failed run is not a tool that ran into its own time or memory limit; empty when it is."""
    t, p, m = row["termination"], row["protocol"], row["measurement"]
    trigger, limits, samples = t["trigger"], t["limits"], m["samples"] or []
    if row["tool"] == "chilmesh":
        return ["CHILmesh did not finish"]
    if trigger not in ("timeout", "rss-limit"):
        return [f"ended by {trigger}, not by a limit"]
    reasons = []
    if limits not in campaign.LIMITS.values():
        reasons.append("limits differ from the policy")
    elif trigger == "timeout" and not (m["process_wall_s"] or 0) >= limits["wall_s"]:
        reasons.append("ended before the time limit")
    elif trigger == "rss-limit" and not (samples and (samples[-1]["rss_bytes"] or 0) > limits["rss_bytes"]):
        reasons.append("no memory sample above the limit")
    if p["start_s"] is None:
        reasons.append("the limit was hit before the read started")
    elif p["end_s"] is not None:
        reasons.append("the read had finished; the limit was hit in the output check")
    stamps = [s["monotonic_s"] for s in samples]
    if (not stamps or t["spawn_s"] is None or stamps[0] - t["spawn_s"] > MAX_GAP_S
            or any(not 0 <= b - a <= MAX_GAP_S for a, b in zip(stamps, stamps[1:]))):
        reasons.append("memory sample gap")
    if any(s["rss_bytes"] is None or s["descendants"] for s in samples):
        reasons.append("memory sample missing, or the tool started other processes")
    reasons += [f"{key} check failed" for key in ("cache", "load") if row["measurement_validity"][key]["valid"] is not True]
    return reasons


def run_verdict(row):
    """('ok' | 'limit' | 'skip' | 'bad', reason). 'skip' is a cell that has no contract, so nothing ran."""
    if row["outcome"] == "ok":
        return "ok", ""
    if row["outcome"] == "not-comparable":
        return "skip", ""
    if row["outcome"] == "failed":
        reasons = _limit_reasons(row)
        if not reasons:
            return "limit", row["termination"]["trigger"]
        return "bad", f"failed: {row['reason']} ({'; '.join(reasons)})"
    causes = [f"{key}: {check['reason']}" for key, check in row["measurement_validity"].items() if not check["valid"]]
    causes += (row["load"].get("reasons") or []) + (row["measurement"].get("coverage_reasons") or [])
    return "bad", f"{row['outcome']}: {row['reason']}" + (f" ({'; '.join(causes)})" if row["outcome"] == "invalid" and causes else "")


def stop_reason(row):
    """The reason to end this mesh now, or None."""
    verdict, reason = run_verdict(row)
    return f"{row['tool']} {row['operation']} {reason}" if verdict == "bad" else None


def _sidecar_reasons(directory, row):
    for section, field in (("measurement", "samples"), ("termination", "stdout"), ("termination", "stderr")):
        path, digest = row[section].get(field + "_path"), row[section].get(field + "_sha256")
        if not path or not digest:
            yield f"no {field} file recorded"
            continue
        file = directory / path
        if Path(path).is_absolute() or not file.resolve().is_relative_to(directory.resolve()):
            yield f"{field} path is not relative to the campaign"
        elif not file.is_file():
            yield f"{field} file is missing"
        else:
            raw = file.read_bytes()
            if hashlib.sha256(raw).hexdigest() != digest:
                yield f"{field} file differs from its recorded hash"
            elif field == "samples" and json.loads(raw) != row["measurement"]["samples"]:
                yield "samples differ from the record"


def _load_reasons(row):
    """Judge the saved observations again instead of trusting the saved verdict."""
    t, load = row["termination"], row["load"]
    if not load["observations"] or t["launch_s"] is None:
        return ["no load observations"]
    again = machine.evaluate_load(load["observations"], launch_s=t["launch_s"], spawn_s=t["spawn_s"], host_id=row["host_id"],
                                  allocation=row["host_allocation"], child_cgroup=t["cgroup"], require_child_cgroup=True)
    return [] if again["verdict"] == load["verdict"] == "clean" else [f"load: {', '.join(again['reasons']) or load['verdict']}"]


def _topology(row):
    return ((row.get("adapter_result") or {}).get("operation_output") or {}).get("topology_sha256")


def _row_reasons(directory, row, entry, manifest, references, commit):
    reasons = []
    contract = operation_contract(entry["tool"], entry["operation"], options=row["options"])
    if (any(row[k] != entry[k] for k in ("cell_id", "series_id", "repeat_index", "execution_order", "tool", "operation", "backend"))
            or row["manifest_sha256"] != manifest["manifest_sha256"] or row["campaign_id"] != manifest["campaign_id"]
            or row["contract_id"] != contract["contract_id"] or row["host_id"] != manifest["host_id"]):
        reasons.append("differs from the frozen schedule or contract")
    if row["chilmesh_git_sha"] != commit:
        reasons.append(f"measured commit {row['chilmesh_git_sha']}")
    verdict, why = run_verdict(row)
    if verdict == "skip":
        return verdict, reasons if contract["equivalence"] == "not-comparable" else reasons + ["marked not comparable"]
    if verdict == "bad":
        return verdict, reasons + [why]
    reasons += _sidecar_reasons(directory, row)
    reasons += _load_reasons(row)
    ref = references.get(row["reference_id"]) or {}
    if ref.get("name") != entry["mesh"] or ref.get("verification_state") != "verified":
        reasons.append("no verified independent reference")
    if verdict == "limit":
        return verdict, reasons
    seen = row["output_verification"]
    if any(ref.get(key) is None or seen.get(name) != ref[key] for name, key in CONTENT.items()):
        reasons.append("output differs from the independent reference")
    if entry["operation"].startswith("adjacency-"):
        actual = (row.get("adapter_result") or {}).get("actual_backend") or {}
        reasons += [f"{part} ran on {actual.get(part)}, not on {entry['backend']}" for part in ("adjacency", "peel")
                    if actual.get(part) != entry["backend"]]
        if not _topology(row):
            reasons.append("no hash of the edges and layers")
    m, t, p = row["measurement"], row["termination"], row["protocol"]
    stamps = [s["monotonic_s"] for s in m["samples"] if t["launch_s"] <= s["monotonic_s"] <= p["end_s"]]
    if not stamps or t["spawn_s"] is None or stamps[0] - t["spawn_s"] > MAX_GAP_S or p["end_s"] - stamps[-1] > MAX_GAP_S:
        reasons.append("memory samples do not cover the start or the end")
    return verdict, reasons


def check_campaign(directory, commit, mesh_sha256=None):
    """(problems, notes, number of accepted runs) for one campaign folder with evidence/, attempts/ and raw/."""
    directory, problems, notes = Path(directory), [], []
    evidence = directory / "evidence"
    try:
        manifest = campaign.validate_manifest(json.loads((evidence / "campaign.json").read_text()), require_ready=True)
        raw = (evidence / "references.json").read_bytes()
        if json.loads((evidence / "reference-hashes.json").read_text())["references.json"] != hashlib.sha256(raw).hexdigest():
            problems.append("references.json differs from its recorded hash")
        references = json.loads(raw)
        index = {r["repeat_id"]: r for r in json.loads((evidence / "record-hashes.json").read_text())["records"]}
    except (OSError, ValueError, KeyError, TypeError) as exc:
        return [f"campaign evidence unusable: {type(exc).__name__}: {exc}"], notes, 0
    meshes = manifest["meshes"]
    if manifest["chilmesh_git_sha"] != commit:
        problems.append(f"campaign commit is {manifest['chilmesh_git_sha']}")
    built = [e["source_revision"] for e in manifest["environment_manifests"] if e["tool_distribution"] == "chilmesh"]
    if len(built) != 1 or built[0].rpartition("@")[2] != commit:
        problems.append(f"installed CHILmesh is {built}")
    if mesh_sha256 and {r.get("raw_file_sha256") for r in references.values()} != {mesh_sha256}:
        problems.append("mesh file is not the expected one (SHA-256)")
    if manifest["previous_series_id"]:
        notes.append(f"replaces {manifest['previous_campaign_id']}/{manifest['previous_series_id']}: {manifest['replacement_rationale']}")
    planned = collections.Counter((e["mesh"], e["tool"], e["operation"]) for e in manifest["schedule"])
    for mesh in meshes:
        repeats = campaign.REPEATS["stofs" if "stofs" in mesh.lower() else "small"]
        problems += [f"{mesh}: {tool} {op} is scheduled {planned[mesh, tool, op]} times, not {repeats}"
                     for tool, op in REQUIRED_CELLS if planned[mesh, tool, op] != repeats]
    if set(index) != {e["repeat_id"] for e in manifest["schedule"]}:
        problems.append("the list of runs differs from the schedule")
    never, accepted, cells, topology = collections.Counter(), 0, collections.defaultdict(list), collections.defaultdict(set)
    for entry in manifest["schedule"]:  # one record at a time: a long run holds many samples
        label = f"{entry['mesh']}: {entry['tool']} {entry['operation']} repeat {entry['repeat_index']}"
        try:
            row = records.read_record(evidence / index[entry["repeat_id"]]["path"], expected_sha256=index[entry["repeat_id"]]["sha256"])
            verdict, reasons = _row_reasons(directory, row, entry, manifest, references, commit)
            if row["outcome"] == "not-run":  # one line for all of them, not one for each
                never[row["reason"]] += 1
                continue
        except (OSError, ValueError, KeyError, TypeError, AttributeError) as exc:
            verdict, reasons = "bad", [f"record unusable: {type(exc).__name__}: {exc}"]
        problems += [f"{label}: {reason}" for reason in reasons]
        if not reasons and verdict in ("ok", "limit"):
            accepted += 1
            if entry["operation"].startswith("adjacency-"):
                topology[entry["mesh"]].add(_topology(row))
            cells[entry["mesh"], entry["tool"], entry["operation"]].append((entry["repeat_id"], verdict, row["measurement"]))
    problems += [f"{count} runs never started: {reason}" for reason, count in never.items()]
    problems += [f"{mesh}: the runs do not all give the same edges and layers" for mesh, seen in topology.items() if len(seen) > 1]
    for (mesh, tool, op), runs in cells.items():
        limited = sum(verdict == "limit" for _, verdict, _ in runs)
        if limited:
            notes.append(f"{mesh}: {tool} {op} hit its limit in {limited} of {len(runs)} runs")
        wide = [name for name, unit in METRICS.items()
                if summarize_metric([(i, m[name]) for i, v, m in runs if v == "ok"], unit=unit)["unstable"]]
        if wide and limited < len(runs):
            notes.append(f"{mesh}: {tool} {op} spread above 10%, no comparison claim: {', '.join(wide)}")
    return problems, notes, accepted


def main(directories, commit, mesh_sha256=None):
    """Print the result of every campaign; 0 only when all of them pass."""
    failed = total = 0
    for directory in directories:
        problems, notes, accepted = check_campaign(directory, commit, mesh_sha256)
        for line in problems:
            print(f"GATE PROBLEM {directory}: {line}")
        for line in notes:
            print(f"GATE NOTE {directory}: {line}")
        print(f"GATE {'FAILED' if problems else 'OK'} {directory}: {accepted} accepted runs, {len(problems)} problems")
        failed += bool(problems)
        total += accepted
    print(f"GATE {'FAILED' if failed else 'OK'}: {total} accepted runs in {len(directories)} campaigns")
    return 1 if failed or not directories else 0
