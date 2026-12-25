"""Early check of one mesh on the bench machine, before any timed run.

mesh:     get the mesh file and require enough memory and disk for its campaign.
prepared: require that a prepared campaign can run every cell that it schedules. Then do one untimed run
          of each tool under the limits of the mesh class, and compare its output with the reference as
          the timed runs do. CHILmesh must use the named backend for both the edge numbering and the layer
          peel: when C++ declines a mesh, CHILmesh answers from Python, so every timed adjacency-cpp run
          would be invalid. C++ and Python must give the same edges and layers.

Usage (after ``cgroups setup``, with the base interpreter):
    python -m benchmarks.competitors.scripts.check_mesh mesh --out-dir D --name STOFS2DGlobal_v2.1.14
    python -m benchmarks.competitors.scripts.check_mesh mesh --out-dir D --name EC2015 --path /mesh/ec2015.14
    python -m benchmarks.competitors.scripts.check_mesh prepared --out-dir D

``--sha256`` is the hash that the file must have, from an earlier record or another trusted source.
Without ``--path`` the mesh comes from Valence (VALENCE_TOKEN) into D/meshes, where prepare finds it again.
The last line starts with ``CHECK OK`` or ``CHECK FAILED``. Exit code 1 means: do not start timed runs.
"""
from __future__ import annotations

import argparse
import json
import os
import shutil
import sys
import tempfile
from pathlib import Path

from benchmarks.competitors import campaign, machine, valence
from benchmarks.competitors.measure import run_measured
from benchmarks.competitors.scripts.prepare_fair_campaign import NETCDF_OPERATION, OPERATIONS, TOOLS, _sha
from benchmarks.competitors.verification import verify_output
from benchmarks.competitors.w2 import tools

RESULT_PER_INPUT = 1.25  # bytes of one raw result.json per byte of fort.14
FIXED_PER_INPUT = 6  # mesh, reference files with their sort scratch, two NetCDF files
TRIAL_CELLS = (("chilmesh", "adjacency-cpp"), ("chilmesh", "adjacency-python"), ("adcircpy", "parse"), ("ocsmesh", "parse"))


def mesh_class(name):
    return "stofs" if "stofs" in name.lower() else "small"  # same rule as campaign._layout


def disk_needed(size, name):
    """Bytes that one campaign on a fort.14 of ``size`` bytes writes, the evidence archive included."""
    cells = sum(tools.operation_contract(t, op if isinstance(op, str) else op[0])["equivalence"] != "not-comparable"
                for op in OPERATIONS for t in TOOLS)
    raw = cells * campaign.REPEATS[mesh_class(name)] * RESULT_PER_INPUT
    return int(size * (FIXED_PER_INPUT + raw * 1.5))


def backend_reasons(result, wanted):
    actual = (result.get("adapter_result") or {}).get("actual_backend") or {}
    wrong = [f"{part} ran on {actual.get(part) or 'an unreported backend'}" for part in ("adjacency", "peel")
             if actual.get(part) != wanted]
    return [f"the {wanted} backend did not do this mesh: " + ", ".join(wrong)] if wrong else []


def limit_reasons(name, path, out_dir, *, ram=None, free=None):
    """Reasons why this machine cannot hold the campaign on this mesh; empty when it can."""
    limits, reasons = campaign.LIMITS[mesh_class(name)], []
    ram = machine._ram_bytes() if ram is None else ram
    free = shutil.disk_usage(out_dir).free if free is None else free
    if ram is None or ram <= limits["rss_bytes"]:
        reasons.append(f"memory {ram} bytes is not above the limit of one run ({limits['rss_bytes']} bytes)")
    need = disk_needed(Path(path).stat().st_size, name)
    if free < need:
        reasons.append(f"free disk {free} bytes is below the {need} bytes that this campaign can write")
    return reasons


def trial(name, tool, operation, command, reference, out_dir, *, runner=run_measured):
    """Reasons why one untimed run of this cell would not count, a summary line, and the hash of its edges and layers."""
    limits, label = campaign.LIMITS[mesh_class(name)], f"{tool} {operation}"
    with tempfile.TemporaryDirectory(dir=out_dir, prefix="check-") as work:
        env = {**os.environ, **campaign.THREAD_ENV, "PYTHONPATH": str(machine.REPO_ROOT)}
        env.pop("VALENCE_TOKEN", None)
        if tool == "chilmesh":
            env["CHILMESH_BACKEND"] = operation.rpartition("-")[2]
        result = runner(command, timeout_s=limits["wall_s"], rss_limit_bytes=limits["rss_bytes"], env=env,
                        cwd=str(machine.REPO_ROOT), repeat_id="early-check", artifact_dir=Path(work) / "raw")
    if result["status"] != "ok":
        tail = (result.get("stderr_tail") or "").strip().splitlines()[-1:]
        return [f"{label} cannot do one untimed run: " + "; ".join([result.get("reason") or "failed", *tail])], "", None
    got = result.get("adapter_result") or {}
    proof = verify_output(got.get("output") or {}, reference)
    reasons, topology = [f"{label} output: {reason}" for reason in proof["reasons"]], None
    if operation.startswith("adjacency-"):
        reasons += backend_reasons(result, env["CHILMESH_BACKEND"])
        work = got.get("operation_output") or {}
        topology = work.get("topology_sha256")
        if work.get("verification_state") != "verified":
            reasons.append(f"{label}: {work.get('reason') or 'edges and layers not checked'}")
    peak = result.get("peak_rss_bytes") or 0
    return reasons, (f"{label}: nodes {proof['n_nodes']} elements {proof['n_elems']} process wall {result.get('wall_s') or 0:.0f} s "
                     f"of {limits['wall_s']} s, peak memory {peak / 2**30:.1f} GiB of {limits['rss_bytes'] / 2**30:.0f} GiB"), topology


def trials(manifest, prepared, out_dir, *, runner=run_measured):
    """One untimed run per mesh and tool; yields (reasons, summary line)."""
    for mesh in manifest["meshes"]:
        seen = set()
        for cell in TRIAL_CELLS:
            commands = [prepared["commands"].get(e["repeat_id"]) for e in manifest["schedule"]
                        if (e["mesh"], e["tool"], e["operation"]) == (mesh, *cell)]
            if commands and commands[0]:
                reasons, detail, topology = trial(mesh, *cell, commands[0], prepared["references"][mesh], out_dir, runner=runner)
                if topology and seen - {topology}:
                    reasons.append("C++ and Python give different edges or layers")
                seen |= {topology} - {None}
                yield [f"{mesh}: {reason}" for reason in reasons], f"{mesh} {detail}" if detail else ""


def prepared_reasons(manifest, prepared):
    """Why a prepared campaign would record invalid or missing runs; empty when every cell can run."""
    reasons = [f"no reference for {mesh}: {prepared.get('notes', {}).get(mesh)}"
               for mesh in manifest["meshes"] if mesh not in prepared["references"]]
    for mesh, ref in prepared["references"].items():
        if ref.get("verification_state") != "verified":
            reasons.append(f"{mesh}: reference is {ref.get('verification_state')} "
                           f"({ref.get('precision_token_count_gt17')} numbers with more than 17 digits)")
        if not all((ref.get("file_order_ids_sequential") or {}).get(k) for k in ("nodes", "elements")):
            reasons.append(f"{mesh}: file IDs are not 1..N in order, so CHILmesh output cannot be verified")
    missing = {(e["mesh"], e["operation"], e["tool"]) for e in manifest["schedule"]
               if e["repeat_id"] not in prepared["commands"]
               and tools.operation_contract(e["tool"], e["operation"])["equivalence"] != "not-comparable"}
    reasons += [f"{mesh}: no command for {tool} {op}" + (" (NetCDF conversion failed)" if op == NETCDF_OPERATION else "")
                for mesh, op, tool in sorted(missing)]
    return reasons


def main(argv=None):
    ap = argparse.ArgumentParser()
    ap.add_argument("mode", choices=["mesh", "prepared"])
    ap.add_argument("--out-dir", required=True)
    ap.add_argument("--name")
    ap.add_argument("--path", help="local fort.14; without it the mesh comes from Valence")
    ap.add_argument("--sha256", help="refuse the mesh unless its file has this SHA-256")
    args = ap.parse_args(argv)
    out = Path(args.out_dir)
    if args.mode == "prepared":
        label = str(out)
        manifest = json.loads((out / "campaign.json").read_text())
        prepared = json.loads((out / "evidence" / "prepared.json").read_text())
        reasons = prepared_reasons(manifest, prepared)
        if not reasons:
            for found, detail in trials(manifest, prepared, out):
                reasons += found
                if detail:
                    print(f"check {detail}", flush=True)
    else:
        if not args.name:
            ap.error("mesh needs --name")
        label, path = args.name, args.path
        out.mkdir(parents=True, exist_ok=True)
        reasons = []
        if path is None:
            fetched = valence.fetch_mesh_file(args.name, out / "meshes")
            path = fetched.get("path")
            if fetched["status"] != "ok":
                reasons = [fetched["reason"]]
        if not reasons and args.sha256 and _sha(path) != args.sha256:
            reasons = ["the mesh file does not have the expected SHA-256"]
        if not reasons:
            reasons = limit_reasons(args.name, path, out)
    print(f"CHECK FAILED {label}: " + "; ".join(reasons) if reasons else f"CHECK OK {label}")
    return 1 if reasons else 0


if __name__ == "__main__":
    sys.exit(main())
