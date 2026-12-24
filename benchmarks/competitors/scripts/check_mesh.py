"""Early check of one mesh on the bench machine, before any timed run.

mesh:     read the mesh once with the real CHILmesh worker, under the limits of its mesh class, and
          require that the C++ backend did both the edge numbering and the layer peel. When C++ declines
          a mesh, CHILmesh answers from Python, so every timed adjacency-cpp run would be invalid.
prepared: require that a prepared campaign can run every cell that it schedules.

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
from benchmarks.competitors.scripts.prepare_fair_campaign import NETCDF_OPERATION, OPERATIONS, TOOLS, _sha, command_for
from benchmarks.competitors.w2 import tools

RESULT_PER_INPUT = 1.25  # bytes of one raw result.json per byte of fort.14
FIXED_PER_INPUT = 6  # mesh, reference files with their sort scratch, two NetCDF files


def mesh_class(name):
    return "stofs" if "stofs" in name.lower() else "small"  # same rule as campaign._layout


def disk_needed(size, name):
    """Bytes that one campaign on a fort.14 of ``size`` bytes writes, the evidence archive included."""
    cells = sum(tools.operation_contract(t, op if isinstance(op, str) else op[0])["equivalence"] != "not-comparable"
                for op in OPERATIONS for t in TOOLS)
    raw = cells * campaign.REPEATS[mesh_class(name)] * RESULT_PER_INPUT
    return int(size * (FIXED_PER_INPUT + raw * 1.5))


def backend_reasons(result):
    actual = (result.get("adapter_result") or {}).get("actual_backend") or {}
    wrong = [f"{part} ran on {actual.get(part) or 'an unreported backend'}" for part in ("adjacency", "peel")
             if actual.get(part) != "cpp"]
    return ["the C++ backend declined this mesh: " + ", ".join(wrong)] if wrong else []


def check_mesh(name, path, out_dir, python, *, runner=run_measured, ram=None, free=None):
    """Reasons not to run the campaign on this mesh (empty when it may run), and a summary line."""
    path, limits = Path(path), campaign.LIMITS[mesh_class(name)]
    reasons = []
    ram = machine._ram_bytes() if ram is None else ram
    free = shutil.disk_usage(out_dir).free if free is None else free
    if ram is None or ram <= limits["rss_bytes"]:
        reasons.append(f"memory {ram} bytes is not above the limit of one run ({limits['rss_bytes']} bytes)")
    need = disk_needed(path.stat().st_size, name)
    if free < need:
        reasons.append(f"free disk {free} bytes is below the {need} bytes that this campaign can write")
    if reasons:
        return reasons, ""
    with tempfile.TemporaryDirectory(dir=out_dir, prefix="check-") as work:
        env = {**os.environ, **campaign.THREAD_ENV, "PYTHONPATH": str(machine.REPO_ROOT), "CHILMESH_BACKEND": "cpp"}
        env.pop("VALENCE_TOKEN", None)
        result = runner(command_for("chilmesh", "adjacency-cpp", python, str(path), str(Path(work) / "output.json")),
                        timeout_s=limits["wall_s"], rss_limit_bytes=limits["rss_bytes"], env=env,
                        cwd=str(machine.REPO_ROOT), repeat_id="early-check", artifact_dir=Path(work) / "raw")
    if result["status"] != "ok":
        tail = (result.get("stderr_tail") or "").strip().splitlines()[-1:]
        reasons.append("CHILmesh cannot do one untimed run: " + "; ".join([result.get("reason") or "failed", *tail]))
    else:
        reasons += backend_reasons(result)
    out = (result.get("adapter_result") or {}).get("output") or {}
    peak = result.get("peak_rss_bytes") or 0
    return reasons, (f"nodes {out.get('n_nodes')} elements {out.get('n_elems')} process wall {result.get('wall_s') or 0:.0f} s "
                     f"of {limits['wall_s']} s, peak memory {peak / 2**30:.1f} GiB of {limits['rss_bytes'] / 2**30:.0f} GiB")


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
    ap.add_argument("--python", default="/opt/fair/chilmesh/bin/python")
    args = ap.parse_args(argv)
    out, detail = Path(args.out_dir), ""
    if args.mode == "prepared":
        label = str(out)
        reasons = prepared_reasons(json.loads((out / "campaign.json").read_text()),
                                   json.loads((out / "evidence" / "prepared.json").read_text()))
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
            reasons, detail = check_mesh(args.name, path, out, args.python)
    if detail:
        print(f"check {label}: {detail}")
    print(f"CHECK FAILED {label}: " + "; ".join(reasons) if reasons else f"CHECK OK {label}")
    return 1 if reasons else 0


if __name__ == "__main__":
    sys.exit(main())
